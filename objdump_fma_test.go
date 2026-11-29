// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package crmath

import (
	"bufio"
	"bytes"
	"go/ast"
	"go/parser"
	"go/token"
	"os"
	"os/exec"
	"path/filepath"
	"regexp"
	"strconv"
	"strings"
	"testing"
)

var (
	fusedOpcodeRe = regexp.MustCompile(`\b(FMADD[DS]|FMSUB[DS]|FNMADD[DS]|FNMSUB[DS]|V?FN?M(ADD|SUB)(132|213|231)?(SD|SS|PD|PS))\b`)
	asmLineRe     = regexp.MustCompile(`^\s+0x[0-9a-f]+\s+\d+\s+\(([^():]+):(\d+)\)\s+(.*)$`)
)

// collectExplicitFMALines returns the set of (file, line) locations covered by
// explicit math.FMA(...) calls in production .go files.
func collectExplicitFMALines(t *testing.T) map[string]bool {
	t.Helper()
	fset := token.NewFileSet()
	entries, err := os.ReadDir(".")
	if err != nil {
		t.Fatalf("readdir: %v", err)
	}
	allowed := make(map[string]bool)
	for _, e := range entries {
		name := e.Name()
		if e.IsDir() || strings.HasPrefix(name, ".") || !strings.HasSuffix(name, ".go") || strings.HasSuffix(name, "_test.go") || name == "oracle_cgo.go" {
			continue
		}
		f, err := parser.ParseFile(fset, name, nil, 0)
		if err != nil {
			t.Fatalf("parse %s: %v", name, err)
		}
		ast.Inspect(f, func(n ast.Node) bool {
			call, ok := n.(*ast.CallExpr)
			if !ok {
				return true
			}
			sel, ok := call.Fun.(*ast.SelectorExpr)
			if !ok || sel.Sel.Name != "FMA" {
				return true
			}
			id, ok := sel.X.(*ast.Ident)
			if !ok || id.Name != "math" {
				return true
			}
			start := fset.Position(call.Pos())
			end := fset.Position(call.End())
			base := filepath.Base(start.Filename)
			for ln := start.Line; ln <= end.Line; ln++ {
				allowed[base+":"+strconv.Itoa(ln)] = true
			}
			return true
		})
	}
	return allowed
}

// TestCompiledCodeNoUnintendedFMA compiles crmath with full optimizations via
// `go build -gcflags=-S` for both arm64 and amd64 (GOAMD64=v3) and verifies
// that every hardware fused multiply-add/sub instruction emitted in production
// code corresponds to an explicit math.FMA(...) call site.
func TestCompiledCodeNoUnintendedFMA(t *testing.T) {
	allowed := collectExplicitFMALines(t)
	if len(allowed) == 0 {
		t.Fatal("expected at least one explicit math.FMA call site in crmath")
	}

	targets := []struct {
		name    string
		goarch  string
		goamd64 string
	}{
		{"arm64", "arm64", ""},
		{"amd64-v3", "amd64", "v3"},
	}

	for _, tgt := range targets {
		t.Run(tgt.name, func(t *testing.T) {
			cmd := exec.Command("go", "build", "-gcflags=-S", ".")
			cmd.Env = append(os.Environ(),
				"CGO_ENABLED=0",
				"GOARCH="+tgt.goarch,
			)
			if tgt.goamd64 != "" {
				cmd.Env = append(cmd.Env, "GOAMD64="+tgt.goamd64)
			}
			out, err := cmd.CombinedOutput()
			if err != nil {
				t.Fatalf("go build -gcflags=-S (%s): %v\n%s", tgt.name, err, out)
			}

			var curFunc string
			var totalFMA, unexpected int
			sc := bufio.NewScanner(bytes.NewReader(out))
			for sc.Scan() {
				line := sc.Text()
				if strings.Contains(line, " STEXT ") {
					fields := strings.Fields(line)
					if len(fields) >= 1 {
						curFunc = fields[0]
					}
					continue
				}
				m := asmLineRe.FindStringSubmatch(line)
				if m == nil {
					continue
				}
				srcFile := filepath.Base(m[1])
				srcLine := m[2]
				asm := m[3]
				if fusedOpcodeRe.MatchString(asm) {
					totalFMA++
					key := srcFile + ":" + srcLine
					if !allowed[key] {
						t.Errorf("%s: unintended fused instruction in %s at %s: %s", tgt.name, curFunc, key, strings.TrimSpace(asm))
						unexpected++
					}
				}
			}
			if err := sc.Err(); err != nil {
				t.Fatalf("scan asm: %v", err)
			}
			if totalFMA == 0 {
				t.Fatalf("%s: expected hardware FMA instructions from explicit math.FMA, found 0", tgt.name)
			}
			if unexpected == 0 {
				t.Logf("%s: verified %d hardware FMA instructions, all matching explicit math.FMA calls (0 unintended)", tgt.name, totalFMA)
			}
		})
	}
}
