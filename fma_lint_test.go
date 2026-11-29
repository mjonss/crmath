// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package crmath

import (
	"fmt"
	"go/ast"
	"go/build"
	"go/importer"
	"go/parser"
	"go/token"
	"go/types"
	"os"
	"os/exec"
	"path/filepath"
	"strings"
	"testing"
)

func ensureGoRoot(t *testing.T) {
	t.Helper()
	if build.Default.GOROOT != "" {
		return
	}
	out, err := exec.Command("go", "env", "GOROOT").Output()
	if err != nil {
		return
	}
	goroot := strings.TrimSpace(string(out))
	if goroot == "" {
		return
	}
	prev := build.Default.GOROOT
	build.Default.GOROOT = goroot
	t.Cleanup(func() {
		build.Default.GOROOT = prev
	})
	t.Setenv("GOROOT", goroot)
}

// checkNoUnintendedFMA verifies that every runtime (non-constant) float64
// multiplication (* or *=) is immediately enclosed in an explicit float64(...)
// conversion. Per the Go language spec ("Floating-point operators"), the
// compiler may contract multiplications with additions/subtractions even across
// statements or inlined calls unless guarded by an explicit float64(...)
// rounding barrier.
func checkNoUnintendedFMA(fset *token.FileSet, files []*ast.File, info *types.Info) []string {
	isFloat64 := func(e ast.Expr) bool {
		tv, ok := info.Types[e]
		if !ok || tv.Type == nil {
			return false
		}
		b, ok := tv.Type.Underlying().(*types.Basic)
		return ok && (b.Kind() == types.Float64 || b.Kind() == types.UntypedFloat)
	}

	isFloat64Conv := func(c *ast.CallExpr) bool {
		if len(c.Args) != 1 {
			return false
		}
		id, ok := c.Fun.(*ast.Ident)
		if !ok || id.Name != "float64" {
			return false
		}
		tv, ok := info.Types[c]
		if !ok || tv.Type == nil {
			return false
		}
		b, ok := tv.Type.Underlying().(*types.Basic)
		return ok && b.Kind() == types.Float64
	}

	var violations []string
	for _, f := range files {
		// Track parent stack during AST walk so we know whether a MUL is directly
		// wrapped in float64(...) (possibly through parentheses or unary +/-).
		var stack []ast.Node
		ast.Inspect(f, func(n ast.Node) bool {
			if n == nil {
				stack = stack[:len(stack)-1]
				return false
			}
			defer func() {
				// Push handled below; pop happens on nil visit.
			}()
			switch node := n.(type) {
			case *ast.AssignStmt:
				if node.Tok == token.MUL_ASSIGN && len(node.Lhs) == 1 && isFloat64(node.Lhs[0]) {
					violations = append(violations, fmt.Sprintf("unguarded float64 *= (FMA-contractable across statements) at %s", fset.Position(node.Pos())))
				}
			case *ast.BinaryExpr:
				if node.Op == token.MUL && isFloat64(node) {
					// Compile-time constant multiplications (e.g. 2*math.Pi) cannot contract at runtime.
					if tv, ok := info.Types[node]; ok && tv.Value != nil {
						break
					}
					guarded := false
					for i := len(stack) - 1; i >= 0; i-- {
						switch p := stack[i].(type) {
						case *ast.ParenExpr:
							continue
						case *ast.UnaryExpr:
							if p.Op == token.ADD || p.Op == token.SUB {
								continue
							}
						case *ast.CallExpr:
							if isFloat64Conv(p) {
								guarded = true
							}
						}
						break
					}
					if !guarded {
						violations = append(violations, fmt.Sprintf("unguarded float64 multiplication (must wrap in float64(...)) at %s", fset.Position(node.Pos())))
					}
				}
			}
			stack = append(stack, n)
			return true
		})
	}
	return violations
}

// TestNoUnintendedFMAContraction verifies via go/ast + go/types that every
// runtime float64 multiplication in package crmath is guarded by float64(...),
// preventing unintended FMA contraction within expressions, across statements,
// in compound assignments (+=/-=/*=), or across inlined helpers.
func TestNoUnintendedFMAContraction(t *testing.T) {
	ensureGoRoot(t)
	if _, err := os.Stat("go.mod"); err != nil {
		t.Fatalf("expected go.mod in current directory: %v", err)
	}

	fset := token.NewFileSet()
	entries, err := os.ReadDir(".")
	if err != nil {
		t.Fatalf("readdir: %v", err)
	}
	var files []*ast.File
	for _, e := range entries {
		name := e.Name()
		if e.IsDir() || strings.HasPrefix(name, ".") || !strings.HasSuffix(name, ".go") || strings.HasSuffix(name, "_test.go") || name == "oracle_cgo.go" {
			continue
		}
		f, err := parser.ParseFile(fset, filepath.Join(".", name), nil, 0)
		if err != nil {
			t.Fatalf("parse %s: %v", name, err)
		}
		files = append(files, f)
	}

	info := &types.Info{
		Types: make(map[ast.Expr]types.TypeAndValue),
	}
	cfg := types.Config{
		Importer: importer.Default(),
	}
	if _, err := cfg.Check("crmath", fset, files, info); err != nil {
		t.Fatalf("typecheck: %v", err)
	}

	violations := checkNoUnintendedFMA(fset, files, info)
	for _, v := range violations {
		t.Error(v)
	}
	if len(violations) == 0 {
		t.Logf("checked %d production files: 0 unguarded float64 multiplications", len(files))
	}
}

// TestFMALintCatchesViolations verifies that checkNoUnintendedFMA flags direct
// mul+add, cross-statement mul+add, +=/-=, and *= while allowing guarded
// float64(...) multiplications and compile-time constants.
func TestFMALintCatchesViolations(t *testing.T) {
	ensureGoRoot(t)

	badCases := []struct {
		name string
		src  string
	}{
		{"direct_mul_add", `package p; func f(a, b, c float64) float64 { return a*b + c }`},
		{"cross_stmt_mul", `package p; func f(a, b, c float64) float64 { p := a * b; return p + c }`},
		{"add_assign_mul", `package p; func f(a, b, c float64) float64 { c += a * b; return c }`},
		{"sub_assign_mul", `package p; func f(a, b, c float64) float64 { c -= a * b; return c }`},
		{"mul_assign", `package p; func f(a, b, c float64) float64 { a *= b; return a + c }`},
	}
	for _, tc := range badCases {
		fset := token.NewFileSet()
		f, err := parser.ParseFile(fset, tc.name+".go", tc.src, 0)
		if err != nil {
			t.Fatalf("%s parse: %v", tc.name, err)
		}
		info := &types.Info{Types: make(map[ast.Expr]types.TypeAndValue)}
		cfg := types.Config{Importer: importer.Default()}
		if _, err := cfg.Check("p", fset, []*ast.File{f}, info); err != nil {
			t.Fatalf("%s typecheck: %v", tc.name, err)
		}
		if v := checkNoUnintendedFMA(fset, []*ast.File{f}, info); len(v) == 0 {
			t.Errorf("%s: expected violation, got 0", tc.name)
		}
	}

	goodSrc := `package p
import "math"
func ok(a, b, c float64) float64 {
	const k = 2.0 * math.Pi
	p := float64(a * b)
	c += float64(a * b)
	return float64(p*k) + c + math.FMA(a, b, c)
}
`
	fset := token.NewFileSet()
	f, err := parser.ParseFile(fset, "good.go", goodSrc, 0)
	if err != nil {
		t.Fatalf("good parse: %v", err)
	}
	info := &types.Info{Types: make(map[ast.Expr]types.TypeAndValue)}
	cfg := types.Config{Importer: importer.Default()}
	if _, err := cfg.Check("p", fset, []*ast.File{f}, info); err != nil {
		t.Fatalf("good typecheck: %v", err)
	}
	if v := checkNoUnintendedFMA(fset, []*ast.File{f}, info); len(v) != 0 {
		t.Errorf("good code reported unexpected violations: %v", v)
	}
}
