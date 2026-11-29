package crmath

import (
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

// TestNoUnintendedFMAContraction verifies via go/ast + go/types that no
// production file in package crmath contains an unguarded float64 multiplication
// directly feeding an addition or subtraction (which Go's compiler is allowed
// to fuse into FMA differently across architectures unless wrapped in float64(...)).
func TestNoUnintendedFMAContraction(t *testing.T) {
	if build.Default.GOROOT == "" {
		if out, err := exec.Command("go", "env", "GOROOT").Output(); err == nil {
			if goroot := strings.TrimSpace(string(out)); goroot != "" {
				build.Default.GOROOT = goroot
				t.Setenv("GOROOT", goroot)
			}
		}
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

	isFloat64 := func(e ast.Expr) bool {
		tv, ok := info.Types[e]
		if !ok || tv.Type == nil {
			return false
		}
		b, ok := tv.Type.Underlying().(*types.Basic)
		return ok && (b.Kind() == types.Float64 || b.Kind() == types.UntypedFloat)
	}

	unwrapParens := func(e ast.Expr) ast.Expr {
		for {
			if p, ok := e.(*ast.ParenExpr); ok {
				e = p.X
				continue
			}
			return e
		}
	}

	isUnguardedMul := func(e ast.Expr) bool {
		e = unwrapParens(e)
		if u, ok := e.(*ast.UnaryExpr); ok && (u.Op == token.SUB || u.Op == token.ADD) {
			e = unwrapParens(u.X)
		}
		bin, ok := e.(*ast.BinaryExpr)
		if !ok || bin.Op != token.MUL {
			return false
		}
		// Constant folding (e.g. 2*math.Pi) has a non-nil constant Value and cannot contract at runtime.
		if tv, ok := info.Types[bin]; ok && tv.Value != nil {
			return false
		}
		return isFloat64(bin)
	}

	var violations int
	for _, f := range files {
		ast.Inspect(f, func(n ast.Node) bool {
			bin, ok := n.(*ast.BinaryExpr)
			if !ok {
				return true
			}
			if bin.Op != token.ADD && bin.Op != token.SUB {
				return true
			}
			if !isFloat64(bin) {
				return true
			}
			if isUnguardedMul(bin.X) || isUnguardedMul(bin.Y) {
				pos := fset.Position(bin.Pos())
				t.Errorf("unguarded float64 mul+add/sub (FMA-contractable) at %s", pos)
				violations++
			}
			return true
		})
	}
	if violations == 0 {
		t.Logf("checked %d production files: 0 unguarded float64 mul+add/sub expressions", len(files))
	}
}
