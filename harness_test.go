// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

//go:build cmath_oracle

package crmath

import (
	"bufio"
	"math"
	"os"
	"path/filepath"
	"strconv"
	"strings"
	"testing"
)

func sameFloat(got, want float64) bool {
	if math.IsNaN(want) {
		return math.IsNaN(got)
	}
	return math.Float64bits(got) == math.Float64bits(want)
}

type splitMix64 struct {
	state uint64
}

func (r *splitMix64) next() uint64 {
	r.state += 0x9e3779b97f4a7c15
	z := r.state
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
	z = (z ^ (z >> 27)) * 0x94d049bb133111eb
	return z ^ (z >> 31)
}

// nextLogUniform returns a random finite float64 across the entire IEEE 754 range.
func (r *splitMix64) nextAnyFinite() float64 {
	for {
		u := r.next()
		if (u & 0x7ff0000000000000) != 0x7ff0000000000000 {
			return math.Float64frombits(u)
		}
	}
}

// nextRange returns a random float64 with exponent in [minExp, maxExp] and random sign if signed.
func (r *splitMix64) nextRange(minExp, maxExp int, signed bool) float64 {
	u := r.next()
	span := uint64(maxExp - minExp + 1)
	exp := uint64(minExp+1023) + (u % span)
	mant := r.next() & ((1 << 52) - 1)
	sign := uint64(0)
	if signed && (u&(1<<63)) != 0 {
		sign = 1 << 63
	}
	return math.Float64frombits(sign | (exp << 52) | mant)
}

var commonSpecials = []float64{
	0.0,
	math.Copysign(0, -1),
	math.SmallestNonzeroFloat64,
	-math.SmallestNonzeroFloat64,
	math.Float64frombits(0x000fffffffffffff), // max subnormal
	math.Float64frombits(0x800fffffffffffff),
	math.Float64frombits(0x0010000000000000), // min normal
	math.Float64frombits(0x8010000000000000),
	1e-300, -1e-300,
	1e-16, -1e-16,
	1e-9, -1e-9,
	0.25, -0.25,
	0.5, -0.5,
	math.Nextafter(0.5, 0), math.Nextafter(0.5, 1),
	math.Nextafter(-0.5, 0), math.Nextafter(-0.5, -1),
	0.75, -0.75,
	math.Nextafter(1.0, 0), 1.0, math.Nextafter(1.0, 2),
	math.Nextafter(-1.0, 0), -1.0, math.Nextafter(-1.0, -2),
	math.Pi / 4, -math.Pi / 4,
	math.Pi / 2, -math.Pi / 2,
	math.Pi, -math.Pi,
	2 * math.Pi, -2 * math.Pi,
	2.0, -2.0, 3.0, -3.0, 10.0, -10.0, 100.0, -100.0,
	709.782712893384, -709.782712893384, -745.1332191019412,
	1e10, -1e10, 1e100, -1e100, 1e300, -1e300,
	math.MaxFloat64, -math.MaxFloat64,
	math.Inf(1), math.Inf(-1),
	math.NaN(),
	math.Float64frombits(0x7ff4000000000000), // +sNaN
	math.Float64frombits(0xfff4000000000000), // -sNaN
	math.Float64frombits(0x7ff8000000000001), // +qNaN with payload
	math.Float64frombits(0xfff8000000000000), // -qNaN
}

func checkUnary(t *testing.T, name string, gotFn, wantFn func(float64) float64, extra []float64, randCount int, minExp, maxExp int, signed bool) {
	t.Helper()
	var mismatches int
	check := func(x float64) {
		got := gotFn(x)
		want := wantFn(x)
		if !sameFloat(got, want) {
			if mismatches < 15 {
				t.Errorf("%s(%x / %v): got %016x (%v), want %016x (%v)",
					name, math.Float64bits(x), x,
					math.Float64bits(got), got,
					math.Float64bits(want), want)
			}
			mismatches++
		}
	}

	for _, x := range commonSpecials {
		check(x)
	}
	for _, x := range extra {
		check(x)
		if !math.IsNaN(x) && !math.IsInf(x, 0) {
			check(math.Nextafter(x, math.Inf(1)))
			check(math.Nextafter(x, math.Inf(-1)))
		}
	}

	rng := splitMix64{state: 0x123456789abcdef0}
	for i := 0; i < randCount; i++ {
		check(rng.nextRange(minExp, maxExp, signed))
	}
	for i := 0; i < randCount/4; i++ {
		check(rng.nextAnyFinite())
	}
	if mismatches > 0 {
		t.Fatalf("%s: %d total mismatches", name, mismatches)
	}
}

func checkSincos(t *testing.T, gotFn, wantFn func(float64) (float64, float64), extra []float64, randCount int) {
	t.Helper()
	var mismatches int
	check := func(x float64) {
		gs, gc := gotFn(x)
		ws, wc := wantFn(x)
		if !sameFloat(gs, ws) || !sameFloat(gc, wc) {
			if mismatches < 15 {
				t.Errorf("Sincos(%x / %v): got (%016x, %016x), want (%016x, %016x)",
					math.Float64bits(x), x,
					math.Float64bits(gs), math.Float64bits(gc),
					math.Float64bits(ws), math.Float64bits(wc))
			}
			mismatches++
		}
	}

	for _, x := range commonSpecials {
		check(x)
	}
	for _, x := range extra {
		check(x)
		if !math.IsNaN(x) && !math.IsInf(x, 0) {
			check(math.Nextafter(x, math.Inf(1)))
			check(math.Nextafter(x, math.Inf(-1)))
		}
	}

	rng := splitMix64{state: 0xfeedfacecafebeef}
	for i := 0; i < randCount; i++ {
		check(rng.nextRange(-60, 40, true))
	}
	for i := 0; i < randCount/4; i++ {
		check(rng.nextAnyFinite())
	}
	if mismatches > 0 {
		t.Fatalf("Sincos: %d total mismatches", mismatches)
	}
}

func checkBinary(t *testing.T, name string, gotFn, wantFn func(float64, float64) float64, extra [][2]float64, randCount int, xMinExp, xMaxExp int, xSigned bool, yMinExp, yMaxExp int, ySigned bool) {
	t.Helper()
	var mismatches int
	check := func(a, b float64) {
		got := gotFn(a, b)
		want := wantFn(a, b)
		if !sameFloat(got, want) {
			if mismatches < 15 {
				t.Errorf("%s(%016x [%v], %016x [%v]): got %016x (%v), want %016x (%v)",
					name, math.Float64bits(a), a, math.Float64bits(b), b,
					math.Float64bits(got), got,
					math.Float64bits(want), want)
			}
			mismatches++
		}
	}

	// Cross-product of a compact special grid.
	grid := []float64{
		0.0, math.Copysign(0, -1),
		math.SmallestNonzeroFloat64, -math.SmallestNonzeroFloat64,
		1e-200, -1e-200, 1e-10, -1e-10,
		0.5, -0.5, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0,
		math.Nextafter(1.0, 0), math.Nextafter(1.0, 2),
		math.Nextafter(-1.0, 0), math.Nextafter(-1.0, -2),
		10.0, -10.0, 1024.0, -1024.0, 1e200, -1e200,
		math.MaxFloat64, -math.MaxFloat64,
		math.Inf(1), math.Inf(-1), math.NaN(),
		math.Float64frombits(0x7ff4000000000000),
		math.Float64frombits(0xfff4000000000000),
	}
	for _, a := range grid {
		for _, b := range grid {
			check(a, b)
		}
	}
	for _, p := range extra {
		check(p[0], p[1])
	}

	rng := splitMix64{state: 0x0123456789abcdef}
	for i := 0; i < randCount; i++ {
		check(rng.nextRange(xMinExp, xMaxExp, xSigned), rng.nextRange(yMinExp, yMaxExp, ySigned))
	}
	for i := 0; i < randCount/4; i++ {
		check(rng.nextAnyFinite(), rng.nextAnyFinite())
	}
	if mismatches > 0 {
		t.Fatalf("%s: %d total mismatches", name, mismatches)
	}
}

func parseWCFloat(s string) (float64, bool) {
	s = strings.TrimSpace(s)
	if s == "" {
		return 0, false
	}
	switch {
	case strings.HasPrefix(s, "snan"), strings.HasPrefix(s, "+snan"):
		return math.Float64frombits(0x7ff4000000000000), true
	case strings.HasPrefix(s, "-snan"):
		return math.Float64frombits(0xfff4000000000000), true
	case strings.HasPrefix(s, "qnan"), strings.HasPrefix(s, "+qnan"):
		return math.Float64frombits(0x7ff8000000000000), true
	case strings.HasPrefix(s, "-qnan"):
		return math.Float64frombits(0xfff8000000000000), true
	}
	// Strip any trailing comment or fields after whitespace.
	if idx := strings.IndexAny(s, " \t"); idx >= 0 {
		s = s[:idx]
	}
	v, err := strconv.ParseFloat(s, 64)
	if err != nil {
		return 0, false
	}
	return v, true
}

func checkWCUnary(t *testing.T, fnName string, gotFn, wantFn func(float64) float64) {
	t.Helper()
	wcRoot := os.Getenv("COREMATH_WC_DIR")
	if wcRoot == "" {
		t.Skip("COREMATH_WC_DIR not set; skipping .wc worst-case sweep")
	}
	path := filepath.Join(wcRoot, fnName, fnName+".wc")
	f, err := os.Open(path)
	if err != nil {
		t.Fatalf("open %s: %v", path, err)
	}
	defer f.Close()

	sc := bufio.NewScanner(f)
	buf := make([]byte, 0, 1024*1024)
	sc.Buffer(buf, 1024*1024)
	var tested, mismatches int
	for sc.Scan() {
		line := sc.Text()
		if len(line) == 0 || line[0] == '#' {
			continue
		}
		x, ok := parseWCFloat(line)
		if !ok {
			continue
		}
		tested++
		got := gotFn(x)
		want := wantFn(x)
		if !sameFloat(got, want) {
			if mismatches < 15 {
				t.Errorf("%s.wc line %d (%s -> %016x): got %016x (%v), want %016x (%v)",
					fnName, tested, line, math.Float64bits(x),
					math.Float64bits(got), got,
					math.Float64bits(want), want)
			}
			mismatches++
		}
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("scan %s: %v", path, err)
	}
	t.Logf("%s.wc: verified %d worst-case entries, %d mismatches", fnName, tested, mismatches)
	if mismatches > 0 {
		t.Fatalf("%s.wc: %d mismatches out of %d", fnName, mismatches, tested)
	}
}

func checkWCSincos(t *testing.T, gotFn, wantFn func(float64) (float64, float64)) {
	t.Helper()
	wcRoot := os.Getenv("COREMATH_WC_DIR")
	if wcRoot == "" {
		t.Skip("COREMATH_WC_DIR not set; skipping .wc worst-case sweep")
	}
	path := filepath.Join(wcRoot, "sincos", "sincos.wc")
	f, err := os.Open(path)
	if err != nil {
		t.Fatalf("open %s: %v", path, err)
	}
	defer f.Close()

	sc := bufio.NewScanner(f)
	var tested, mismatches int
	for sc.Scan() {
		line := sc.Text()
		if len(line) == 0 || line[0] == '#' {
			continue
		}
		x, ok := parseWCFloat(line)
		if !ok {
			continue
		}
		tested++
		gs, gc := gotFn(x)
		ws, wc := wantFn(x)
		if !sameFloat(gs, ws) || !sameFloat(gc, wc) {
			if mismatches < 15 {
				t.Errorf("sincos.wc entry %d (%s): got (%016x, %016x), want (%016x, %016x)",
					tested, line,
					math.Float64bits(gs), math.Float64bits(gc),
					math.Float64bits(ws), math.Float64bits(wc))
			}
			mismatches++
		}
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("scan %s: %v", path, err)
	}
	t.Logf("sincos.wc: verified %d worst-case entries, %d mismatches", tested, mismatches)
	if mismatches > 0 {
		t.Fatalf("sincos.wc: %d mismatches out of %d", mismatches, tested)
	}
}

func checkWCBinary(t *testing.T, fnName string, gotFn, wantFn func(float64, float64) float64) {
	t.Helper()
	wcRoot := os.Getenv("COREMATH_WC_DIR")
	if wcRoot == "" {
		t.Skip("COREMATH_WC_DIR not set; skipping .wc worst-case sweep")
	}
	path := filepath.Join(wcRoot, fnName, fnName+".wc")
	f, err := os.Open(path)
	if err != nil {
		t.Fatalf("open %s: %v", path, err)
	}
	defer f.Close()

	sc := bufio.NewScanner(f)
	var tested, mismatches int
	for sc.Scan() {
		line := sc.Text()
		if len(line) == 0 || line[0] == '#' {
			continue
		}
		comma := strings.IndexByte(line, ',')
		if comma < 0 {
			continue
		}
		x, ok1 := parseWCFloat(line[:comma])
		y, ok2 := parseWCFloat(line[comma+1:])
		if !ok1 || !ok2 {
			continue
		}
		tested++
		got := gotFn(x, y)
		want := wantFn(x, y)
		if !sameFloat(got, want) {
			if mismatches < 15 {
				t.Errorf("%s.wc entry %d (%s): got %016x (%v), want %016x (%v)",
					fnName, tested, line,
					math.Float64bits(got), got,
					math.Float64bits(want), want)
			}
			mismatches++
		}
	}
	if err := sc.Err(); err != nil {
		t.Fatalf("scan %s: %v", path, err)
	}
	t.Logf("%s.wc: verified %d worst-case entries, %d mismatches", fnName, tested, mismatches)
	if mismatches > 0 {
		t.Fatalf("%s.wc: %d mismatches out of %d", fnName, mismatches, tested)
	}
}
