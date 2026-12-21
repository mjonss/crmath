// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package crmath

import (
	"encoding/binary"
	"hash/fnv"
	"math"
	"os"
	"strconv"
	"strings"
	"testing"
)

type pureRNG struct {
	state uint64
}

func (r *pureRNG) next() uint64 {
	r.state += 0x9e3779b97f4a7c15
	z := r.state
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
	z = (z ^ (z >> 27)) * 0x94d049bb133111eb
	return z ^ (z >> 31)
}

func (r *pureRNG) nextRange(minExp, maxExp int, signed bool) float64 {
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

func (r *pureRNG) nextAnyFinite() float64 {
	for {
		u := r.next()
		if (u & 0x7ff0000000000000) != 0x7ff0000000000000 {
			return math.Float64frombits(u)
		}
	}
}

func canonBits(x float64) uint64 {
	if math.IsNaN(x) {
		return 0x7ff8000000000000
	}
	return math.Float64bits(x)
}

func hashUnaryPure(name string, fn func(float64) float64, minExp, maxExp int, signed bool, n int) uint64 {
	h := fnv.New64a()
	var buf [8]byte
	add := func(x float64) {
		binary.LittleEndian.PutUint64(buf[:], canonBits(fn(x)))
		h.Write(buf[:])
	}
	specials := []float64{
		0, math.Copysign(0, -1), math.SmallestNonzeroFloat64, -math.SmallestNonzeroFloat64,
		1e-300, -1e-300, 0.25, -0.25, 0.5, -0.5, 1.0, -1.0,
		math.Nextafter(1.0, 0), math.Nextafter(1.0, 2),
		math.Pi / 4, math.Pi / 2, math.Pi, -math.Pi, 2 * math.Pi,
		10.0, -10.0, 709.782712893384, -745.1332191019412,
		1e20, -1e20, 1e100, math.MaxFloat64, -math.MaxFloat64,
		math.Inf(1), math.Inf(-1), math.NaN(),
	}
	for _, x := range specials {
		add(x)
	}
	rng := pureRNG{state: 0x243f6a8885a308d3 ^ uint64(len(name))}
	for i := 0; i < n; i++ {
		add(rng.nextRange(minExp, maxExp, signed))
	}
	for i := 0; i < n/4; i++ {
		add(rng.nextAnyFinite())
	}
	return h.Sum64()
}

func hashSincosPure(n int) uint64 {
	h := fnv.New64a()
	var buf [16]byte
	add := func(x float64) {
		s, c := Sincos(x)
		binary.LittleEndian.PutUint64(buf[0:8], canonBits(s))
		binary.LittleEndian.PutUint64(buf[8:16], canonBits(c))
		h.Write(buf[:])
	}
	specials := []float64{
		0, math.Copysign(0, -1), math.SmallestNonzeroFloat64, -math.SmallestNonzeroFloat64,
		math.Pi / 4, math.Pi / 2, math.Pi, 1e20, 1e100, math.MaxFloat64, math.Inf(1), math.NaN(),
	}
	for _, x := range specials {
		add(x)
	}
	rng := pureRNG{state: 0x13198a2e03707344}
	for i := 0; i < n; i++ {
		add(rng.nextRange(-60, 40, true))
	}
	for i := 0; i < n/4; i++ {
		add(rng.nextAnyFinite())
	}
	return h.Sum64()
}

func hashBinaryPure(name string, fn func(float64, float64) float64, xMin, xMax int, xSigned bool, yMin, yMax int, ySigned bool, n int) uint64 {
	h := fnv.New64a()
	var buf [8]byte
	add := func(a, b float64) {
		binary.LittleEndian.PutUint64(buf[:], canonBits(fn(a, b)))
		h.Write(buf[:])
	}
	grid := []float64{
		0, math.Copysign(0, -1), math.SmallestNonzeroFloat64, -math.SmallestNonzeroFloat64,
		0.5, -0.5, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0,
		math.MaxFloat64, -math.MaxFloat64, math.Inf(1), math.Inf(-1), math.NaN(),
	}
	for _, a := range grid {
		for _, b := range grid {
			add(a, b)
		}
	}
	rng := pureRNG{state: 0xa4093822299f31d0 ^ uint64(len(name))}
	for i := 0; i < n; i++ {
		add(rng.nextRange(xMin, xMax, xSigned), rng.nextRange(yMin, yMax, ySigned))
	}
	for i := 0; i < n/4; i++ {
		add(rng.nextAnyFinite(), rng.nextAnyFinite())
	}
	return h.Sum64()
}

// TestCrossArchBitHash checks deterministic FNV-1a hashes across 3.5M inputs
// (250k per function plus specials) pinned against upstream C CORE-MATH on
// darwin/arm64, darwin/amd64 (software math.FMA), and linux/amd64 (v1 and v3).
func TestCrossArchBitHash(t *testing.T) {
	const N = 200000
	checks := []struct {
		name string
		got  uint64
		want uint64
	}{
		{"Sin", hashUnaryPure("Sin", Sin, -60, 40, true, N), 0x0d1e3e43eb01403d},
		{"Cos", hashUnaryPure("Cos", Cos, -60, 40, true, N), 0xc4d09f38ef4418d2},
		{"Sincos", hashSincosPure(N), 0x4a6ca35bef1b8c07},
		{"Tan", hashUnaryPure("Tan", Tan, -60, 40, true, N), 0x447386bb26c94b3d},
		{"Asin", hashUnaryPure("Asin", Asin, -60, -1, true, N), 0x4a8ab0c8b27211f1},
		{"Acos", hashUnaryPure("Acos", Acos, -60, -1, true, N), 0x7cd0a1241fcd5f95},
		{"Atan", hashUnaryPure("Atan", Atan, -60, 40, true, N), 0xb184ef489ce87ada},
		{"Atan2", hashBinaryPure("Atan2", Atan2, -60, 40, true, -60, 40, true, N), 0x9803d14c408dae38},
		{"Atanh", hashUnaryPure("Atanh", Atanh, -60, -1, true, N), 0x8d5b3ae406aa53a8},
		{"Exp", hashUnaryPure("Exp", Exp, -60, 9, true, N), 0xd704cb83bdbf7010},
		{"Log", hashUnaryPure("Log", Log, -60, 60, false, N), 0x1ccaeaf2e6c8ca95},
		{"Log2", hashUnaryPure("Log2", Log2, -60, 60, false, N), 0xf2fdbaab49240453},
		{"Log10", hashUnaryPure("Log10", Log10, -60, 60, false, N), 0xb44703be3b61609f},
		{"Pow", hashBinaryPure("Pow", Pow, -10, 10, true, -6, 6, true, N), 0x182c48f8fb33f7e1},
	}
	var combined uint64 = 14695981039346656037
	for _, c := range checks {
		if c.got != c.want {
			t.Errorf("%s bit-hash mismatch: got %016x, want %016x", c.name, c.got, c.want)
		}
		combined ^= c.got
		combined *= 1099511628211
	}
	if combined != 0xd7df64f83b8903ae {
		t.Errorf("combined hash mismatch: got %016x, want d7df64f83b8903ae", combined)
	}
}

func TestSpecialValuesAndHardCases(t *testing.T) {
	negZero := math.Copysign(0, -1)
	checkBits := func(name string, got, want float64) {
		t.Helper()
		if math.IsNaN(want) {
			if !math.IsNaN(got) {
				t.Errorf("%s: got %v, want NaN", name, got)
			}
			return
		}
		if math.Float64bits(got) != math.Float64bits(want) {
			t.Errorf("%s: got %016x (%v), want %016x (%v)", name, math.Float64bits(got), got, math.Float64bits(want), want)
		}
	}

	checkBits("Sin(+0)", Sin(0), 0)
	checkBits("Sin(-0)", Sin(negZero), negZero)
	checkBits("Sin(Inf)", Sin(math.Inf(1)), math.NaN())
	checkBits("Cos(0)", Cos(0), 1)
	checkBits("Cos(-0)", Cos(negZero), 1)
	checkBits("Tan(-0)", Tan(negZero), negZero)
	checkBits("Asin(-0)", Asin(negZero), negZero)
	checkBits("Asin(2)", Asin(2), math.NaN())
	checkBits("Acos(1)", Acos(1), 0)
	checkBits("Acos(-2)", Acos(-2), math.NaN())
	checkBits("Atan(-0)", Atan(negZero), negZero)
	checkBits("Atan2(-0,-0)", Atan2(negZero, negZero), -math.Pi)
	checkBits("Atan2(+0,-0)", Atan2(0, negZero), math.Pi)
	checkBits("Atan2(151bit-1)", Atan2(0x1.8000000000003p-51, 0x1.0000000000003p+0), 0x1.7ffffffffffffp-51)
	checkBits("Atan2(151bit-2)", Atan2(0x1.7fffffffffffdp-51, 0x1.ffffffffffffap-1), 0x1.8000000000002p-51)
	checkBits("Atanh(1)", Atanh(1), math.Inf(1))
	checkBits("Atanh(-1)", Atanh(-1), math.Inf(-1))
	checkBits("Atanh(-0)", Atanh(negZero), negZero)
	checkBits("Exp(0)", Exp(0), 1)
	checkBits("Exp(1)", Exp(1), math.E)
	checkBits("Log(1)", Log(1), 0)
	checkBits("Log(0)", Log(0), math.Inf(-1))
	checkBits("Log(-1)", Log(-1), math.NaN())
	checkBits("Log2(8)", Log2(8), 3)
	checkBits("Log10(1000)", Log10(1000), 3)
	checkBits("Pow(1,NaN)", Pow(1, math.NaN()), 1)
	checkBits("Pow(NaN,0)", Pow(math.NaN(), 0), 1)
	checkBits("Pow(-1,Inf)", Pow(-1, math.Inf(1)), 1)
	checkBits("Pow(-1,-Inf)", Pow(-1, math.Inf(-1)), 1)
	checkBits("Pow(-0,3)", Pow(negZero, 3), negZero)
	checkBits("Pow(-0,2)", Pow(negZero, 2), 0)

	for pair, wantBits := range atan2ExtremeWorstCases {
		y := math.Float64frombits(pair[0])
		x := math.Float64frombits(pair[1])
		got := Atan2(y, x)
		if math.Float64bits(got) != wantBits {
			t.Errorf("Atan2(%x, %x): got %016x, want %016x", y, x, math.Float64bits(got), wantBits)
		}
	}
}

// atan2ExtremeWorstCases holds 151-bit ties, which need the 512-bit fallback.
// Expected values verified to 300 decimal digits.
var atan2ExtremeWorstCases = map[[2]uint64]uint64{
	{math.Float64bits(0x1.8000000000003p-51), math.Float64bits(0x1.0000000000003p+00)}: 0x3cc7ffffffffffff,
	{math.Float64bits(0x1.7fffffffffffdp-51), math.Float64bits(0x1.ffffffffffffap-01)}: 0x3cc8000000000002,
	{math.Float64bits(0x1.dffffffffffe2p-49), math.Float64bits(0x1.3ffffffffffe2p-01)}: 0x3cf800000000000c,
	{math.Float64bits(0x1.4ffffffffffebp-48), math.Float64bits(0x1.bffffffffffd6p-01)}: 0x3cf800000000000c,
	{math.Float64bits(0x1.e00000000000fp-50), math.Float64bits(0x1.400000000000fp-01)}: 0x3ce7fffffffffffa,
	{math.Float64bits(0x1.dffffffffffb5p-47), math.Float64bits(0x1.fffffffffff88p-01)}: 0x3d0e000000000026,
	{math.Float64bits(0x1.e00000000001ep-49), math.Float64bits(0x1.400000000001ep-01)}: 0x3cf7fffffffffff4,
	{math.Float64bits(0x1.b00000000001bp-49), math.Float64bits(0x1.200000000001bp-01)}: 0x3cf7fffffffffff4,
	{math.Float64bits(0x1.800000000000cp-50), math.Float64bits(0x1.000000000000cp-01)}: 0x3ce7fffffffffffa,
	{math.Float64bits(0x1.2000000000012p-48), math.Float64bits(0x1.8000000000024p-01)}: 0x3cf7fffffffffff4,
	{math.Float64bits(0x1.8000000000006p-51), math.Float64bits(0x1.0000000000006p-01)}: 0x3cd7fffffffffffd,
	{math.Float64bits(0x1.7fffffffffff4p-49), math.Float64bits(0x1.fffffffffffe8p-01)}: 0x3ce8000000000006,
	{math.Float64bits(0x1.2000000000009p-49), math.Float64bits(0x1.8000000000012p-01)}: 0x3ce7fffffffffffa,
	{math.Float64bits(0x1.1fffffffffff7p-49), math.Float64bits(0x1.7ffffffffffeep-01)}: 0x3ce8000000000006,
	{math.Float64bits(0x1.affffffffffe5p-49), math.Float64bits(0x1.1ffffffffffe5p-01)}: 0x3cf800000000000c,
	{math.Float64bits(0x1.7fffffffffffap-50), math.Float64bits(0x1.ffffffffffff4p-01)}: 0x3cd8000000000003,
	{math.Float64bits(0x1.1ffffffffffeep-48), math.Float64bits(0x1.7ffffffffffdcp-01)}: 0x3cf800000000000c,
	{math.Float64bits(0x1.7ffffffffffe8p-48), math.Float64bits(0x1.fffffffffffdp-01)}:  0x3cf800000000000c,
	{math.Float64bits(0x1.1ffffffffffe5p-47), math.Float64bits(0x1.fffffffffffb8p-01)}: 0x3d0200000000000e,
	{math.Float64bits(0x1.dfffffffffff1p-50), math.Float64bits(0x1.3fffffffffff1p-01)}: 0x3ce8000000000006,
	{math.Float64bits(0x1.5000000000015p-48), math.Float64bits(0x1.c00000000002ap-01)}: 0x3cf7fffffffffff4,
	{math.Float64bits(0x1.200000000001bp-48), math.Float64bits(0x1.0000000000024p-01)}: 0x3d01fffffffffff3,
	{math.Float64bits(0x1.8000000000003p-52), math.Float64bits(0x1.0000000000003p-01)}: 0x3cc7ffffffffffff,
	{math.Float64bits(0x1.8000000000018p-49), math.Float64bits(0x1.0000000000018p-01)}: 0x3cf7fffffffffff4,
	{math.Float64bits(0x1.e00000000004bp-48), math.Float64bits(0x1.000000000003cp-01)}: 0x3d0dffffffffffdb,
}

func TestHardCases(t *testing.T) {
	data, err := os.ReadFile("testdata/hard_cases.txt")
	if err != nil {
		t.Fatal(err)
	}
	unary := map[string]func(float64) float64{"sin": Sin, "tan": Tan}
	binary := map[string]func(float64, float64) float64{"atan2": Atan2, "pow": Pow}
	n := 0
	for _, line := range strings.Split(string(data), "\n") {
		f := strings.Fields(line)
		if len(f) == 0 || f[0] == "#" {
			continue
		}
		v := make([]float64, 0, 3)
		for _, s := range f[1:] {
			u, err := strconv.ParseUint(s, 16, 64)
			if err != nil {
				t.Fatal(err)
			}
			v = append(v, math.Float64frombits(u))
		}
		var got float64
		if len(v) == 2 {
			got = unary[f[0]](v[0])
		} else {
			got = binary[f[0]](v[0], v[1])
		}
		if want := v[len(v)-1]; math.Float64bits(got) != math.Float64bits(want) {
			t.Errorf("%s(%x): got %x, want %x", f[0], v[:len(v)-1], got, want)
		}
		n++
	}
	if n != 490 {
		t.Errorf("read %d cases, want 490", n)
	}
}

var pureAllocSink float64

func TestZeroAllocsAll14(t *testing.T) {
	cases := []struct {
		name string
		fn   func()
	}{
		{"Sin", func() { pureAllocSink = Sin(1.2345) }},
		{"Cos", func() { pureAllocSink = Cos(1.2345) }},
		{"Sincos", func() { s, c := Sincos(1.2345); pureAllocSink = s + c }},
		{"Tan", func() { pureAllocSink = Tan(1.2345) }},
		{"Asin", func() { pureAllocSink = Asin(0.37) }},
		{"Acos", func() { pureAllocSink = Acos(0.37) }},
		{"Atan", func() { pureAllocSink = Atan(1.37) }},
		{"Atan2", func() { pureAllocSink = Atan2(0.7, 1.3) }},
		{"Atanh", func() { pureAllocSink = Atanh(0.37) }},
		{"Exp", func() { pureAllocSink = Exp(1.5) }},
		{"Log", func() { pureAllocSink = Log(2.5) }},
		{"Log2", func() { pureAllocSink = Log2(2.5) }},
		{"Log10", func() { pureAllocSink = Log10(2.5) }},
		{"Pow", func() { pureAllocSink = Pow(2.5, 3.7) }},
		{"Atan2_extreme_tie", func() { pureAllocSink = Atan2(0x1.8000000000003p-51, 0x1.0000000000003p+00) }},
	}
	for _, tc := range cases {
		if a := testing.AllocsPerRun(500, tc.fn); a != 0 {
			t.Errorf("%s: got %v allocs/op, want 0", tc.name, a)
		}
	}
}

func TestAtan2Fallback512AllQuadrants(t *testing.T) {
	pairs := [][2]float64{
		{0.3, 0.7},
		{0.7, 0.3},
		{-0.3, 0.7},
		{0.3, -0.7},
		{-0.3, -0.7},
		{1.0, 1.0},
		{1e-20, 1.0},
		{1.0, 1e-20},
		{1e-300, 1e-300},
		{0x1p-1022, 1.0},
		{1e-100, -1.0},
	}
	for _, p := range pairs {
		got := atan2_fallback512(p[0], p[1])
		want := Atan2(p[0], p[1])
		if f64Bits(got) != f64Bits(want) {
			t.Errorf("atan2_fallback512(%g, %g) = %016x, want %016x", p[0], p[1], f64Bits(got), f64Bits(want))
		}
	}
	if a := testing.AllocsPerRun(200, func() {
		pureAllocSink = atan2_fallback512(0.3, -0.7)
	}); a != 0 {
		t.Errorf("atan2_fallback512(0.3, -0.7): got %v allocs/op, want 0", a)
	}
}
