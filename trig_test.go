// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

//go:build cmath_oracle

package crmath

import (
	"math"
	"testing"
)

func trigExtraInputs() []float64 {
	xs := []float64{
		// Exact thresholds and boundaries from sin.c, cos.c, sincos.c, tan.c
		0x1p-27, -0x1p-27,
		0x1p-26, -0x1p-26,
		0x1.d12ed0af1a27ep-27, -0x1.d12ed0af1a27ep-27,
		0x1.7137449123ef6p-26, -0x1.7137449123ef6p-26,
		0x1p-16, -0x1p-16,
		0x1.921fb54442d17p+2, -0x1.921fb54442d17p+2,
		0x1.921fb54442d18p+2, -0x1.921fb54442d18p+2,
		0x1p+23, -0x1p+23,
		0x1p+31, -0x1p+31,
		0x1p+52, -0x1p+52,
		0x1p+64, -0x1p+64,
		0x1p+100, -0x1p+100,
		0x1p+500, -0x1p+500,
		0x1p+1023, -0x1p+1023,

		// Hard-to-round exceptions from cos.c / sincos.c
		0x1.8000000000009p-23, -0x1.8000000000009p-23,
		0x1.8000000000024p-22, -0x1.8000000000024p-22,
		0x1.800000000009p-21, -0x1.800000000009p-21,
		0x1.20000000000f3p-20, -0x1.20000000000f3p-20,

		// Hard-to-round exceptions from tan.c
		0x1.dffffffffff1fp-22, -0x1.dffffffffff1fp-22,
		0x1.dfffffffffc7cp-21, -0x1.dfffffffffc7cp-21,

		// Extreme near-multiples of pi/2 noted in CORE-MATH comments
		0x1.6ac5b262ca1ffp+851, -0x1.6ac5b262ca1ffp+851,
		0x1.61a3db8c8d129p+1023, -0x1.61a3db8c8d129p+1023,
		0x1.54a9ad28f0a25p+225, -0x1.54a9ad28f0a25p+225,
		0x1.64dd7934d0fdfp+953, -0x1.64dd7934d0fdfp+953,

		// Additional NaN / sNaN bit patterns from check_special.c
		math.Float64frombits(0x7ff0000000000001),
		math.Float64frombits(0xfff0000000000001),
		math.Float64frombits(0x7ff1000000000000),
		math.Float64frombits(0xfff1000000000000),
		math.Float64frombits(0x7ff7ffffffffffff),
		math.Float64frombits(0xfff7ffffffffffff),
		math.Float64frombits(0x7fffffffffffffff),
		math.Float64frombits(0xffffffffffffffff),
	}

	// Near multiples of pi/2 across small, moderate, and large scales.
	for k := 1; k <= 64; k++ {
		v := float64(k) * (math.Pi / 2)
		xs = append(xs, v, -v)
	}
	for _, scale := range []float64{1e3, 1e6, 1e9, 1e12, 1e15, 0x1p30, 0x1p31, 0x1p40, 0x1p50} {
		v := scale * (math.Pi / 2)
		xs = append(xs, v, -v)
	}

	// Sample across every exponent bin including huge arguments 2^100..2^1023.
	rng := splitMix64{state: 0xdeadbeef12345678}
	for exp := -1074; exp <= 1023; exp += 7 {
		if exp < -1022 {
			u := uint64(1) << uint(exp+1074)
			xs = append(xs, math.Float64frombits(u), math.Float64frombits(u|(1<<63)))
			continue
		}
		xs = append(xs, rng.nextRange(exp, exp, true))
	}
	for i := 0; i < 2000; i++ {
		xs = append(xs, rng.nextRange(100, 1023, true))
	}
	return xs
}

func TestSin(t *testing.T) {
	checkUnary(t, "Sin", Sin, refSin, trigExtraInputs(), 250_000, -60, 1023, true)
}

func TestCos(t *testing.T) {
	checkUnary(t, "Cos", Cos, refCos, trigExtraInputs(), 250_000, -60, 1023, true)
}

func TestSincos(t *testing.T) {
	checkSincos(t, Sincos, refSincos, trigExtraInputs(), 250_000)
}

func TestTan(t *testing.T) {
	checkUnary(t, "Tan", Tan, refTan, trigExtraInputs(), 250_000, -60, 1023, true)
}

func TestWC_Sin(t *testing.T) {
	checkWCUnary(t, "sin", Sin, refSin)
}

func TestWC_Cos(t *testing.T) {
	checkWCUnary(t, "cos", Cos, refCos)
}

func TestWC_Sincos(t *testing.T) {
	checkWCSincos(t, Sincos, refSincos)
}

func TestWC_Tan(t *testing.T) {
	checkWCUnary(t, "tan", Tan, refTan)
}

// TestTrigAccuratePaths directly exercises every accurate-path routine across
// all table indices, quadrants, and exponent regimes (including Payne-Hanek
// f < 64, f == 64, f > 64) against the C CORE-MATH oracle, ensuring every
// single entry of S1u, S2u, C2u, T, PS, PC, tan_S, tan_C, tan_Tinv, tan_T is
// verified even though random inputs rarely miss the fast-path filter.
func TestTrigAccuratePaths(t *testing.T) {
	rng := splitMix64{state: 0xabcdef0123456789}

	// 1. trig_sinSmallAccurate for 2^-60 <= |x| < 2^-16
	for i := 0; i < 10_000; i++ {
		x := rng.nextRange(-60, -17, true)
		got := trig_sinSmallAccurate(x)
		want := refSin(x)
		if !sameFloat(got, want) {
			t.Fatalf("trig_sinSmallAccurate(%x / %v): got %016x, want %016x",
				math.Float64bits(x), x, math.Float64bits(got), math.Float64bits(want))
		}
	}

	// 2. sin_largeAccurate for |x| >= 2^-16 across all k = 0..8191 and huge exponents
	for k := 0; k < 8192; k++ {
		// Target each (i1, i2, sbit) bin in [0, 2*pi)
		x := (float64(k) + 0.37) * (2 * math.Pi / 8192.0)
		for _, v := range []float64{x, -x} {
			if math.Abs(v) < 0x1p-16 {
				continue
			}
			got := sin_largeAccurate(v)
			want := refSin(v)
			if !sameFloat(got, want) {
				t.Fatalf("sin_largeAccurate(%x / %v): got %016x, want %016x",
					math.Float64bits(v), v, math.Float64bits(got), math.Float64bits(want))
			}
		}
	}
	for i := 0; i < 20_000; i++ {
		x := rng.nextRange(-16, 1023, true)
		got := sin_largeAccurate(x)
		want := refSin(x)
		if !sameFloat(got, want) {
			t.Fatalf("sin_largeAccurate(%x / %v): got %016x, want %016x",
				math.Float64bits(x), x, math.Float64bits(got), math.Float64bits(want))
		}
	}

	// 3. cos_largeAccurate for |x| >= 2^-27 across all k = 0..8191 and huge exponents
	for k := 0; k < 8192; k++ {
		x := (float64(k) + 0.63) * (2 * math.Pi / 8192.0)
		if x < 0x1p-27 {
			continue
		}
		got := cos_largeAccurate(x)
		want := refCos(x)
		if !sameFloat(got, want) {
			t.Fatalf("cos_largeAccurate(%x / %v): got %016x, want %016x",
				math.Float64bits(x), x, math.Float64bits(got), math.Float64bits(want))
		}
	}
	for i := 0; i < 20_000; i++ {
		x := rng.nextRange(-27, 1023, false)
		got := cos_largeAccurate(x)
		want := refCos(x)
		if !sameFloat(got, want) {
			t.Fatalf("cos_largeAccurate(%x / %v): got %016x, want %016x",
				math.Float64bits(x), x, math.Float64bits(got), math.Float64bits(want))
		}
	}

	// 4. tan_accurate across all 2048 table bins, all exponents -26..1023 (hitting
	// e <= 1, f < 64, f == 64, f > 64), and near-multiples of pi/2.
	for k := 0; k < 2048; k++ {
		x := (float64(k) + 0.41) * (2 * math.Pi / 2048.0)
		for _, v := range []float64{x, -x} {
			got := tan_accurate(v)
			want := refTan(v)
			if !sameFloat(got, want) {
				t.Fatalf("tan_accurate(%x / %v): got %016x, want %016x",
					math.Float64bits(v), v, math.Float64bits(got), math.Float64bits(want))
			}
		}
	}
	for exp := -26; exp <= 1023; exp++ {
		for rep := 0; rep < 20; rep++ {
			x := rng.nextRange(exp, exp, true)
			if math.Abs(x) <= 0x1.d12ed0af1a27ep-27 {
				continue
			}
			got := tan_accurate(x)
			want := refTan(x)
			if !sameFloat(got, want) {
				t.Fatalf("tan_accurate(%x / %v): got %016x, want %016x",
					math.Float64bits(x), x, math.Float64bits(got), math.Float64bits(want))
			}
		}
	}
}

var trigSink float64

func TestTrigAllocs(t *testing.T) {
	inputs := []float64{
		0.5,
		0x1.8000000000009p-23,
		0x1.dffffffffff1fp-22,
		0x1.6ac5b262ca1ffp+851,
	}
	for _, x := range inputs {
		if n := testing.AllocsPerRun(100, func() { trigSink = Sin(x) }); n != 0 {
			t.Errorf("Sin(%v): %v allocs/op, want 0", x, n)
		}
		if n := testing.AllocsPerRun(100, func() { trigSink = Cos(x) }); n != 0 {
			t.Errorf("Cos(%v): %v allocs/op, want 0", x, n)
		}
		if n := testing.AllocsPerRun(100, func() {
			s, c := Sincos(x)
			trigSink = s + c
		}); n != 0 {
			t.Errorf("Sincos(%v): %v allocs/op, want 0", x, n)
		}
		if n := testing.AllocsPerRun(100, func() { trigSink = Tan(x) }); n != 0 {
			t.Errorf("Tan(%v): %v allocs/op, want 0", x, n)
		}
	}
}
