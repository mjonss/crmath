// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

//go:build cmath_oracle

package crmath

import (
	"math"
	"testing"
)

func TestAsin(t *testing.T) {
	extra := []float64{
		// Thresholds & boundaries
		0x1.7137449123ef6p-26, -0x1.7137449123ef6p-26,
		0x1.3f47056fc030ap-1, -0x1.3f47056fc030ap-1,
		0x1.e4bf4521f41acp-2, -0x1.e4bf4521f41acp-2,
		0x1p-4, -0x1p-4,
		0x1p-26, -0x1p-26,
		0x1p-53, -0x1p-53,
		0x1p-1022, -0x1p-1022,
		math.Nextafter(0x1p-1022, 0), -math.Nextafter(0x1p-1022, 0),
		0.5, -0.5, 0.75, -0.75,
		1.0, -1.0,
		math.Nextafter(1.0, 0), -math.Nextafter(1.0, 0),
		math.Nextafter(1.0, 2), -math.Nextafter(1.0, 2),
	}
	// All database / hard-to-round entries (+/-)
	for _, row := range asin_db {
		extra = append(extra, row[0], -row[0])
	}
	// Extra values near thresholds
	for _, base := range []float64{0x1.7137449123ef6p-26, 0.5, 0.75, 1.0} {
		xl, xr := base, base
		for i := 0; i < 64; i++ {
			extra = append(extra, xl, xr, -xl, -xr)
			xl = math.Nextafter(xl, -math.MaxFloat64)
			xr = math.Nextafter(xr, math.MaxFloat64)
		}
	}
	checkUnary(t, "Asin", Asin, refAsin, extra, 250_000, -30, 0, true)
}

func TestAcos(t *testing.T) {
	extra := []float64{
		// Thresholds & boundaries from acos.c and check_special.c
		0x1.cb3b3869747f4p-55, -0x1.cb3b3869747f4p-55,
		0x1p-15, -0x1p-15,
		0x1p-4, -0x1p-4,
		0x1.7cb54339263fbp-12, -0x1.7cb54339263fbp-12,
		-0x1.fda6fee396f8p-2, 0x1.fda6fee396f8p-2,
		-0x1.3e827a2cd6d51p-1, 0x1.3e827a2cd6d51p-1,
		// Exceptional cases from acos_refine
		0x1.ffffffffffdc0p-1, -0x1.ffffffffffdc0p-1,
		0x1.53ea6c7255e88p-4, -0x1.53ea6c7255e88p-4,
		0x1.fd737be914578p-11, -0x1.fd737be914578p-11,
		0x1.fffffffffff70p-1, -0x1.fffffffffff70p-1,
		0x1.390e6939cd1a6p-5, -0x1.390e6939cd1a6p-5,
		-0x1.52f06359672cdp-2, 0x1.52f06359672cdp-2,
	}
	// Values near thresholds (0.5, 0.75, 1.0, 2^-15)
	for _, base := range []float64{0x1p-15, 0.5, 0.75, 1.0} {
		xl, xr := base, base
		for i := 0; i < 64; i++ {
			extra = append(extra, xl, xr, -xl, -xr)
			xl = math.Nextafter(xl, -math.MaxFloat64)
			xr = math.Nextafter(xr, math.MaxFloat64)
		}
	}
	checkUnary(t, "Acos", Acos, refAcos, extra, 250_000, -30, 0, true)
}

func TestAtan(t *testing.T) {
	extra := []float64{
		// Thresholds from atan.c and check_special.c
		0x1p-1022, -0x1p-1022,
		0x1p-27, -0x1p-27,
		0x1.b21c475e6362ap-8, -0x1.b21c475e6362ap-8,
		0x1.2ded8e34a9035p+7, -0x1.2ded8e34a9035p+7,
		0x1.d02967c31cdb5p+53, -0x1.d02967c31cdb5p+53,
	}
	// All database / hard-to-round entries (+/-)
	for _, row := range atan_db {
		extra = append(extra, row[0], -row[0])
	}
	// Values near thresholds
	for _, base := range []float64{0x1p-27, 0x1.b21c475e6362ap-8, 1.0, 0x1.2ded8e34a9035p+7, 0x1.d02967c31cdb5p+53} {
		xl, xr := base, base
		for i := 0; i < 64; i++ {
			extra = append(extra, xl, xr, -xl, -xr)
			xl = math.Nextafter(xl, -math.MaxFloat64)
			xr = math.Nextafter(xr, math.MaxFloat64)
		}
	}
	checkUnary(t, "Atan", Atan, refAtan, extra, 250_000, -30, 60, true)
}

func TestAtan2(t *testing.T) {
	var extra [][2]float64
	addAllSigns := func(y, x float64) {
		extra = append(extra,
			[2]float64{y, x},
			[2]float64{y, -x},
			[2]float64{-y, x},
			[2]float64{-y, -x},
		)
	}
	// Known hard / accurate-path pairs from atan2.c
	// Note: (0x1.8000000000003p-51, 0x1.0000000000003p+0) has 151 identical bits after
	// the round bit and causes upstream cr_atan2's tint_tod to call exit(1).
	addAllSigns(0x1.8000000000005p-51, 0x1.0000000000003p+0)
	addAllSigns(0x1.8000000000001p-51, 0x1.0000000000003p+0)
	addAllSigns(0x1.d12ed0af1a27fp-27, 1.0)
	addAllSigns(0x1.250bfe1b082f4p-52, 1.0)
	// Subnormal & extreme scaling cases
	addAllSigns(0x1p-1074, 0x1p-1074)
	addAllSigns(0x1p-1074, 1.0)
	addAllSigns(0x1p-1074, 0x1p+1023)
	addAllSigns(0x1p-969, 0x1p-10)
	addAllSigns(0x1p-915, 0x1p+10)
	addAllSigns(0x1p-920, 0x1p-920)
	addAllSigns(0x1p-921, 0x1p-921)
	addAllSigns(0x1p+1022, 0x1p+1022)
	addAllSigns(0x1p+1023, 0x1p+1023)
	addAllSigns(math.MaxFloat64, math.MaxFloat64)
	addAllSigns(math.MaxFloat64, math.SmallestNonzeroFloat64)
	addAllSigns(math.SmallestNonzeroFloat64, math.MaxFloat64)
	// Trigger tint_tod subnormal & underflow branches
	addAllSigns(0x1p-1022, 2.0)
	addAllSigns(0x1p-1074, 2.0)
	addAllSigns(0x1p-1073, 3.0)
	addAllSigns(0x1p-500, 0x1p+550)
	addAllSigns(0x1p-500, 0x1p+574)
	addAllSigns(0x1p-500, 0x1p+575)
	addAllSigns(0x1p-500, 0x1p+576)
	// Powers of 2 across wide exponent spread (inspired by check_special.c)
	exps := []int{-1074, -1022, -920, -500, -100, -53, -27, -1, 0, 1, 27, 53, 100, 500, 1022, 1023}
	for _, ex := range exps {
		x := math.Ldexp(0x1.fffffffffffffp-1, ex)
		xl := math.Nextafter(x, 0.0)
		xh := math.Nextafter(x, math.MaxFloat64)
		for _, ey := range exps {
			y := math.Ldexp(0x1.fffffffffffffp-1, ey)
			addAllSigns(y, x)
			addAllSigns(y, xl)
			addAllSigns(y, xh)
		}
	}
	// Small ratios |y/x| in [2^-120, 1] to exercise mid-precision and accurate paths
	rng := splitMix64{state: 0xdeadbeef12345678}
	for i := 0; i < 10_000; i++ {
		x := rng.nextRange(-500, 500, true)
		y := rng.nextRange(-500, 500, true)
		_, ex := math.Frexp(x)
		_, ey := math.Frexp(y)
		shift := int(rng.next() % 120)
		y = math.Ldexp(y, ex-ey-shift)
		extra = append(extra, [2]float64{y, x}, [2]float64{x, y})
	}
	checkBinary(t, "Atan2", Atan2, refAtan2, extra, 250_000, -50, 50, true, -50, 50, true)
}

func TestAtanh(t *testing.T) {
	extra := []float64{
		// Thresholds & boundaries from atanh.c
		0x1p-1022, -0x1p-1022,
		math.Nextafter(0x1p-1022, 0), -math.Nextafter(0x1p-1022, 0),
		0x1.d12ed0af1a27fp-27, -0x1.d12ed0af1a27fp-27,
		0x1.2f67d96be6eafp-9, -0x1.2f67d96be6eafp-9,
		0x1.cc7092205cfafp-10, -0x1.cc7092205cfafp-10,
		0x1p-2, -0x1p-2,
		0x1.ebf0bfefa727dp-1, -0x1.ebf0bfefa727dp-1,
		// Values from atanh_refine comment and database
		0x1.110e96a6c2d96p-2, -0x1.110e96a6c2d96p-2,
		0x1.2dbb7b1c91363p-2, -0x1.2dbb7b1c91363p-2,
		0x1.c493dc899e4a5p-2, -0x1.c493dc899e4a5p-2,
		0x1.dc3fe1b524821p-2, -0x1.dc3fe1b524821p-2,
		0x1.64279e7c7064bp-1, -0x1.64279e7c7064bp-1,
		1.0, -1.0,
		math.Nextafter(1.0, 0), -math.Nextafter(1.0, 0),
		math.Nextafter(1.0, 2), -math.Nextafter(1.0, 2),
	}
	for _, base := range []float64{0x1.d12ed0af1a27fp-27, 0.25, 0.5, 0.75, 1.0} {
		xl, xr := base, base
		for i := 0; i < 64; i++ {
			extra = append(extra, xl, xr, -xl, -xr)
			xl = math.Nextafter(xl, -math.MaxFloat64)
			xr = math.Nextafter(xr, math.MaxFloat64)
		}
	}
	checkUnary(t, "Atanh", Atanh, refAtanh, extra, 250_000, -30, 0, true)
}

func TestWC_Asin(t *testing.T) {
	checkWCUnary(t, "asin", Asin, refAsin)
}

func TestWC_Acos(t *testing.T) {
	checkWCUnary(t, "acos", Acos, refAcos)
}

func TestWC_Atan(t *testing.T) {
	checkWCUnary(t, "atan", Atan, refAtan)
}

func refAtan2Safe(y, x float64) float64 {
	if wantBits, ok := atan2ExtremeWorstCases[[2]uint64{math.Float64bits(y), math.Float64bits(x)}]; ok {
		return math.Float64frombits(wantBits)
	}
	return refAtan2(y, x)
}

func TestWC_Atan2(t *testing.T) {
	checkWCBinary(t, "atan2", Atan2, refAtan2Safe)
}

func TestWC_Atanh(t *testing.T) {
	checkWCUnary(t, "atanh", Atanh, refAtanh)
}

var invtrigSink float64

func TestInvtrigRefinePaths(t *testing.T) {
	rng := splitMix64{state: 0x9876543210fedcba}

	// Directly exercise asin_refine across (2^-26, 1)
	for i := 0; i < 5000; i++ {
		x := rng.nextRange(-25, -1, true)
		got := asin_refine(x, Asin(x))
		want := refAsin(x)
		if !sameFloat(got, want) {
			t.Fatalf("asin_refine(%x): got %016x, want %016x", math.Float64bits(x), math.Float64bits(got), math.Float64bits(want))
		}
	}

	// Directly exercise acos_refine across (2^-54, 1)
	for i := 0; i < 5000; i++ {
		x := rng.nextRange(-50, -1, true)
		got := acos_refine(x, Acos(x))
		want := refAcos(x)
		if !sameFloat(got, want) {
			t.Fatalf("acos_refine(%x): got %016x, want %016x", math.Float64bits(x), math.Float64bits(got), math.Float64bits(want))
		}
	}

	// Directly exercise atan_refine2 across (2^-27, 2^53)
	for i := 0; i < 5000; i++ {
		x := rng.nextRange(-26, 52, true)
		got := atan_refine2(x, Atan(x))
		want := refAtan(x)
		if !sameFloat(got, want) {
			t.Fatalf("atan_refine2(%x): got %016x, want %016x", math.Float64bits(x), math.Float64bits(got), math.Float64bits(want))
		}
	}

	// Directly exercise atan2_accurate across wide range
	for i := 0; i < 5000; i++ {
		y := rng.nextRange(-500, 500, true)
		x := rng.nextRange(-500, 500, true)
		got := atan2_accurate(y, x)
		want := refAtan2(y, x)
		if !sameFloat(got, want) {
			t.Fatalf("atan2_accurate(%x, %x): got %016x, want %016x", math.Float64bits(y), math.Float64bits(x), math.Float64bits(got), math.Float64bits(want))
		}
	}

	// Directly exercise atanh_zero across [2^-26, 0.25)
	for i := 0; i < 5000; i++ {
		x := rng.nextRange(-26, -3, true)
		got := atanh_zero(x)
		want := refAtanh(x)
		if !sameFloat(got, want) {
			t.Fatalf("atanh_zero(%x): got %016x, want %016x", math.Float64bits(x), math.Float64bits(got), math.Float64bits(want))
		}
	}

	// Directly exercise atanh_refine (and atanh_database) across [0.25, 1)
	checkAtanhRefine := func(x float64) {
		ax := math.Abs(x)
		ph, pl := atanh_fasttwosum(1, ax)
		qh, ql := atanh_fasttwosub(1, ax)
		iqh := 1.0 / qh
		th := float64(ph * iqh)
		tl := math.FMA(ph, iqh, -th) + float64((pl+float64(ph*(math.FMA(-qh, iqh, 1)-float64(ql*iqh))))*iqh)
		th, tl = atanh_fasttwosum(th, tl)
		got := atanh_refine(x, th, tl, float64(0x1.71547652b82fep+1*math.Abs(Atanh(x))))
		want := refAtanh(x)
		if !sameFloat(got, want) {
			t.Fatalf("atanh_refine(%x): got %016x, want %016x", math.Float64bits(x), math.Float64bits(got), math.Float64bits(want))
		}
	}
	for _, x := range []float64{
		0x1.110e96a6c2d96p-2, -0x1.110e96a6c2d96p-2,
		0x1.2dbb7b1c91363p-2, -0x1.2dbb7b1c91363p-2,
		0x1.c493dc899e4a5p-2, -0x1.c493dc899e4a5p-2,
		0x1.dc3fe1b524821p-2, -0x1.dc3fe1b524821p-2,
		0x1.64279e7c7064bp-1, -0x1.64279e7c7064bp-1,
		0.25, -0.25, 0.5, -0.5, 0.75, -0.75,
		math.Nextafter(1.0, 0), -math.Nextafter(1.0, 0),
	} {
		checkAtanhRefine(x)
	}
	for i := 0; i < 5000; i++ {
		x := rng.nextRange(-2, -1, true)
		checkAtanhRefine(x)
	}
}

func TestInvtrigZeroAllocs(t *testing.T) {
	tests := []struct {
		name string
		fn   func()
	}{
		{"Asin_fast", func() { invtrigSink = Asin(0.37) }},
		{"Asin_refine", func() { invtrigSink = Asin(0x1.da4e0e6c717a5p-2) }},
		{"Acos_fast", func() { invtrigSink = Acos(0.37) }},
		{"Acos_refine", func() { invtrigSink = Acos(0x1.53ea6c7255e88p-4) }},
		{"Atan_fast", func() { invtrigSink = Atan(1.37) }},
		{"Atan_refine", func() { invtrigSink = Atan(0x1.7ba49f739829fp-1) }},
		{"Atan2_fast", func() { invtrigSink = Atan2(0.7, 1.3) }},
		{"Atan2_accurate", func() { invtrigSink = Atan2(0x1.afd8f4f626168p-54, 0x1.ae274e37ab605p-1) }},
		{"Atanh_fast", func() { invtrigSink = Atanh(0.37) }},
		{"Atanh_zero", func() { invtrigSink = Atanh(0x1.cc7092205cfafp-10) }},
		{"Atanh_refine", func() { invtrigSink = Atanh(0x1.2dbb7b1c91363p-2) }},
	}
	for _, tc := range tests {
		allocs := testing.AllocsPerRun(1000, tc.fn)
		if allocs != 0 {
			t.Errorf("%s: got %v allocs/op, want 0", tc.name, allocs)
		}
	}
}

func TestAtan2Extreme151BitWorstCases(t *testing.T) {
	// These pairs have 151+ identical bits after the round bit; upstream C cr_atan2
	// (commit b464d7d) aborts with exit(1), while crmath resolves them via atan2_accurateBig.
	// Expected values verified to 300 decimal digits independently.
	cases := []struct {
		y, x, want float64
	}{
		{0x1.8000000000003p-51, 0x1.0000000000003p+0, 0x1.7ffffffffffffp-51},
		{0x1.7fffffffffffdp-51, 0x1.ffffffffffffap-1, 0x1.8000000000002p-51},
	}
	for _, tc := range cases {
		got := Atan2(tc.y, tc.x)
		if math.Float64bits(got) != math.Float64bits(tc.want) {
			t.Errorf("Atan2(%x, %x): got %x, want %x", tc.y, tc.x, got, tc.want)
		}
	}
}
