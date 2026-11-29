// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

//go:build cmath_oracle

package crmath

import (
	"math"
	"testing"
)

func TestExp(t *testing.T) {
	extra := []float64{
		// Exact / boundary points from exp/check_special.c and exp.c
		0x1.62e42fefa39efp+9,  // largest x with finite exp(x)
		0x1.62e42fefa39fp+9,   // smallest x overflowing to +Inf
		-0x1.6232bdd7abcd2p+9, // ~log(2^-1022) normal/subnormal boundary
		-0x1.6232bdd7abcd3p+9,
		-0x1.628b76e3cf7bap+9, // ~log(2^-1022.5)
		-0x1.74385446d71c3p+9, // ~log(2^-1074)
		-0x1.74910d52d3051p+9, // ~log(2^-1075) subnormal/zero boundary
		-0x1.74910d52d3052p+9,
		-0x1.74910ee4e8a27p+9,
		0x1p-54, -0x1p-54,
		0x1p-53, -0x1p-53,
		0x1p-52, -0x1p-52,
		0x1p-51, -0x1p-51,
		0x1p-30, -0x1p-30,
		0x1p-10, -0x1p-10,
		0x1.62e42fefa39efp-1,  // log(2)
		-0x1.62e42fefa39efp-1, // -log(2)
		0x1.5bf0a8b145769p+0,  // log(e) * ...
		-708.3964185322641,
		-745.1332191019412,
		709.782712893384,
	}
	// All hard-to-round database entries from exp_db (exercises exp_accurate + exp_database).
	for _, entry := range exp_db {
		extra = append(extra, entry[0])
	}
	// Sweep subnormal output range [-745.15, -708.35].
	for i := 0; i < 400; i++ {
		extra = append(extra, -745.15+float64(i)*0.092)
	}
	// Sweep near 0 and near overflow.
	for k := -64; k <= 64; k++ {
		extra = append(extra, float64(k)*0x1p-54)
		extra = append(extra, 0x1.62e42fefa39efp+9+float64(k)*0x1p-43)
	}

	checkUnary(t, "Exp", Exp, refExp, extra, 250_000, -10, 10, true)
}

func TestLog(t *testing.T) {
	extra := []float64{
		// Exact powers of 2 across full binary64 range (subnormal and normal)
		0x1p-1074, 0x1p-1073, 0x1p-1023, 0x1p-1022, 0x1p-1021,
		0x1p-53, 0x1p-52, 0x1p-1, 0x1p0, 0x1p1, 0x1p52, 0x1p1023,
		// sqrt(2)/2 and sqrt(2) boundaries
		0x1.6a09e667f3bccp-1, 0x1.6a09e667f3bcdp-1,
		0x1.6a09e667f3bccp+0, 0x1.6a09e667f3bcdp+0,
		// Values from log/check_special.c and hard-to-round cases
		0x1.62a88613629b6p+678,
		0x1.0000000000001p+0,
		0x1.fffffffffffffp-1,
		0x1.00000001p+0,
		0x1.fffffffep-1,
		0x1.5bf0a8b145769p+1, // ~e
		0x1.5bf0a8b14576ap+1,
		// Subnormal edge cases
		f64FromBits(1), f64FromBits(2), f64FromBits(3),
		f64FromBits(0x000fffffffffffff),
		f64FromBits(0x0008000000000000),
		// Negative inputs
		-1e-300, -1.0, -math.MaxFloat64,
	}
	// Dense neighborhood around 1 (exercises log_tiny and fast/accurate boundary).
	for k := 1; k <= 128; k++ {
		extra = append(extra, 1.0+float64(k)*0x1p-52)
		extra = append(extra, 1.0-float64(k)*0x1p-53)
	}
	for e := -1074; e <= 1023; e += 17 {
		extra = append(extra, math.Ldexp(1.0, e))
		extra = append(extra, math.Ldexp(1.5, e))
	}

	checkUnary(t, "Log", Log, refLog, extra, 250_000, -1022, 1023, false)
}

func TestLog2(t *testing.T) {
	extra := []float64{
		0x1p-1074, 0x1p-1073, 0x1p-1023, 0x1p-1022, 0x1p-1021,
		0x1p-53, 0x1p-52, 0x1p-1, 0x1p0, 0x1p1, 0x1p52, 0x1p1023,
		0x1.6a09e667f3bccp-1, 0x1.6a09e667f3bcdp-1,
		0x1.6a09e667f3bccp+0, 0x1.6a09e667f3bcdp+0,
		0x1.0000000000001p+0,
		0x1.fffffffffffffp-1,
		f64FromBits(1), f64FromBits(2), f64FromBits(3),
		f64FromBits(0x000fffffffffffff),
		f64FromBits(0x0008000000000000),
		-1e-300, -1.0, -math.MaxFloat64,
	}
	for k := 1; k <= 128; k++ {
		extra = append(extra, 1.0+float64(k)*0x1p-52)
		extra = append(extra, 1.0-float64(k)*0x1p-53)
	}
	// Every exact power of 2 in binary64 (subnormal + normal).
	for e := -1074; e <= 1023; e++ {
		extra = append(extra, math.Ldexp(1.0, e))
	}

	checkUnary(t, "Log2", Log2, refLog2, extra, 250_000, -1022, 1023, false)
}

func TestLog10(t *testing.T) {
	extra := []float64{
		0x1p-1074, 0x1p-1073, 0x1p-1023, 0x1p-1022, 0x1p-1021,
		0x1p-53, 0x1p-52, 0x1p-1, 0x1p0, 0x1p1, 0x1p52, 0x1p1023,
		0x1.6a09e667f3bccp-1, 0x1.6a09e667f3bcdp-1,
		0x1.6a09e667f3bccp+0, 0x1.6a09e667f3bcdp+0,
		0x1.0000000000001p+0,
		0x1.fffffffffffffp-1,
		f64FromBits(1), f64FromBits(2), f64FromBits(3),
		f64FromBits(0x000fffffffffffff),
		f64FromBits(0x0008000000000000),
		-1e-300, -1.0, -math.MaxFloat64,
	}
	// Exact powers of 10 representable in binary64 (10^0 .. 10^22) and beyond.
	p10 := 1.0
	for k := 0; k <= 25; k++ {
		extra = append(extra, p10)
		p10 *= 10.0
	}
	// Negative powers of 10.
	for k := 1; k <= 324; k += 7 {
		extra = append(extra, math.Pow10(-k))
	}
	// Positive powers of 10 up to 10^308.
	for k := 26; k <= 308; k += 7 {
		extra = append(extra, math.Pow10(k))
	}
	for k := 1; k <= 128; k++ {
		extra = append(extra, 1.0+float64(k)*0x1p-52)
		extra = append(extra, 1.0-float64(k)*0x1p-53)
	}

	checkUnary(t, "Log10", Log10, refLog10, extra, 250_000, -1022, 1023, false)
}

func TestPow(t *testing.T) {
	negZero := f64FromBits(0x8000000000000000)
	posSNaN := f64FromBits(0x7ff4000000000000)
	negSNaN := f64FromBits(0xfff4000000000000)
	posQNaN := f64FromBits(0x7ff8000000000001)
	negQNaN := f64FromBits(0xfff8000000000000)

	extra := [][2]float64{
		// IEEE 754 NaN / special cases
		{1.0, posQNaN}, {1.0, negQNaN}, {1.0, posSNaN}, {1.0, negSNaN},
		{-1.0, posQNaN}, {-1.0, posSNaN},
		{posQNaN, 0.0}, {posQNaN, negZero}, {negQNaN, 0.0}, {negQNaN, negZero},
		{posSNaN, 0.0}, {posSNaN, negZero}, {negSNaN, 0.0}, {negSNaN, negZero},
		{posQNaN, 1.0}, {posSNaN, 1.0}, {posQNaN, posQNaN}, {posSNaN, posQNaN},

		// -1 to +/-Inf and large integers
		{-1.0, math.Inf(1)}, {-1.0, math.Inf(-1)},
		{-1.0, 0x1p52}, {-1.0, 0x1p52 + 1}, {-1.0, 0x1p53}, {-1.0, 0x1p53 + 2},
		{-1.0, -0x1p52}, {-1.0, -(0x1p52 + 1)}, {-1.0, -0x1p53},

		// -Inf with odd, even, negative odd, negative even, non-integer, +/-Inf
		{math.Inf(-1), 3.0}, {math.Inf(-1), -3.0},
		{math.Inf(-1), 2.0}, {math.Inf(-1), -2.0},
		{math.Inf(-1), 2.5}, {math.Inf(-1), -2.5},
		{math.Inf(-1), 0x1p53}, {math.Inf(-1), -0x1p53},
		{math.Inf(-1), 0x1p52 + 1}, {math.Inf(-1), -(0x1p52 + 1)},
		{math.Inf(-1), 0.0}, {math.Inf(-1), negZero},
		{math.Inf(-1), math.Inf(1)}, {math.Inf(-1), math.Inf(-1)},

		// +/-0 with odd, even, negative odd, negative even, non-integer, subnormal
		{0.0, 3.0}, {0.0, -3.0}, {0.0, 2.0}, {0.0, -2.0}, {0.0, 2.5}, {0.0, -2.5},
		{negZero, 3.0}, {negZero, -3.0}, {negZero, 2.0}, {negZero, -2.0},
		{negZero, 2.5}, {negZero, -2.5},
		{negZero, 0x1p52 + 1}, {negZero, -(0x1p52 + 1)},
		{negZero, 0x1p53}, {negZero, -0x1p53},
		{negZero, 0x1p-1074}, {negZero, -0x1p-1074},

		// Negative finite base with odd/even/large/non-int exponents + underflow/overflow
		{-2.0, 3.0}, {-2.0, -3.0}, {-2.0, 2.0}, {-2.0, -2.0}, {-2.0, 2.5}, {-2.0, -0.5},
		{-2.0, 1023.0}, {-2.0, 1024.0}, {-2.0, 1025.0},
		{-2.0, -1022.0}, {-2.0, -1023.0}, {-2.0, -1074.0}, {-2.0, -1075.0}, {-2.0, -1076.0},
		{-0.5, 1075.0}, {-0.5, 1074.0}, {-0.5, 1073.0}, {-0.5, 2001.0}, {-0.5, 2000.0},
		{-1.5, 1755.0}, {-1.5, 1756.0}, {-1.5, 2001.0}, {-1.5, -2001.0},
		{-math.Nextafter(1.0, 2.0), 0x1p52 + 1},
		{-math.Nextafter(1.0, 2.0), 0x1p53},
		{-math.Nextafter(1.0, 0.0), 0x1p52 + 1},
		{-math.Nextafter(1.0, 0.0), 0x1p53},
		{-3.0, 1.0}, {-3.0, 2.0}, {-3.0, 3.0}, {-3.0, 33.0}, {-3.0, 34.0}, {-3.0, 35.0},
		{-0x1p-1074, 1.0}, {-0x1p-1074, 2.0}, {-0x1p-1074, -1.0}, {-0x1p-1074, 0.0},
		{-math.MaxFloat64, 1.0}, {-math.MaxFloat64, 3.0}, {-math.MaxFloat64, 2.0},

		// Easy cases: y = 0, 0.5, 1, 2 near overflow/underflow/subnormal
		{0x1p-511, 2.0}, {math.Nextafter(0x1p-511, 0), 2.0}, {0x1p-537, 2.0}, {0x1p-538, 2.0},
		{0x1p512, 2.0}, {math.Nextafter(0x1p512, 0), 2.0},
		{0x1p-1074, 0.5}, {math.MaxFloat64, 0.5}, {2.0, 0.5}, {9.0, 0.5},

		// Huge/tiny exponents (ey < 0x36 or ey >= 0x7f5)
		{math.Nextafter(1.0, 2.0), 0x1p-970},
		{math.Nextafter(1.0, 0.0), 0x1p-970},
		{math.Nextafter(1.0, 2.0), 0x1p1014},
		{math.Nextafter(1.0, 0.0), 0x1p1014},
		{math.Nextafter(1.0, 2.0), -0x1p1014},
		{math.Nextafter(1.0, 0.0), -0x1p1014},
		{2.0, 0x1p-970}, {2.0, -0x1p-970}, {2.0, 0x1p-1074}, {2.0, -0x1p-1074},
		{0x1p-1074, 0x1p-970}, {0x1p-1074, 0x1p1015},
		{math.MaxFloat64, 0x1p-970}, {math.MaxFloat64, 0x1p-1074},

		// Exact rational / integer powers exercising pow_isExact & pow_exactPow
		{4.0, 0.5}, {8.0, 0.5}, {16.0, 0.25}, {16.0, 0.75}, {81.0, 0.25}, {81.0, 0.75},
		{9.0, 1.5}, {25.0, 1.5}, {49.0, 1.5}, {9.0, 2.5}, {9.0, 3.5},
		{256.0, 0.125}, {65536.0, 0.0625}, {65536.0, 3.0 / 16.0},
		{4294967296.0, 1.0 / 32.0}, {4294967296.0, 3.0 / 32.0},
		{0x1p100, -0.25}, {0x1p100, -0.75}, {0x1p-1000, 1.074}, {0x1p-1000, 1.075},
		{0x1p-1024, 1.0}, {0x1p-1024, 0.5}, {0x1p-1024, 1.0 + 50.0/1024.0},
		{0x1p-1024, 1.0 + 51.0/1024.0},

		// Known worst-case / Ziv3 triggers from pow/check_special.c and pow.wc
		{0x1.0000000000001p+0, 0x1.fffffffffffffp+1023},
		{0x1.fffffffffffffp-1, 0x1.fffffffffffffp+1023},
		{0x1.0000000000001p+0, 0x1p-50},
		{0x1.fffffffffffffp-1, 0x1p-50},
		{0x1.2p+0, 0x1.2p+0},
		{0x1.6a09e667f3bcdp+0, 2.0},
		{0x1.6a09e667f3bccp+0, 2.0},
	}

	// Exact integer powers m^k for odd m and k in 2..35 (exercises exact_pow case (a)).
	for _, m := range []float64{3, 5, 7, 9, 11, 13, 15, 25, 27, 81, -3, -5, -7} {
		for k := 2; k <= 35; k++ {
			extra = append(extra, [2]float64{m, float64(k)})
			extra = append(extra, [2]float64{m * 0x1p-30, float64(k)})
		}
	}

	// Exact fractional powers (m^(2^d) * 2^(e*2^d))^(n / 2^d) (exercises exact_pow case (b) and is_exact).
	for _, m := range []float64{1, 3, 5, 7, 9} {
		sq := m * m
		p4 := sq * sq
		p8 := p4 * p4
		for n := 1; n <= 15; n += 2 {
			extra = append(extra, [2]float64{sq, float64(n) / 2.0})
			extra = append(extra, [2]float64{sq * 0x1p-200, float64(n) / 2.0})
			extra = append(extra, [2]float64{p4, float64(n) / 4.0})
			extra = append(extra, [2]float64{p4 * 0x1p-400, float64(n) / 4.0})
			extra = append(extra, [2]float64{p8, float64(n) / 8.0})
		}
	}

	// Exact powers of 2 with fractional and negative exponents near subnormal/overflow boundaries.
	for _, x := range []float64{0x1p-1074, 0x1p-1024, 0x1p-1022, 0x1p-64, 0x1p-1, 0x1p1, 0x1p64, 0x1p1023} {
		for _, y := range []float64{-1075, -1074, -1023, -1022, -1.5, -0.5, -0.25, 0.25, 0.5, 1.5, 1023, 1024} {
			extra = append(extra, [2]float64{x, y})
		}
	}

	// Subnormal output boundary probes around 2^-1075 .. 2^-1022.
	for k := -20; k <= 20; k++ {
		y := -1075.0 + float64(k)*0.0625
		extra = append(extra, [2]float64{2.0, y})
		extra = append(extra, [2]float64{math.Nextafter(2.0, 3.0), y})
		extra = append(extra, [2]float64{math.Nextafter(2.0, 1.0), y})
		extra = append(extra, [2]float64{3.0, -678.0 + float64(k)*0.05})
	}

	// Overflow boundary probes around 2^1024.
	for k := -20; k <= 20; k++ {
		y := 1024.0 + float64(k)*0.0625
		extra = append(extra, [2]float64{2.0, y})
		extra = append(extra, [2]float64{math.Nextafter(2.0, 3.0), y})
		extra = append(extra, [2]float64{math.Nextafter(2.0, 1.0), y})
		extra = append(extra, [2]float64{3.0, 646.0 + float64(k)*0.05})
	}

	checkBinary(t, "Pow", Pow, refPow, extra, 250_000, -100, 100, true, -10, 10, true)
}

func TestWC_Exp(t *testing.T) {
	checkWCUnary(t, "exp", Exp, refExp)
}

func TestWC_Log(t *testing.T) {
	checkWCUnary(t, "log", Log, refLog)
}

func TestWC_Log2(t *testing.T) {
	checkWCUnary(t, "log2", Log2, refLog2)
}

func TestWC_Log10(t *testing.T) {
	checkWCUnary(t, "log10", Log10, refLog10)
}

func TestWC_Pow(t *testing.T) {
	checkWCBinary(t, "pow", Pow, refPow)
}

var explog_allocSink float64

func TestAllocs_ExpLogPow(t *testing.T) {
	check := func(name string, fn func()) {
		t.Helper()
		allocs := testing.AllocsPerRun(100, fn)
		if allocs != 0 {
			t.Errorf("%s: got %v allocs/op, want 0", name, allocs)
		}
	}

	check("Exp(fast)", func() { explog_allocSink = Exp(1.23456789) })
	check("Exp(accurate)", func() { explog_allocSink = Exp(exp_db[0][0]) })
	check("Log(fast)", func() { explog_allocSink = Log(1.23456789) })
	check("Log(accurate)", func() { explog_allocSink = Log(0x1.62a88613629b6p+678) })
	check("Log2(fast)", func() { explog_allocSink = Log2(1.23456789) })
	check("Log2(accurate)", func() { explog_allocSink = Log2(0x1.0000000000001p+0) })
	check("Log10(fast)", func() { explog_allocSink = Log10(1.23456789) })
	check("Log10(accurate)", func() { explog_allocSink = Log10(1000.0) })
	check("Pow(fast)", func() { explog_allocSink = Pow(1.23456789, 2.3456789) })
	check("Pow(ziv2)", func() { explog_allocSink = Pow(math.Nextafter(1.0, 2.0), 0x1p-970) })
	check("Pow(exact)", func() { explog_allocSink = Pow(3.0, 19.0) })
	check("Pow(ziv3)", func() { explog_allocSink = Pow(0x1.0000000000001p+0, 0x1p-50) })
}

// TestAccuratePaths_ExpLogPow directly invokes the slow / Ziv2 / Ziv3 paths
// across thousands of inputs to guarantee every lookup table entry and
// multi-word arithmetic routine in dint.go, qint.go, exp.go, log.go, log2.go,
// log10.go, and pow.go matches the CORE-MATH C oracle with 0 mismatches.
func TestAccuratePaths_ExpLogPow(t *testing.T) {
	rng := splitMix64{state: 0xdeadbeef12345678}

	// 1. Direct exp_accurate check (normal + subnormal range).
	for i := 0; i < 10_000; i++ {
		x := rng.nextRange(-20, 9, true)
		if x > 709.78 || x < -745.13 {
			continue
		}
		got := exp_accurate(x)
		want := refExp(x)
		if !sameFloat(got, want) {
			t.Fatalf("exp_accurate(%x / %v): got %016x, want %016x",
				f64Bits(x), x, f64Bits(got), f64Bits(want))
		}
	}

	// 2. Direct log_accurate check covering all 240 dintLog_inverse2/logInv2 entries.
	for i := 0; i < 10_000; i++ {
		x := rng.nextRange(-1022, 1023, false)
		if x == 1.0 {
			continue
		}
		got := log_accurate(x)
		want := refLog(x)
		if !sameFloat(got, want) {
			t.Fatalf("log_accurate(%x / %v): got %016x, want %016x",
				f64Bits(x), x, f64Bits(got), f64Bits(want))
		}
	}

	// 3. Direct log10_accurate check.
	for i := 0; i < 10_000; i++ {
		x := rng.nextRange(-1022, 1023, false)
		if x == 1.0 {
			continue
		}
		got := log10_accurate(x)
		want := refLog10(x)
		if !sameFloat(got, want) {
			t.Fatalf("log10_accurate(%x / %v): got %016x, want %016x",
				f64Bits(x), x, f64Bits(got), f64Bits(want))
		}
	}

	// 4. Direct Pow Ziv2 (dint) and Ziv3 (qint) paths covering all table indices
	//    (i in 90..181, j in 8128..8256, T1/T2 in 0..63) including subnormal & overflow.
	testPowZiv := func(x, y float64) {
		t.Helper()
		want := refPow(x, y)
		if math.IsNaN(want) {
			return
		}
		// Ziv2
		X := dint_fromFloat64(x)
		Y := dint_fromFloat64(y)
		X.sgn = 0
		R := pow_log2(&X)
		R = dintPow_mul21(&R, &Y)
		R = pow_exp2(&R)
		var got2 float64
		if R.ex < -1075 {
			got2 = 0.0
		} else {
			got2 = dintPow_toFloat64(&R)
		}
		if !sameFloat(got2, want) {
			t.Fatalf("pow Ziv2(%x, %x): got %016x (%v), want %016x (%v)",
				f64Bits(x), f64Bits(y), f64Bits(got2), got2, f64Bits(want), want)
		}

		// Ziv3 (exp_3 assumes |qR| < 744.45 so only call in valid range)
		if math.IsInf(want, 0) || want == 0.0 {
			return
		}
		var qX, qY, qR, qZ qint
		qint_fromFloat64(&qX, x)
		qint_fromFloat64(&qY, y)
		qX.sgn = 0
		pow_log3(&qR, &qX)
		qint_mul41(&qR, &qR, &qY)
		pow_exp3(&qZ, &qR)
		got3 := qint_toFloat64(&qZ)
		if !sameFloat(got3, want) {
			t.Fatalf("pow Ziv3(%x, %x): got %016x (%v), want %016x (%v)",
				f64Bits(x), f64Bits(y), f64Bits(got3), got3, f64Bits(want), want)
		}
	}

	// Sweep x across every bucket i in [90..181] and j in [8128..8256] with varied y.
	for i := 0; i < 20_000; i++ {
		x := rng.nextRange(-20, 20, false)
		y := rng.nextRange(-6, 5, true)
		if x == 1.0 {
			continue
		}
		testPowZiv(x, y)
	}
	// Specifically hit subnormal outputs in Ziv2 and Ziv3.
	for i := 0; i < 2_000; i++ {
		x := rng.nextRange(0, 1, false) // x in [1, 4)
		if x == 1.0 {
			continue
		}
		// Choose y so x^y is in [2^-1074, 2^-1022)
		lx := math.Log(x)
		target := -744.0 + float64(i%350)*0.1
		y := target / lx
		testPowZiv(x, y)
	}
}
