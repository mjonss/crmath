// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package crmath

import (
	"math"
	"testing"
)

func seedFuzzFloats(f *testing.F) {
	seeds := []uint64{
		0x0000000000000000, // +0
		0x8000000000000000, // -0
		0x0000000000000001, // smallest subnormal
		0x000fffffffffffff, // max subnormal
		0x0010000000000000, // min normal
		0x3fe0000000000000, // 0.5
		0x3ff0000000000000, // 1.0
		0x3fefffffffffffff, // 1.0 - ulp
		0x3ff0000000000001, // 1.0 + ulp
		0x400921fb54442d18, // pi
		0x40862e42fefa39ef, // ~709.78 (exp overflow edge)
		0x7fefffffffffffff, // MaxFloat64
		0x7ff0000000000000, // +Inf
		0xfff0000000000000, // -Inf
		0x7ff8000000000000, // qNaN
		0x7ff4000000000000, // sNaN
	}
	for _, u := range seeds {
		f.Add(u)
		f.Add(u ^ (1 << 63))
	}
}

func FuzzTrigIdentities(f *testing.F) {
	seedFuzzFloats(f)
	f.Fuzz(func(t *testing.T, u uint64) {
		x := math.Float64frombits(u)
		s := Sin(x)
		c := Cos(x)
		scS, scC := Sincos(x)
		tn := Tan(x)

		if math.IsNaN(x) || math.IsInf(x, 0) {
			if !math.IsNaN(s) || !math.IsNaN(c) || !math.IsNaN(scS) || !math.IsNaN(scC) || !math.IsNaN(tn) {
				t.Fatalf("expected NaN for %x", u)
			}
			return
		}
		if math.Float64bits(s) != math.Float64bits(scS) || math.Float64bits(c) != math.Float64bits(scC) {
			t.Fatalf("Sincos(%x) != (Sin, Cos)", u)
		}
		if math.Abs(s) > 1.0 || math.Abs(c) > 1.0 {
			t.Fatalf("range violation for %x: sin=%v cos=%v", u, s, c)
		}
		if math.Float64bits(Sin(-x)) != math.Float64bits(-s) {
			t.Fatalf("Sin odd symmetry failed for %x", u)
		}
		if math.Float64bits(Cos(-x)) != math.Float64bits(c) {
			t.Fatalf("Cos even symmetry failed for %x", u)
		}
		if math.Float64bits(Tan(-x)) != math.Float64bits(-tn) {
			t.Fatalf("Tan odd symmetry failed for %x", u)
		}
	})
}

func FuzzInvTrigIdentities(f *testing.F) {
	seedFuzzFloats(f)
	f.Fuzz(func(t *testing.T, u uint64) {
		x := math.Float64frombits(u)
		as := Asin(x)
		ac := Acos(x)
		at := Atan(x)
		ah := Atanh(x)

		if !math.IsNaN(x) {
			if math.Float64bits(Atan(-x)) != math.Float64bits(-at) {
				t.Fatalf("Atan odd symmetry failed for %x", u)
			}
			if math.Abs(at) > math.Pi/2 {
				t.Fatalf("Atan(%x) out of range: %v", u, at)
			}
			if math.Abs(x) <= 1.0 {
				if math.Float64bits(Asin(-x)) != math.Float64bits(-as) {
					t.Fatalf("Asin odd symmetry failed for %x", u)
				}
				if math.Abs(as) > math.Pi/2 || ac < 0 || ac > math.Pi {
					t.Fatalf("Asin/Acos(%x) out of range: %v, %v", u, as, ac)
				}
				if math.Float64bits(Atanh(-x)) != math.Float64bits(-ah) {
					t.Fatalf("Atanh odd symmetry failed for %x", u)
				}
			} else {
				if !math.IsNaN(as) || !math.IsNaN(ac) || !math.IsNaN(ah) {
					t.Fatalf("expected NaN outside [-1,1] for %x", u)
				}
			}
		}
	})
}

func FuzzExpLog(f *testing.F) {
	seedFuzzFloats(f)
	f.Fuzz(func(t *testing.T, u uint64) {
		x := math.Float64frombits(u)
		ex := Exp(x)
		lg := Log(x)
		l2 := Log2(x)
		l10 := Log10(x)

		if math.IsNaN(x) {
			if !math.IsNaN(ex) || !math.IsNaN(lg) || !math.IsNaN(l2) || !math.IsNaN(l10) {
				t.Fatalf("expected NaN for NaN input %x", u)
			}
			return
		}
		if ex < 0 {
			t.Fatalf("Exp(%x) < 0: %v", u, ex)
		}
		if x < 0 {
			if !math.IsNaN(lg) || !math.IsNaN(l2) || !math.IsNaN(l10) {
				t.Fatalf("expected NaN log for negative %x", u)
			}
		}
	})
}

func FuzzAtan2Pow(f *testing.F) {
	f.Add(uint64(0x3ff0000000000000), uint64(0x4000000000000000))
	f.Add(uint64(0x0000000000000000), uint64(0x8000000000000000))
	f.Add(math.Float64bits(0x1.8000000000003p-51), math.Float64bits(0x1.0000000000003p+00))
	f.Add(uint64(0x7ff0000000000000), uint64(0xfff0000000000000))
	f.Fuzz(func(t *testing.T, u1, u2 uint64) {
		y := math.Float64frombits(u1)
		x := math.Float64frombits(u2)
		a := Atan2(y, x)
		if !math.IsNaN(y) && !math.IsNaN(x) {
			if math.Abs(a) > math.Pi {
				t.Fatalf("Atan2(%x, %x) out of range: %v", u1, u2, a)
			}
			if math.Float64bits(Atan2(-y, x)) != math.Float64bits(-a) {
				t.Fatalf("Atan2 y-symmetry failed for %x, %x", u1, u2)
			}
		}
		_ = Pow(x, y)
		// IEEE 754-2019: pow(x, 0) == 1 and pow(1, y) == 1 except for signaling NaNs (bit 51 == 0).
		isSNaN := func(v float64) bool {
			return math.IsNaN(v) && (math.Float64bits(v)&(1<<51)) == 0
		}
		if !isSNaN(x) && Pow(x, 0) != 1.0 {
			t.Fatalf("Pow(%016x, 0) != 1.0", u2)
		}
		if !isSNaN(y) && Pow(1.0, y) != 1.0 {
			t.Fatalf("Pow(1.0, %016x) != 1.0", u1)
		}
	})
}
