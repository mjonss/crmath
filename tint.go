// Copyright (c) 2026 Mattias Jonsson
// Ported from CORE-MATH (src/binary64/atan2/tint.h):
// Copyright (c) 2023-2024 Paul Zimmermann and Alexei Sibidanov.
// SPDX-License-Identifier: MIT

package crmath

import (
	"math"
	"math/bits"
)

// Fast 192-bit floating-point arithmetic routines for Atan2 accurate path.
// Ported from upstream MIT-licensed CORE-MATH (src/binary64/atan2/tint.h).
//
// Represents (-1)^sgn * (h/2^64 + m/2^128 + l/2^192) * 2^ex.
// Either h = m = l = 0 (representing ±0) or the most significant bit of h is 1.
type tint struct {
	h, m, l uint64
	ex      int64
	sgn     uint64
}

var (
	tintZERO = tint{h: 0, m: 0, l: 0, ex: -1076, sgn: 0}
	tintONE  = tint{h: 0x8000000000000000, m: 0, l: 0, ex: 1, sgn: 0}
	tintPI   = tint{h: 0xc90fdaa22168c234, m: 0xc4c6628b80dc1cd1, l: 0x29024e088a67cc74, ex: 2, sgn: 0}
	tintPI2  = tint{h: 0xc90fdaa22168c234, m: 0xc4c6628b80dc1cd1, l: 0x29024e088a67cc74, ex: 1, sgn: 0}
)

// tintMul multiplies two tint numbers (error < 10 ulps).
// Overlap between r and a or b is allowed.
func tintMul(r, a, b *tint) {
	ah, am, al := a.h, a.m, a.l
	bh, bm, bl := b.h, b.m, b.l
	ex := a.ex + b.ex
	sgn := a.sgn ^ b.sgn

	rh, rm := bits.Mul64(ah, bh)
	rm1Hi, rl := bits.Mul64(ah, bm)
	rm2Hi, rm2Lo := bits.Mul64(am, bh)
	rl1Hi, _ := bits.Mul64(ah, bl)
	rl2Hi, _ := bits.Mul64(am, bm)
	rl3Hi, _ := bits.Mul64(al, bh)

	var c, cm uint64
	// accumulate rm1
	rm, c = bits.Add64(rm, rm1Hi, 0)
	rh += c
	// accumulate rm2
	rl, cm = bits.Add64(rl, rm2Lo, 0)
	rm, c = bits.Add64(rm, rm2Hi, 0)
	rh += c
	// accumulate rl1+rl2+rl3
	sumL, c1 := bits.Add64(rl1Hi, rl2Hi, 0)
	sumL, c2 := bits.Add64(sumL, rl3Hi, 0)
	cm += c1 + c2
	rl, c3 := bits.Add64(rl, sumL, 0)
	cm += c3
	// accumulate cm
	rm, c = bits.Add64(rm, cm, 0)
	rh += c

	if (rh >> 63) == 0 {
		rh = (rh << 1) | (rm >> 63)
		rm = (rm << 1) | (rl >> 63)
		rl = rl << 1
		ex--
	}

	r.h = rh
	r.m = rm
	r.l = rl
	r.ex = ex
	r.sgn = sgn
}

// tintCmpAbs compares |a| and |b|, returning -1, 0, or +1.
func tintCmpAbs(a, b *tint) int {
	if a.h == 0 {
		if b.h == 0 {
			return 0
		}
		return -1
	}
	if b.h == 0 {
		return 1
	}
	if a.ex != b.ex {
		if a.ex < b.ex {
			return -1
		}
		return 1
	}
	if a.h != b.h {
		if a.h < b.h {
			return -1
		}
		return 1
	}
	if a.m != b.m {
		if a.m < b.m {
			return -1
		}
		return 1
	}
	if a.l != b.l {
		if a.l < b.l {
			return -1
		}
		return 1
	}
	return 0
}

func tintRshiftRaw(bh, bm, bl, k uint64) (h, m, l uint64) {
	if k == 0 {
		return bh, bm, bl
	}
	if k < 64 {
		return bh >> k, (bh << (64 - k)) | (bm >> k), (bm << (64 - k)) | (bl >> k)
	}
	if k == 64 {
		return 0, bh, bm
	}
	if k < 128 {
		s := k - 64
		return 0, bh >> s, (bh << (64 - s)) | (bm >> s)
	}
	if k == 128 {
		return 0, 0, bh
	}
	if k < 192 {
		return 0, 0, bh >> (k - 128)
	}
	return 0, 0, 0
}

func tintLshiftRaw(bh, bm, bl, k uint64) (h, m, l uint64) {
	if k == 0 {
		return bh, bm, bl
	}
	if k < 64 {
		return (bh << k) | (bm >> (64 - k)), (bm << k) | (bl >> (64 - k)), bl << k
	}
	if k == 64 {
		return bm, bl, 0
	}
	if k < 128 {
		s := k - 64
		return (bm << s) | (bl >> (64 - s)), bl << s, 0
	}
	if k == 128 {
		return bl, 0, 0
	}
	if k < 192 {
		return bl << (k - 128), 0, 0
	}
	return 0, 0, 0
}

// tintAdd adds two tint values (error bounded by 2 ulps).
// Overlap between r and a or b is allowed.
func tintAdd(r, a, b *tint) {
	switch tintCmpAbs(a, b) {
	case 0:
		if (a.sgn ^ b.sgn) != 0 {
			*r = tintZERO
			return
		}
		*r = *a
		r.ex++
		return
	case -1:
		a, b = b, a
	}

	ah, am, al, aex, asgn := a.h, a.m, a.l, a.ex, a.sgn
	bh, bm, bl, bex, bsgn := b.h, b.m, b.l, b.ex, b.sgn
	sh := uint64(aex - bex)
	th, tm, tl := tintRshiftRaw(bh, bm, bl, sh)

	if (asgn ^ bsgn) != 0 { // subtraction
		var borrow uint64
		tl, borrow = bits.Sub64(al, tl, 0)
		tm, borrow = bits.Sub64(am, tm, borrow)
		th, _ = bits.Sub64(ah, th, borrow)
		var ex uint64
		if th != 0 {
			ex = uint64(bits.LeadingZeros64(th))
		} else if tm != 0 {
			ex = 64 + uint64(bits.LeadingZeros64(tm))
		} else {
			ex = 128 + uint64(bits.LeadingZeros64(tl))
		}
		if ex <= 1 || sh == 0 {
			r.h, r.m, r.l = tintLshiftRaw(th, tm, tl, ex)
			r.ex = aex - int64(ex)
		} else {
			th, tm, tl = tintLshiftRaw(bh, bm, bl, ex-sh)
			rh, rm, rl := tintLshiftRaw(ah, am, al, ex)
			tl, borrow = bits.Sub64(rl, tl, 0)
			tm, borrow = bits.Sub64(rm, tm, borrow)
			th, _ = bits.Sub64(rh, th, borrow)
			var ex1 uint64
			if th != 0 {
				ex1 = uint64(bits.LeadingZeros64(th))
			} else if tm != 0 {
				ex1 = 64 + uint64(bits.LeadingZeros64(tm))
			} else {
				ex1 = 128 + uint64(bits.LeadingZeros64(tl))
			}
			r.h, r.m, r.l = tintLshiftRaw(th, tm, tl, ex1)
			r.ex = aex - int64(ex+ex1)
		}
	} else { // addition
		var c, ch uint64
		rl, c := bits.Add64(al, tl, 0)
		rm, c := bits.Add64(am, tm, c)
		rh, ch := bits.Add64(ah, th, c)
		if ch != 0 {
			r.ex = aex + 1
			r.l = (rm << 63) | (rl >> 1)
			r.m = (rh << 63) | (rm >> 1)
			r.h = (ch << 63) | (rh >> 1)
		} else {
			r.ex = aex
			r.h = rh
			r.m = rm
			r.l = rl
		}
	}
	r.sgn = asgn
}

// tintFromFloat64 sets a <- x exactly, assuming x is finite and non-zero.
func tintFromFloat64(a *tint, x float64) {
	u := f64Bits(x)
	a.sgn = u >> 63
	ax := u & 0x7fffffffffffffff
	e := int64(ax >> 52)
	if e != 0 {
		a.ex = e - 0x3fe
		a.h = (1 << 63) | (ax << 11)
	} else {
		lz := int64(bits.LeadingZeros64(ax))
		a.ex = -0x3f2 - lz
		a.h = ax << uint(lz)
	}
	a.m = 0
	a.l = 0
}

// tintLdexp1 returns 2^i for -1022 <= i <= 1023.
func tintLdexp1(i int64) float64 {
	return f64FromBits(uint64(0x3ff+i) << 52)
}

// tintToFloat64 converts a to float64 with correct rounding under RN.
// If err == 0, truncates to 53 bits (used for exact float64 or initial reciprocal).
func tintToFloat64(a *tint, err uint64) float64 {
	v, _ := tintToFloat64Checked(a, err)
	return v
}

// tintToFloat64Checked converts a to float64 under RN, returning ok=false if
// a is within err ulps of a rounding boundary (so a higher-precision fallback is needed).
func tintToFloat64Checked(a *tint, err uint64) (float64, bool) {
	if a.ex >= 1025 {
		if a.sgn != 0 {
			return math.Inf(-1), true
		}
		return math.Inf(1), true
	}
	if a.ex <= -1074 {
		base := 0x1p-1074
		if a.sgn != 0 {
			base = -0x1p-1074
		}
		if a.ex < -1074 {
			return float64(base * 0.5), true
		}
		mid := a.h == (1<<63) && a.m == 0 && a.l == 0
		if mid {
			return float64(base * 0.5), true
		}
		return float64(base * 0.75), true
	}
	hh, mm, ll := a.h, a.m, a.l
	ex := a.ex
	low := hh & 0x7ff
	if err != 0 && (mm == 0 || ^mm == 0) {
		if (mm == 0 && (low == 0 || low == 0x400) && ll < err) ||
			(^mm == 0 && (low == 0x3ff || low == 0x7ff) && ^ll < err) {
			return 0, false
		}
	}
	if ex <= -1022 {
		sh := uint(-1021 - ex)
		var sticky uint64
		if ll > 0 {
			sticky = 1
		}
		ll = (mm << (64 - sh)) | (ll >> sh) | sticky
		mm = (hh << (64 - sh)) | (mm >> sh)
		hh = hh >> sh
		low = hh & 0x7ff
		ex += int64(sh)
	}
	h := float64(hh >> 11)
	var l float64
	if err == 0 {
		l = 0
	} else if low < 0x400 {
		l = 0.25
	} else if low > 0x400 {
		l = 0.75
	} else {
		if mm == 0 && ll == 0 {
			l = 0.5
		} else {
			l = 0.75
		}
	}
	s := 1.0
	if a.sgn != 0 {
		s = -1.0
	}
	h = math.FMA(l, s, float64(s*h))
	h = float64(h * 0x1p-52)
	return float64(h * tintLdexp1(ex-1)), true
}

// tintInv computes an approximation of 1/A (A != 0).
func tintInv(r, A *tint) {
	var q tint
	a := tintToFloat64(A, 0)
	subnormal := math.Abs(a) < 0x1p-1022
	if subnormal {
		a = float64(a * 0x1p53)
	}
	tintFromFloat64(r, 1.0/a)
	if subnormal {
		r.ex += 53
	}
	tintMul(&q, A, r)
	q.sgn = 1 - q.sgn
	tintAdd(&q, &tintONE, &q)
	tintMul(&q, r, &q)
	tintAdd(r, r, &q)
}

// tintDiv computes an approximation of b/a (a != 0) with relative error < 2^-185.53.
func tintDiv(r, b, a *tint) {
	var Y, Z tint
	tintInv(&Y, a)
	tintMul(r, &Y, b)
	tintMul(&Z, a, r)
	Z.sgn = 1 - Z.sgn
	tintAdd(&Z, b, &Z)
	tintMul(&Z, &Y, &Z)
	tintAdd(r, r, &Z)
}

// tintDivFloat64 computes an approximation of b/a for finite non-zero float64 values.
func tintDivFloat64(r *tint, b, a float64) {
	var A, B tint
	tintFromFloat64(&A, a)
	tintFromFloat64(&B, b)
	tintDiv(r, &B, &A)
}
