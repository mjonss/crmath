// Copyright (c) 2026 Mattias Jonsson
// Ported from CORE-MATH (src/binary64/sin/sin.c):
// Copyright (c) 2026 Paul Zimmermann and Alexei Sibidanov.
// SPDX-License-Identifier: MIT

package crmath

import "math"

// Sin returns the correctly rounded (round-to-nearest-even) sine of x.
// Ported from CORE-MATH binary64 sin.c (MIT license, Copyright (c) 2026
// Paul Zimmermann and Alexei Sibidanov).
func Sin(x float64) float64 {
	tu := f64Bits(x)
	e := int((tu >> 52) & 0x7ff)
	// Deal with tiny x to avoid underflow.
	if e < 0x3ff-26 { // |x| < 2^-26
		if (tu << 1) == 0 {
			return x
		}
		return math.FMA(x, -0x1p-54, x)
	}
	if e < 0x3ff+31 { // |x| < 2^31 (moderate fast path)
		ax := f64FromBits(tu & 0x7fffffffffffffff)
		const invpi = 0x1.45f306dc9c883p+12
		k := roundEvenFinite(float64(invpi * ax))
		rh := math.FMA(k, trig_pih, ax)
		rl := float64(k * trig_pil)

		r := rh + rl
		r2 := float64(r * r)
		j := int64(k)
		sbit := int(tu>>63) ^ int((j>>14)&1)
		u1 := &trig_U1[(j>>7)&0x7f]
		u2 := &trig_U2[j&0x7f]
		s1h, s1l := trig_mulDD(u1[0], u1[1], u2[2], u2[3])
		s2h, s2l := trig_mulDD(u2[0], u2[1], u1[2], u1[3])
		sh0, sl0 := trig_fastSum(s1h, s1l, s2h, s2l)
		ch0 := float64(u1[2]*u2[2]) - float64(u1[0]*u2[0])

		sh := float64(r * (1.0 - float64(0x1.55555553068fp-3*r2)))
		ch := float64(r2 * (-0.5 + float64(0x1.55555553bfd3p-5*r2)))
		fh := sh0
		fl := (sl0 + float64(sh0*ch)) + float64(ch0*sh)
		sg := trig_sgn[sbit&1]
		fh = float64(sg * fh)
		fl = float64(sg * fl)

		const eps = 0x1.dep-64
		lb := fh + (fl - eps)
		ub := fh + (fl + eps)
		if ub == lb {
			return lb
		}
		if ax < 0x1p-16 {
			return trig_sinSmallAccurate(x)
		}
		return sin_largeAccurate(x)
	}
	if e == 0x7ff { // NaN, +Inf, -Inf
		return f64FromBits(0x7ff8000000000000)
	}
	return sin_large(x)
}

// sin_large is the fast path for |x| >= 2^31.
func sin_large(x float64) float64 {
	ax := math.Abs(x)
	j, r := trig_reduceLarge(ax)
	sbit := 0
	if x < 0 {
		sbit = 1
	}

	r2 := float64(r * r)
	sbit ^= int(j >> 14)
	i1 := int((j >> 7) & 0x7f)
	i2 := int(j & 0x7f)

	u1 := &trig_U1[i1]
	u2 := &trig_U2[i2]
	s1h, s1l := trig_mulDD(u1[0], u1[1], u2[2], u2[3])
	s2h, s2l := trig_mulDD(u2[0], u2[1], u1[2], u1[3])
	sh0, sl0 := trig_fastSum(s1h, s1l, s2h, s2l)
	ch0 := float64(u1[2]*u2[2]) - float64(u1[0]*u2[0])

	sh := float64(r * (0x1.921fb54442d18p2 - float64(0x1.4abbcdb6b26d1p5*r2)))
	ch := float64(r2 * (-0x1.3bd3cc9be45dep4 + float64(0x1.03c1eee483083p6*r2)))
	fh := sh0
	fl := (sl0 + float64(sh0*ch)) + float64(ch0*sh)
	sgn := [2]float64{1.0, -1.0}
	fh = float64(sgn[sbit] * fh)
	fl = float64(sgn[sbit] * fl)

	const eps = 0x1.01p-63
	lb := fh + (fl - eps)
	ub := fh + (fl + eps)
	if lb == ub {
		return lb
	}
	return sin_largeAccurate(x)
}

// sin_largeAccurate is the accurate path for |x| >= 2^-16.
func sin_largeAccurate(x float64) float64 {
	k, r, neg := trig_reduceLargeAcc(x)

	r = u128Shl(r, 3)
	u2 := trig_mhUU(r, r)
	u4 := trig_mhUU(u2, u2)
	u2h := u2.hi

	sbit := 0
	if x <= 0 {
		sbit = 1
	}
	sbit ^= int(k >> 12)
	i1 := int((k >> 6) & 0x3f)
	i2 := int(k & 0x3f)

	var s1, c1 u128
	if i1 <= 32 {
		s1 = trig_S1u[i1]
		c1 = trig_S1u[32-i1]
	} else {
		s1 = trig_S1u[64-i1]
		c1 = trig_S1u[i1-32]
	}

	s1u := trig_mhUU(s1, trig_C2u[i2])
	t := trig_mhUU(c1, trig_S2u[i2])
	if i1 < 32 {
		s1u = u128Add(s1u, t)
	} else {
		s1u = u128Sub(s1u, t)
	}

	c1u := trig_mhUU(c1, trig_C2u[i2])
	t = trig_mhUU(s1, trig_S2u[i2])
	if i1 < 32 {
		c1u = u128Sub(c1u, t)
	} else {
		c1u = u128Add(c1u, t)
	}

	sr := trig_evalPS(r, u2, u2h, u4)
	cr := trig_evalPC(u2, u2h, u4)

	s1u = trig_mhUU(s1u, cr)
	c1u = trig_mhUU(c1u, sr)

	if (i1 < 32) != (neg != 0) {
		s1u = u128Add(s1u, c1u)
	} else if u128Cmp(s1u, c1u) < 0 {
		s1u = u128Sub(c1u, s1u)
		sbit ^= 1
	} else {
		s1u = u128Sub(s1u, c1u)
	}
	return trig_u128Tod(s1u, sbit)
}
