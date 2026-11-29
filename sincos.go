// Copyright (c) 2026 Mattias Jonsson
// Ported from CORE-MATH (src/binary64/sincos/sincos.c):
// Copyright (c) 2026 Alexei Sibidanov <sibid@uvic.ca> and Paul Zimmermann.
// SPDX-License-Identifier: MIT

package crmath

import "math"

// Sincos returns the correctly rounded (round-to-nearest-even) sine and cosine of x.
// Ported from CORE-MATH binary64 sincos.c (MIT license, Copyright (c) 2026
// Alexei Sibidanov and Paul Zimmermann).
func Sincos(x float64) (sin, cos float64) {
	tu := f64Bits(x)
	e := int((tu >> 52) & 0x7ff)

	// Deal with tiny x to avoid underflow.
	if e < 0x3ff-27 { // |x| < 2^-27
		cos = math.FMA(x, -x, 1.0)
		if (tu << 1) == 0 {
			sin = x
		} else {
			sin = math.FMA(x, -0x1p-54, x)
		}
		return sin, cos
	}

	if e < 0x3ff+31 { // |x| < 2^31 (moderate fast path)
		sbit := int(tu >> 63)
		ax := f64FromBits(tu & 0x7fffffffffffffff)
		const invpi = 0x1.45f306dc9c883p+12
		k := roundEvenFinite(float64(invpi * ax))
		rh := math.FMA(k, trig_pih, ax)
		rl := float64(k * trig_pil)

		r := rh + rl
		r2 := float64(r * r)
		j := int64(k)
		cbit := int((j >> 14) & 1)
		sbit ^= cbit

		u1 := &trig_U1[(j>>7)&0x7f]
		u2 := &trig_U2[j&0x7f]
		s1h, s1l := u1[0], u1[1]
		c1h, c1l := u1[2], u1[3]
		s2h, s2l := u2[0], u2[1]
		c2h, c2l := u2[2], u2[3]

		s12h, s12l := trig_mulDD(s1h, s1l, c2h, c2l)
		th, tl := trig_mulDD(c1h, c1l, s2h, s2l)
		s12h, s12l = trig_fastSum(s12h, s12l, th, tl)

		c12h, c12l := trig_mulDD(c1h, c1l, c2h, c2l)
		th, tl = trig_mulDD(s1h, s1l, s2h, s2l)
		c12h, c12l = trig_fastSum(c12h, c12l, -th, -tl)

		sh := float64(r * (1.0 - float64(0x1.55555553068fp-3*r2)))
		ch := float64(r2 * (0.5 - float64(0x1.55555553bfd3p-5*r2)))

		s12l -= float64(s12h*ch) - float64(c12h*sh)
		c12l -= float64(c12h*ch) + float64(s12h*sh)

		sg := trig_sgn[sbit&1]
		s12h = float64(s12h * sg)
		s12l = float64(s12l * sg)
		cg := trig_sgn[cbit&1]
		c12h = float64(c12h * cg)
		c12l = float64(c12l * cg)

		const eps = 0x1.dep-64
		lb := s12h + (s12l - eps)
		ub := s12h + (s12l + eps)
		if ub == lb {
			sin = lb
		} else if ax < 0x1p-16 {
			sin = trig_sinSmallAccurate(x)
		} else {
			sin = sin_largeAccurate(x)
		}

		lb = c12h + (c12l - eps)
		ub = c12h + (c12l + eps)
		if ub == lb {
			cos = lb
		} else {
			cos = cos_largeAccurate(ax)
		}
		return sin, cos
	}

	if e == 0x7ff { // NaN, +Inf, -Inf
		q := f64FromBits(tu | (uint64(1) << 51))
		return q, q
	}

	return sincos_large(x)
}

// sincos_large is the fast path for |x| >= 2^31.
func sincos_large(x float64) (s, c float64) {
	tu := f64Bits(x)
	sbit := int(tu >> 63)
	ax := math.Abs(x)
	j, r := trig_reduceLarge(ax)

	r2 := float64(r * r)
	cbit := int(j >> 14)
	sbit ^= cbit
	i1 := int((j >> 7) & 0x7f)
	i2 := int(j & 0x7f)

	u1 := &trig_U1[i1]
	u2 := &trig_U2[i2]
	s1h, s1l := u1[0], u1[1]
	c1h, c1l := u1[2], u1[3]
	s2h, s2l := u2[0], u2[1]
	c2h, c2l := u2[2], u2[3]

	s12h, s12l := trig_mulDD(s1h, s1l, c2h, c2l)
	th, tl := trig_mulDD(c1h, c1l, s2h, s2l)
	s12h, s12l = trig_fastSum(s12h, s12l, th, tl)

	c12h, c12l := trig_mulDD(c1h, c1l, c2h, c2l)
	th, tl = trig_mulDD(s1h, s1l, s2h, s2l)
	c12h, c12l = trig_fastSum(c12h, c12l, -th, -tl)

	sh := float64(r * (0x1.921fb54442d18p2 - float64(0x1.4abbcdb6b26d1p5*r2)))
	ch := float64(r2 * (0x1.3bd3cc9be45dep4 - float64(0x1.03c1eee483083p6*r2)))

	s12l -= float64(s12h*ch) - float64(c12h*sh)
	c12l -= float64(c12h*ch) + float64(s12h*sh)

	sgn := [2]float64{1.0, -1.0}
	s12h = float64(s12h * sgn[sbit])
	s12l = float64(s12l * sgn[sbit])
	c12h = float64(c12h * sgn[cbit])
	c12l = float64(c12l * sgn[cbit])

	const eps = 0x1.01p-63
	lb := s12h + (s12l - eps)
	ub := s12h + (s12l + eps)
	if ub == lb {
		s = lb
	} else {
		s = sin_largeAccurate(x)
	}

	lb = c12h + (c12l - eps)
	ub = c12h + (c12l + eps)
	if ub == lb {
		c = lb
	} else {
		c = cos_largeAccurate(ax)
	}
	return s, c
}
