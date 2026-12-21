// Copyright (c) 2026 Mattias Jonsson
// Ported from CORE-MATH (src/binary64/pow/{pow.c, pow.h}):
// Copyright (c) 2022-2025 CERN and Inria.
// SPDX-License-Identifier: MIT

package crmath

import (
	"math"
	"math/bits"
)

func pow_isSignaling(x float64) bool {
	return (f64Bits(x) & (1 << 51)) == 0
}

func pow_fastSum(a, bh, bl float64) (hi, lo float64) {
	hi, lo = fastTwoSum(a, bh)
	lo += bl
	return hi, lo
}

func pow_aMul(a, b float64) (hi, lo float64) {
	hi = float64(a * b)
	lo = math.FMA(a, b, -hi)
	return hi, lo
}

func pow_sMul(a, bh, bl float64) (hi, lo float64) {
	hi, s := pow_aMul(a, bh)
	lo = math.FMA(a, bl, s)
	return hi, lo
}

func pow_dMul(ah, al, bh, bl float64) (hi, lo float64) {
	hi, s := pow_aMul(ah, bh)
	t := math.FMA(al, bh, s)
	lo = math.FMA(ah, bl, t)
	return hi, lo
}

func pow_isInt(x float64) bool {
	return x == roundEvenFinite(x)
}

// pow_extract returns (e, m) with m odd such that |x| = 2^e * m.
func pow_extract(x float64) (e int64, m uint64) {
	u := f64Bits(x)
	eu := (u >> 52) & 0x7ff
	m = u & (^uint64(0) >> 12)
	var sub int64
	if eu != 0 {
		m += 1 << 52
	} else {
		sub = 1
	}
	t := bits.TrailingZeros64(m)
	m >>= uint(t)
	e = int64(eu) + int64(t) - (0x433 - sub)
	return e, m
}

func pow_round54(x *dint) (G, k int64) {
	G = x.ex - 53
	k = int64((x.r.hi >> 10) + ((x.r.hi >> 9) & 1))
	return G, k
}

func pow_pow2(x *float64, e int64) {
	if (e & 1) != 0 {
		*x = float64(*x * 0x1p+1)
	}
	e2 := f64FromBits(uint64(((e>>1)+0x3ff)&0x7ff) << 52)
	*x = float64(float64(*x*e2) * e2)
}

func pow_q2(y *dint) dint {
	r := dintPow_mul11(y, &dintPow_Q2[0])
	dintPow_add11(&r, &dintPow_Q2[1], &r)

	r = dintPow_mul11(y, &r)
	dintPow_add11(&r, &dintPow_Q2[2], &r)

	r = dintPow_mul11(y, &r)
	r = dintPow_add(&dintPow_Q2[3], &r)

	r = dintPow_mul(y, &r)
	r = dintPow_add(&dintPow_Q2[4], &r)

	r = dintPow_mul(y, &r)
	r = dintPow_add(&dintPow_Q2[5], &r)

	r = dintPow_mul(y, &r)
	r = dintPow_add(&dintPow_Q2[6], &r)

	r = dintPow_mul(y, &r)
	r = dintPow_add(&dintPow_Q2[7], &r)
	return r
}

func pow_q3(r, y *qint) {
	qint_mul11(r, y, &qint_Q3[0])
	qint_add22(r, &qint_Q3[1], r)

	for k := 2; k < 7; k++ {
		qint_mul22(r, y, r)
		qint_add22(r, &qint_Q3[k], r)
	}
	for k := 7; k < 12; k++ {
		qint_mul33(r, y, r)
		qint_add(r, &qint_Q3[k], r)
	}
	for k := 12; k < 15; k++ {
		qint_mul(r, y, r)
		qint_add(r, &qint_Q3[k], r)
	}
}

func pow_p2(z *dint) dint {
	r := dintPow_mul11(z, &dintPow_P2[0])
	dintPow_add11(&r, &dintPow_P2[1], &r)

	r = dintPow_mul11(z, &r)
	dintPow_add11(&r, &dintPow_P2[2], &r)

	r = dintPow_mul11(z, &r)
	dintPow_add11(&r, &dintPow_P2[3], &r)

	r = dintPow_mul11(z, &r)
	r = dintPow_add(&dintPow_P2[4], &r)

	r = dintPow_mul21(&r, z)
	r = dintPow_add(&dintPow_P2[5], &r)

	r = dintPow_mul21(&r, z)
	r = dintPow_add(&dintPow_P2[6], &r)

	r = dintPow_mul21(&r, z)
	r = dintPow_add(&dintPow_P2[7], &r)

	r = dintPow_mul21(&r, z)
	r = dintPow_add(&dintPow_P2[8], &r)

	return dintPow_mul21(&r, z)
}

func pow_p3(r, z *qint) {
	qint_mul11(r, &qint_P3[0], z)
	qint_add22(r, &qint_P3[1], r)

	for k := 2; k < 4; k++ {
		qint_mul11(r, r, z)
		qint_add22(r, &qint_P3[k], r)
	}
	for k := 4; k < 8; k++ {
		qint_mul21(r, r, z)
		qint_add22(r, &qint_P3[k], r)
	}
	for k := 8; k < 14; k++ {
		qint_mul31(r, r, z)
		qint_add(r, &qint_P3[k], r)
	}
	for k := 14; k < 18; k++ {
		qint_mul41(r, r, z)
		qint_add(r, &qint_P3[k], r)
	}
	qint_mul41(r, r, z)
}

func pow_log1(x float64) (h, l float64, cancel int) {
	xu := f64Bits(x)
	m := xu & (^uint64(0) >> 12)
	e := int64((xu >> 52) & 0x7ff)

	var t float64
	if e != 0 {
		t = f64FromBits(m | (uint64(0x3ff) << 52))
		m += 1 << 52
		e -= 0x3ff
	} else {
		k := uint(bits.LeadingZeros64(m) - 11)
		e = -0x3fe - int64(k)
		m <<= k
		t = f64FromBits(m | (uint64(0x3ff) << 52))
	}

	var c int
	if m >= 0x16a09e667f3bcd {
		c = 1
	}
	e += int64(c)
	E := float64(e)
	var i uint64
	if c == 0 {
		i = m >> 44
	} else {
		i = m >> 45
		t = float64(t * 0.5)
	}

	r := pow_inverse[i-181]
	l1 := pow_logInv[i-181][0]
	l2 := pow_logInv[i-181][1]

	z := math.FMA(r, t, -1.0)

	const (
		log2H = 0x1.62e42fefa38p-1
		log2L = 0x1.ef35793c7673p-45
	)
	th := math.FMA(E, log2H, l1)
	tl := math.FMA(E, log2L, l2)

	h, l = pow_fastSum(th, z, tl)
	// Inlined pow_p1(z)
	wh, wl := pow_aMul(z, z)
	pt := math.FMA(pow_P1[5], z, pow_P1[4])
	pu := math.FMA(pow_P1[3], z, pow_P1[2])
	pv := math.FMA(pow_P1[1], z, pow_P1[0])
	pu = math.FMA(pt, wh, pu)
	pv = math.FMA(pu, wh, pv)
	pu = float64(pv * wh)
	ph := float64(-0.5 * wh)
	pl := math.FMA(pu, z, float64(-0.5*wl))
	h, l = pow_fastSum(h, ph, l+pl)

	if e == 0 && math.Abs(l) > float64(math.Abs(h)*0x1p-24) {
		h, l = fastTwoSum(h, l)
		return h, l, 1
	}
	return h, l, 0
}

func pow_log2(x *dint) dint {
	E := x.ex
	var i uint64
	if x.r.hi > 0xb504f333f9de6484 {
		E++
		i = x.r.hi >> (63 + 1 - 7)
	} else {
		i = x.r.hi >> (63 - 7)
	}
	xv := *x
	xv.ex -= E

	z := dintPow_mul11(&xv, &dintPow_inverse21[i-90])
	j := z.r.hi >> uint(63-13-z.ex)
	z = dintPow_mul11(&z, &dintPow_inverse22[j-8128])
	z = dintPow_add(&dintPow_mOne, &z)

	r := dintPow_mulInt64(&dintPow_log2, E)
	p := pow_p2(&z)
	p = dintPow_add(&dintPow_logInv22[j-8128], &p)
	p = dintPow_add(&dintPow_logInv21[i-90], &p)
	return dintPow_add(&p, &r)
}

func pow_log3(r, x *qint) {
	E := x.ex
	var i uint64
	if x.rh.hi > 0xb504f333f9de6484 {
		E++
		i = x.rh.hi >> (63 + 1 - 7)
	} else {
		i = x.rh.hi >> (63 - 7)
	}
	x.ex -= E

	var z qint
	qint_mul(&z, x, &qint_inverse31[i-90])
	j := z.rh.hi >> uint(63-13-z.ex)
	qint_mul(&z, &z, &qint_inverse32[j-8128])
	qint_add(&z, &qint_mOne, &z)

	qint_mul2(r, E, &qint_log2)
	var p qint
	pow_p3(&p, &z)
	qint_add(&p, &qint_logInv32[j-8128], &p)
	qint_add(&p, &qint_logInv31[i-90], &p)
	qint_add(r, &p, r)
}

func pow_exp1(rh, rl, s float64) (eh, el float64) {
	const (
		rho0 = -0x1.74910ee4e8a27p+9
		rho1 = -0x1.483b8cca421afp+9
		rho2 = 0x1.62e42e709a95bp+9
		rho3 = 0x1.62e4316ea5df9p+9
	)

	if rh != rh || rh > rho2 {
		if rh == rh && rh > rho3 {
			v := float64(0x1.fffffffffffffp+1023 * s)
			return v, v
		}
		nan := math.NaN()
		return nan, nan
	}

	if rh < rho1 {
		if rh < rho0 {
			z := math.Copysign(0.0, s)
			return z, z
		}
		nan := math.NaN()
		return nan, nan
	}

	const (
		invLog2 = 0x1.71547652b82fep+12
		log2H   = 0x1.62e42fefa39efp-13
		log2L   = 0x1.abc9e3b39803fp-68
	)

	k := roundEvenFinite(float64(rh * invLog2))
	zh := math.FMA(log2H, -k, rh)
	zl := math.FMA(log2L, -k, rl)

	K := int64(k)
	M := (K >> 12) + 0x3ff
	i2 := (K >> 6) & 0x3f
	i1 := K & 0x3f

	eh, el = pow_dMul(pow_T2[i1][0], pow_T2[i1][1], pow_T1[i2][0], pow_T1[i2][1])
	// Inlined pow_q1(zh + zl)
	qz := zh + zl
	qq := math.FMA(pow_Q1[4], qz, pow_Q1[3])
	qq = math.FMA(qq, qz, pow_Q1[2])
	qh0 := math.FMA(qq, qz, pow_Q1[1])
	qh1, ql1 := pow_aMul(qz, qh0)
	qh, ql := pow_fastSum(pow_Q1[0], qh1, ql1)
	eh, el = pow_dMul(eh, el, qh, ql)

	d := float64(f64FromBits(uint64(M)<<52) * s)
	eh = float64(eh * d)
	el = float64(el * d)
	return eh, el
}

func pow_exp2(x *dint) dint {
	if x.ex >= 10 {
		r := *x
		if x.sgn == 1 {
			r.ex = -1076
		} else {
			r.ex = 1025
		}
		r.sgn = 0
		return r
	}

	K := dintPow_mul11(x, &dintPow_log2Inv)
	k := dintPow_toInt64(&K)

	K = dintPow_mulInt64(&dintPow_log2, k)
	K.ex -= 12
	K.sgn ^= 1

	y := dintPow_add(x, &K)

	M := k >> 12
	i2 := (k >> 6) & 0x3f
	i1 := k & 0x3f

	r := pow_q2(&y)
	r = dintPow_mul(&dintPow_T12[i2], &r)
	r = dintPow_mul(&dintPow_T22[i1], &r)
	r.ex += M
	return r
}

func pow_exp3(r, x *qint) {
	var K, y qint
	qint_mul11(&K, x, &qint_log2Inv)
	k := qint_toInt64(&K)

	qint_mul2(&K, k, &qint_log2)
	K.ex -= 12
	K.sgn ^= 1

	qint_add(&y, x, &K)

	M := k >> 12
	i2 := (k >> 6) & 0x3f
	i1 := k & 0x3f

	pow_q3(r, &y)
	qint_mul(r, &qint_T13[i2], r)
	qint_mul(r, &qint_T23[i1], r)
	r.ex += M
}

// pow_exactPow detects exact and midpoint cases fitting in 54 bits.
func pow_exactPow(r *float64, x, y float64, z *dint, exact bool) bool {
	sSign := int64(1)
	if z.sgn != 0 {
		sSign = -1
	}

	E, m := pow_extract(x)
	if m == 1 {
		G := float64(float64(E) * y)
		if pow_isInt(G) {
			sign := float64(sSign)
			switch {
			case G <= -1075:
				*r = math.Copysign(0, sign)
			case G >= 1024:
				*r = math.Copysign(math.Inf(1), sign)
			default:
				*r = sign
				pow_pow2(r, int64(G))
			}
			return true
		}
		return false
	}

	if y < 0.0 || y > 34.0 {
		return false
	}

	F, n := pow_extract(y)
	if n > 34 || F < -5 {
		return false
	}

	if F < 0 {
		if (uint64(E) & (^uint64(0) >> uint(64+F))) != 0 {
			return false
		}
		g := (E >> uint(-F)) * int64(n)
		G, k := pow_round54(z)

		if !exact {
			cnt := bits.LeadingZeros64(uint64(k))
			d := dint{
				r:   u128{hi: uint64(k) << uint(cnt), lo: 0},
				ex:  G + 63 - int64(cnt),
				sgn: 1 - z.sgn,
			}
			d = dintPow_add(z, &d)
			d.ex += 116
			if dintPow_cmpAbs(&d, z) >= 0 {
				return false
			}
		}

		if G > g {
			return false
		}

		sh := uint(g - G)
		if (uint64(k) & ^(^uint64(1) << sh)) == (uint64(1) << sh) {
			*r = float64((k >> sh) * sSign)
			pow_pow2(r, g)
			return true
		}
		return false
	}

	// Case (a): y is an integer in [2, 34].
	t := n << uint(F)
	k := uint64(1)
	for t != 0 {
		if (t & 1) != 0 {
			hi, lo := bits.Mul64(m, k)
			if hi != 0 || lo >= (1<<63) {
				return false
			}
			k = lo
		}
		t >>= 1
		if t != 0 {
			hi, lo := bits.Mul64(m, m)
			if hi != 0 {
				return false
			}
			m = lo
		}
	}

	if (k >> 54) != 0 {
		return false
	}

	*r = float64(int64(k) * sSign)
	G := E * int64(n<<uint(F))
	pow_pow2(r, G)
	return true
}

// pow_xmax[y] for 1 <= y <= 33 is the largest odd m such that m^y fits in 53 bits.
var pow_xmax = [34]uint64{
	0, 0xffffffffffffffff,
	94906265, 208063, 9741, 1551, 455, 189, 97,
	59, 39, 27, 21, 15, 13, 11, 9, 7, 7, 5, 5,
	5, 5, 4, 3, 3, 3, 3, 3, 3, 3, 3, 3, 3,
}

func pow_isExact(x, y float64) bool {
	vu := f64Bits(x)
	wu := f64Bits(y)
	if (vu<<1) != 0x7fe0000000000000 && (wu<<22) != 0 {
		return false
	}
	if (vu << 1) == 0x7fe0000000000000 {
		return true
	}

	if y >= 0 && pow_isInt(y) {
		m := vu & 0xfffffffffffff
		e := int64((vu<<1)>>53) - 0x433
		if e >= -1074 {
			m |= 0x10000000000000
		} else {
			e++
		}
		t := bits.TrailingZeros64(m)
		m >>= uint(t)
		e += int64(t)
		if y == 0 || y == 1 {
			return true
		}
		if m == 1 {
			ye := float64(y * float64(e))
			return y <= 1074 && -1074 <= ye && ye < 1024
		}
		if y < 0 || 33 < y {
			return false
		}
		yInt := int(y)
		if m > pow_xmax[yInt] {
			return false
		}
		my := m * m
		for i := 2; i < yInt; i++ {
			my *= m
		}
		t = 64 - bits.LeadingZeros64(my)
		ez := e*int64(yInt) + int64(t)
		if ez <= -1074 || 1024 < ez {
			return false
		}
		return e*int64(yInt) >= -1074
	}

	n := wu & 0xfffffffffffff
	f := int64((wu<<1)>>53) - 0x433
	if f >= -1074 {
		n |= 0x10000000000000
	} else {
		f++
	}
	t := bits.TrailingZeros64(n)
	n >>= uint(t)
	f += int64(t)

	m := vu & 0xfffffffffffff
	e := int64((vu<<1)>>53) - 0x433
	if e >= -1074 {
		m |= 0x10000000000000
	} else {
		e++
	}
	t = bits.TrailingZeros64(m)
	m >>= uint(t)
	e += int64(t)

	if y < 0 {
		if m != 1 {
			return false
		}
		var ez int64
		if f >= 0 {
			if f < 12 {
				ez = (-int64(n) * e) << uint(f)
			} else {
				ez = 1024
			}
		} else {
			t = bits.TrailingZeros64(uint64(e))
			if -f > int64(t) {
				return false
			}
			ez = (-e >> uint(-f)) * int64(n)
		}
		return -1074 <= ez && ez < 1024
	}

	for f != 0 {
		f++
		if (e & 1) != 0 {
			return false
		}
		e /= 2
		dm := float64(m)
		s := math.Round(math.Sqrt(dm))
		if float64(s*s) != dm {
			return false
		}
		m = uint64(s)
	}

	if m > 1 {
		if 33 < n || m > pow_xmax[n] {
			return false
		}
	} else if n > 2048 {
		return false
	}

	my := m
	for n0 := n; n0 > 1; n0-- {
		my *= m
	}
	t = 64 - bits.LeadingZeros64(my)
	en := e * int64(n)
	return -1074 <= en && en+int64(t) <= 1024
}

// Pow returns x**y, the base-x exponential of y, correctly rounded to
// nearest-even in IEEE 754 binary64.
func Pow(x, y float64) float64 {
	s := 1.0
	x0 := x

	xu := f64Bits(x)
	yu := f64Bits(y)

	if xu >= 0x7ff0000000000000 || yu >= 0x7ff0000000000000 {
		if math.IsNaN(x) {
			if y == 0.0 && !pow_isSignaling(x) {
				return 1.0
			}
			return x + x
		}
		if math.IsNaN(y) {
			if x == 1.0 && !pow_isSignaling(y) {
				return 1.0
			}
			return y + y
		}

		switch xu {
		case 0x7ff0000000000000: // x = +Inf
			if y == 0.0 {
				return 1.0
			}
			if y < 0.0 {
				return 0.0
			}
			if y > 0.0 {
				return math.Inf(1)
			}
		case 0xfff0000000000000: // x = -Inf
			if yu == 0x7ff0000000000000 {
				return y
			}
			if yu == 0xfff0000000000000 {
				return 0.0
			}
			if pow_isInt(y) && !pow_isInt(float64(y*0.5)) {
				if y < 0.0 {
					return f64FromBits(0x8000000000000000)
				}
				return math.Inf(-1)
			}
			if y < 0.0 {
				return 0.0
			}
			if y > 0.0 {
				return math.Inf(1)
			}
		}

		switch yu {
		case 0x7ff0000000000000: // y = +Inf
			if x == 0.0 {
				return 0.0
			}
			if x == -1.0 || x == 1.0 {
				return 1.0
			}
			if -1.0 < x && x < 1.0 {
				return 0.0
			}
			if x < -1.0 || 1.0 < x {
				return math.Inf(1)
			}
		case 0xfff0000000000000: // y = -Inf
			if x == 0.0 {
				return math.Inf(1)
			}
			if x == -1.0 || x == 1.0 {
				return 1.0
			}
			if -1.0 < x && x < 1.0 {
				return math.Inf(1)
			}
			if x < -1.0 || 1.0 < x {
				return 0.0
			}
		}
	}

	// From now on, x and y are finite.
	if x <= 0.0 {
		if y == 0.0 {
			return 1.0
		}

		switch xu {
		case 0x0: // x = +0.0
			if pow_isInt(y) && !pow_isInt(float64(y*0.5)) {
				if y < 0.0 {
					return math.Inf(1)
				}
				return 0.0
			}
			if y > 0.0 {
				return 0.0
			}
			return math.Inf(1)

		case 0x8000000000000000: // x = -0.0
			if pow_isInt(y) && !pow_isInt(float64(y*0.5)) {
				if y < 0.0 {
					return math.Inf(-1)
				}
				return f64FromBits(0x8000000000000000)
			}
			if y > 0.0 {
				return 0.0
			}
			return math.Inf(1)
		}

		if !pow_isInt(y) {
			return math.NaN()
		}

		if math.Abs(y) < 0x1p53 && (int64(y)&1) != 0 {
			s = -1.0
		}
		x = -x
	}

	// Phase 1: fast double-double path.
	lh, ll, cancel := pow_log1(x)

	ey := (yu >> 52) & 0x7ff
	if ey < 0x36 || ey >= 0x7f5 {
		nan := math.NaN()
		lh, ll = nan, nan
	}

	rh, rl := pow_sMul(y, lh, ll)
	resH, resL := pow_exp1(rh, rl, s)

	errBound := 0x1.27p-64
	if cancel != 0 {
		errBound = 0x1.57p-58
	}
	resMin := resH + math.FMA(errBound, -resH, resL)
	resMax := resH + math.FMA(errBound, resH, resL)

	if resMin == resMax {
		return resMax
	}

	// Easy cases
	if y == 1.0 {
		return float64(s * x)
	}
	if y == 2.0 {
		return float64(x * x)
	}
	if y == 0.5 {
		return math.Sqrt(x)
	}
	if y == 0.0 {
		return 1.0
	}

	// Phase 2: 128-bit dint path.
	X := dint_fromFloat64(x)
	Y := dint_fromFloat64(y)
	X.sgn = 0

	R := pow_log2(&X)
	R = dintPow_mul21(&R, &Y)
	R = pow_exp2(&R)

	if R.ex < -1075 {
		return math.Copysign(0.0, s)
	}

	var rd bool
	if R.ex < -1022 {
		ex := uint64(-(1022 + R.ex))
		m := (R.r.lo >> (10 + ex)) | (R.r.hi << (54 - ex))
		rd = m+14 > 28
	} else {
		lo := (R.r.lo >> 10) | (R.r.hi << 54)
		rd = lo+28 > 56
	}

	if s == -1.0 {
		R.sgn = 1
	} else {
		R.sgn = 0
	}

	if rd {
		return dintPow_toFloat64(&R)
	}

	// Exact / midpoint boundary check.
	var e float64
	if pow_exactPow(&e, x0, y, &R, pow_isExact(x, y)) {
		return e
	}

	// Phase 3: 256-bit qint path.
	var qX, qY, qR, qZ qint
	qint_fromFloat64(&qX, x)
	qint_fromFloat64(&qY, y)
	qX.sgn = 0

	pow_log3(&qR, &qX)
	qint_mul41(&qR, &qR, &qY)
	if qR.ex >= 10 {
		if qR.sgn == 0 {
			return math.Copysign(math.Inf(1), s)
		}
		return math.Copysign(0, s)
	}
	pow_exp3(&qZ, &qR)

	const errBnd3 = 60
	r1 := (qZ.rh.hi << 54) | (qZ.rh.lo >> 10)
	r2 := (qZ.rh.lo << 54) | (qZ.rl.hi >> 10)
	r3 := (qZ.rl.hi << 54) | (qZ.rl.lo >> 10)
	rd = !((r1 == 0 && r2 == 0 && r3 <= errBnd3) ||
		(^r1 == 0 && ^r2 == 0 && r3+(2*errBnd3) <= errBnd3))

	if rd {
		if s == -1.0 {
			qZ.sgn = 1
		} else {
			qZ.sgn = 0
		}
		qZ.rl.lo &= ^uint64(0x3ff)
		return qint_toFloat64(&qZ)
	}

	if qR.ex < -56 {
		return 1.0
	}

	if s == -1.0 {
		qZ.sgn = 1
	} else {
		qZ.sgn = 0
	}
	return qint_toFloat64(&qZ)
}

var pow_inverse = [182]float64{
	0x1.69p+0, 0x1.67p+0, 0x1.65p+0, 0x1.63p+0, 0x1.61p+0, 0x1.5fp+0, 0x1.5ep+0,
	0x1.5cp+0, 0x1.5ap+0, 0x1.58p+0, 0x1.56p+0, 0x1.54p+0, 0x1.53p+0, 0x1.51p+0,
	0x1.4fp+0, 0x1.4ep+0, 0x1.4cp+0, 0x1.4ap+0, 0x1.48p+0, 0x1.47p+0, 0x1.45p+0,
	0x1.44p+0, 0x1.42p+0, 0x1.4p+0, 0x1.3fp+0, 0x1.3dp+0, 0x1.3cp+0, 0x1.3ap+0,
	0x1.39p+0, 0x1.37p+0, 0x1.36p+0, 0x1.34p+0, 0x1.33p+0, 0x1.32p+0, 0x1.3p+0,
	0x1.2fp+0, 0x1.2dp+0, 0x1.2cp+0, 0x1.2bp+0, 0x1.29p+0, 0x1.28p+0, 0x1.27p+0,
	0x1.25p+0, 0x1.24p+0, 0x1.23p+0, 0x1.21p+0, 0x1.2p+0, 0x1.1fp+0, 0x1.1ep+0,
	0x1.1cp+0, 0x1.1bp+0, 0x1.1ap+0, 0x1.19p+0, 0x1.17p+0, 0x1.16p+0, 0x1.15p+0,
	0x1.14p+0, 0x1.13p+0, 0x1.12p+0, 0x1.1p+0, 0x1.0fp+0, 0x1.0ep+0, 0x1.0dp+0,
	0x1.0cp+0, 0x1.0bp+0, 0x1.0ap+0, 0x1.09p+0, 0x1.08p+0, 0x1.07p+0, 0x1.06p+0,
	0x1.05p+0, 0x1.04p+0, 0x1.03p+0, 0x1.02p+0, 0x1.00p+0, 0x1.00p+0, 0x1.fdp-1,
	0x1.fbp-1, 0x1.f9p-1, 0x1.f7p-1, 0x1.f5p-1, 0x1.f3p-1, 0x1.f1p-1, 0x1.fp-1,
	0x1.eep-1, 0x1.ecp-1, 0x1.eap-1, 0x1.e8p-1, 0x1.e6p-1, 0x1.e5p-1, 0x1.e3p-1,
	0x1.e1p-1, 0x1.dfp-1, 0x1.ddp-1, 0x1.dcp-1, 0x1.dap-1, 0x1.d8p-1, 0x1.d7p-1,
	0x1.d5p-1, 0x1.d3p-1, 0x1.d2p-1, 0x1.dp-1, 0x1.cep-1, 0x1.cdp-1, 0x1.cbp-1,
	0x1.c9p-1, 0x1.c8p-1, 0x1.c6p-1, 0x1.c5p-1, 0x1.c3p-1, 0x1.c2p-1, 0x1.cp-1,
	0x1.bfp-1, 0x1.bdp-1, 0x1.bcp-1, 0x1.bap-1, 0x1.b9p-1, 0x1.b7p-1, 0x1.b6p-1,
	0x1.b4p-1, 0x1.b3p-1, 0x1.b1p-1, 0x1.bp-1, 0x1.aep-1, 0x1.adp-1, 0x1.acp-1,
	0x1.aap-1, 0x1.a9p-1, 0x1.a7p-1, 0x1.a6p-1, 0x1.a5p-1, 0x1.a3p-1, 0x1.a2p-1,
	0x1.a1p-1, 0x1.9fp-1, 0x1.9ep-1, 0x1.9dp-1, 0x1.9cp-1, 0x1.9ap-1, 0x1.99p-1,
	0x1.98p-1, 0x1.96p-1, 0x1.95p-1, 0x1.94p-1, 0x1.93p-1, 0x1.91p-1, 0x1.9p-1,
	0x1.8fp-1, 0x1.8ep-1, 0x1.8dp-1, 0x1.8bp-1, 0x1.8ap-1, 0x1.89p-1, 0x1.88p-1,
	0x1.87p-1, 0x1.86p-1, 0x1.84p-1, 0x1.83p-1, 0x1.82p-1, 0x1.81p-1, 0x1.8p-1,
	0x1.7fp-1, 0x1.7ep-1, 0x1.7cp-1, 0x1.7bp-1, 0x1.7ap-1, 0x1.79p-1, 0x1.78p-1,
	0x1.77p-1, 0x1.76p-1, 0x1.75p-1, 0x1.74p-1, 0x1.73p-1, 0x1.72p-1, 0x1.71p-1,
	0x1.7p-1, 0x1.6fp-1, 0x1.6ep-1, 0x1.6dp-1, 0x1.6cp-1, 0x1.6bp-1, 0x1.6ap-1,
}

var pow_logInv = [182][2]float64{
	{-0x1.5ff3070a79p-2, -0x1.e9e439f105039p-45},
	{-0x1.5a42ab0f4dp-2, 0x1.e63af2df7ba69p-50},
	{-0x1.548a2c3addp-2, -0x1.3167e63081cf7p-45},
	{-0x1.4ec97326p-2, -0x1.34d7aaf04d104p-45},
	{-0x1.4900680401p-2, 0x1.8bccffe1a0f8cp-44},
	{-0x1.432ef2a04fp-2, 0x1.fb129931715adp-44},
	{-0x1.404308686ap-2, -0x1.f8ef43049f7d3p-44},
	{-0x1.3a64c55694p-2, -0x1.7a71cbcd735dp-44},
	{-0x1.347dd9a988p-2, 0x1.5594dd4c58092p-45},
	{-0x1.2e8e2bae12p-2, 0x1.67b1e99b72bd8p-45},
	{-0x1.2895a13de8p-2, -0x1.a8d7ad24c13fp-44},
	{-0x1.22941fbcf8p-2, 0x1.a6976f5eb0963p-44},
	{-0x1.1f8ff9e48ap-2, -0x1.7946c040cbe77p-45},
	{-0x1.1980d2dd42p-2, -0x1.b7b3a7a361c9ap-45},
	{-0x1.136870293bp-2, 0x1.d3e8499d67123p-44},
	{-0x1.1058bf9ae5p-2, 0x1.4ab9d817d52cdp-44},
	{-0x1.0a324e2739p-2, -0x1.c6bee7ef4030ep-47},
	{-0x1.0402594b4dp-2, -0x1.036b89ef42d7fp-48},
	{-0x1.fb9186d5e4p-3, 0x1.d572aab993c87p-47},
	{-0x1.f550a564b8p-3, 0x1.323e3a09202fep-45},
	{-0x1.e8c0252aa6p-3, 0x1.6805b80e8e6ffp-45},
	{-0x1.e27076e2bp-3, 0x1.a342c2af0003cp-44},
	{-0x1.d5c216b4fcp-3, 0x1.1ba91bbca681bp-45},
	{-0x1.c8ff7c79aap-3, 0x1.7794f689f8434p-45},
	{-0x1.c2968558c2p-3, 0x1.cfd73dee38a4p-45},
	{-0x1.b5b519e8fcp-3, 0x1.4b722ec011f31p-44},
	{-0x1.af3c94e80cp-3, 0x1.a4e633fcd9066p-52},
	{-0x1.a23bc1fe2cp-3, 0x1.539cd91dc9f0bp-44},
	{-0x1.9bb362e7ep-3, 0x1.1f2a8a1ce0ffcp-45},
	{-0x1.8e928de886p-3, -0x1.a8154b13d72d5p-44},
	{-0x1.87fa06520cp-3, -0x1.22120401202fcp-44},
	{-0x1.7ab890210ep-3, 0x1.bdb9072534a58p-45},
	{-0x1.740f8f5404p-3, 0x1.0b66c99018aa1p-44},
	{-0x1.6d60fe719ep-3, 0x1.bc6e557134767p-44},
	{-0x1.5ff3070a7ap-3, 0x1.8586f183bebf2p-44},
	{-0x1.59338d9982p-3, -0x1.0ba68b7555d4ap-48},
	{-0x1.4ba36f39a6p-3, 0x1.4354bb3f219e5p-44},
	{-0x1.44d2b6ccb8p-3, 0x1.70cc16135783cp-46},
	{-0x1.3dfc2b0eccp-3, -0x1.8a72a62b8c13fp-45},
	{-0x1.303d718e48p-3, 0x1.680b5ce3ecb05p-50},
	{-0x1.29552f82p-3, 0x1.5b967f4471dfcp-44},
	{-0x1.2266f190a6p-3, 0x1.4d20ab840e7f6p-45},
	{-0x1.1478584674p-3, -0x1.563451027c75p-46},
	{-0x1.0d77e7cd08p-3, -0x1.cb2cd2ee2f482p-44},
	{-0x1.0671512ca6p-3, 0x1.a47579cdc0a3dp-45},
	{-0x1.f0a30c0118p-4, 0x1.d599e83368e91p-44},
	{-0x1.e27076e2bp-4, 0x1.a342c2af0003cp-45},
	{-0x1.d4313d66ccp-4, 0x1.9454379135713p-45},
	{-0x1.c5e548f5bcp-4, -0x1.d0c57585fbe06p-46},
	{-0x1.a926d3a4acp-4, -0x1.563650bd22a9cp-44},
	{-0x1.9ab4246204p-4, 0x1.8a64826787061p-45},
	{-0x1.8c345d6318p-4, -0x1.b20f5acb42a66p-44},
	{-0x1.7da766d7bp-4, -0x1.2cc844480c89bp-44},
	{-0x1.60658a9374p-4, -0x1.0c3b1dee9c4f8p-44},
	{-0x1.51b073f06p-4, -0x1.83f69278e686ap-44},
	{-0x1.42edcbea64p-4, -0x1.bc0eeea7c9acdp-46},
	{-0x1.341d7961bcp-4, -0x1.1d0929983761p-44},
	{-0x1.253f62f0ap-4, -0x1.416f8fb69a701p-44},
	{-0x1.16536eea38p-4, 0x1.47c5e768fa309p-46},
	{-0x1.f0a30c0118p-5, 0x1.d599e83368e91p-45},
	{-0x1.d276b8adbp-5, -0x1.6a423c78a64bp-46},
	{-0x1.b42dd71198p-5, 0x1.c827ae5d6704cp-46},
	{-0x1.95c830ec9p-5, 0x1.c148297c5feb8p-45},
	{-0x1.77458f633p-5, 0x1.181dce586af09p-44},
	{-0x1.58a5bafc9p-5, 0x1.b2b739570ad39p-45},
	{-0x1.39e87b9fe8p-5, -0x1.eafd480ad9015p-44},
	{-0x1.1b0d98924p-5, 0x1.3401e9ae889bbp-44},
	{-0x1.f829b0e78p-6, -0x1.980267c7e09e4p-45},
	{-0x1.b9fc027bp-6, 0x1.b9a010ae6922ap-44},
	{-0x1.7b91b07d6p-6, 0x1.3b955b602ace4p-44},
	{-0x1.3cea44347p-6, 0x1.6a2c432d6a40bp-44},
	{-0x1.fc0a8b0fcp-7, -0x1.f1e7cf6d3a69cp-50},
	{-0x1.7dc475f82p-7, 0x1.eb1245b5da1f5p-44},
	{-0x1.fe02a6b1p-8, -0x1.9e23f0dda40e4p-46},
	{0, 0},
	{0, 0},
	{0x1.812121458p-8, 0x1.ad50382973f27p-46},
	{0x1.41929f968p-7, 0x1.977c755d01368p-46},
	{0x1.c317384c8p-7, -0x1.41f33fcefb9fep-44},
	{0x1.228fb1feap-6, 0x1.713e3284991fep-45},
	{0x1.63d617869p-6, 0x1.7abf389596542p-47},
	{0x1.a55f548c6p-6, -0x1.de0709f2d03c9p-45},
	{0x1.e72bf2814p-6, -0x1.8d75149774d47p-45},
	{0x1.0415d89e78p-5, -0x1.dddc7f461c516p-44},
	{0x1.252f32f8dp-5, 0x1.83e9ae021b67bp-45},
	{0x1.466aed42ep-5, -0x1.c167375bdfd28p-45},
	{0x1.67c94f2d48p-5, 0x1.dac20827cca0cp-44},
	{0x1.894aa149f8p-5, 0x1.9a19a8be97661p-44},
	{0x1.aaef2d0fbp-5, 0x1.0fc1a353bb42ep-45},
	{0x1.bbcebfc69p-5, -0x1.7bf868c317c2ap-46},
	{0x1.dda8adc68p-5, -0x1.1b1ac64d9e42fp-45},
	{0x1.ffa6911ab8p-5, 0x1.3008c98381a8fp-45},
	{0x1.10e45b3cbp-4, -0x1.7cf69284a3465p-44},
	{0x1.2207b5c784p-4, 0x1.49d8cfc10c7bfp-44},
	{0x1.2aa04a447p-4, 0x1.7a48ba8b1cb41p-44},
	{0x1.3bdf5a7d2p-4, -0x1.19bd0ad125895p-44},
	{0x1.4d3115d208p-4, -0x1.53a2582f4e1efp-48},
	{0x1.55e10050ep-4, 0x1.c1d740c53c72ep-47},
	{0x1.674f089364p-4, 0x1.a79994c9d3302p-44},
	{0x1.78d02263d8p-4, 0x1.69b5794b69fb7p-47},
	{0x1.8197e2f41p-4, -0x1.c0fe460d20041p-44},
	{0x1.9335e5d594p-4, 0x1.3115c3abd47dap-45},
	{0x1.a4e7640b1cp-4, -0x1.e42b6b94407c8p-47},
	{0x1.adc77ee5bp-4, -0x1.573b209c31904p-44},
	{0x1.bf968769fcp-4, 0x1.4218c8d824283p-45},
	{0x1.d179788218p-4, 0x1.36433b5efbeedp-44},
	{0x1.da72763844p-4, 0x1.a89401fa71733p-46},
	{0x1.ec739830ap-4, 0x1.11fcba80cdd1p-44},
	{0x1.f57bc7d9p-4, 0x1.76a6c9ea8b04ep-46},
	{0x1.03cdc0a51ep-3, 0x1.81a9cf169fc5cp-44},
	{0x1.08598b59e4p-3, -0x1.7e5dd7009902cp-45},
	{0x1.1178e8227ep-3, 0x1.1ef78ce2d07f2p-45},
	{0x1.160c8024b2p-3, 0x1.ec2d2a9009e3dp-45},
	{0x1.1f3b925f26p-3, -0x1.5f74e9b083633p-46},
	{0x1.23d712a49cp-3, 0x1.00d238fd3df5cp-46},
	{0x1.2d1610c868p-3, 0x1.39d6ccb81b4a1p-47},
	{0x1.31b994d3a4p-3, 0x1.f098ee3a5081p-44},
	{0x1.3b08b6758p-3, -0x1.aade8f29320fbp-44},
	{0x1.3fb45a5992p-3, 0x1.19713c0cae559p-44},
	{0x1.4913d8333cp-3, -0x1.53e43558124c4p-44},
	{0x1.4dc7b897bcp-3, 0x1.c79b60ae1ff0fp-47},
	{0x1.5737cc9018p-3, 0x1.9baa7a6b887f6p-44},
	{0x1.5bf406b544p-3, -0x1.27023eb68981cp-46},
	{0x1.6574ebe8c2p-3, -0x1.98c1d34f0f462p-44},
	{0x1.6a399dabbep-3, -0x1.8f934e66a15a6p-44},
	{0x1.6f0128b756p-3, 0x1.577390d31ef0fp-44},
	{0x1.7898d85444p-3, 0x1.8e67be3dbaf3fp-44},
	{0x1.7d6903caf6p-3, -0x1.4c06b17c301d7p-45},
	{0x1.871213750ep-3, 0x1.328eb42f9af75p-44},
	{0x1.8beafeb39p-3, -0x1.73d54aae92cd1p-47},
	{0x1.90c6db9fccp-3, -0x1.935f57718d7cap-46},
	{0x1.9a8778debap-3, 0x1.470fa3efec39p-44},
	{0x1.9f6c40708ap-3, -0x1.337d94bcd3f43p-44},
	{0x1.a454082e6ap-3, 0x1.60a77c81f7171p-44},
	{0x1.ae2ca6f672p-3, 0x1.7a8d5ae54f55p-44},
	{0x1.b31d8575bcp-3, 0x1.c794e562a63cbp-44},
	{0x1.b811730b82p-3, 0x1.e90683b9cd768p-46},
	{0x1.bd087383bep-3, -0x1.d4bc4595412b6p-45},
	{0x1.c6ffbc6fp-3, 0x1.ee138d3a69d43p-44},
	{0x1.cc000c9db4p-3, -0x1.d6d585d57aff9p-46},
	{0x1.d1037f2656p-3, -0x1.84a7e75b6f6e4p-47},
	{0x1.db13db0d48p-3, 0x1.2806a847527e6p-44},
	{0x1.e020cc6236p-3, -0x1.52b00adb91424p-45},
	{0x1.e530effe72p-3, -0x1.fdbdbb13f7c18p-44},
	{0x1.ea4449f04ap-3, 0x1.5e91663732a36p-44},
	{0x1.f474b134ep-3, -0x1.bae49f1df7b5ep-44},
	{0x1.f991c6cb3cp-3, -0x1.90d04cd7cc834p-44},
	{0x1.feb2233eap-3, 0x1.f3418de00938bp-45},
	{0x1.01eae5626cp-2, 0x1.a43dcfade85aep-44},
	{0x1.047e60cde8p-2, 0x1.dbdf10d397f3cp-45},
	{0x1.09aa572e6cp-2, 0x1.b50a1e1734342p-44},
	{0x1.0c42d67616p-2, 0x1.7188b163ceae9p-45},
	{0x1.0edd060b78p-2, 0x1.019b52d8435f5p-47},
	{0x1.1178e8227ep-2, 0x1.1ef78ce2d07f2p-44},
	{0x1.14167ef367p-2, 0x1.e0c07824daaf5p-44},
	{0x1.16b5ccbadp-2, -0x1.23299042d74bfp-44},
	{0x1.1bf99635a7p-2, -0x1.1ac89575c2125p-44},
	{0x1.1e9e16788ap-2, -0x1.82eaed3c8b65ep-44},
	{0x1.214456d0ecp-2, -0x1.caf0428b728a3p-44},
	{0x1.23ec5991ecp-2, -0x1.6dbe448a2e522p-44},
	{0x1.269621134ep-2, -0x1.1b61f10522625p-44},
	{0x1.2941afb187p-2, -0x1.210c2b730e28bp-44},
	{0x1.2bef07cdc9p-2, 0x1.a9cfa4a5004f4p-45},
	{0x1.314f1e1d36p-2, -0x1.8e27ad3213cb8p-45},
	{0x1.3401e12aedp-2, -0x1.17c73556e291dp-44},
	{0x1.36b6776be1p-2, 0x1.16ecdb0f177c8p-46},
	{0x1.396ce359bcp-2, -0x1.5839c5663663dp-47},
	{0x1.3c25277333p-2, 0x1.83b54b606bd5cp-46},
	{0x1.3edf463c17p-2, -0x1.f067c297f2c3fp-44},
	{0x1.419b423d5fp-2, -0x1.ce379226de3ecp-44},
	{0x1.44591e053ap-2, -0x1.6e95892923d88p-47},
	{0x1.4718dc271cp-2, 0x1.06c18fb4c14c5p-44},
	{0x1.49da7f3bccp-2, 0x1.07b334daf4b9ap-44},
	{0x1.4c9e09e173p-2, -0x1.e20891b0ad8a4p-45},
	{0x1.4f637ebbaap-2, -0x1.fc158cb3124b9p-44},
	{0x1.522ae0738ap-2, 0x1.ebe708164c759p-45},
	{0x1.54f431b7bep-2, 0x1.a8954c0910952p-46},
	{0x1.57bf753c8dp-2, 0x1.fadedee5d40efp-46},
	{0x1.5a8cadbbeep-2, -0x1.7c79b0af7ecf8p-48},
	{0x1.5d5bddf596p-2, -0x1.a0b2a08a465dcp-47},
	{0x1.602d08af09p-2, 0x1.ebe9176df3f65p-46},
	{0x1.630030b3abp-2, -0x1.db623e731aep-45},
}

var pow_T1 = [64][2]float64{
	{0x1p+0, 0x0p+0},
	{0x1.02c9a3e778061p+0, -0x1.19083535b085dp-56},
	{0x1.059b0d3158574p+0, 0x1.d73e2a475b465p-55},
	{0x1.0874518759bc8p+0, 0x1.186be4bb284ffp-57},
	{0x1.0b5586cf9890fp+0, 0x1.8a62e4adc610bp-54},
	{0x1.0e3ec32d3d1a2p+0, 0x1.03a1727c57b53p-59},
	{0x1.11301d0125b51p+0, -0x1.6c51039449b3ap-54},
	{0x1.1429aaea92dep+0, -0x1.32fbf9af1369ep-54},
	{0x1.172b83c7d517bp+0, -0x1.19041b9d78a76p-55},
	{0x1.1a35beb6fcb75p+0, 0x1.e5b4c7b4968e4p-55},
	{0x1.1d4873168b9aap+0, 0x1.e016e00a2643cp-54},
	{0x1.2063b88628cd6p+0, 0x1.dc775814a8495p-55},
	{0x1.2387a6e756238p+0, 0x1.9b07eb6c70573p-54},
	{0x1.26b4565e27cddp+0, 0x1.2bd339940e9d9p-55},
	{0x1.29e9df51fdee1p+0, 0x1.612e8afad1255p-55},
	{0x1.2d285a6e4030bp+0, 0x1.0024754db41d5p-54},
	{0x1.306fe0a31b715p+0, 0x1.6f46ad23182e4p-55},
	{0x1.33c08b26416ffp+0, 0x1.32721843659a6p-54},
	{0x1.371a7373aa9cbp+0, -0x1.63aeabf42eae2p-54},
	{0x1.3a7db34e59ff7p+0, -0x1.5e436d661f5e3p-56},
	{0x1.3dea64c123422p+0, 0x1.ada0911f09ebcp-55},
	{0x1.4160a21f72e2ap+0, -0x1.ef3691c309278p-58},
	{0x1.44e086061892dp+0, 0x1.89b7a04ef80dp-59},
	{0x1.486a2b5c13cdp+0, 0x1.3c1a3b69062fp-56},
	{0x1.4bfdad5362a27p+0, 0x1.d4397afec42e2p-56},
	{0x1.4f9b2769d2ca7p+0, -0x1.4b309d25957e3p-54},
	{0x1.5342b569d4f82p+0, -0x1.07abe1db13cadp-55},
	{0x1.56f4736b527dap+0, 0x1.9bb2c011d93adp-54},
	{0x1.5ab07dd485429p+0, 0x1.6324c054647adp-54},
	{0x1.5e76f15ad2148p+0, 0x1.ba6f93080e65ep-54},
	{0x1.6247eb03a5585p+0, -0x1.383c17e40b497p-54},
	{0x1.6623882552225p+0, -0x1.bb60987591c34p-54},
	{0x1.6a09e667f3bcdp+0, -0x1.bdd3413b26456p-54},
	{0x1.6dfb23c651a2fp+0, -0x1.bbe3a683c88abp-57},
	{0x1.71f75e8ec5f74p+0, -0x1.16e4786887a99p-55},
	{0x1.75feb564267c9p+0, -0x1.0245957316dd3p-54},
	{0x1.7a11473eb0187p+0, -0x1.41577ee04992fp-55},
	{0x1.7e2f336cf4e62p+0, 0x1.05d02ba15797ep-56},
	{0x1.82589994cce13p+0, -0x1.d4c1dd41532d8p-54},
	{0x1.868d99b4492edp+0, -0x1.fc6f89bd4f6bap-54},
	{0x1.8ace5422aa0dbp+0, 0x1.6e9f156864b27p-54},
	{0x1.8f1ae99157736p+0, 0x1.5cc13a2e3976cp-55},
	{0x1.93737b0cdc5e5p+0, -0x1.75fc781b57ebcp-57},
	{0x1.97d829fde4e5p+0, -0x1.d185b7c1b85d1p-54},
	{0x1.9c49182a3f09p+0, 0x1.c7c46b071f2bep-56},
	{0x1.a0c667b5de565p+0, -0x1.359495d1cd533p-54},
	{0x1.a5503b23e255dp+0, -0x1.d2f6edb8d41e1p-54},
	{0x1.a9e6b5579fdbfp+0, 0x1.0fac90ef7fd31p-54},
	{0x1.ae89f995ad3adp+0, 0x1.7a1cd345dcc81p-54},
	{0x1.b33a2b84f15fbp+0, -0x1.2805e3084d708p-57},
	{0x1.b7f76f2fb5e47p+0, -0x1.5584f7e54ac3bp-56},
	{0x1.bcc1e904bc1d2p+0, 0x1.23dd07a2d9e84p-55},
	{0x1.c199bdd85529cp+0, 0x1.11065895048ddp-55},
	{0x1.c67f12e57d14bp+0, 0x1.2884dff483cadp-54},
	{0x1.cb720dcef9069p+0, 0x1.503cbd1e949dbp-56},
	{0x1.d072d4a07897cp+0, -0x1.cbc3743797a9cp-54},
	{0x1.d5818dcfba487p+0, 0x1.2ed02d75b3707p-55},
	{0x1.da9e603db3285p+0, 0x1.c2300696db532p-54},
	{0x1.dfc97337b9b5fp+0, -0x1.1a5cd4f184b5cp-54},
	{0x1.e502ee78b3ff6p+0, 0x1.39e8980a9cc8fp-55},
	{0x1.ea4afa2a490dap+0, -0x1.e9c23179c2893p-54},
	{0x1.efa1bee615a27p+0, 0x1.dc7f486a4b6bp-54},
	{0x1.f50765b6e454p+0, 0x1.9d3e12dd8a18bp-54},
	{0x1.fa7c1819e90d8p+0, 0x1.74853f3a5931ep-55},
}

var pow_T2 = [64][2]float64{
	{0x1p+0, 0x0p+0},
	{0x1.000b175effdc7p+0, 0x1.ae8e38c59c72ap-54},
	{0x1.00162f3904052p+0, -0x1.7b5d0d58ea8f4p-58},
	{0x1.0021478e11ce6p+0, 0x1.4115cb6b16a8ep-54},
	{0x1.002c605e2e8cfp+0, -0x1.d7c96f201bb2fp-55},
	{0x1.003779a95f959p+0, 0x1.84711d4c35e9fp-54},
	{0x1.0042936faa3d8p+0, -0x1.0484245243777p-55},
	{0x1.004dadb113dap+0, -0x1.4b237da2025f9p-54},
	{0x1.0058c86da1c0ap+0, -0x1.5e00e62d6b30dp-56},
	{0x1.0063e3a559473p+0, 0x1.a1d6cedbb9481p-54},
	{0x1.006eff583fc3dp+0, -0x1.4acf197a00142p-54},
	{0x1.007a1b865a8cap+0, -0x1.eaf2ea42391a5p-57},
	{0x1.0085382faef83p+0, 0x1.da93f90835f75p-56},
	{0x1.00905554425d4p+0, -0x1.6a79084ab093cp-55},
	{0x1.009b72f41a12bp+0, 0x1.86364f8fbe8f8p-54},
	{0x1.00a6910f3b6fdp+0, -0x1.82e8e14e3110ep-55},
	{0x1.00b1afa5abcbfp+0, -0x1.4f6b2a7609f71p-55},
	{0x1.00bcceb7707ecp+0, -0x1.e1a258ea8f71bp-56},
	{0x1.00c7ee448ee02p+0, 0x1.4362ca5bc26f1p-56},
	{0x1.00d30e4d0c483p+0, 0x1.095a56c919d02p-54},
	{0x1.00de2ed0ee0f5p+0, -0x1.406ac4e81a645p-57},
	{0x1.00e94fd0398ep+0, 0x1.b5a6902767e09p-54},
	{0x1.00f4714af41d3p+0, -0x1.91b2060859321p-54},
	{0x1.00ff93412315cp+0, 0x1.427068ab22306p-55},
	{0x1.010ab5b2cbd11p+0, 0x1.c1d0660524e08p-54},
	{0x1.0115d89ff3a8bp+0, -0x1.e7bdfb3204be8p-54},
	{0x1.0120fc089ff63p+0, 0x1.843aa8b9cbbc6p-55},
	{0x1.012c1fecd613bp+0, -0x1.34104ee7edae9p-56},
	{0x1.0137444c9b5b5p+0, -0x1.2b6aeb6176892p-56},
	{0x1.01426927f5278p+0, 0x1.a8cd33b8a1bb3p-56},
	{0x1.014d8e7ee8d2fp+0, 0x1.2edc08e5da99ap-56},
	{0x1.0158b4517bb88p+0, 0x1.57ba2dc7e0c73p-55},
	{0x1.0163da9fb3335p+0, 0x1.b61299ab8cdb7p-54},
	{0x1.016f0169949edp+0, -0x1.90565902c5f44p-54},
	{0x1.017a28af25567p+0, 0x1.70fc41c5c2d53p-55},
	{0x1.018550706ab62p+0, 0x1.4b9a6e145d76cp-54},
	{0x1.019078ad6a19fp+0, -0x1.008eff5142bf9p-56},
	{0x1.019ba16628de2p+0, -0x1.77669f033c7dep-54},
	{0x1.01a6ca9aac5f3p+0, -0x1.09bb78eeead0ap-54},
	{0x1.01b1f44af9f9ep+0, 0x1.371231477ece5p-54},
	{0x1.01bd1e77170b4p+0, 0x1.5e7626621eb5bp-56},
	{0x1.01c8491f08f08p+0, -0x1.bc72b100828a5p-54},
	{0x1.01d37442d507p+0, -0x1.ce39cbbab8bbep-57},
	{0x1.01de9fe280ac8p+0, 0x1.16996709da2e2p-55},
	{0x1.01e9cbfe113efp+0, -0x1.c11f5239bf535p-55},
	{0x1.01f4f8958c1c6p+0, 0x1.e1d4eb5edc6b3p-55},
	{0x1.020025a8f6a35p+0, -0x1.afb99946ee3fp-54},
	{0x1.020b533856324p+0, -0x1.8f06d8a148a32p-54},
	{0x1.02168143b0281p+0, -0x1.2bf310fc54eb6p-55},
	{0x1.0221afcb09e3ep+0, -0x1.c95a035eb4175p-54},
	{0x1.022cdece68c4fp+0, -0x1.491793e46834dp-54},
	{0x1.02380e4dd22adp+0, -0x1.3e8d0d9c49091p-56},
	{0x1.02433e494b755p+0, -0x1.314aa16278aa3p-54},
	{0x1.024e6ec0da046p+0, 0x1.48daf888e9651p-55},
	{0x1.02599fb483385p+0, 0x1.56dc8046821f4p-55},
	{0x1.0264d1244c719p+0, 0x1.45b42356b9d47p-54},
	{0x1.027003103b10ep+0, -0x1.082ef51b61d7ep-56},
	{0x1.027b357854772p+0, 0x1.2106ed0920a34p-56},
	{0x1.0286685c9e059p+0, -0x1.fd4cf26ea5d0fp-54},
	{0x1.02919bbd1d1d8p+0, -0x1.09f8775e78084p-54},
	{0x1.029ccf99d720ap+0, 0x1.64cbba902ca27p-58},
	{0x1.02a803f2d170dp+0, 0x1.4383ef231d207p-54},
	{0x1.02b338c811703p+0, 0x1.4a47a505b3a47p-54},
	{0x1.02be6e199c811p+0, 0x1.e47120223467fp-54},
}

var pow_P1 = [6]float64{
	0x1.5555555555558p-2,  // degree 3
	-0x1.0000000000003p-2, // degree 4
	0x1.999999981f535p-3,  // degree 5
	-0x1.55555553d1eb4p-3, // degree 6
	0x1.2494526fd4a06p-3,  // degree 7
	-0x1.0001f0c80e8cep-3, // degree 8
}

var pow_Q1 = [5]float64{
	0x1p0,                // degree 0
	0x1p0,                // degree 1
	0x1p-1,               // degree 2
	0x1.5555555997996p-3, // degree 3
	0x1.5555555849d8dp-5, // degree 4
}
