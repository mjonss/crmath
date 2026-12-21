// Copyright (c) 2026 Mattias Jonsson
// Ported from CORE-MATH (src/binary64/pow/qint.h):
// Copyright (c) 2022, 2023 CERN and Inria.
// SPDX-License-Identifier: MIT

package crmath

import "math/bits"

// qint is the 256-bit floating-point type from CORE-MATH pow/qint.h, used in
// the third Ziv iteration of Pow.
//
// Value represented:
//
//	(-1)^sgn * (rh.hi + rh.lo/2^64 + rl.hi/2^128 + rl.lo/2^192) * 2^(ex - 63)
//
// Field mapping from C qint64_t:
//
//	hh = rh.hi, hl = rh.lo, lh = rl.hi, ll = rl.lo
type qint struct {
	rh  u128
	rl  u128
	ex  int64
	sgn uint64
}

var (
	qint_one     = qint{rh: u128{hi: 0x8000000000000000}, ex: 0, sgn: 0}
	qint_mOne    = qint{rh: u128{hi: 0x8000000000000000}, ex: 0, sgn: 1}
	qint_log2    = qint{rh: u128{hi: 0xb17217f7d1cf79ab, lo: 0xc9e3b39803f2f6af}, rl: u128{hi: 0x40f343267298b62d, lo: 0x8a0d175b8baafa2b}, ex: -1, sgn: 0}
	qint_log2Inv = qint{rh: u128{hi: 0xb8aa3b295c17f0bc}, ex: 12, sgn: 0}
	qint_zero    = qint{}
)

func qint_cmp(a, b *qint) int {
	if c := dint_cmpI64(a.ex, b.ex); c != 0 {
		return c
	}
	if c := u128Cmp(a.rh, b.rh); c != 0 {
		return c
	}
	return u128Cmp(a.rl, b.rl)
}

func qint_cmp22(a, b *qint) int {
	if c := dint_cmpI64(a.ex, b.ex); c != 0 {
		return c
	}
	return u128Cmp(a.rh, b.rh)
}

func qint_clz256(ch, cl u128) uint64 {
	if ch.hi != 0 {
		return uint64(bits.LeadingZeros64(ch.hi))
	}
	if ch.lo != 0 {
		return 64 + uint64(bits.LeadingZeros64(ch.lo))
	}
	if cl.hi != 0 {
		return 128 + uint64(bits.LeadingZeros64(cl.hi))
	}
	return 192 + uint64(bits.LeadingZeros64(cl.lo))
}

func qint_add(r, a, b *qint) {
	if a.rh.hi == 0 && a.rh.lo == 0 && a.rl.hi == 0 && a.rl.lo == 0 {
		*r = *b
		return
	}
	if b.rh.hi == 0 && b.rh.lo == 0 && b.rl.hi == 0 && b.rl.lo == 0 {
		*r = *a
		return
	}

	switch qint_cmp(a, b) {
	case 0:
		if (a.sgn ^ b.sgn) != 0 {
			*r = qint_zero
			return
		}
		*r = *a
		r.ex++
		return
	case -1:
		qint_add(r, b, a)
		return
	}

	// From now on, |a| > |b|.
	ah, al := a.rh, a.rl
	origBH, origBL := b.rh, b.rl
	bh, bl := origBH, origBL
	asgn, bsgn := a.sgn, b.sgn

	mEx := a.ex
	k := a.ex - b.ex

	if k > 0 {
		if k >= 128 {
			if k < 256 {
				bl = u128Shr(bh, uint(k-128))
			} else {
				bl = u128{}
			}
			bh = u128{}
		} else {
			bl = dint_u128Or(u128Shr(bl, uint(k)), u128Shl(bh, uint(128-k)))
			bh = u128Shr(bh, uint(k))
		}
	}

	r.ex = mEx
	var ch, cl u128

	if (asgn ^ bsgn) != 0 {
		// Subtraction case
		ch = u128Sub(ah, bh)
		var borrow uint64
		cl, borrow = dint_u128SubBorrow(al, bl)
		if borrow != 0 {
			ch = u128Sub(ch, u128{lo: 1})
		}

		ex := qint_clz256(ch, cl)

		if ex > 0 {
			if ex >= 128 {
				ah = u128Shl(al, uint(ex-128))
				al = u128{}
			} else {
				ah = dint_u128Or(u128Shl(ah, uint(ex)), u128Shr(al, uint(128-ex)))
				al = u128Shl(al, uint(ex))
			}
			sh := int64(ex) - k
			bh = origBH
			bl = origBL
			if sh >= 0 {
				if sh >= 128 {
					bh = u128Shl(bl, uint(sh-128))
					bl = u128{}
				} else if sh > 0 {
					bh = dint_u128Or(u128Shl(bh, uint(sh)), u128Shr(bl, uint(128-sh)))
					bl = u128Shl(bl, uint(sh))
				}
			} else {
				j := -sh
				if j >= 128 {
					bl = u128Shr(bh, uint(j-128))
					bh = u128{}
				} else {
					bl = dint_u128Or(u128Shl(bh, uint(128-j)), u128Shr(bl, uint(j)))
					bh = u128Shr(bh, uint(j))
				}
			}
			r.ex -= int64(ex)
			ch = u128Sub(ah, bh)
			cl, borrow = dint_u128SubBorrow(al, bl)
			if borrow != 0 {
				ch = u128Sub(ch, u128{lo: 1})
			}
			ex = qint_clz256(ch, cl)
		}
		if ex != 0 {
			ch = dint_u128Or(u128Shl(ch, uint(ex)), u128Shr(cl, uint(128-ex)))
			cl = u128Shl(cl, uint(ex))
		}
		r.ex -= int64(ex)
	} else {
		// Addition case
		var cy, clCy uint64
		ch, cy = dint_u128AddCarry(ah, bh)
		cl, clCy = dint_u128AddCarry(al, bl)
		if clCy != 0 {
			ch = u128Add64(ch, 1)
			if ch.hi == 0 && ch.lo == 0 {
				cy++
			}
		}
		if cy != 0 {
			cl = dint_u128Or(u128Shl(ch, 127), u128Shr(cl, 1))
			ch = dint_u128Or(u128{hi: 1 << 63}, u128Shr(ch, 1))
			r.ex++
		}
	}

	r.sgn = asgn
	r.rh = ch
	r.rl = cl
}

func qint_add22(r, a, b *qint) {
	if a.rh.hi == 0 && a.rh.lo == 0 {
		*r = *b
		return
	}
	if b.rh.hi == 0 && b.rh.lo == 0 {
		*r = *a
		return
	}

	switch qint_cmp22(a, b) {
	case 0:
		if (a.sgn ^ b.sgn) != 0 {
			*r = qint_zero
			return
		}
		*r = *a
		r.ex++
		return
	case -1:
		qint_add22(r, b, a)
		return
	}

	ah := a.rh
	origBH := b.rh
	bh := origBH
	asgn, bsgn := a.sgn, b.sgn

	mEx := a.ex
	k := uint64(a.ex - b.ex)

	if k > 0 {
		if k >= 128 {
			bh = u128{}
		} else {
			bh = u128Shr(bh, uint(k))
		}
	}

	r.ex = mEx
	var ch u128

	if (asgn ^ bsgn) != 0 {
		ch = u128Sub(ah, bh)
		var ex uint64
		if ch.hi != 0 {
			ex = uint64(bits.LeadingZeros64(ch.hi))
		} else {
			ex = 64 + uint64(bits.LeadingZeros64(ch.lo))
		}

		if ex > 0 {
			ah = u128Shl(ah, uint(ex))
			if ex >= k {
				bh = u128Shl(origBH, uint(ex-k))
			} else {
				bh = u128Shr(origBH, uint(k-ex))
			}
			r.ex -= int64(ex)
			ch = u128Sub(ah, bh)
			if ch.hi != 0 {
				ex = uint64(bits.LeadingZeros64(ch.hi))
			} else {
				ex = 64 + uint64(bits.LeadingZeros64(ch.lo))
			}
		}
		ch = u128Shl(ch, uint(ex))
		r.ex -= int64(ex)
	} else {
		var cy uint64
		ch, cy = dint_u128AddCarry(ah, bh)
		if cy != 0 {
			ch = dint_u128Or(u128{hi: 1 << 63}, u128Shr(ch, 1))
			r.ex++
		}
	}

	r.sgn = asgn
	r.rh = ch
	r.rl = u128{}
}

func qint_mul(r, a, b *qint) {
	aex, bex := a.ex, b.ex
	asgn, bsgn := a.sgn, b.sgn

	r33 := u128Mul64(a.rh.hi, b.rh.hi)

	r32 := u128Mul64(a.rh.hi, b.rh.lo)
	r23 := u128Mul64(a.rh.lo, b.rh.hi)

	r31 := u128Mul64(a.rh.hi, b.rl.hi)
	r13 := u128Mul64(a.rl.hi, b.rh.hi)
	r22 := u128Mul64(a.rh.lo, b.rh.lo)

	r30 := u128Mul64(a.rh.hi, b.rl.lo)
	r03 := u128Mul64(a.rl.lo, b.rh.hi)
	r21 := u128Mul64(a.rh.lo, b.rl.hi)
	r12 := u128Mul64(a.rl.hi, b.rh.lo)

	t3 := u128Add64(u128Add64(u128Add64(u128{lo: r12.hi}, r21.hi), r03.hi), r30.hi)

	t4, c4 := dint_u128AddCarry(r22, t3)
	var cy uint64
	t4, cy = dint_u128AddCarry(r13, t4)
	c4 += cy
	t4, cy = dint_u128AddCarry(r31, t4)
	c4 += cy

	t5, c5 := dint_u128AddCarry(r23, u128{lo: t4.hi})
	t5, cy = dint_u128AddCarry(r32, t5)
	c5 += cy

	t6 := u128Add64(u128Add(r33, u128{hi: c5, lo: t5.hi}), c4)

	var ex uint64
	if (t6.hi >> 63) == 0 {
		ex = 1
	}

	t5 = u128{hi: t5.lo, lo: t4.lo}
	if ex != 0 {
		r.rh = dint_u128Or(u128Shl(t6, 1), u128{lo: t5.hi >> 63})
		r.rl = u128Shl(t5, 1)
	} else {
		r.rh = t6
		r.rl = t5
	}

	r.ex = aex + bex + 1 - int64(ex)
	r.sgn = asgn ^ bsgn
}

func qint_mul33(r, a, b *qint) {
	aex, bex := a.ex, b.ex
	asgn, bsgn := a.sgn, b.sgn

	r33 := u128Mul64(a.rh.hi, b.rh.hi)

	r32 := u128Mul64(a.rh.hi, b.rh.lo)
	r23 := u128Mul64(a.rh.lo, b.rh.hi)

	r31 := u128Mul64(a.rh.hi, b.rl.hi)
	r13 := u128Mul64(a.rl.hi, b.rh.hi)
	r22 := u128Mul64(a.rh.lo, b.rh.lo)

	r21 := u128Mul64(a.rh.lo, b.rl.hi)
	r12 := u128Mul64(a.rl.hi, b.rh.lo)

	t3 := u128Add64(u128{lo: r12.hi}, r21.hi)

	t4, c4 := dint_u128AddCarry(r22, t3)
	var cy uint64
	t4, cy = dint_u128AddCarry(r13, t4)
	c4 += cy
	t4, cy = dint_u128AddCarry(r31, t4)
	c4 += cy

	t5, c5 := dint_u128AddCarry(r23, u128{lo: t4.hi})
	t5, cy = dint_u128AddCarry(r32, t5)
	c5 += cy

	t6 := u128Add64(u128Add(r33, u128{hi: c5, lo: t5.hi}), c4)

	var ex uint64
	if (t6.hi >> 63) == 0 {
		ex = 1
	}

	t5 = u128{hi: t5.lo, lo: t4.lo}
	if ex != 0 {
		r.rh = dint_u128Or(u128Shl(t6, 1), u128{lo: t5.hi >> 63})
		r.rl = u128Shl(t5, 1)
	} else {
		r.rh = t6
		r.rl = t5
	}

	r.ex = aex + bex + 1 - int64(ex)
	r.sgn = asgn ^ bsgn
}

func qint_mul41(r, a, b *qint) {
	aex, bex := a.ex, b.ex
	asgn, bsgn := a.sgn, b.sgn

	bhh := b.rh.hi
	r33 := u128Mul64(a.rh.hi, bhh)
	r23 := u128Mul64(a.rh.lo, bhh)
	r13 := u128Mul64(a.rl.hi, bhh)
	r03 := u128Mul64(a.rl.lo, bhh)

	t3 := u128{lo: r03.hi}
	t4, c4 := dint_u128AddCarry(r13, t3)
	t5, c5 := dint_u128AddCarry(r23, u128{lo: t4.hi})
	t6 := u128Add64(u128Add(r33, u128{hi: c5, lo: t5.hi}), c4)

	var ex uint64
	if (t6.hi >> 63) == 0 {
		ex = 1
	}

	t5 = u128{hi: t5.lo, lo: t4.lo}
	if ex != 0 {
		r.rh = dint_u128Or(u128Shl(t6, 1), u128{lo: t5.hi >> 63})
		r.rl = u128Shl(t5, 1)
	} else {
		r.rh = t6
		r.rl = t5
	}

	r.ex = aex + bex + 1 - int64(ex)
	r.sgn = asgn ^ bsgn
}

func qint_mul31(r, a, b *qint) {
	aex, bex := a.ex, b.ex
	asgn, bsgn := a.sgn, b.sgn

	bhh := b.rh.hi
	r33 := u128Mul64(a.rh.hi, bhh)
	r23 := u128Mul64(a.rh.lo, bhh)
	r13 := u128Mul64(a.rl.hi, bhh)

	t4 := r13
	t5, c5 := dint_u128AddCarry(r23, u128{lo: t4.hi})
	t6 := u128Add(r33, u128{hi: c5, lo: t5.hi})

	var ex uint64
	if (t6.hi >> 63) == 0 {
		ex = 1
	}

	t5 = u128{hi: t5.lo, lo: t4.lo}
	if ex != 0 {
		r.rh = dint_u128Or(u128Shl(t6, 1), u128{lo: t5.hi >> 63})
		r.rl = u128Shl(t5, 1)
	} else {
		r.rh = t6
		r.rl = t5
	}

	r.ex = aex + bex + 1 - int64(ex)
	r.sgn = asgn ^ bsgn
}

func qint_mul22(r, a, b *qint) {
	aex, bex := a.ex, b.ex
	asgn, bsgn := a.sgn, b.sgn

	r33 := u128Mul64(a.rh.hi, b.rh.hi)
	r32 := u128Mul64(a.rh.hi, b.rh.lo)
	r23 := u128Mul64(a.rh.lo, b.rh.hi)
	r22 := u128Mul64(a.rh.lo, b.rh.lo)

	t4 := r22
	t5, c5 := dint_u128AddCarry(r23, u128{lo: t4.hi})
	var cy uint64
	t5, cy = dint_u128AddCarry(r32, t5)
	c5 += cy

	t6 := u128Add(r33, u128{hi: c5, lo: t5.hi})

	var ex uint64
	if (t6.hi >> 63) == 0 {
		ex = 1
	}

	t5 = u128{hi: t5.lo, lo: t4.lo}
	if ex != 0 {
		r.rh = dint_u128Or(u128Shl(t6, 1), u128{lo: t5.hi >> 63})
		r.rl = u128Shl(t5, 1)
	} else {
		r.rh = t6
		r.rl = t5
	}

	r.ex = aex + bex + 1 - int64(ex)
	r.sgn = asgn ^ bsgn
}

func qint_mul21(r, a, b *qint) {
	aex, bex := a.ex, b.ex
	asgn, bsgn := a.sgn, b.sgn

	bhh := b.rh.hi
	r33 := u128Mul64(a.rh.hi, bhh)
	r23 := u128Mul64(a.rh.lo, bhh)

	t6 := u128Add64(r33, r23.hi)

	var ex uint64
	if (t6.hi >> 63) == 0 {
		ex = 1
	}

	t5 := u128{hi: r23.lo, lo: 0}
	if ex != 0 {
		r.rh = dint_u128Or(u128Shl(t6, 1), u128{lo: t5.hi >> 63})
		r.rl = u128Shl(t5, 1)
	} else {
		r.rh = t6
		r.rl = t5
	}

	r.ex = aex + bex + 1 - int64(ex)
	r.sgn = asgn ^ bsgn
}

func qint_mul11(r, a, b *qint) {
	aex, bex := a.ex, b.ex
	asgn, bsgn := a.sgn, b.sgn

	t6 := u128Mul64(a.rh.hi, b.rh.hi)
	var ex uint64
	if (t6.hi >> 63) == 0 {
		ex = 1
	}

	r.rh = u128Shl(t6, uint(ex))
	r.rl = u128{}
	r.ex = aex + bex + 1 - int64(ex)
	r.sgn = asgn ^ bsgn
}

func qint_mul2(r *qint, b int64, a *qint) {
	if b == 0 {
		*r = qint_zero
		return
	}

	var c uint64
	var bNeg uint64
	if b < 0 {
		c = uint64(-b)
		bNeg = 1
	} else {
		c = uint64(b)
	}
	if c == 1 {
		*r = *a
		r.sgn = bNeg ^ a.sgn
		return
	}

	arh, arl := a.rh, a.rl
	aex, asgn := a.ex, a.sgn

	r.sgn = bNeg ^ asgn
	r.ex = aex + 64

	k := bits.LeadingZeros64(c)
	c <<= uint(k)
	r.ex -= int64(k)

	t3 := u128Mul64(arh.hi, c)
	t2 := u128Mul64(arh.lo, c)
	t1 := u128Mul64(arl.hi, c)
	t0 := u128Mul64(arl.lo, c)

	var cy uint64
	t1, cy = dint_u128AddCarry(u128{lo: t0.hi}, t1)
	t2, cy = dint_u128AddCarry(u128{hi: cy, lo: t1.hi}, t2)
	t3 = u128Add(t3, u128{hi: cy, lo: t2.hi})

	ex := bits.LeadingZeros64(t3.hi)
	t2 = u128{hi: t2.lo, lo: t1.lo}

	if ex != 0 {
		r.rh = dint_u128Or(u128Shl(t3, 1), u128{lo: t2.hi >> 63})
		r.rl = u128Shl(t2, 1)
		r.ex--
	} else {
		r.rh = t3
		r.rl = t2
	}
}

func qint_fromFloat64(a *qint, b float64) {
	ex, hh := dint_fastExtract(b)

	t := uint32(bits.LeadingZeros64(hh))
	if b < 0.0 {
		a.sgn = 1
	} else {
		a.sgn = 0
	}
	if t > 11 {
		a.ex = ex - int64(t-12)
	} else {
		a.ex = ex
	}
	a.rh = u128{hi: hh << t, lo: 0}
	a.rl = u128{}
}

func qint_toInt64(a *qint) int64 {
	if a.ex < 0 {
		return 0
	}
	r := int64(a.rh.hi >> uint(63-a.ex))
	if a.sgn != 0 {
		return -r
	}
	return r
}

func qint_subnormalize(a *qint) {
	if a.ex > -1023 {
		return
	}

	ex := uint64(-(1011 + a.ex))
	hi := a.rh.hi >> ex
	md := (a.rh.hi >> (ex - 1)) & 0x1
	var lo uint64
	if (a.rh.hi&(^uint64(0)>>ex)) != 0 || a.rh.lo != 0 || a.rl.hi != 0 || a.rl.lo != 0 {
		lo = 1
	}

	// RN only
	if lo != 0 {
		hi += md
	} else {
		hi += hi & md
	}

	a.rh.hi = hi << ex
	a.rh.lo = 0
	a.rl = u128{}

	if a.rh.hi == 0 {
		a.ex++
		a.rh.hi = 1 << 63
	}
}

func qint_toFloat64(a *qint) float64 {
	if a.ex <= -1075 {
		rf := 0.0
		if a.ex == -1075 && (a.rh.hi<<1 != 0 || a.rh.lo != 0 || a.rl.hi != 0 || a.rl.lo != 0) {
			rf = 0x1p-1074
		}
		if a.sgn != 0 {
			return -rf
		}
		return rf
	}
	qint_subnormalize(a)

	rBits := (a.rh.hi >> 11) | (uint64(0x3ff) << 52) | (a.sgn << 63)
	rf := f64FromBits(rBits)

	rd := 0.0
	if (a.rh.hi & 0x400) != 0 {
		rd += 0x1p-53
	}
	if (a.rh.hi&0x3ff) != 0 || a.rh.lo != 0 || a.rl.hi != 0 || a.rl.lo != 0 {
		rd += 0x1p-54
	}
	if a.sgn != 0 {
		rd = -rd
	}
	rf += rd

	var ef float64
	if a.ex > -1023 {
		if a.ex > 1023 {
			if a.ex == 1024 {
				rf = float64(rf * 0x1p+1)
				ef = 0x1p+1023
			} else {
				rf = 0x1.fffffffffffffp+1023
				ef = 0x1.fffffffffffffp+1023
			}
		} else {
			ef = f64FromBits(uint64((a.ex+1023)&0x7ff) << 52)
		}
	} else {
		if a.ex < -1074 {
			if a.ex == -1075 {
				rf = float64(rf * 0x1p-1)
				ef = 0x1p-1074
			} else {
				rf = 0x0.0000000000001p-1022
				ef = 0x0.0000000000001p-1022
			}
		} else {
			ef = f64FromBits(uint64(1) << uint(a.ex+1074))
		}
	}

	return float64(rf * ef)
}

// _INVERSE_3_1[i-90] for 90 <= i <= 181.
var qint_inverse31 = [92]qint{
	{rh: u128{hi: 0xb500000000000000}, ex: 0, sgn: 0x0},  // i=90
	{rh: u128{hi: 0xb300000000000000}, ex: 0, sgn: 0x0},  // i=91
	{rh: u128{hi: 0xb100000000000000}, ex: 0, sgn: 0x0},  // i=92
	{rh: u128{hi: 0xaf00000000000000}, ex: 0, sgn: 0x0},  // i=93
	{rh: u128{hi: 0xad80000000000000}, ex: 0, sgn: 0x0},  // i=94
	{rh: u128{hi: 0xab80000000000000}, ex: 0, sgn: 0x0},  // i=95
	{rh: u128{hi: 0xaa00000000000000}, ex: 0, sgn: 0x0},  // i=96
	{rh: u128{hi: 0xa800000000000000}, ex: 0, sgn: 0x0},  // i=97
	{rh: u128{hi: 0xa680000000000000}, ex: 0, sgn: 0x0},  // i=98
	{rh: u128{hi: 0xa480000000000000}, ex: 0, sgn: 0x0},  // i=99
	{rh: u128{hi: 0xa300000000000000}, ex: 0, sgn: 0x0},  // i=100
	{rh: u128{hi: 0xa180000000000000}, ex: 0, sgn: 0x0},  // i=101
	{rh: u128{hi: 0xa000000000000000}, ex: 0, sgn: 0x0},  // i=102
	{rh: u128{hi: 0x9e80000000000000}, ex: 0, sgn: 0x0},  // i=103
	{rh: u128{hi: 0x9d00000000000000}, ex: 0, sgn: 0x0},  // i=104
	{rh: u128{hi: 0x9b80000000000000}, ex: 0, sgn: 0x0},  // i=105
	{rh: u128{hi: 0x9a00000000000000}, ex: 0, sgn: 0x0},  // i=106
	{rh: u128{hi: 0x9880000000000000}, ex: 0, sgn: 0x0},  // i=107
	{rh: u128{hi: 0x9700000000000000}, ex: 0, sgn: 0x0},  // i=108
	{rh: u128{hi: 0x9580000000000000}, ex: 0, sgn: 0x0},  // i=109
	{rh: u128{hi: 0x9480000000000000}, ex: 0, sgn: 0x0},  // i=110
	{rh: u128{hi: 0x9300000000000000}, ex: 0, sgn: 0x0},  // i=111
	{rh: u128{hi: 0x9180000000000000}, ex: 0, sgn: 0x0},  // i=112
	{rh: u128{hi: 0x9080000000000000}, ex: 0, sgn: 0x0},  // i=113
	{rh: u128{hi: 0x8f00000000000000}, ex: 0, sgn: 0x0},  // i=114
	{rh: u128{hi: 0x8e00000000000000}, ex: 0, sgn: 0x0},  // i=115
	{rh: u128{hi: 0x8c80000000000000}, ex: 0, sgn: 0x0},  // i=116
	{rh: u128{hi: 0x8b80000000000000}, ex: 0, sgn: 0x0},  // i=117
	{rh: u128{hi: 0x8a80000000000000}, ex: 0, sgn: 0x0},  // i=118
	{rh: u128{hi: 0x8900000000000000}, ex: 0, sgn: 0x0},  // i=119
	{rh: u128{hi: 0x8800000000000000}, ex: 0, sgn: 0x0},  // i=120
	{rh: u128{hi: 0x8700000000000000}, ex: 0, sgn: 0x0},  // i=121
	{rh: u128{hi: 0x8580000000000000}, ex: 0, sgn: 0x0},  // i=122
	{rh: u128{hi: 0x8480000000000000}, ex: 0, sgn: 0x0},  // i=123
	{rh: u128{hi: 0x8380000000000000}, ex: 0, sgn: 0x0},  // i=124
	{rh: u128{hi: 0x8280000000000000}, ex: 0, sgn: 0x0},  // i=125
	{rh: u128{hi: 0x8180000000000000}, ex: 0, sgn: 0x0},  // i=126
	{rh: u128{hi: 0x8000000000000000}, ex: 0, sgn: 0x0},  // i=127
	{rh: u128{hi: 0x8000000000000000}, ex: 0, sgn: 0x0},  // i=128
	{rh: u128{hi: 0xfd00000000000000}, ex: -1, sgn: 0x0}, // i=129
	{rh: u128{hi: 0xfb00000000000000}, ex: -1, sgn: 0x0}, // i=130
	{rh: u128{hi: 0xf900000000000000}, ex: -1, sgn: 0x0}, // i=131
	{rh: u128{hi: 0xf780000000000000}, ex: -1, sgn: 0x0}, // i=132
	{rh: u128{hi: 0xf580000000000000}, ex: -1, sgn: 0x0}, // i=133
	{rh: u128{hi: 0xf380000000000000}, ex: -1, sgn: 0x0}, // i=134
	{rh: u128{hi: 0xf200000000000000}, ex: -1, sgn: 0x0}, // i=135
	{rh: u128{hi: 0xf000000000000000}, ex: -1, sgn: 0x0}, // i=136
	{rh: u128{hi: 0xee80000000000000}, ex: -1, sgn: 0x0}, // i=137
	{rh: u128{hi: 0xec80000000000000}, ex: -1, sgn: 0x0}, // i=138
	{rh: u128{hi: 0xeb00000000000000}, ex: -1, sgn: 0x0}, // i=139
	{rh: u128{hi: 0xe900000000000000}, ex: -1, sgn: 0x0}, // i=140
	{rh: u128{hi: 0xe780000000000000}, ex: -1, sgn: 0x0}, // i=141
	{rh: u128{hi: 0xe600000000000000}, ex: -1, sgn: 0x0}, // i=142
	{rh: u128{hi: 0xe480000000000000}, ex: -1, sgn: 0x0}, // i=143
	{rh: u128{hi: 0xe300000000000000}, ex: -1, sgn: 0x0}, // i=144
	{rh: u128{hi: 0xe100000000000000}, ex: -1, sgn: 0x0}, // i=145
	{rh: u128{hi: 0xdf80000000000000}, ex: -1, sgn: 0x0}, // i=146
	{rh: u128{hi: 0xde00000000000000}, ex: -1, sgn: 0x0}, // i=147
	{rh: u128{hi: 0xdc80000000000000}, ex: -1, sgn: 0x0}, // i=148
	{rh: u128{hi: 0xdb00000000000000}, ex: -1, sgn: 0x0}, // i=149
	{rh: u128{hi: 0xd980000000000000}, ex: -1, sgn: 0x0}, // i=150
	{rh: u128{hi: 0xd880000000000000}, ex: -1, sgn: 0x0}, // i=151
	{rh: u128{hi: 0xd700000000000000}, ex: -1, sgn: 0x0}, // i=152
	{rh: u128{hi: 0xd580000000000000}, ex: -1, sgn: 0x0}, // i=153
	{rh: u128{hi: 0xd400000000000000}, ex: -1, sgn: 0x0}, // i=154
	{rh: u128{hi: 0xd280000000000000}, ex: -1, sgn: 0x0}, // i=155
	{rh: u128{hi: 0xd180000000000000}, ex: -1, sgn: 0x0}, // i=156
	{rh: u128{hi: 0xd000000000000000}, ex: -1, sgn: 0x0}, // i=157
	{rh: u128{hi: 0xce80000000000000}, ex: -1, sgn: 0x0}, // i=158
	{rh: u128{hi: 0xcd80000000000000}, ex: -1, sgn: 0x0}, // i=159
	{rh: u128{hi: 0xcc00000000000000}, ex: -1, sgn: 0x0}, // i=160
	{rh: u128{hi: 0xcb00000000000000}, ex: -1, sgn: 0x0}, // i=161
	{rh: u128{hi: 0xc980000000000000}, ex: -1, sgn: 0x0}, // i=162
	{rh: u128{hi: 0xc880000000000000}, ex: -1, sgn: 0x0}, // i=163
	{rh: u128{hi: 0xc700000000000000}, ex: -1, sgn: 0x0}, // i=164
	{rh: u128{hi: 0xc600000000000000}, ex: -1, sgn: 0x0}, // i=165
	{rh: u128{hi: 0xc500000000000000}, ex: -1, sgn: 0x0}, // i=166
	{rh: u128{hi: 0xc380000000000000}, ex: -1, sgn: 0x0}, // i=167
	{rh: u128{hi: 0xc280000000000000}, ex: -1, sgn: 0x0}, // i=168
	{rh: u128{hi: 0xc180000000000000}, ex: -1, sgn: 0x0}, // i=169
	{rh: u128{hi: 0xc000000000000000}, ex: -1, sgn: 0x0}, // i=170
	{rh: u128{hi: 0xbf00000000000000}, ex: -1, sgn: 0x0}, // i=171
	{rh: u128{hi: 0xbe00000000000000}, ex: -1, sgn: 0x0}, // i=172
	{rh: u128{hi: 0xbd00000000000000}, ex: -1, sgn: 0x0}, // i=173
	{rh: u128{hi: 0xbc00000000000000}, ex: -1, sgn: 0x0}, // i=174
	{rh: u128{hi: 0xba80000000000000}, ex: -1, sgn: 0x0}, // i=175
	{rh: u128{hi: 0xb980000000000000}, ex: -1, sgn: 0x0}, // i=176
	{rh: u128{hi: 0xb880000000000000}, ex: -1, sgn: 0x0}, // i=177
	{rh: u128{hi: 0xb780000000000000}, ex: -1, sgn: 0x0}, // i=178
	{rh: u128{hi: 0xb680000000000000}, ex: -1, sgn: 0x0}, // i=179
	{rh: u128{hi: 0xb580000000000000}, ex: -1, sgn: 0x0}, // i=180
	{rh: u128{hi: 0xb480000000000000}, ex: -1, sgn: 0x0}, // i=181
}

// _INVERSE_3_2[j-8128] for 8128 <= j <= 8256.
var qint_inverse32 = [129]qint{
	{rh: u128{hi: 0x8100000000000000}, ex: 0, sgn: 0x0},  // j=8128
	{rh: u128{hi: 0x80fc000000000000}, ex: 0, sgn: 0x0},  // j=8129
	{rh: u128{hi: 0x80f8000000000000}, ex: 0, sgn: 0x0},  // j=8130
	{rh: u128{hi: 0x80f4000000000000}, ex: 0, sgn: 0x0},  // j=8131
	{rh: u128{hi: 0x80f0000000000000}, ex: 0, sgn: 0x0},  // j=8132
	{rh: u128{hi: 0x80ec000000000000}, ex: 0, sgn: 0x0},  // j=8133
	{rh: u128{hi: 0x80e8000000000000}, ex: 0, sgn: 0x0},  // j=8134
	{rh: u128{hi: 0x80e4000000000000}, ex: 0, sgn: 0x0},  // j=8135
	{rh: u128{hi: 0x80e0000000000000}, ex: 0, sgn: 0x0},  // j=8136
	{rh: u128{hi: 0x80dc000000000000}, ex: 0, sgn: 0x0},  // j=8137
	{rh: u128{hi: 0x80d8000000000000}, ex: 0, sgn: 0x0},  // j=8138
	{rh: u128{hi: 0x80d4000000000000}, ex: 0, sgn: 0x0},  // j=8139
	{rh: u128{hi: 0x80d0000000000000}, ex: 0, sgn: 0x0},  // j=8140
	{rh: u128{hi: 0x80cc000000000000}, ex: 0, sgn: 0x0},  // j=8141
	{rh: u128{hi: 0x80c8000000000000}, ex: 0, sgn: 0x0},  // j=8142
	{rh: u128{hi: 0x80c4000000000000}, ex: 0, sgn: 0x0},  // j=8143
	{rh: u128{hi: 0x80c0000000000000}, ex: 0, sgn: 0x0},  // j=8144
	{rh: u128{hi: 0x80bc000000000000}, ex: 0, sgn: 0x0},  // j=8145
	{rh: u128{hi: 0x80b8000000000000}, ex: 0, sgn: 0x0},  // j=8146
	{rh: u128{hi: 0x80b4000000000000}, ex: 0, sgn: 0x0},  // j=8147
	{rh: u128{hi: 0x80b0000000000000}, ex: 0, sgn: 0x0},  // j=8148
	{rh: u128{hi: 0x80ac000000000000}, ex: 0, sgn: 0x0},  // j=8149
	{rh: u128{hi: 0x80a8000000000000}, ex: 0, sgn: 0x0},  // j=8150
	{rh: u128{hi: 0x80a4000000000000}, ex: 0, sgn: 0x0},  // j=8151
	{rh: u128{hi: 0x80a0000000000000}, ex: 0, sgn: 0x0},  // j=8152
	{rh: u128{hi: 0x809c000000000000}, ex: 0, sgn: 0x0},  // j=8153
	{rh: u128{hi: 0x8098000000000000}, ex: 0, sgn: 0x0},  // j=8154
	{rh: u128{hi: 0x8094000000000000}, ex: 0, sgn: 0x0},  // j=8155
	{rh: u128{hi: 0x8090000000000000}, ex: 0, sgn: 0x0},  // j=8156
	{rh: u128{hi: 0x808c000000000000}, ex: 0, sgn: 0x0},  // j=8157
	{rh: u128{hi: 0x8088000000000000}, ex: 0, sgn: 0x0},  // j=8158
	{rh: u128{hi: 0x8084000000000000}, ex: 0, sgn: 0x0},  // j=8159
	{rh: u128{hi: 0x8080000000000000}, ex: 0, sgn: 0x0},  // j=8160
	{rh: u128{hi: 0x807c000000000000}, ex: 0, sgn: 0x0},  // j=8161
	{rh: u128{hi: 0x8078000000000000}, ex: 0, sgn: 0x0},  // j=8162
	{rh: u128{hi: 0x8074000000000000}, ex: 0, sgn: 0x0},  // j=8163
	{rh: u128{hi: 0x8070000000000000}, ex: 0, sgn: 0x0},  // j=8164
	{rh: u128{hi: 0x806c000000000000}, ex: 0, sgn: 0x0},  // j=8165
	{rh: u128{hi: 0x8068000000000000}, ex: 0, sgn: 0x0},  // j=8166
	{rh: u128{hi: 0x8064000000000000}, ex: 0, sgn: 0x0},  // j=8167
	{rh: u128{hi: 0x8060000000000000}, ex: 0, sgn: 0x0},  // j=8168
	{rh: u128{hi: 0x805c000000000000}, ex: 0, sgn: 0x0},  // j=8169
	{rh: u128{hi: 0x8058000000000000}, ex: 0, sgn: 0x0},  // j=8170
	{rh: u128{hi: 0x8054000000000000}, ex: 0, sgn: 0x0},  // j=8171
	{rh: u128{hi: 0x8050000000000000}, ex: 0, sgn: 0x0},  // j=8172
	{rh: u128{hi: 0x804c000000000000}, ex: 0, sgn: 0x0},  // j=8173
	{rh: u128{hi: 0x8048000000000000}, ex: 0, sgn: 0x0},  // j=8174
	{rh: u128{hi: 0x8044000000000000}, ex: 0, sgn: 0x0},  // j=8175
	{rh: u128{hi: 0x8040000000000000}, ex: 0, sgn: 0x0},  // j=8176
	{rh: u128{hi: 0x803c000000000000}, ex: 0, sgn: 0x0},  // j=8177
	{rh: u128{hi: 0x8038000000000000}, ex: 0, sgn: 0x0},  // j=8178
	{rh: u128{hi: 0x8034000000000000}, ex: 0, sgn: 0x0},  // j=8179
	{rh: u128{hi: 0x8030000000000000}, ex: 0, sgn: 0x0},  // j=8180
	{rh: u128{hi: 0x802c000000000000}, ex: 0, sgn: 0x0},  // j=8181
	{rh: u128{hi: 0x8028000000000000}, ex: 0, sgn: 0x0},  // j=8182
	{rh: u128{hi: 0x8024000000000000}, ex: 0, sgn: 0x0},  // j=8183
	{rh: u128{hi: 0x8020000000000000}, ex: 0, sgn: 0x0},  // j=8184
	{rh: u128{hi: 0x801c000000000000}, ex: 0, sgn: 0x0},  // j=8185
	{rh: u128{hi: 0x8018000000000000}, ex: 0, sgn: 0x0},  // j=8186
	{rh: u128{hi: 0x8014000000000000}, ex: 0, sgn: 0x0},  // j=8187
	{rh: u128{hi: 0x8010000000000000}, ex: 0, sgn: 0x0},  // j=8188
	{rh: u128{hi: 0x800c000000000000}, ex: 0, sgn: 0x0},  // j=8189
	{rh: u128{hi: 0x8008000000000000}, ex: 0, sgn: 0x0},  // j=8190
	{rh: u128{hi: 0x8000000000000000}, ex: 0, sgn: 0x0},  // j=8191
	{rh: u128{hi: 0x8000000000000000}, ex: 0, sgn: 0x0},  // j=8192
	{rh: u128{hi: 0xfff4000000000000}, ex: -1, sgn: 0x0}, // j=8193
	{rh: u128{hi: 0xffec000000000000}, ex: -1, sgn: 0x0}, // j=8194
	{rh: u128{hi: 0xffe4000000000000}, ex: -1, sgn: 0x0}, // j=8195
	{rh: u128{hi: 0xffdc000000000000}, ex: -1, sgn: 0x0}, // j=8196
	{rh: u128{hi: 0xffd4000000000000}, ex: -1, sgn: 0x0}, // j=8197
	{rh: u128{hi: 0xffcc000000000000}, ex: -1, sgn: 0x0}, // j=8198
	{rh: u128{hi: 0xffc4000000000000}, ex: -1, sgn: 0x0}, // j=8199
	{rh: u128{hi: 0xffbc000000000000}, ex: -1, sgn: 0x0}, // j=8200
	{rh: u128{hi: 0xffb4000000000000}, ex: -1, sgn: 0x0}, // j=8201
	{rh: u128{hi: 0xffac000000000000}, ex: -1, sgn: 0x0}, // j=8202
	{rh: u128{hi: 0xffa4000000000000}, ex: -1, sgn: 0x0}, // j=8203
	{rh: u128{hi: 0xff9c000000000000}, ex: -1, sgn: 0x0}, // j=8204
	{rh: u128{hi: 0xff94000000000000}, ex: -1, sgn: 0x0}, // j=8205
	{rh: u128{hi: 0xff8c000000000000}, ex: -1, sgn: 0x0}, // j=8206
	{rh: u128{hi: 0xff84000000000000}, ex: -1, sgn: 0x0}, // j=8207
	{rh: u128{hi: 0xff7c000000000000}, ex: -1, sgn: 0x0}, // j=8208
	{rh: u128{hi: 0xff74000000000000}, ex: -1, sgn: 0x0}, // j=8209
	{rh: u128{hi: 0xff6c000000000000}, ex: -1, sgn: 0x0}, // j=8210
	{rh: u128{hi: 0xff64000000000000}, ex: -1, sgn: 0x0}, // j=8211
	{rh: u128{hi: 0xff5c000000000000}, ex: -1, sgn: 0x0}, // j=8212
	{rh: u128{hi: 0xff54000000000000}, ex: -1, sgn: 0x0}, // j=8213
	{rh: u128{hi: 0xff4c000000000000}, ex: -1, sgn: 0x0}, // j=8214
	{rh: u128{hi: 0xff44000000000000}, ex: -1, sgn: 0x0}, // j=8215
	{rh: u128{hi: 0xff3c000000000000}, ex: -1, sgn: 0x0}, // j=8216
	{rh: u128{hi: 0xff34000000000000}, ex: -1, sgn: 0x0}, // j=8217
	{rh: u128{hi: 0xff2c000000000000}, ex: -1, sgn: 0x0}, // j=8218
	{rh: u128{hi: 0xff24000000000000}, ex: -1, sgn: 0x0}, // j=8219
	{rh: u128{hi: 0xff1c000000000000}, ex: -1, sgn: 0x0}, // j=8220
	{rh: u128{hi: 0xff14000000000000}, ex: -1, sgn: 0x0}, // j=8221
	{rh: u128{hi: 0xff0c000000000000}, ex: -1, sgn: 0x0}, // j=8222
	{rh: u128{hi: 0xff04000000000000}, ex: -1, sgn: 0x0}, // j=8223
	{rh: u128{hi: 0xfefc000000000000}, ex: -1, sgn: 0x0}, // j=8224
	{rh: u128{hi: 0xfef4000000000000}, ex: -1, sgn: 0x0}, // j=8225
	{rh: u128{hi: 0xfeec000000000000}, ex: -1, sgn: 0x0}, // j=8226
	{rh: u128{hi: 0xfee4000000000000}, ex: -1, sgn: 0x0}, // j=8227
	{rh: u128{hi: 0xfedc000000000000}, ex: -1, sgn: 0x0}, // j=8228
	{rh: u128{hi: 0xfed4000000000000}, ex: -1, sgn: 0x0}, // j=8229
	{rh: u128{hi: 0xfecc000000000000}, ex: -1, sgn: 0x0}, // j=8230
	{rh: u128{hi: 0xfec4000000000000}, ex: -1, sgn: 0x0}, // j=8231
	{rh: u128{hi: 0xfebc000000000000}, ex: -1, sgn: 0x0}, // j=8232
	{rh: u128{hi: 0xfeb4000000000000}, ex: -1, sgn: 0x0}, // j=8233
	{rh: u128{hi: 0xfeac000000000000}, ex: -1, sgn: 0x0}, // j=8234
	{rh: u128{hi: 0xfea4000000000000}, ex: -1, sgn: 0x0}, // j=8235
	{rh: u128{hi: 0xfe9c000000000000}, ex: -1, sgn: 0x0}, // j=8236
	{rh: u128{hi: 0xfe98000000000000}, ex: -1, sgn: 0x0}, // j=8237
	{rh: u128{hi: 0xfe90000000000000}, ex: -1, sgn: 0x0}, // j=8238
	{rh: u128{hi: 0xfe88000000000000}, ex: -1, sgn: 0x0}, // j=8239
	{rh: u128{hi: 0xfe80000000000000}, ex: -1, sgn: 0x0}, // j=8240
	{rh: u128{hi: 0xfe78000000000000}, ex: -1, sgn: 0x0}, // j=8241
	{rh: u128{hi: 0xfe70000000000000}, ex: -1, sgn: 0x0}, // j=8242
	{rh: u128{hi: 0xfe68000000000000}, ex: -1, sgn: 0x0}, // j=8243
	{rh: u128{hi: 0xfe60000000000000}, ex: -1, sgn: 0x0}, // j=8244
	{rh: u128{hi: 0xfe58000000000000}, ex: -1, sgn: 0x0}, // j=8245
	{rh: u128{hi: 0xfe50000000000000}, ex: -1, sgn: 0x0}, // j=8246
	{rh: u128{hi: 0xfe48000000000000}, ex: -1, sgn: 0x0}, // j=8247
	{rh: u128{hi: 0xfe40000000000000}, ex: -1, sgn: 0x0}, // j=8248
	{rh: u128{hi: 0xfe38000000000000}, ex: -1, sgn: 0x0}, // j=8249
	{rh: u128{hi: 0xfe30000000000000}, ex: -1, sgn: 0x0}, // j=8250
	{rh: u128{hi: 0xfe28000000000000}, ex: -1, sgn: 0x0}, // j=8251
	{rh: u128{hi: 0xfe20000000000000}, ex: -1, sgn: 0x0}, // j=8252
	{rh: u128{hi: 0xfe18000000000000}, ex: -1, sgn: 0x0}, // j=8253
	{rh: u128{hi: 0xfe10000000000000}, ex: -1, sgn: 0x0}, // j=8254
	{rh: u128{hi: 0xfe08000000000000}, ex: -1, sgn: 0x0}, // j=8255
	{rh: u128{hi: 0xfe00000000000000}, ex: -1, sgn: 0x0}, // j=8256
}

// _LOG_INV_3_1[i-90] for 90 <= i <= 181.
var qint_logInv31 = [92]qint{
	{rh: u128{hi: 0xb1641795ce3ca97b, lo: 0x7af915300e517391}, rl: u128{hi: 0x362aee92bfa25a80, lo: 0x1646679ea2568305}, ex: -2, sgn: 0x1}, // i=90
	{rh: u128{hi: 0xabb3b8ba2ad362a4, lo: 0xd5b6506cc17a01f1}, rl: u128{hi: 0x706866327ef7c050, lo: 0x628f2d55f109eac9}, ex: -2, sgn: 0x1}, // i=91
	{rh: u128{hi: 0xa5f2fcabbbc506da, lo: 0x64ca4fb7ec323d72}, rl: u128{hi: 0xa68b0ce7a5e0a7ea, lo: 0xd6cad0f0b6c847ef}, ex: -2, sgn: 0x1}, // i=92
	{rh: u128{hi: 0xa0218434353f1de8, lo: 0x6093efa632530ac8}, rl: u128{hi: 0x304fb3b2345b41a9, lo: 0xe440d92b32eac488}, ex: -2, sgn: 0x1}, // i=93
	{rh: u128{hi: 0x9bb93315fec2d792, lo: 0xa7589fba0865790d}, rl: u128{hi: 0x82b75e91fcdfa14e, lo: 0x98d12c3138e33333}, ex: -2, sgn: 0x1}, // i=94
	{rh: u128{hi: 0x95c981d5c4e924ed, lo: 0x29404f5aa577d6b1}, rl: u128{hi: 0xba0ea3f2ae1e1d07, lo: 0x758e4ab7f718ea9f}, ex: -2, sgn: 0x1}, // i=95
	{rh: u128{hi: 0x914a0fde7bcb2d12, lo: 0x1429ed3aea197a5d}, rl: u128{hi: 0x355a6f4f0ec5ce8f, lo: 0xc4eca5fff76cbf20}, ex: -2, sgn: 0x1}, // i=96
	{rh: u128{hi: 0x8b3ae55d5d30701c, lo: 0xe63eab883717047e}, rl: u128{hi: 0xcfa09487833ea69, lo: 0x8791b8732b281e2f}, ex: -2, sgn: 0x1},  // i=97
	{rh: u128{hi: 0x86a35abcd5ba5903, lo: 0xec81c3cbd925cccf}, rl: u128{hi: 0x6a2f869f2c41ea0a, lo: 0x261913d1bbc49faf}, ex: -2, sgn: 0x1}, // i=98
	{rh: u128{hi: 0x8073622d6a80e634, lo: 0x6a97009015316070}, rl: u128{hi: 0x9f1d0d49f7cf8122, lo: 0xc0baf08f2dd617cf}, ex: -2, sgn: 0x1}, // i=99
	{rh: u128{hi: 0xf7856e5ee2c9b290, lo: 0xc6f2a1b84190a7d6}, rl: u128{hi: 0x94261a0e91f0e8f2, lo: 0x960d286867d7da8d}, ex: -3, sgn: 0x1}, // i=100
	{rh: u128{hi: 0xee0de5055f63eb06, lo: 0x98a33316df83ba56}, rl: u128{hi: 0xa28f0225cea42f20, lo: 0xc8c87785c07b059d}, ex: -3, sgn: 0x1}, // i=101
	{rh: u128{hi: 0xe47fbe3cd4d10d61, lo: 0x2ec0f797fdcd1257}, rl: u128{hi: 0x1d97a9d046b706c5, lo: 0xc3c4cfd592ff1d1b}, ex: -3, sgn: 0x1}, // i=102
	{rh: u128{hi: 0xdada8cf47dad2374, lo: 0x4ffb833c3409ee78}, rl: u128{hi: 0x3713df786be7d79f, lo: 0xdfdccbdb9cc5e4fc}, ex: -3, sgn: 0x1}, // i=103
	{rh: u128{hi: 0xd11de0ff15ab18c9, lo: 0xb88d83d4cc613f1f}, rl: u128{hi: 0x8db36c5996f30e02, lo: 0x67caaac70b1e203f}, ex: -3, sgn: 0x1}, // i=104
	{rh: u128{hi: 0xc74946f4436a0552, lo: 0xc4f5cb531201c0d0}, rl: u128{hi: 0xe377c62941756dda, lo: 0xbf31ff26e7952aa7}, ex: -3, sgn: 0x1}, // i=105
	{rh: u128{hi: 0xbd5c481086c848df, lo: 0x1b596b503040323f}, rl: u128{hi: 0xf0a4a6c408595abb, lo: 0x18b2e81de5a7413d}, ex: -3, sgn: 0x1}, // i=106
	{rh: u128{hi: 0xb3566a13956a86f6, lo: 0xff1b1e1574d9fd53}, rl: u128{hi: 0xd790e4993973cb21, lo: 0xb570c1978023c83}, ex: -3, sgn: 0x1},  // i=107
	{rh: u128{hi: 0xa9372f1d0da1bd17, lo: 0x200eb71e58cd36de}, rl: u128{hi: 0x631daa222aa1cc5e, lo: 0xc53df36a99bd161e}, ex: -3, sgn: 0x1}, // i=108
	{rh: u128{hi: 0x9efe158766314e54, lo: 0xc571827efe892fc4}, rl: u128{hi: 0x5fb87ab4717a500, lo: 0x73890974d65b5cfd}, ex: -3, sgn: 0x1},  // i=109
	{rh: u128{hi: 0x981eb8c723fe97f4, lo: 0xa31c134fb702d431}, rl: u128{hi: 0xa1267633d7a950a6, lo: 0xf1d435478be2e98d}, ex: -3, sgn: 0x1}, // i=110
	{rh: u128{hi: 0x8db956a97b3d0148, lo: 0x3023472cd739f9de}, rl: u128{hi: 0x3f642654cbb04a9b, lo: 0x501b839196278b37}, ex: -3, sgn: 0x1}, // i=111
	{rh: u128{hi: 0x8338a89652cb7150, lo: 0xc647eb86498c2ce1}, rl: u128{hi: 0x6fdaaacd24ed99fc, lo: 0x73619b3ac0a2580e}, ex: -3, sgn: 0x1}, // i=112
	{rh: u128{hi: 0xf85186008b15330b, lo: 0xe64b8b775997898d}, rl: u128{hi: 0x3474d3375b525967, lo: 0x1851f0a96f698496}, ex: -4, sgn: 0x1}, // i=113
	{rh: u128{hi: 0xe2f2a47ade3a18ae, lo: 0xb0bf7c0b0d8bb4ec}, rl: u128{hi: 0xb357c6e1bb965608, lo: 0xb1f3fb65de3326ac}, ex: -4, sgn: 0x1}, // i=114
	{rh: u128{hi: 0xd49369d256ab1b28, lo: 0x5e9154e1d5263cd4}, rl: u128{hi: 0xfb3f11769cc680ef, lo: 0x5588fd21488d3117}, ex: -4, sgn: 0x1}, // i=115
	{rh: u128{hi: 0xbed3b36bd8966422, lo: 0x240644d7d9ed08ae}, rl: u128{hi: 0x8bd331e0f0163a57, lo: 0xad0c8b665d0ba662}, ex: -4, sgn: 0x1}, // i=116
	{rh: u128{hi: 0xb032c549ba861d8e, lo: 0xf74e27bc92ce336a}, rl: u128{hi: 0x476c441f8cbfb247, lo: 0xb421b4cceddb6dec}, ex: -4, sgn: 0x1}, // i=117
	{rh: u128{hi: 0xa176e5f5323781dd, lo: 0xd4f935996c92e8cb}, rl: u128{hi: 0xb1ed0cd9e5eb16c4, lo: 0xd070037b7a65dbb6}, ex: -4, sgn: 0x1}, // i=118
	{rh: u128{hi: 0x8b29b7751bd70743, lo: 0x12e0b9ee992f236d}, rl: u128{hi: 0x21482d3342d35569, lo: 0xbf365c4132567724}, ex: -4, sgn: 0x1}, // i=119
	{rh: u128{hi: 0xf85186008b15330b, lo: 0xe64b8b775997898d}, rl: u128{hi: 0x3474d3375b525967, lo: 0x1851f0a96f698496}, ex: -5, sgn: 0x1}, // i=120
	{rh: u128{hi: 0xda16eb88cb8df614, lo: 0x68a63ecfb66e94ab}, rl: u128{hi: 0xce26340fc53dc9e7, lo: 0x7778bea9e4485112}, ex: -5, sgn: 0x1}, // i=121
	{rh: u128{hi: 0xac52dd7e4726a463, lo: 0x547a963a91bb3012}, rl: u128{hi: 0x6146c24c8704d774, lo: 0x9181c8e24fdd9bf3}, ex: -5, sgn: 0x1}, // i=122
	{rh: u128{hi: 0x8d86cc491ecbfe16, lo: 0x51776453b7e8254d}, rl: u128{hi: 0x1fe3399d400c4228, lo: 0x939ae69b03a586bc}, ex: -5, sgn: 0x1}, // i=123
	{rh: u128{hi: 0xdcfe013d7c8cbfde, lo: 0xa32dbac46f30cffe}, rl: u128{hi: 0xda998fa29b9bb98b, lo: 0x121d35ae45b4e2e1}, ex: -6, sgn: 0x1}, // i=124
	{rh: u128{hi: 0x9e75221a352ba779, lo: 0xa52b7ea62f2198d0}, rl: u128{hi: 0x797189a4ceffb772, lo: 0x67b1205aea8ed5f1}, ex: -6, sgn: 0x1}, // i=125
	{rh: u128{hi: 0xbee23afc0853b6e9, lo: 0x289782c20df350a1}, rl: u128{hi: 0x4943001d3f0647d1, lo: 0x907db46b91a9be11}, ex: -7, sgn: 0x1}, // i=126
	{rh: u128{hi: 0x0, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 255, sgn: 0x1},                                                            // i=127
	{rh: u128{hi: 0x0, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 255, sgn: 0x1},                                                            // i=128
	{rh: u128{hi: 0xc122451c45155104, lo: 0xb16137f09a002b3c}, rl: u128{hi: 0x114425f06f494d45, lo: 0xe2fa6c6fbca3a43a}, ex: -7, sgn: 0x0}, // i=129
	{rh: u128{hi: 0xa195492cc06604e6, lo: 0x4a18dff7cdb4ae5c}, rl: u128{hi: 0x1b120e15ca3dceb7, lo: 0x62148cc46c40db43}, ex: -6, sgn: 0x0}, // i=130
	{rh: u128{hi: 0xe31e9760a5578c63, lo: 0xf9eb2f284f31c35c}, rl: u128{hi: 0x739276a47bc0067f, lo: 0x13d3be097b445a02}, ex: -6, sgn: 0x0}, // i=131
	{rh: u128{hi: 0x8a4f1f2002d46756, lo: 0x5be970314148c644}, rl: u128{hi: 0xd7177b23dafc1e78, lo: 0x62496477de5b9b70}, ex: -5, sgn: 0x0}, // i=132
	{rh: u128{hi: 0xab8ae2601e777722, lo: 0x3b89d7f254f8d4d}, rl: u128{hi: 0x7fea49aded4406bd, lo: 0xbd68cbc383b2b959}, ex: -5, sgn: 0x0},  // i=133
	{rh: u128{hi: 0xcd0c3dab9ef3dd1b, lo: 0x13b26f298aa357c8}, rl: u128{hi: 0x307b8ee396d79ef6, lo: 0x801ddc72263552e3}, ex: -5, sgn: 0x0}, // i=134
	{rh: u128{hi: 0xe65b9e6eed965c36, lo: 0xe09f5fe2058d6005}, rl: u128{hi: 0xb58f9a65c1043b41, lo: 0xe2faca238c300fa9}, ex: -5, sgn: 0x0}, // i=135
	{rh: u128{hi: 0x842cc5acf1d03445, lo: 0x1fecdfa819b96097}, rl: u128{hi: 0xe362c7f8dd18e5cb, lo: 0x2c885ebb0a67bc24}, ex: -4, sgn: 0x0}, // i=136
	{rh: u128{hi: 0x9103dae3c2a4ec67, lo: 0xe0863df62ab56719}, rl: u128{hi: 0xe0c7d4d12db021b8, lo: 0x55776e4da79f922a}, ex: -4, sgn: 0x0}, // i=137
	{rh: u128{hi: 0xa242f01edefd6a37, lo: 0x469355b78dc796e2}, rl: u128{hi: 0xb3c575a2031956ec, lo: 0x395fd54d8695b022}, ex: -4, sgn: 0x0}, // i=138
	{rh: u128{hi: 0xaf4ad26cbc8e5be7, lo: 0xe8b8b88a14ff0cd}, rl: u128{hi: 0x9ad6b7f2deaa8ae6, lo: 0x47e37e4affafd5a1}, ex: -4, sgn: 0x0},  // i=139
	{rh: u128{hi: 0xc0cbf17a071f80dc, lo: 0xf96ffdf76a147ccc}, rl: u128{hi: 0x3700761ca4fb5278, lo: 0xf6961709acabf991}, ex: -4, sgn: 0x0}, // i=140
	{rh: u128{hi: 0xce06196a692a41fb, lo: 0xbe3ccc15326765f}, rl: u128{hi: 0x733187c6d6f39bb8, lo: 0xe3f54edc6e2e0350}, ex: -4, sgn: 0x0},  // i=141
	{rh: u128{hi: 0xdb56446d6ad8deff, lo: 0xa8112e35a60e6374}, rl: u128{hi: 0xdd62571dda9ce602, lo: 0xe44b58c81d361f18}, ex: -4, sgn: 0x0}, // i=142
	{rh: u128{hi: 0xe8bcbc410c9b219d, lo: 0xaf7df76ad29e5b5f}, rl: u128{hi: 0xe6a09f8913389334, lo: 0x7de7a2535752b786}, ex: -4, sgn: 0x0}, // i=143
	{rh: u128{hi: 0xf639cc185088fe5d, lo: 0x4066e87f2c0f733f}, rl: u128{hi: 0x8296a39b87519924, lo: 0x5a18333a98b0adbc}, ex: -4, sgn: 0x0}, // i=144
	{rh: u128{hi: 0x842cc5acf1d03445, lo: 0x1fecdfa819b96097}, rl: u128{hi: 0xe362c7f8dd18e5cb, lo: 0x2c885ebb0a67bc24}, ex: -3, sgn: 0x0}, // i=145
	{rh: u128{hi: 0x8b064012593d85a5, lo: 0x52013c7a80ad089b}, rl: u128{hi: 0x42ada32f6b02af2d, lo: 0x88cfab3b8ffc09bc}, ex: -3, sgn: 0x0}, // i=146
	{rh: u128{hi: 0x91eb89524e100d23, lo: 0x8fd3df5c52d67e7b}, rl: u128{hi: 0x2024f18ebc9b8af6, lo: 0x81f936979eefae26}, ex: -3, sgn: 0x0}, // i=147
	{rh: u128{hi: 0x98dcca69d27c263b, lo: 0x8e94203f336fc8c4}, rl: u128{hi: 0xcfe4e777e9932f10, lo: 0x9ed7ba1820b6ff5}, ex: -3, sgn: 0x0},  // i=148
	{rh: u128{hi: 0x9fda2d2cc9465c4f, lo: 0x32b9565f5355181}, rl: u128{hi: 0xdc751798a72b3dc9, lo: 0x56eca518e7d2fe44}, ex: -3, sgn: 0x0},  // i=149
	{rh: u128{hi: 0xa6e3dc4bde0e3cdb, lo: 0x570ff874170d2a8}, rl: u128{hi: 0xc7be23c834886156, lo: 0xbd706a5a2627f5aa}, ex: -3, sgn: 0x0},  // i=150
	{rh: u128{hi: 0xab9be6480c66ea9e, lo: 0x9ae21fd871b8d27c}, rl: u128{hi: 0x7851f4e516e5c9bf, lo: 0xc1c5a79f56e96b76}, ex: -3, sgn: 0x0}, // i=151
	{rh: u128{hi: 0xb2ba75f46099cf8b, lo: 0x2c3c2e77904afa78}, rl: u128{hi: 0x77fa400e7e689a3, lo: 0x30a5f043d61bad59}, ex: -3, sgn: 0x0},  // i=152
	{rh: u128{hi: 0xb9e5c83a7e8a655b, lo: 0xcbffe9661fe72421}, rl: u128{hi: 0x2096b17331fac5dc, lo: 0x7775b110db2591bd}, ex: -3, sgn: 0x0}, // i=153
	{rh: u128{hi: 0xc11e0b2a8d1e0ddb, lo: 0x9a631e830fd30903}, rl: u128{hi: 0xd59edb68f6b3f63b, lo: 0x9ede162ed215bb6b}, ex: -3, sgn: 0x0}, // i=154
	{rh: u128{hi: 0xc8636dcfe5e6ca0a, lo: 0x88e72835b3292d4f}, rl: u128{hi: 0xd07fb98b088395ee, lo: 0x10b2726db3c15971}, ex: -3, sgn: 0x0}, // i=155
	{rh: u128{hi: 0xcd43bc6f5d51c3e8, lo: 0xfbfb0e3f0fd23074}, rl: u128{hi: 0x435c6598be364fab, lo: 0x938d2827ce902e72}, ex: -3, sgn: 0x0}, // i=156
	{rh: u128{hi: 0xd49f69e456cf1b79, lo: 0x5f53bd2e406e66e7}, rl: u128{hi: 0x7188af8f4f45b9ee, lo: 0x7ec0d7bfb6b65f0d}, ex: -3, sgn: 0x0}, // i=157
	{rh: u128{hi: 0xdc08b985c11e9068, lo: 0x3b9cd767c3b1ac52}, rl: u128{hi: 0x81fdd139ee15996c, lo: 0xdf9da9ae69110ecb}, ex: -3, sgn: 0x0}, // i=158
	{rh: u128{hi: 0xe1014558bfcda3e2, lo: 0x35470a74be1230ec}, rl: u128{hi: 0x7ea4f73313d9cef6, lo: 0x7a6dd1127f07bf9a}, ex: -3, sgn: 0x0}, // i=159
	{rh: u128{hi: 0xe881bf932af3dac0, lo: 0xc524848e3443e03f}, rl: u128{hi: 0xc22bd8fede6ee351, lo: 0x93f48308bc589a07}, ex: -3, sgn: 0x0}, // i=160
	{rh: u128{hi: 0xed89ed86a44a01aa, lo: 0x11d49f96cb88317a}, rl: u128{hi: 0xb09cac07eab378a8, lo: 0xe6342851611cc8be}, ex: -3, sgn: 0x0}, // i=161
	{rh: u128{hi: 0xf52224f82557a459, lo: 0x8dcca8d7f17fa2a9}, rl: u128{hi: 0x330d7e7fe8c1c62a, lo: 0x18d25c613e0e9a6d}, ex: -3, sgn: 0x0}, // i=162
	{rh: u128{hi: 0xfa3a589a6f9146d8, lo: 0x388212895529a6fa}, rl: u128{hi: 0x937d820ed16d615e, lo: 0x6bf1e0ae92585a10}, ex: -3, sgn: 0x0}, // i=163
	{rh: u128{hi: 0x80f572b1363487b9, lo: 0xf5bd0b5b3479d5f4}, rl: u128{hi: 0x501b8b4a63fd6f67, lo: 0x6e9f54a7361289b3}, ex: -2, sgn: 0x0}, // i=164
	{rh: u128{hi: 0x8389c3026ac3139b, lo: 0x62dda9d2270fa1f4}, rl: u128{hi: 0x29aec44c9ebb0731, lo: 0xee2b9479c54b01fb}, ex: -2, sgn: 0x0}, // i=165
	{rh: u128{hi: 0x86216b3b0b17188b, lo: 0x163ceae88f720f1d}, rl: u128{hi: 0x9a8ffa0ca490b651, lo: 0x815baea454ee87ca}, ex: -2, sgn: 0x0}, // i=166
	{rh: u128{hi: 0x8a0b3f79b3bc180f, lo: 0x49b55ea7d3730d7}, rl: u128{hi: 0x1f95d048ae9871b6, lo: 0xb7eb0007a2dfe5c0}, ex: -2, sgn: 0x0},  // i=167
	{rh: u128{hi: 0x8cab69dcde17d2f7, lo: 0x3ad1aa142b94f169}, rl: u128{hi: 0x82d7e38d0ce7657c, lo: 0x800bbe6769b633e0}, ex: -2, sgn: 0x0}, // i=168
	{rh: u128{hi: 0x8f4f0b3c44cfa2a2, lo: 0x586e9343c9cfdbac}, rl: u128{hi: 0x1fee2e686760d584, lo: 0xc0243088b56a6c0f}, ex: -2, sgn: 0x0}, // i=169
	{rh: u128{hi: 0x934b1089a6dc93c1, lo: 0xdf5bb3b60554e151}, rl: u128{hi: 0x87a486e65aa1bcd5, lo: 0xad047f998c197d96}, ex: -2, sgn: 0x0}, // i=170
	{rh: u128{hi: 0x95f783e6e49a9cfa, lo: 0x4a5004f3ef063312}, rl: u128{hi: 0xcac9f0589aff46a5, lo: 0x3b2136f4975a446e}, ex: -2, sgn: 0x0}, // i=171
	{rh: u128{hi: 0x98a78f0e9ae71d85, lo: 0x2cdec34784707839}, rl: u128{hi: 0x4861cab8c5ee1c94, lo: 0xb0ddc91e9b86138f}, ex: -2, sgn: 0x0}, // i=172
	{rh: u128{hi: 0x9b5b3bb5f088b766, lo: 0xd878bbe3d392be25}, rl: u128{hi: 0x24f04843d0f8f41, lo: 0xd27746bfed0adcfe}, ex: -2, sgn: 0x0},  // i=173
	{rh: u128{hi: 0x9e1293b9998c1daa, lo: 0x5b035eae273a855e}, rl: u128{hi: 0xf58182e4db06261c, lo: 0x73db477d896b83f5}, ex: -2, sgn: 0x0}, // i=174
	{rh: u128{hi: 0xa22c8f029cfa45a9, lo: 0xdb5b709e0b69e773}, rl: u128{hi: 0x5e171935b5381c36, lo: 0x930e7dec83978f45}, ex: -2, sgn: 0x0}, // i=175
	{rh: u128{hi: 0xa4ed3f9de620f666, lo: 0x9b5e973353638c10}, rl: u128{hi: 0xd81763d28db5c039, lo: 0xaef301c1c91f3649}, ex: -2, sgn: 0x0}, // i=176
	{rh: u128{hi: 0xa7b1bf5dd4c07d4e, lo: 0x699db68db75e9a7e}, rl: u128{hi: 0x8e98852150ea76b5, lo: 0x2d4a158846053fd7}, ex: -2, sgn: 0x0}, // i=177
	{rh: u128{hi: 0xaa7a18dbdf0d44aa, lo: 0x604884a8dd76d08a}, rl: u128{hi: 0x6c40e044972eeeb2, lo: 0x8d4e70541a83bec5}, ex: -2, sgn: 0x0}, // i=178
	{rh: u128{hi: 0xad4656ddf6fd070c, lo: 0x9ea10260fe452ba2}, rl: u128{hi: 0x59b0b64abac9cb07, lo: 0x30a999bf35a66756}, ex: -2, sgn: 0x0}, // i=179
	{rh: u128{hi: 0xb0168457848f5f48, lo: 0xbb6f9fb246068d52}, rl: u128{hi: 0x3e567a3312c2443d, lo: 0xe963d8ddfd9f7f8b}, ex: -2, sgn: 0x0}, // i=180
	{rh: u128{hi: 0xb2eaac6a67005513, lo: 0xf4b716f6fec8156b}, rl: u128{hi: 0x2c74b8f4ed61d394, lo: 0x1166335bb2b54fe0}, ex: -2, sgn: 0x0}, // i=181
}

// _LOG_INV_3_2[j-8128] for 8128 <= j <= 8256.
var qint_logInv32 = [129]qint{
	{rh: u128{hi: 0xff015358833c47e1, lo: 0xbb481c8ee1416959}, rl: u128{hi: 0xed961f7cd039d43b, lo: 0x3813c435abc461e9}, ex: -8, sgn: 0x1},  // j=8128
	{rh: u128{hi: 0xfb0933b732572a6d, lo: 0x214cca3dd1d4796a}, rl: u128{hi: 0x63275973180916, lo: 0xce33d61e9d12b379}, ex: -8, sgn: 0x1},    // j=8129
	{rh: u128{hi: 0xf710f492711d9d26, lo: 0xfbc7b38b17b2019}, rl: u128{hi: 0x53eb4b80e74f4d9f, lo: 0xec0f1ece69a0881}, ex: -8, sgn: 0x1},    // j=8130
	{rh: u128{hi: 0xf31895e84b1a6be6, lo: 0xb76782b9e88c84cb}, rl: u128{hi: 0x3765e2cb07bc7842, lo: 0x1b2970050550b17b}, ex: -8, sgn: 0x1},  // j=8131
	{rh: u128{hi: 0xef2017b6cba9cf9a, lo: 0x2dc85881664025b4}, rl: u128{hi: 0xce96efdd54fdcc41, lo: 0xc953aa9864a2c806}, ex: -8, sgn: 0x1},  // j=8132
	{rh: u128{hi: 0xeb2779fbfdf96874, lo: 0xce4ab4e678d0ed03}, rl: u128{hi: 0x7c9ecdfd8f89db96, lo: 0xa637f86e778c350c}, ex: -8, sgn: 0x1},  // j=8133
	{rh: u128{hi: 0xe72ebcb5ed08382b, lo: 0xb60585f4c4bb6062}, rl: u128{hi: 0x1caec15031f4dc54, lo: 0x197d0a42fdccbac4}, ex: -8, sgn: 0x1},  // j=8134
	{rh: u128{hi: 0xe335dfe2a3a69c2b, lo: 0x59bcffe9d5650564}, rl: u128{hi: 0x50c342f5fce295a8, lo: 0xac842dc0defcda11}, ex: -8, sgn: 0x1},  // j=8135
	{rh: u128{hi: 0xdf3ce3802c7647cd, lo: 0x3602021fa93b1e18}, rl: u128{hi: 0x4f178f6a8fbb9ca5, lo: 0x4f07c79076670299}, ex: -8, sgn: 0x1},  // j=8136
	{rh: u128{hi: 0xdb43c78c91ea3e8c, lo: 0x9944002534d09b3d}, rl: u128{hi: 0x2354c6de776e85ab, lo: 0x7bfb018bb7288d07}, ex: -8, sgn: 0x1},  // j=8137
	{rh: u128{hi: 0xd74a8c05de46ce3a, lo: 0x87aa95782311a277}, rl: u128{hi: 0x2ba2456733804a75, lo: 0x33512ca3a3f6fe2b}, ex: -8, sgn: 0x1},  // j=8138
	{rh: u128{hi: 0xd35130ea1ba18930, lo: 0xb88be10313a1303c}, rl: u128{hi: 0xc17153c5ab3b0225, lo: 0xe1f11ff3205d196e}, ex: -8, sgn: 0x1},  // j=8139
	{rh: u128{hi: 0xcf57b63753e14083, lo: 0xad54bc31433dddba}, rl: u128{hi: 0x3d675807b776c8c3, lo: 0x50075ac879e03385}, ex: -8, sgn: 0x1},  // j=8140
	{rh: u128{hi: 0xcb5e1beb90bdfe33, lo: 0xe1b7d813e3f825e0}, rl: u128{hi: 0xd24faf76303783f0, lo: 0x55ff6c2398186fbe}, ex: -8, sgn: 0x1},  // j=8141
	{rh: u128{hi: 0xc7646204dbc0ff5e, lo: 0x14f8c1be7370f218}, rl: u128{hi: 0xb165fd239443b62c, lo: 0x237e837cc1f0bdfb}, ex: -8, sgn: 0x1},  // j=8142
	{rh: u128{hi: 0xc36a88813e44ae6a, lo: 0xac27c5a6139cd30c}, rl: u128{hi: 0x3e814a96bc97e05e, lo: 0xa2417a23566b2cd7}, ex: -8, sgn: 0x1},  // j=8143
	{rh: u128{hi: 0xbf708f5ec1749d3c, lo: 0x2d23a0744e00f594}, rl: u128{hi: 0x68f9c68b2e5248, lo: 0x1d701478d6f6c2b6}, ex: -8, sgn: 0x1},    // j=8144
	{rh: u128{hi: 0xbb76769b6e4d7f5c, lo: 0xd235e25fb9644c30}, rl: u128{hi: 0x869c4dd8468b27de, lo: 0x605b72cc1d8025bc}, ex: -8, sgn: 0x1},  // j=8145
	{rh: u128{hi: 0xb77c3e354d9d242b, lo: 0x361ee0bcb5db0449}, rl: u128{hi: 0x567cab7f031b369, lo: 0xd9bec487ee14afeb}, ex: -8, sgn: 0x1},   // j=8146
	{rh: u128{hi: 0xb381e62a68027106, lo: 0x18660815da3d7962}, rl: u128{hi: 0xd14621e31d9f0de1, lo: 0x8fbb93f3b4e5b10e}, ex: -8, sgn: 0x1},  // j=8147
	{rh: u128{hi: 0xaf876e78c5ed5b77, lo: 0x39c357b6bfdf81b4}, rl: u128{hi: 0xf2591df10cea40d0, lo: 0x730872806a501e6e}, ex: -8, sgn: 0x1},  // j=8148
	{rh: u128{hi: 0xab8cd71e6f9ee35d, lo: 0x5076c62c951204f5}, rl: u128{hi: 0xb058f99c8186daa4, lo: 0xae0d7dcbc2a675ab}, ex: -8, sgn: 0x1},  // j=8149
	{rh: u128{hi: 0xa79220196d290d15, lo: 0x146244d643f7fa2a}, rl: u128{hi: 0x90fee0b93d40db31, lo: 0xe67bce480f351d7b}, ex: -8, sgn: 0x1},  // j=8150
	{rh: u128{hi: 0xa3974967c66edba1, lo: 0x62bb0f3208d9a1ba}, rl: u128{hi: 0xcdd5aab43dfdb463, lo: 0x9338ef1dac85e113}, ex: -8, sgn: 0x1},  // j=8151
	{rh: u128{hi: 0x9f9c530783244ad2, lo: 0x7926e92808bd580c}, rl: u128{hi: 0x9a874314df180c72, lo: 0x2272c79abfdb422c}, ex: -8, sgn: 0x1},  // j=8152
	{rh: u128{hi: 0x9ba13cf6aace496c, lo: 0x4819e620d5fcc067}, rl: u128{hi: 0x9066b677760637d4, lo: 0x308f6e39ffa6ca4c}, ex: -8, sgn: 0x1},  // j=8153
	{rh: u128{hi: 0x97a6073344c2b34b, lo: 0xdc494943d427214e}, rl: u128{hi: 0x423f0610339ed04b, lo: 0x185c41879a1a0e44}, ex: -8, sgn: 0x1},  // j=8154
	{rh: u128{hi: 0x93aab1bb58284b8b, lo: 0xdf0805c4161e404b}, rl: u128{hi: 0xb467a7c6839cc262, lo: 0x831c3f31eb48d551}, ex: -8, sgn: 0x1},  // j=8155
	{rh: u128{hi: 0x8faf3c8cebf6b6a8, lo: 0x2d615caaa0514c3b}, rl: u128{hi: 0xf729c68cd270f129, lo: 0xaab9342f19cba76c}, ex: -8, sgn: 0x1},  // j=8156
	{rh: u128{hi: 0x8bb3a7a606f674a0, lo: 0x85c60c12eca0aedb}, rl: u128{hi: 0xa3fb0e5c1d39e0e8, lo: 0x1dca7781b6e7202f}, ex: -8, sgn: 0x1},  // j=8157
	{rh: u128{hi: 0x87b7f304afc0db1a, lo: 0x4c207a522524f8de}, rl: u128{hi: 0x3d54277ac7f378a6, lo: 0xa5d1bbca5392d277}, ex: -8, sgn: 0x1},  // j=8158
	{rh: u128{hi: 0x83bc1ea6ecc00f81, lo: 0x64243e02c6215a4e}, rl: u128{hi: 0xb38c33565546e35c, lo: 0x19646b6a5fd02489}, ex: -8, sgn: 0x1},  // j=8159
	{rh: u128{hi: 0xff805515885e0250, lo: 0x435ab4da6a5bb48c}, rl: u128{hi: 0xcd29dd6d72582491, lo: 0xba6e335a1a33227f}, ex: -9, sgn: 0x1},  // j=8160
	{rh: u128{hi: 0xf7882d5c7832c6cc, lo: 0x9e06fc84b6ea5e24}, rl: u128{hi: 0x699801dab452e328, lo: 0x96dc3d1e75ba8032}, ex: -9, sgn: 0x1},  // j=8161
	{rh: u128{hi: 0xef8fc61eb4b74f6e, lo: 0x91ab122ee427cfb4}, rl: u128{hi: 0x8862e24ccd48f678, lo: 0x95fa76270a5d0366}, ex: -9, sgn: 0x1},  // j=8162
	{rh: u128{hi: 0xe7971f584945efae, lo: 0x5f832513e3211642}, rl: u128{hi: 0xa65998dde4dd76e0, lo: 0xbbb102dc658c60}, ex: -9, sgn: 0x1},    // j=8163
	{rh: u128{hi: 0xdf9e390540da5fbe, lo: 0x5e7b48cfeeb85aa7}, rl: u128{hi: 0xbcaca74cb74df3d2, lo: 0x55bfb0c4fdd76008}, ex: -9, sgn: 0x1},  // j=8164
	{rh: u128{hi: 0xd7a51321a611b0c1, lo: 0xb36a9f58eb4ccd07}, rl: u128{hi: 0x8770a2e82b32cf54, lo: 0xc9fdca283fb5d971}, ex: -9, sgn: 0x1},  // j=8165
	{rh: u128{hi: 0xcfabada9832a4101, lo: 0x3360751e43c7af35}, rl: u128{hi: 0x5d10db5217ec2ab8, lo: 0xc60248447782dce7}, ex: -9, sgn: 0x1},  // j=8166
	{rh: u128{hi: 0xc7b20898e203b01e, lo: 0x6fab78aca91193cb}, rl: u128{hi: 0x5e4d97ba155a9de6, lo: 0xcdd79f978d1afd7b}, ex: -9, sgn: 0x1},  // j=8167
	{rh: u128{hi: 0xbfb823ebcc1ed344, lo: 0xeb432409cffdad8d}, rl: u128{hi: 0x568dc2013b32ced6, lo: 0x72b53615be59209e}, ex: -9, sgn: 0x1},  // j=8168
	{rh: u128{hi: 0xb7bdff9e4a9da959, lo: 0x793b5acf3a336461}, rl: u128{hi: 0x9cffddada1c113a2, lo: 0xb54d414e644993a8}, ex: -9, sgn: 0x1},  // j=8169
	{rh: u128{hi: 0xafc39bac66434f27, lo: 0xc3ea2cd93f316b33}, rl: u128{hi: 0xbfcaabcf0318ef95, lo: 0x85a480f694e7b857}, ex: -9, sgn: 0x1},  // j=8170
	{rh: u128{hi: 0xa7c8f8122773f38d, lo: 0xfc679a28e9d9f212}, rl: u128{hi: 0x487785d971aec0af, lo: 0x61cbdae5b7255821}, ex: -9, sgn: 0x1},  // j=8171
	{rh: u128{hi: 0x9fce14cb9634cba6, lo: 0xb20f215bd3b58c60}, rl: u128{hi: 0xd8ba6eedf272eeb0, lo: 0x574dfcf4f87b33e8}, ex: -9, sgn: 0x1},  // j=8172
	{rh: u128{hi: 0x97d2f1d4ba2c06f0, lo: 0xd1aacedcefe9d376}, rl: u128{hi: 0xb21c7fe4cdbc5967, lo: 0xd35c35c4241c3714}, ex: -9, sgn: 0x1},  // j=8173
	{rh: u128{hi: 0x8fd78f299aa0c375, lo: 0xcbef6fac33691e95}, rl: u128{hi: 0x466fab846a1e3e70, lo: 0xef6ef4000ffc2f4b}, ex: -9, sgn: 0x1},  // j=8174
	{rh: u128{hi: 0x87dbecc63e7b01ed, lo: 0xe2f1775134c8da75}, rl: u128{hi: 0x134f09715ee9c6cf, lo: 0x48be7593379645aa}, ex: -9, sgn: 0x1},  // j=8175
	{rh: u128{hi: 0xffc0154d588733c5, lo: 0x3c742a7c76356395}, rl: u128{hi: 0xb1d845d134023d8e, lo: 0x66ad982559cdd0ce}, ex: -10, sgn: 0x1}, // j=8176
	{rh: u128{hi: 0xefc7d18dd4485b9e, lo: 0xca47c52b7d7ffce2}, rl: u128{hi: 0x13c8ea71e3d8fe30, lo: 0x8edd8e108ea7f135}, ex: -10, sgn: 0x1}, // j=8177
	{rh: u128{hi: 0xdfcf0e45fbce3e80, lo: 0x7e4cfbd830393b87}, rl: u128{hi: 0x83304a61505642d8, lo: 0xceeccccf5069ebf8}, ex: -10, sgn: 0x1}, // j=8178
	{rh: u128{hi: 0xcfd5cb6dd9ef05dd, lo: 0x7370ae83f9e72748}, rl: u128{hi: 0x140f4a016e0c0d28, lo: 0x5aea5efc41fa18fd}, ex: -10, sgn: 0x1}, // j=8179
	{rh: u128{hi: 0xbfdc08fd78c229b9, lo: 0xe6dbb624f9739781}, rl: u128{hi: 0xbbd85b81581c98f8, lo: 0xe1340de77cd6a600}, ex: -10, sgn: 0x1}, // j=8180
	{rh: u128{hi: 0xafe1c6ece1a058dd, lo: 0x97fa2fd0c9dc723d}, rl: u128{hi: 0x998985ef1e4636e0, lo: 0x306c5597c846f0b9}, ex: -10, sgn: 0x1}, // j=8181
	{rh: u128{hi: 0x9fe705341d236102, lo: 0x7199cd06ae5d39b3}, rl: u128{hi: 0x67da60b1a110ff9, lo: 0x14c940c27f248ced}, ex: -10, sgn: 0x1},  // j=8182
	{rh: u128{hi: 0x8febc3cb332616ff, lo: 0x7b6d1248c3e1fd3f}, rl: u128{hi: 0xd8ceb8a313143c9c, lo: 0xe1449e20d24508b2}, ex: -10, sgn: 0x1}, // j=8183
	{rh: u128{hi: 0xffe0055455887de0, lo: 0x26828c92649a3a38}, rl: u128{hi: 0xc3585d8bbd3ac1b8, lo: 0xd315929badc83115}, ex: -11, sgn: 0x1}, // j=8184
	{rh: u128{hi: 0xdfe7839214b4e8ae, lo: 0xda6959f7f0e01bf0}, rl: u128{hi: 0x3ff9151061ec91aa, lo: 0x8f307c96ffa40bba}, ex: -11, sgn: 0x1}, // j=8185
	{rh: u128{hi: 0xbfee023faf0c2480, lo: 0xb47505bfa5a03b06}, rl: u128{hi: 0x2b8ff7c8377c9037, lo: 0x6cd9392c0d17528b}, ex: -11, sgn: 0x1}, // j=8186
	{rh: u128{hi: 0x9ff3814d2e4a36b2, lo: 0xa8740b91c95df537}, rl: u128{hi: 0x5526081fe3d93a56, lo: 0x3f68c3cd00e45f8b}, ex: -11, sgn: 0x1}, // j=8187
	{rh: u128{hi: 0xfff0015535588833, lo: 0x3c56c598c659c2a2}, rl: u128{hi: 0xf5c74f2f07e4f272, lo: 0xc451b2e04ebd63ee}, ex: -12, sgn: 0x1}, // j=8188
	{rh: u128{hi: 0xbff7008ff5e0c257, lo: 0x379eba7e6465ff63}, rl: u128{hi: 0x3535a7e74bbb0089, lo: 0x937a324b4307d36}, ex: -12, sgn: 0x1},  // j=8189
	{rh: u128{hi: 0xfff8005551558885, lo: 0xde026e271ee0549c}, rl: u128{hi: 0x8cd0b8002d083c9b, lo: 0x2e9198222f25f83c}, ex: -13, sgn: 0x1}, // j=8190
	{rh: u128{hi: 0x0, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 255, sgn: 0x1},                                                             // j=8191
	{rh: u128{hi: 0x0, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 255, sgn: 0x1},                                                             // j=8192
	{rh: u128{hi: 0xc004802401440c26, lo: 0xdfeb485085f6f453}, rl: u128{hi: 0xb62f8fe41e621f91, lo: 0x274178d2188f9ea7}, ex: -13, sgn: 0x0}, // j=8193
	{rh: u128{hi: 0xa00640535a37a37a, lo: 0x6bc1e20eac8448b4}, rl: u128{hi: 0xdf9f60ec72f7062, lo: 0x6f190de53deca5e8}, ex: -12, sgn: 0x0},  // j=8194
	{rh: u128{hi: 0xe00c40e4bd6e4efd, lo: 0xc72446cc1bf728bd}, rl: u128{hi: 0x5e7d3be7e456c8a7, lo: 0x180e4b0fc869da77}, ex: -12, sgn: 0x0}, // j=8195
	{rh: u128{hi: 0x900a20f319a3e273, lo: 0x569b26aaa485ea5b}, rl: u128{hi: 0xf5e4d6d9243bca81, lo: 0x2714208ba14d04c8}, ex: -11, sgn: 0x0}, // j=8196
	{rh: u128{hi: 0xb00f21bbe3e388ee, lo: 0x5f69768284463b9b}, rl: u128{hi: 0x18baa187613466f, lo: 0x5b94041491764cd7}, ex: -11, sgn: 0x0},  // j=8197
	{rh: u128{hi: 0xd01522dcc4f87991, lo: 0x14d9d76196d8043a}, rl: u128{hi: 0x179e870f7485c2eb, lo: 0x7931552a9aec92fb}, ex: -11, sgn: 0x0}, // j=8198
	{rh: u128{hi: 0xf01c2465c5e61b6f, lo: 0x661e135f49a47c40}, rl: u128{hi: 0x42882a135aa4aa82, lo: 0x82166812bed98c2d}, ex: -11, sgn: 0x0}, // j=8199
	{rh: u128{hi: 0x881213337898871e, lo: 0x9a31ba0cbc030352}, rl: u128{hi: 0xdc58134f3ce2ed6e, lo: 0x6c0826bdc4127939}, ex: -10, sgn: 0x0}, // j=8200
	{rh: u128{hi: 0x98169478296fad41, lo: 0x7ad1e9c315328f7d}, rl: u128{hi: 0xcc0b6a758f391573, lo: 0xa0bdfad5f77c4a7f}, ex: -10, sgn: 0x0}, // j=8201
	{rh: u128{hi: 0xa81b9608fc3c50ec, lo: 0xf105b66ec4703ede}, rl: u128{hi: 0x76406288c82a0e9c, lo: 0xc06e5c3eaccc9b65}, ex: -10, sgn: 0x0}, // j=8202
	{rh: u128{hi: 0xb82117edf8832797, lo: 0xd6aef30cd312169a}, rl: u128{hi: 0x24ed9892618f8da1, lo: 0x6091c8f53e42724e}, ex: -10, sgn: 0x0}, // j=8203
	{rh: u128{hi: 0xc8271a2f2689e388, lo: 0xe6e2acf8f4d4c249}, rl: u128{hi: 0x830dad0cbcb297de, lo: 0x6f8eeb67afc8978d}, ex: -10, sgn: 0x0}, // j=8204
	{rh: u128{hi: 0xd82d9cd48f574c00, lo: 0x28bb3cd9f2a65fb4}, rl: u128{hi: 0x9c8f264a305434a2, lo: 0x719267af576b8da7}, ex: -10, sgn: 0x0}, // j=8205
	{rh: u128{hi: 0xe8349fe63cb35564, lo: 0x224a96f5a7471c45}, rl: u128{hi: 0xd39ed746e5b2ba94, lo: 0xdb742c4b8aeaa82e}, ex: -10, sgn: 0x0}, // j=8206
	{rh: u128{hi: 0xf83c236c39273972, lo: 0xd462b63756c87e80}, rl: u128{hi: 0x157ee3bffb879ef4, lo: 0x9e384ccad23b6068}, ex: -10, sgn: 0x0}, // j=8207
	{rh: u128{hi: 0x842213b747fec7bb, lo: 0x3ff51287882500ed}, rl: u128{hi: 0x124d4848d57cf1e2, lo: 0xca3575b044a7e9d6}, ex: -9, sgn: 0x0},  // j=8208
	{rh: u128{hi: 0x8c2655faa6a1323f, lo: 0x1ab9679b55f78a6a}, rl: u128{hi: 0x84963a91b59a785c, lo: 0xf77577a5e4380677}, ex: -9, sgn: 0x0},  // j=8209
	{rh: u128{hi: 0x942ad8843ee1a9cd, lo: 0x17e4b7ac6c600cb4}, rl: u128{hi: 0x6767118f1a71745b, lo: 0x98a85668eda9496f}, ex: -9, sgn: 0x0},  // j=8210
	{rh: u128{hi: 0x9c2f9b581787cf0d, lo: 0xfd1a09c848e3950d}, rl: u128{hi: 0xe0e66fad558345db, lo: 0xd0914651b6655eb2}, ex: -9, sgn: 0x0},  // j=8211
	{rh: u128{hi: 0xa4349e7a37bc21ed, lo: 0x318b2ddd9d0a33b3}, rl: u128{hi: 0x9dd7a4359a20f4ae, lo: 0x176ea6faed5bf263}, ex: -9, sgn: 0x0},  // j=8212
	{rh: u128{hi: 0xac39e1eea7080dbc, lo: 0x9dd91e52c79fd070}, rl: u128{hi: 0x184596be172aa3d1, lo: 0x8a86b1bb367fee8}, ex: -9, sgn: 0x0},   // j=8213
	{rh: u128{hi: 0xb43f65b96d55f55a, lo: 0x72de1d99ce252efd}, rl: u128{hi: 0x149ec47368e2b10f, lo: 0xb294ccdf83577dc0}, ex: -9, sgn: 0x0},  // j=8214
	{rh: u128{hi: 0xbc4529de92f13f58, lo: 0xd7bd1d62ef25480d}, rl: u128{hi: 0x7b1a44d708e0875b, lo: 0x83a3462cb58566da}, ex: -9, sgn: 0x0},  // j=8215
	{rh: u128{hi: 0xc44b2e6220866227, lo: 0x7f921124f1ecb59e}, rl: u128{hi: 0x7696655fbc6715a6, lo: 0xb820b79a7e7be96f}, ex: -9, sgn: 0x0},  // j=8216
	{rh: u128{hi: 0xcc5173481f22f03f, lo: 0x271ee1cd6d5cdf9d}, rl: u128{hi: 0x808228274a503b4b, lo: 0x3ec027918b227262}, ex: -9, sgn: 0x0},  // j=8217
	{rh: u128{hi: 0xd457f8949835a44e, lo: 0xfad0cc8b5faea8cb}, rl: u128{hi: 0xa39dee1517d770f7, lo: 0x87b62eb6a5071ae6}, ex: -9, sgn: 0x0},  // j=8218
	{rh: u128{hi: 0xdc5ebe4b958e6d6b, lo: 0xe57a0acb9d5cd4de}, rl: u128{hi: 0xd926113c7cf9cae4, lo: 0x2cc6a626c5980669}, ex: -9, sgn: 0x0},  // j=8219
	{rh: u128{hi: 0xe465c471215e7b41, lo: 0xc81bb5a8d789f443}, rl: u128{hi: 0x8c30a4efa2085a91, lo: 0xd8416fa14d8a0531}, ex: -9, sgn: 0x0},  // j=8220
	{rh: u128{hi: 0xec6d0b0946384a46, lo: 0x9b1beb40437575f4}, rl: u128{hi: 0x86e839aee0bd3623, lo: 0x447c2a52014276c5}, ex: -9, sgn: 0x0},  // j=8221
	{rh: u128{hi: 0xf47492180f0fafef, lo: 0x7944509046652d98}, rl: u128{hi: 0xb65fa4f60aca7f76, lo: 0x4229769700e69546}, ex: -9, sgn: 0x0},  // j=8222
	{rh: u128{hi: 0xfc7c59a18739e6e7, lo: 0x94e51ebff53a2f15}, rl: u128{hi: 0x12a476e601733b9f, lo: 0xe7eb2f0e037ceedb}, ex: -9, sgn: 0x0},  // j=8223
	{rh: u128{hi: 0x824230d4dd36cda4, lo: 0x8bbc7f765b13ebbe}, rl: u128{hi: 0x68772abd1ce3258c, lo: 0xe7cf18b488213d56}, ex: -8, sgn: 0x0},  // j=8224
	{rh: u128{hi: 0x8646551a5a617b6b, lo: 0xf61305ef7390939c}, rl: u128{hi: 0x1819673e1d680b66, lo: 0x3bb660c119045dcb}, ex: -8, sgn: 0x0},  // j=8225
	{rh: u128{hi: 0x8a4a99a34159d69f, lo: 0x3abc32a78afd4b7a}, rl: u128{hi: 0xea68f0383acd9ff4, lo: 0xe7d3305627ebab51}, ex: -8, sgn: 0x0},  // j=8226
	{rh: u128{hi: 0x8e4efe71988d8426, lo: 0x17596a598cb29436}, rl: u128{hi: 0x3dddd5d01649b409, lo: 0x314d41b7d5759903}, ex: -8, sgn: 0x0},  // j=8227
	{rh: u128{hi: 0x92538387669afa1b, lo: 0x1c890bee9a9d743c}, rl: u128{hi: 0x7139a25d67ed976c, lo: 0x715b9888be5228e7}, ex: -8, sgn: 0x0},  // j=8228
	{rh: u128{hi: 0x965828e6b25185ec, lo: 0xeaafbd07b543145c}, rl: u128{hi: 0xb28914b789a13376, lo: 0xc286d314221430a0}, ex: -8, sgn: 0x0},  // j=8229
	{rh: u128{hi: 0x9a5cee9182b15280, lo: 0x6517bc4112d64b17}, rl: u128{hi: 0x3e099f46da82a60f, lo: 0x5ac8c579eeb8644c}, ex: -8, sgn: 0x0},  // j=8230
	{rh: u128{hi: 0x9e61d489deeb6e53, lo: 0xdb94a1dfd653d3a5}, rl: u128{hi: 0x46503739bf42fb2e, lo: 0xeabea04e3ce90eed}, ex: -8, sgn: 0x0},  // j=8231
	{rh: u128{hi: 0xa266dad1ce61d1a3, lo: 0x2ada01ce7ed3607f}, rl: u128{hi: 0x99d41a958f292523, lo: 0x2b08613964628dc6}, ex: -8, sgn: 0x0},  // j=8232
	{rh: u128{hi: 0xa66c016b58a7648c, lo: 0xd3b36c029ea7bb5d}, rl: u128{hi: 0x36f49e73617ad152, lo: 0x967313472d10eeee}, ex: -8, sgn: 0x0},  // j=8233
	{rh: u128{hi: 0xaa71485885800538, lo: 0x94c529f32403828}, rl: u128{hi: 0x253f332743a0ff31, lo: 0x6548b3ed5877119a}, ex: -8, sgn: 0x0},   // j=8234
	{rh: u128{hi: 0xae76af9b5ce08dfb, lo: 0xb6b6676248bba138}, rl: u128{hi: 0xb6c98155115da0b7, lo: 0x6fcf6732c378b707}, ex: -8, sgn: 0x0},  // j=8235
	{rh: u128{hi: 0xb27c3735e6eedb86, lo: 0x7bdd0c2a9c7a679a}, rl: u128{hi: 0x5fb1c32c4c750e98, lo: 0xb5b84cc7549d184a}, ex: -8, sgn: 0x0},  // j=8236
	{rh: u128{hi: 0xb47f0724b1906935, lo: 0x23deb274e953a258}, rl: u128{hi: 0x990d7e42e0f2ed1b, lo: 0xe6c4e93f7ba138fe}, ex: -8, sgn: 0x0},  // j=8237
	{rh: u128{hi: 0xb884bf4697559ffa, lo: 0xdae7e343fa859415}, rl: u128{hi: 0x5e4e41c1b5e85e4a, lo: 0xf82d9009ecaad498}, ex: -8, sgn: 0x0},  // j=8238
	{rh: u128{hi: 0xbc8a97c544fdd5eb, lo: 0x17759bff5c717992}, rl: u128{hi: 0x949294749166f218, lo: 0x780bea6b173a668d}, ex: -8, sgn: 0x0},  // j=8239
	{rh: u128{hi: 0xc09090a2c35aa070, lo: 0x52e7e4dde874dacd}, rl: u128{hi: 0xa952b40de6b303a6, lo: 0x46e9f250087d1466}, ex: -8, sgn: 0x0},  // j=8240
	{rh: u128{hi: 0xc496a9e11b6eb30c, lo: 0xa88971f8277a4d10}, rl: u128{hi: 0xcc6e1825f856fe70, lo: 0x18193291e2b36381}, ex: -8, sgn: 0x0},  // j=8241
	{rh: u128{hi: 0xc89ce382566de587, lo: 0x269de85f0df92587}, rl: u128{hi: 0xe65771fd08853e31, lo: 0xa9b4b0681339900}, ex: -8, sgn: 0x0},   // j=8242
	{rh: u128{hi: 0xcca33d887dbd3a1a, lo: 0x180d255422c3377c}, rl: u128{hi: 0x35564b2dfc6a51cc, lo: 0xad4c9d66d29442ba}, ex: -8, sgn: 0x0},  // j=8243
	{rh: u128{hi: 0xd0a9b7f59af2e3a2, lo: 0x46da70925ee85c05}, rl: u128{hi: 0x7b96716bbe5fc916, lo: 0x949df14f9331856d}, ex: -8, sgn: 0x0},  // j=8244
	{rh: u128{hi: 0xd4b052cbb7d64bcf, lo: 0x37968ceafaf7b452}, rl: u128{hi: 0x866ac7791182f8a4, lo: 0x879a1365f37550b8}, ex: -8, sgn: 0x0},  // j=8245
	{rh: u128{hi: 0xd8b70e0cde601954, lo: 0x5dfba4cfdd38a058}, rl: u128{hi: 0xc04093a8c6018f91, lo: 0x343b553466b61759}, ex: -8, sgn: 0x0},  // j=8246
	{rh: u128{hi: 0xdcbde9bb18ba361b, lo: 0x4ae21abe75d5a19a}, rl: u128{hi: 0xd62f6d57c561e135, lo: 0x49b45337d2f46eb8}, ex: -8, sgn: 0x0},  // j=8247
	{rh: u128{hi: 0xe0c4e5d8713fd576, lo: 0xd3bd4fd98a1e6fe5}, rl: u128{hi: 0x625d637fcaa83aa9, lo: 0x32bb34856444782c}, ex: -8, sgn: 0x0},  // j=8248
	{rh: u128{hi: 0xe4cc0266f27d7a57, lo: 0x33cf7d5ebfb93ad3}, rl: u128{hi: 0x6a8d8f7f711ab809, lo: 0xe15b1d297f6f796c}, ex: -8, sgn: 0x0},  // j=8249
	{rh: u128{hi: 0xe8d33f68a730fd7f, lo: 0x2743c805a4928086}, rl: u128{hi: 0x8923300474737280, lo: 0xd02a66f2f0de4bef}, ex: -8, sgn: 0x0},  // j=8250
	{rh: u128{hi: 0xecda9cdf9a4993ba, lo: 0x5dbeb9795455a5}, rl: u128{hi: 0x5b168ca67fe36520, lo: 0xaf0629427a97e44f}, ex: -8, sgn: 0x0},    // j=8251
	{rh: u128{hi: 0xf0e21acdd6e7d412, lo: 0xb6ed80852ae6fd62}, rl: u128{hi: 0xdfbedfa9caad16a4, lo: 0x5f822584035372e8}, ex: -8, sgn: 0x0},  // j=8252
	{rh: u128{hi: 0xf4e9b935685dbe0b, lo: 0xf237cff1acb306b3}, rl: u128{hi: 0x8557e05d2318ee0, lo: 0x5453667bec383296}, ex: -8, sgn: 0x0},   // j=8253
	{rh: u128{hi: 0xf8f178185a2ebfd9, lo: 0xd81648249cece4c}, rl: u128{hi: 0x3f4609735b1102e2, lo: 0x295ae12732b36daf}, ex: -8, sgn: 0x0},   // j=8254
	{rh: u128{hi: 0xfcf95778b80fbc98, lo: 0x176cd56887ac7fe8}, rl: u128{hi: 0xaa02e8447626768d, lo: 0x553f90bb90928bc4}, ex: -8, sgn: 0x0},  // j=8255
	{rh: u128{hi: 0x8080abac46f38946, lo: 0x662d417ced007a45}, rl: u128{hi: 0xc0be1062bd88c8e8, lo: 0xe925964e76028722}, ex: -7, sgn: 0x0},  // j=8256
}

// T1_3[i] for 0 <= i < 64: 2^(i/64).
var qint_T13 = [64]qint{
	{rh: u128{hi: 0x8000000000000000, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8164d1f3bc030773, lo: 0x7be56527bd14def4}, rl: u128{hi: 0x9eb851655e2e5c4d, lo: 0xd08075ac1f200e4c}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x82cd8698ac2ba1d7, lo: 0x3e2a475b46520bff}, rl: u128{hi: 0x29f1a4afbefa5d7c, lo: 0x2502f15067378a17}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x843a28c3acde4046, lo: 0x1af92eca13fd1582}, rl: u128{hi: 0xd96b414ec4c9d06, lo: 0x806bddad09d9c4a3}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x85aac367cc487b14, lo: 0xc5c95b8c2154c1b2}, rl: u128{hi: 0x148a0459e7585151, lo: 0x5d42b362af1ee859}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x871f61969e8d1010, lo: 0x3a1727c57b52a956}, rl: u128{hi: 0x259ac58894f4fcb3, lo: 0x5229a7352c9b247b}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x88980e8092da8527, lo: 0x5df8d76c98c67562}, rl: u128{hi: 0xe623d58b3772ba13, lo: 0x8bc3587fb118c94d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8a14d575496efd9a, lo: 0x80ca1d92c3680c2}, rl: u128{hi: 0x259c4df53d76e910, lo: 0xe9c32d22e935007d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8b95c1e3ea8bd6e6, lo: 0xfbe4628758a53c90}, rl: u128{hi: 0x1aa84ffbebac349f, lo: 0x91e135ee84a3f734}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8d1adf5b7e5ba9e5, lo: 0xb4c7b4968e41ad36}, rl: u128{hi: 0x183926ae7d718dc2, lo: 0x724a166325437476}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8ea4398b45cd53c0, lo: 0x2dc0144c8783d4c5}, rl: u128{hi: 0xa11037230b367828, lo: 0xeb90ce3700bf59b6}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x9031dc431466b1dc, lo: 0x775814a8494e87e2}, rl: u128{hi: 0x43e90e15c2002132, lo: 0x6f398dfe3f7903f1}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x91c3d373ab11c336, lo: 0xfd6d8e0ae5ac9d8}, rl: u128{hi: 0x1942b34816fb4f26, lo: 0xf1203caf65bfb9b9}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x935a2b2f13e6e92b, lo: 0xd339940e9d924ee7}, rl: u128{hi: 0x2748c36eeaffa273, lo: 0x583eab6852a22bb1}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x94f4efa8fef70961, lo: 0x2e8afad12551de54}, rl: u128{hi: 0x4856046901ff6c05, lo: 0x35fb634c2e63a0f}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x96942d3720185a00, lo: 0x48ea9b683a9c22c4}, rl: u128{hi: 0xe0e68d9f200c5358, lo: 0x9a22b1526bb6a2e4}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x9837f0518db8a96f, lo: 0x46ad23182e42f6f6}, rl: u128{hi: 0x5e139a1b14fa8178, lo: 0xd78b65cbefa7bb70}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x99e0459320b7fa64, lo: 0xe43086cb34b5fcae}, rl: u128{hi: 0x8ac981ca9ceca6b3, lo: 0x1560e51a5df911dc}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x9b8d39b9d54e5538, lo: 0xa2a817a2a3cc3f1f}, rl: u128{hi: 0x928b5fce34cdf21, lo: 0x9769d9b0a908a786}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x9d3ed9a72cffb750, lo: 0xde494cf050e99b0b}, rl: u128{hi: 0x1ff17c29677589a0, lo: 0x33a6fe2d4fd53e8a}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x9ef5326091a111ad, lo: 0xa0911f09ebb9fdd1}, rl: u128{hi: 0x65c15c122133e2a2, lo: 0x21f977fe7c7fa118}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xa0b0510fb9714fc2, lo: 0x192dc79edb0fd9a9}, rl: u128{hi: 0x782a0735d02b1a20, lo: 0x9f33f7bc78dc629f}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xa27043030c496818, lo: 0x9b7a04ef80cfdea7}, rl: u128{hi: 0x9da4384dbc2c8eae, lo: 0x5a7a799221808de9}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xa43515ae09e6809e, lo: 0xd1db4831781e1ee}, rl: u128{hi: 0xbae743abfbc07376, lo: 0x4c72418596cc5bd0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xa5fed6a9b15138ea, lo: 0x1cbd7f621710701b}, rl: u128{hi: 0x1dd170ace2bcfc17, lo: 0x2589c98a8290d3f0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xa7cd93b4e9653569, lo: 0x9ec5b4d5039f72af}, rl: u128{hi: 0x1424bd194d3999e, lo: 0xdd30939a1d1e929c}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xa9a15ab4ea7c0ef8, lo: 0x541e24ec3531fa73}, rl: u128{hi: 0x3951f214c02d824a, lo: 0x325c9e2203504517}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xab7a39b5a93ed337, lo: 0x658023b2759e0079}, rl: u128{hi: 0x7ad59ec00ebe6393, lo: 0x967357d6b36df9f8}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xad583eea42a14ac6, lo: 0x4980a8c8f59a2ec4}, rl: u128{hi: 0x6be409407034fded, lo: 0xb165f141833a67da}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xaf3b78ad690a4374, lo: 0xdf26101ccbb35032}, rl: u128{hi: 0xa4502c14f429ded9, lo: 0x5a8c73beaa946990}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xb123f581d2ac258f, lo: 0x87d037e96d215d8e}, rl: u128{hi: 0x757cfb9913adc577, lo: 0x97ced890d5b0b0c0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xb311c412a9112489, lo: 0x3ecf14dc798a519b}, rl: u128{hi: 0xfa6e051d6f8bc3ff, lo: 0xba1e54cf684354df}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xb504f333f9de6484, lo: 0x597d89b3754abe9f}, rl: u128{hi: 0x1d6f60ba893ba84c, lo: 0xed17ac8583339915}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xb6fd91e328d17791, lo: 0x7165f0ddd541a59}, rl: u128{hi: 0xf88abbe777df360e, lo: 0x20850e774a86cd8f}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xb8fbaf4762fb9ee9, lo: 0x1b879778566b65a1}, rl: u128{hi: 0xa5ab16cf451056ed, lo: 0x322d7893ed4da9a8}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xbaff5ab2133e45fb, lo: 0x74d519d24593838c}, rl: u128{hi: 0x2f30d0bdcaa516d, lo: 0x6c373a75c2828202}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xbd08a39f580c36be, lo: 0xa8811fb66d0faf7a}, rl: u128{hi: 0x15b34bbcb0298f41, lo: 0xd9a4be023ece032}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xbf1799b67a731082, lo: 0xe815d0abcbf0b850}, rl: u128{hi: 0xa13fc7e6faf9c830, lo: 0x83ea957596be426d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xc12c4cca66709456, lo: 0x7c457d59a50087b5}, rl: u128{hi: 0x6b2e5dd607a9969c, lo: 0xdefefee72ae7a33d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xc346ccda24976407, lo: 0x20ec856128b83a42}, rl: u128{hi: 0x6b9f89b7dabbcb2b, lo: 0x5b718d616c4fef19}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xc5672a115506dadd, lo: 0x3e2ad0c964dd9f37}, rl: u128{hi: 0x6b0f939998251a36, lo: 0xc7686006e4e6c093}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xc78d74c8abb9b15c, lo: 0xc13a2e3976c0277e}, rl: u128{hi: 0x4da570a2c574a304, lo: 0xcea65224bc9900d0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xc9b9bd866e2f27a2, lo: 0x80e1f92a0511697e}, rl: u128{hi: 0x257ac0db1f419377, lo: 0xf4dd023ff93c7ffb}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xcbec14fef2727c5c, lo: 0xf4907c8f45ebf6dc}, rl: u128{hi: 0xeb8a25b7b40c0426, lo: 0x639aa6f940962626}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xce248c151f8480e3, lo: 0xe235838f95f2c6ed}, rl: u128{hi: 0x6f28610b8c36485a, lo: 0x2bbd398af35c079f}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xd06333daef2b2594, lo: 0xd6d45c6559a4d502}, rl: u128{hi: 0x11546d3ea28976d6, lo: 0x2a33269ab05c3e5d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xd2a81d91f12ae45a, lo: 0x12248e57c3de4028}, rl: u128{hi: 0x52029c0b81f7be57, lo: 0xfa7663033f05357b}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xd4f35aabcfedfa1f, lo: 0x5921deffa6262c5a}, rl: u128{hi: 0xb8e7a32e5783da5c, lo: 0xfa628009459a2417}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xd744fccad69d6af4, lo: 0x39a68bb9902d3fde}, rl: u128{hi: 0x1d733af522058b16, lo: 0xb5c13ada0e77829a}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xd99d15c278afd7b5, lo: 0xfe873deca3e12bab}, rl: u128{hi: 0xc0edda4d891be43d, lo: 0xb70cfbb1bdf6eb5d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xdbfbb797daf23755, lo: 0x3d840d5a9e29aa64}, rl: u128{hi: 0x481e1ab725b12d56, lo: 0x613b0d1dbfa0d717}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xde60f4825e0e9123, lo: 0xdd07a2d9e8466859}, rl: u128{hi: 0x1438495eacdf256, lo: 0xcc2490c8643ef6b4}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xe0ccdeec2a94e111, lo: 0x65895048dd333ca}, rl: u128{hi: 0x224b251b33092002, lo: 0x1cb99d3f1ff298a2}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xe33f8972be8a5a51, lo: 0x9bfe90795980eec}, rl: u128{hi: 0xf358a8d368fceaea, lo: 0xfa8fcbb2e85b853f}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xe5b906e77c8348a8, lo: 0x1e5e8f4a4edbb0ec}, rl: u128{hi: 0xaacd6065b6e9f6ac, lo: 0xcefcd5b62a14b818}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xe8396a503c4bdc68, lo: 0x791790d0ac70c7dd}, rl: u128{hi: 0xfe312f84fa665204, lo: 0x3a1c6473409c261d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xeac0c6e7dd24392e, lo: 0xd02d75b3706e54fa}, rl: u128{hi: 0xc4faace043b7f91c, lo: 0x17d8d1e8ca31880b}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xed4f301ed9942b84, lo: 0x600d2db6a64bfb12}, rl: u128{hi: 0x3787630a764ae4c9, lo: 0xc8e7c95b06416e6d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xefe4b99bdcdaf5cb, lo: 0x46561cf6948db912}, rl: u128{hi: 0xd4a277eaddaa925c, lo: 0x9392870834f21a53}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xf281773c59ffb139, lo: 0xe8980a9cc8f47a4b}, rl: u128{hi: 0x2cf0b49df0bd70e9, lo: 0x7c43b0ea5d43228d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xf5257d152486cc2c, lo: 0x7b9d0c7aed980fc3}, rl: u128{hi: 0x6f510308677709f5, lo: 0xbdd80329364aa2a0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xf7d0df730ad13bb8, lo: 0xfe90d496d60fb6ea}, rl: u128{hi: 0xe914ffb4723793f1, lo: 0xef6797b5a11efb7c}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xfa83b2db722a033a, lo: 0x7c25bb14315d7fcc}, rl: u128{hi: 0x8006fe21a95d14dc, lo: 0x4844b29bf4af18e8}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0xfd3e0c0cf486c174, lo: 0x853f3a5931e0ee03}, rl: u128{hi: 0x61b7bb285a60791, lo: 0x9d2285b6754edd61}, ex: 0, sgn: 0x0},
}

// T2_3[i] for 0 <= i < 64: 2^(i/2^12).
var qint_T23 = [64]qint{
	{rh: u128{hi: 0x8000000000000000, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80058baf7fee3b5d, lo: 0x1c718b38e549cb93}, rl: u128{hi: 0x34a318717a85d198, lo: 0x945b3ca6120b7d55}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x800b179c82028fd0, lo: 0x945e54e2ae18f2f0}, rl: u128{hi: 0x36ee988aaff03620, lo: 0x76cc37ff9584ce15}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8010a3c708e73282, lo: 0x2b96d62d51c15a07}, rl: u128{hi: 0x68b51f6090715cda, lo: 0xe7a99fea0d150e10}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8016302f17467628, lo: 0x3690dfe44d11d008}, rl: u128{hi: 0x403605216aed73f0, lo: 0x49b8f71dcaa49423}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x801bbcd4afcacb08, lo: 0xe23a986bd3e626f0}, rl: u128{hi: 0x5bdd95c213fb273c, lo: 0x9e66ef0d411e38d0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x802149b7d51ebefb, lo: 0x7bdbadbc888aeb29}, rl: u128{hi: 0x201cf874aa8cafc4, lo: 0x92f52199af16c4de}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8026d6d889ecfd69, lo: 0xb904bbfb40d3a2b6}, rl: u128{hi: 0x84a6d5d525029ce2, lo: 0x32bdce1e8420f0a8}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x802c6436d0e04f50, lo: 0xff8ce94a6797b3ce}, rl: u128{hi: 0x345f82f5b1fae20e, lo: 0x3d0b18c06975c162}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8031f1d2aca39b43, lo: 0xad9db772901d96b5}, rl: u128{hi: 0x8f6321e8e84c97d3, lo: 0x3cc84ae246bf5abb}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80377fac1fe1e56a, lo: 0x61cd0bffd7cfc682}, rl: u128{hi: 0xc0432e96c959387b, lo: 0xb9c4ef247a66c427}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x803d0dc32d464f85, lo: 0x43456f71b96affd4}, rl: u128{hi: 0x34c51656768b5277, lo: 0xb09b272d97fcc8}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80429c17d77c18ed, lo: 0x49fc841afba9c3c5}, rl: u128{hi: 0xaedee98517f79365, lo: 0x836514d2d81fdf14}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80482aaa212e9e95, lo: 0x86f7b54f6c45c85e}, rl: u128{hi: 0x14747b1b6977fb14, lo: 0xbec69e11682e0863}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x804db97a0d095b0c, lo: 0x6c9f1f7d1efcfe68}, rl: u128{hi: 0x6b994b07993e3561, lo: 0x9e86080e1001781d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x805348879db7e67d, lo: 0x171eb1ceef1d1f28}, rl: u128{hi: 0x5629bb4d6d20a74a, lo: 0x7407003ab22ffa82}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8058d7d2d5e5f6b0, lo: 0x94d589f608ee4aa2}, rl: u128{hi: 0x2adc0c3f864ba0f5, lo: 0x9dc70119154b8f9a}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x805e675bb83f5f0f, lo: 0x2ed38ab8472b2143}, rl: u128{hi: 0xc40f99da125c266f, lo: 0x94d103f4365ed44b}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8063f722477010a1, lo: 0xb1652de1378af1a0}, rl: u128{hi: 0x8e5b66f89923f0ce, lo: 0x4c9bb4d5be541cc3}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8069872686241a12, lo: 0xb4ad9233a0390cac}, rl: u128{hi: 0x930d2b4079a002bd, lo: 0x5cf73638639bbbd6}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x806f17687707a7af, lo: 0xe54ec5f966eb1872}, rl: u128{hi: 0x76754509f037248a, lo: 0xd762ffd79b46d451}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8074a7e81cc7036b, lo: 0x4d204ecfc11f4aaa}, rl: u128{hi: 0xf02c00376690ea79, lo: 0x233e0911cc8de5f9}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x807a38a57a0e94dc, lo: 0x9bf3ef4d9be2d1e4}, rl: u128{hi: 0x6dbfe64309a2b072, lo: 0x3c5cacc11f785d53}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x807fc9a0918ae142, lo: 0x7068ab2230585d12}, rl: u128{hi: 0x9fe6067d9e828773, lo: 0xdc2ac4e4e300cb2c}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80855ad965e88b83, lo: 0xa0cc0a49c10ea66a}, rl: u128{hi: 0xf0eb8fefacaf32d8, lo: 0x78899d5679c5b99e}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x808aec4ff9d45430, lo: 0x84099bf6830f2767}, rl: u128{hi: 0x9a875f4408858619, lo: 0xdfa0d299eae4aa3a}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80907e044ffb1984, lo: 0x3aa8b9cbbc65a8aa}, rl: u128{hi: 0x8b22713e014be438, lo: 0x47da7d37d3e079f6}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80960ff66b09d765, lo: 0xf7d88c0928ba3946}, rl: u128{hi: 0xd1441da0989f9760, lo: 0xff7e8daa7390655a}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x809ba2264dada76a, lo: 0x4a8a4f44bb703db6}, rl: u128{hi: 0x212bb24b9d533796, lo: 0xfcdbcb683daab7f0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80a13493fa93c0d4, lo: 0x6699dc50dd96b773}, rl: u128{hi: 0x8712128a139dc866, lo: 0xab9445c9a773244f}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80a6c73f74697897, lo: 0x6e0472ed4ccfa2df}, rl: u128{hi: 0xc2857930dae5bef1, lo: 0x95df5640f17d2dbe}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80ac5a28bddc4157, lo: 0xba2dc7e0c72e51ba}, rl: u128{hi: 0x6765fb22ac558aca, lo: 0x9a33e936c809a0e7}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80b1ed4fd999ab6c, lo: 0x25335719b6e6fd20}, rl: u128{hi: 0x1f60261b05f1202, lo: 0x3c355acba4df4fa}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80b780b4ca4f64df, lo: 0x534dfa7417846aa4}, rl: u128{hi: 0x68164a4ae2414ea4, lo: 0x2c64cb5808ef6fa6}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80bd145792ab3970, lo: 0xfc41c5c2d5336ccc}, rl: u128{hi: 0x65250abea5b33d49, lo: 0xad82dbaac7bfa2e3}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80c2a838355b1297, lo: 0x34dc28baed8f3fde}, rl: u128{hi: 0x533c9eca3a17497d, lo: 0xa1b8b14b109d4838}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80c83c56b50cf77f, lo: 0xb880575ea03548c1}, rl: u128{hi: 0x4704388d9f1b3cd2, lo: 0x86f4e188e2ca8a59}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80cdd0b3146f0d11, lo: 0x32c1f98704428c71}, rl: u128{hi: 0x7e5ed5955b2d4887, lo: 0x5b7e292a686df542}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80d3654d562f95ec, lo: 0x890e222a5eb95372}, rl: u128{hi: 0x1197e58ebf689d43, lo: 0x3896d92dd4431f8b}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80d8fa257cfcf26e, lo: 0x24628efd9ca9d59a}, rl: u128{hi: 0xc5f4be776ef6a61a, lo: 0x101735de189170ec}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80de8f3b8b85a0af, lo: 0x3b13310f5ad57fb0}, rl: u128{hi: 0x9bad68937edd6b38, lo: 0xeae4250b29447d4b}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80e4248f84783c87, lo: 0x1a9dfefaeb616563}, rl: u128{hi: 0x94426c99024f23f0, lo: 0x235b5252cafbaa02}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80e9ba216a837f8c, lo: 0x718d1151d109bf97}, rl: u128{hi: 0x85189bdd7ac4b012, lo: 0x9bea88f10391b325}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80ef4ff140564116, lo: 0x996709da2e25f04b}, rl: u128{hi: 0xe18453f8dafeabf1, lo: 0xf5867174289d8d94}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80f4e5ff089f763e, lo: 0xe0adc640acaa6b0a}, rl: u128{hi: 0x8b6d28b5eb20d2f2, lo: 0xb125fb6305bf7e6d}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x80fa7c4ac60e31e1, lo: 0xd4eb5edc6b341283}, rl: u128{hi: 0x370761b5ce7d7e44, lo: 0xf1eb5df89b727f7c}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x810012d47b51a4a0, lo: 0x8ccd7223820719e3}, rl: u128{hi: 0x118525e07f78529c, lo: 0x97f6dffe47385081}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8105a99c2b191ce1, lo: 0xf24ebd6eb9ca4292}, rl: u128{hi: 0x70f4efb7d5c90568, lo: 0x5301745d3b39c4d0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x810b40a1d81406d4, lo: 0xcef03ab14a6654f}, rl: u128{hi: 0xa9c9ffc2ca67ffde, lo: 0xada5b6f36036c85a}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8110d7e584f1ec6d, lo: 0x4bf94297d1519822}, rl: u128{hi: 0x9ee96b903910b0f, lo: 0x45fe2b1237a101fc}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x81166f673462756d, lo: 0xd0d8372f966cf15d}, rl: u128{hi: 0xb70c0ef050a08aa9, lo: 0xd499953c6b9aa8f0}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x811c0726e9156760, lo: 0xb97931db7b7be2ec}, rl: u128{hi: 0x135c526104fa1c29, lo: 0x215ef11d179cc996}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x81219f24a5baa59d, lo: 0x6abd3b0eab9c7047}, rl: u128{hi: 0xa7712808fe956328, lo: 0x717f9b1d39438323}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x812737606d023148, lo: 0xdaf888e965081519}, rl: u128{hi: 0xada38ad7502e18a9, lo: 0x6ebf0e93981c95f2}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x812ccfda419c2956, lo: 0xdc8046821f46122d}, rl: u128{hi: 0x8b2f742bd9d4370a, lo: 0x5718a10a231edabf}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x813268922638ca8b, lo: 0x6846ad73a8d9027f}, rl: u128{hi: 0x1163a8bcf6bffce3, lo: 0x2e1b37721d94b76}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x813801881d886f7b, lo: 0xe885724f14131286}, rl: u128{hi: 0x9cea3c3530355654, lo: 0xf9c7f1fa9145fa7f}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x813d9abc2a3b9090, lo: 0x83768490519df895}, rl: u128{hi: 0x605362ea89eb07d4, lo: 0x4794c4e3bcb98244}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8143342e4f02c405, lo: 0x661b22b45e25de17}, rl: u128{hi: 0xa82b3121936ae61d, lo: 0x91fe35aa6124aefb}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x8148cdde8e8ebdec, lo: 0xf11430fef78c6ee}, rl: u128{hi: 0x932801def6b0fb, lo: 0x8aa35adbcc33b28e}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x814e67cceb90502c, lo: 0x99775205944eadc4}, rl: u128{hi: 0x2555ab2151b96f7c, lo: 0x1ab6ca4ae6eda941}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x815401f968b86a87, lo: 0x7de463a40d18260}, rl: u128{hi: 0xdc941f1fd7a051c0, lo: 0xdddfd0f8f59dec56}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x81599c6408b81a94, lo: 0x8f4a0b6748df795f}, rl: u128{hi: 0x988da3f28bde163d, lo: 0x951855dd23786b9c}, ex: 0, sgn: 0x0},
	{rh: u128{hi: 0x815f370cce408bc8, lo: 0xe2404468cfe5ab9f}, rl: u128{hi: 0x4db5f07dc6319207, lo: 0x221ce2379e877086}, ex: 0, sgn: 0x0},
}

// P_3: degree-18 polynomial for log(1+z), |z| < 2^-13 (largest degree first).
var qint_P3 = [18]qint{
	{rh: u128{hi: 0xe38e39d490f62b2f, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: -5, sgn: 0x1},                                              // degree 18
	{rh: u128{hi: 0xf0f0f1e1e1d4e1cf, lo: 0xbbb343000334fd0f}, rl: u128{hi: 0x0, lo: 0x0}, ex: -5, sgn: 0x0},                               // degree 17
	{rh: u128{hi: 0xffffffffffff88b8, lo: 0xc17633c5a3181e76}, rl: u128{hi: 0x0, lo: 0x0}, ex: -5, sgn: 0x1},                               // degree 16
	{rh: u128{hi: 0x8888888888885088, lo: 0x8f6a4426b02f93be}, rl: u128{hi: 0x0, lo: 0x0}, ex: -4, sgn: 0x0},                               // degree 15
	{rh: u128{hi: 0x9249249249249249, lo: 0x24a2676c009fc980}, rl: u128{hi: 0x0, lo: 0x0}, ex: -4, sgn: 0x1},                               // degree 14
	{rh: u128{hi: 0x9d89d89d89d89d89, lo: 0xd8ab89d5a96621f1}, rl: u128{hi: 0x0, lo: 0x0}, ex: -4, sgn: 0x0},                               // degree 13
	{rh: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0xaaaaaaaaa815192a}, rl: u128{hi: 0x0, lo: 0x0}, ex: -4, sgn: 0x1},                               // degree 12
	{rh: u128{hi: 0xba2e8ba2e8ba2e8b, lo: 0xa2e8ba2e899ae964}, rl: u128{hi: 0x0, lo: 0x0}, ex: -4, sgn: 0x0},                               // degree 11
	{rh: u128{hi: 0xcccccccccccccccc, lo: 0xcccccccccccccccd}, rl: u128{hi: 0xcc491481418dc51, lo: 0x1cebff4e21be093e}, ex: -4, sgn: 0x1},  // degree 10
	{rh: u128{hi: 0xe38e38e38e38e38e, lo: 0x38e38e38e38e38e3}, rl: u128{hi: 0xba38ce3dcedbed7d, lo: 0xfa2cc6f77565683f}, ex: -4, sgn: 0x0}, // degree 9
	{rh: u128{hi: 0xffffffffffffffff, lo: 0xffffffffffffffff}, rl: u128{hi: 0xfffffffc6072860a, lo: 0x786bd58754911c58}, ex: -4, sgn: 0x1}, // degree 8
	{rh: u128{hi: 0x9249249249249249, lo: 0x2492492492492492}, rl: u128{hi: 0x492492481c930545, lo: 0xf0298bcd6e1b2310}, ex: -3, sgn: 0x0}, // degree 7
	{rh: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0xaaaaaaaaaaaaaaaa}, rl: u128{hi: 0xaaaaaaaaaaaaaab8, lo: 0xd8b61a619485f089}, ex: -3, sgn: 0x1}, // degree 6
	{rh: u128{hi: 0xcccccccccccccccc, lo: 0xcccccccccccccccc}, rl: u128{hi: 0xccccccccccccccd2, lo: 0xccc65d183d01d5ef}, ex: -3, sgn: 0x0}, // degree 5
	{rh: u128{hi: 0xffffffffffffffff, lo: 0xffffffffffffffff}, rl: u128{hi: 0xffffffffffffffff, lo: 0xffffffcdc3a6a23c}, ex: -3, sgn: 0x1}, // degree 4
	{rh: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0xaaaaaaaaaaaaaaaa}, rl: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0xaaaaaaa4aab50b70}, ex: -2, sgn: 0x0}, // degree 3
	{rh: u128{hi: 0x8000000000000000, lo: 0x0}, rl: u128{hi: 0x0, lo: 0xd}, ex: -1, sgn: 0x1},                                              // degree 2
	{rh: u128{hi: 0x8000000000000000, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 0, sgn: 0x0},                                               // degree 1
}

// Q_3: degree-14 polynomial for exp(z), |z| < 0.00016923 (largest degree first).
var qint_Q3 = [15]qint{
	{rh: u128{hi: 0xc9cba547af749429, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: -37, sgn: 0x0},                                             // degree 14
	{rh: u128{hi: 0xb092309ec73dd7db, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: -33, sgn: 0x0},                                             // degree 13
	{rh: u128{hi: 0x8f76c77fc6c4bda8, lo: 0xcd9aab7578033f6d}, rl: u128{hi: 0x0, lo: 0x0}, ex: -29, sgn: 0x0},                              // degree 12
	{rh: u128{hi: 0xd7322b3faa271c7d, lo: 0xb3537cbfd60dcb9}, rl: u128{hi: 0x0, lo: 0x0}, ex: -26, sgn: 0x0},                               // degree 11
	{rh: u128{hi: 0x93f27dbbc4fae397, lo: 0x780b69f6554de3d9}, rl: u128{hi: 0x0, lo: 0x0}, ex: -22, sgn: 0x0},                              // degree 10
	{rh: u128{hi: 0xb8ef1d2ab6399c7d, lo: 0x560e44741a6a8e66}, rl: u128{hi: 0x0, lo: 0x0}, ex: -19, sgn: 0x0},                              // degree 9
	{rh: u128{hi: 0xd00d00d00d00d00d, lo: 0xd00d00d00d00cf}, rl: u128{hi: 0x0, lo: 0x0}, ex: -16, sgn: 0x0},                                // degree 8
	{rh: u128{hi: 0xd00d00d00d00d00d, lo: 0xd00d00d00d00ce}, rl: u128{hi: 0xca5a80878f19216b, lo: 0xd236a7fa15252936}, ex: -13, sgn: 0x0},  // degree 7
	{rh: u128{hi: 0xb60b60b60b60b60b, lo: 0x60b60b60b60b60b6}, rl: u128{hi: 0xb60b60be6ac2e60, lo: 0x800a9987617257e3}, ex: -10, sgn: 0x0}, // degree 6
	{rh: u128{hi: 0x8888888888888888, lo: 0x8888888888888888}, rl: u128{hi: 0x888888890ac16c5a, lo: 0xf78e687c535a714}, ex: -7, sgn: 0x0},  // degree 5
	{rh: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0xaaaaaaaaaaaaaaaa}, rl: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0x6b3ad4c251cd03d5}, ex: -5, sgn: 0x0}, // degree 4
	{rh: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0xaaaaaaaaaaaaaaaa}, rl: u128{hi: 0xaaaaaaaaaaaaaaaa, lo: 0x4df8c3de374c499e}, ex: -3, sgn: 0x0}, // degree 3
	{rh: u128{hi: 0x8000000000000000, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x1446e270}, ex: -1, sgn: 0x0},                                       // degree 2
	{rh: u128{hi: 0x8000000000000000, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x262ce809}, ex: 0, sgn: 0x0},                                        // degree 1
	{rh: u128{hi: 0x8000000000000000, lo: 0x0}, rl: u128{hi: 0x0, lo: 0x0}, ex: 0, sgn: 0x0},                                               // degree 0
}
