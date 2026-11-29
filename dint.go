// 128-bit floating-point arithmetic helpers (dint64_t) for log, log10, and pow.
//
// Ported from the CORE-MATH project (https://core-math.gitlabpages.inria.fr/)
// src/binary64/log/dint.h, src/binary64/log10/dint.h, src/binary64/pow/dint.h
// Copyright (c) 2022, 2023 CERN and Inria.
// Authors: Tom Hubrecht and Paul Zimmermann.
// Licensed under the MIT License.

package crmath

import "math/bits"

// dint represents a 128-bit significand floating-point value:
// (-1)^sgn * (r.hi + r.lo/2^64) * 2^(ex - 63).
type dint struct {
	r   u128
	ex  int64
	sgn uint64
}

func dint_u128AddCarry(a, b u128) (u128, uint64) {
	lo, c := bits.Add64(a.lo, b.lo, 0)
	hi, cy := bits.Add64(a.hi, b.hi, c)
	return u128{hi, lo}, cy
}

func dint_u128SubBorrow(a, b u128) (u128, uint64) {
	lo, br := bits.Sub64(a.lo, b.lo, 0)
	hi, borrow := bits.Sub64(a.hi, b.hi, br)
	return u128{hi, lo}, borrow
}

func dint_u128Or(a, b u128) u128 {
	return u128{a.hi | b.hi, a.lo | b.lo}
}

func dint_cmpI64(a, b int64) int {
	if a > b {
		return 1
	}
	if a < b {
		return -1
	}
	return 0
}

func dint_cmpU64(a, b uint64) int {
	if a > b {
		return 1
	}
	if a < b {
		return -1
	}
	return 0
}

func dint_fastExtract(x float64) (e int64, m uint64) {
	u := f64Bits(x)
	eu := (u >> 52) & 0x7ff
	m = u & (^uint64(0) >> 12)
	if eu != 0 {
		m += 1 << 52
	}
	e = int64(eu) - 0x3ff
	return e, m
}

func dint_fromFloat64(b float64) dint {
	ex, hi := dint_fastExtract(b)
	t := bits.LeadingZeros64(hi)
	var sgn uint64
	if b < 0.0 {
		sgn = 1
	}
	hi <<= uint(t)
	if t > 11 {
		ex -= int64(t - 12)
	}
	return dint{r: u128{hi, 0}, ex: ex, sgn: sgn}
}

// ============================================================================
// dint operations and tables for Log and Log10 (from log/dint.h & log10/dint.h)
// ============================================================================

var (
	dintLog_one          = dint{r: u128{0x8000000000000000, 0}, ex: 0, sgn: 0}
	dintLog_mOne         = dint{r: u128{0x8000000000000000, 0}, ex: 0, sgn: 1}
	dintLog_log2Const    = dint{r: u128{0xb17217f7d1cf79ab, 0xc9e3b39803f2f6af}, ex: -1, sgn: 0}
	dintLog_oneOverLog10 = dint{r: u128{0xde5bd8a937287195, 0x355baaafad33dc32}, ex: -2, sgn: 0}
	dintLog_zero         = dint{r: u128{0, 0}, ex: 0, sgn: 0}
)

func dintLog_cmp(a, b *dint) int {
	if c := dint_cmpI64(a.ex, b.ex); c != 0 {
		return c
	}
	if c := dint_cmpU64(a.r.hi, b.r.hi); c != 0 {
		return c
	}
	return dint_cmpU64(a.r.lo, b.r.lo)
}

func dintLog_add(a, b *dint) dint {
	if (a.r.hi | a.r.lo) == 0 {
		return *b
	}
	if (b.r.hi | b.r.lo) == 0 {
		return *a
	}
	switch dintLog_cmp(a, b) {
	case 0:
		if (a.sgn ^ b.sgn) != 0 {
			return dintLog_zero
		}
		res := *a
		res.ex++
		return res
	case -1:
		a, b = b, a
	}

	A := a.r
	B := b.r
	mEx := a.ex

	if a.ex > b.ex {
		sh := a.ex - b.ex
		if sh <= 128 {
			B = u128Add64(B, u128Shr(B, uint(sh-1)).lo&1)
		}
		if sh < 128 {
			B = u128Shr(B, uint(sh))
		} else {
			B = u128{}
		}
	}

	var C u128
	sgn := a.sgn
	if (a.sgn ^ b.sgn) != 0 {
		C = u128Sub(A, B)
	} else {
		var cy uint64
		C, cy = dint_u128AddCarry(A, B)
		if cy != 0 {
			C = u128Add64(C, C.lo&1)
			C = u128Shr(C, 1)
			C.hi |= 1 << 63
			mEx++
		}
	}

	var ex int64
	if C.hi != 0 {
		ex = int64(bits.LeadingZeros64(C.hi))
	} else if C.lo != 0 {
		ex = 64 + int64(bits.LeadingZeros64(C.lo))
	} else {
		ex = 64 + a.ex
	}
	C = u128Shl(C, uint(ex))
	return dint{r: C, ex: mEx - ex, sgn: sgn}
}

func dintLog_mul(a, b *dint) dint {
	t := u128Mul64(a.r.hi, b.r.hi)
	m1 := u128Mul64(a.r.hi, b.r.lo)
	m2 := u128Mul64(a.r.lo, b.r.hi)

	m, cy := dint_u128AddCarry(m1, m2)
	t.hi += cy
	t = u128Add64(t, m.hi)

	var ex int64
	if (t.hi >> 63) == 0 {
		ex = 1
		t = u128Shl(t, 1)
	}
	t = u128Add64(t, m.lo>>63)

	return dint{
		r:   t,
		ex:  a.ex + b.ex - ex + 1,
		sgn: a.sgn ^ b.sgn,
	}
}

func dintLog_mul2(b int64, a *dint) dint {
	if b == 0 {
		return dintLog_zero
	}
	var c uint64
	sgn := a.sgn
	if b < 0 {
		c = uint64(-b)
		sgn ^= 1
	} else {
		c = uint64(b)
	}

	t := u128Mul64(a.r.hi, c)
	m := 64
	if t.hi != 0 {
		m = bits.LeadingZeros64(t.hi)
	}
	t = u128Shl(t, uint(m))

	l := u128Mul64(a.r.lo, c)
	l = u128Shr(u128Shl(l, uint(m-1)), 63)

	var cy uint64
	t, cy = dint_u128AddCarry(l, t)
	if cy != 0 {
		t = u128Add64(t, t.lo&1)
		t = u128Shr(t, 1)
		t.hi |= 1 << 63
		m--
	}
	return dint{r: t, ex: a.ex + 64 - int64(m), sgn: sgn}
}

func dintLog_p2(z *dint) dint {
	r := dintLog_P2[0]
	for i := 1; i < len(dintLog_P2); i++ {
		r = dintLog_mul(z, &r)
		r = dintLog_add(&dintLog_P2[i], &r)
	}
	return dintLog_mul(z, &r)
}

func dintLog_log2(x *dint) dint {
	E := x.ex
	i := x.r.hi >> 55
	if x.r.hi > 0xb504f333f9de6484 {
		E++
		i >>= 1
	}
	xv := *x
	xv.ex -= E

	z := dintLog_mul(&xv, &dintLog_inverse2[i-128])
	z = dintLog_add(&dintLog_mOne, &z)

	r := dintLog_mul2(E, &dintLog_log2Const)
	p := dintLog_p2(&z)
	p = dintLog_add(&dintLog_logInv2[i-128], &p)
	return dintLog_add(&p, &r)
}

func dintLog_toFloat64(a *dint) float64 {
	r := f64FromBits((a.r.hi >> 11) | (uint64(0x3ff) << 52) | (a.sgn << 63))
	rd := 0x1p-54
	if ((a.r.hi >> 10) & 1) != 0 {
		rd += 0x1p-53
	}
	if a.sgn == 0 {
		r += rd
	} else {
		r -= rd
	}
	e := f64FromBits(uint64((a.ex+1023)&0x7ff) << 52)
	return float64(r * e)
}

var dintLog_inverse2 = [240]dint{
	{r: u128{0x8000000000000000, 0x0}, ex: 1, sgn: 0},
	{r: u128{0xfe03f80fe03f80ff, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xfc0fc0fc0fc0fc10, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xfa232cf252138ac0, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xf83e0f83e0f83e10, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xf6603d980f6603da, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xf4898d5f85bb3951, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xf2b9d6480f2b9d65, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xf0f0f0f0f0f0f0f1, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xef2eb71fc4345239, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xed7303b5cc0ed731, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xebbdb2a5c1619c8c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xea0ea0ea0ea0ea0f, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xe865ac7b7603a197, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xe6c2b4481cd8568a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xe525982af70c880f, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xe38e38e38e38e38f, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xe1fc780e1fc780e2, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xe070381c0e070382, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xdee95c4ca037ba58, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xdd67c8a60dd67c8b, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xdbeb61eed19c5958, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xda740da740da740e, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xd901b2036406c80e, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xd79435e50d79435f, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xd62b80d62b80d62c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xd4c77b03531dec0e, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xd3680d3680d3680e, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xd20d20d20d20d20e, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xd0b69fcbd2580d0c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xcf6474a8819ec8ea, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xce168a7725080ce2, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xcccccccccccccccd, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xcb8727c065c393e1, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xca4587e6b74f032a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc907da4e871146ad, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc7ce0c7ce0c7ce0d, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc6980c6980c6980d, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc565c87b5f9d4d1c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc4372f855d824ca6, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc30c30c30c30c30d, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc1e4bbd595f6e948, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xc0c0c0c0c0c0c0c1, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xbfa02fe80bfa02ff, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xbe82fa0be82fa0bf, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xbd69104707661aa3, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xbc52640bc52640bd, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xbb3ee721a54d880c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xba2e8ba2e8ba2e8c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb92143fa36f5e02f, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb81702e05c0b8171, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb70fbb5a19be3659, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb60b60b60b60b60c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb509e68a9b948220, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb40b40b40b40b40c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb30f63528917c80c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb21642c8590b2165, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb11fd3b80b11fd3c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb02c0b02c0b02c0c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xaf3addc680af3ade, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xae4c415c9882b932, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xad602b580ad602b6, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xac7691840ac76919, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xab8f69e28359cd12, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xaaaaaaaaaaaaaaab, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa9c84a47a07f5638, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa8e83f5717c0a8e9, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa80a80a80a80a80b, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa72f05397829cbc2, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa655c4392d7b73a8, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa57eb50295fad40b, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa4a9cf1d96833752, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa3d70a3d70a3d70b, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa3065e3fae7cd0e1, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa237c32b16cfd773, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa16b312ea8fc377d, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa0a0a0a0a0a0a0a1, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9fd809fd809fd80a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9f1165e7254813e3, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9e4cad23dd5f3a21, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9d89d89d89d89d8a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9cc8e160c3fb19b9, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9c09c09c09c09c0a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9b4c6f9ef03a3caa, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9a90e7d95bc609aa, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x99d722dabde58f07, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x991f1a515885fb38, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9868c809868c8099, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x97b425ed097b425f, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x97012e025c04b80a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x964fda6c0964fda7, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x95a02568095a0257, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x94f2094f2094f20a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9445809445809446, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x939a85c40939a85d, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x92f113840497889d, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x924924924924924a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x91a2b3c4d5e6f80a, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x90fdbc090fdbc091, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x905a38633e06c43b, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8fb823ee08fb823f, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8f1779d9fdc3a219, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8e78356d1408e784, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8dda520237694809, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8d3dcb08d3dcb08e, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8ca29c046514e024, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8c08c08c08c08c09, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8b70344a139bc75b, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8ad8f2fba9386823, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8a42f8705669db47, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x89ae4089ae4089af, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x891ac73ae9819b51, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8888888888888889, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x87f78087f78087f8, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8767ab5f34e47ef2, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x86d905447a34acc7, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x864b8a7de6d1d609, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x85bf37612cee3c9b, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8534085340853409, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x84a9f9c8084a9f9d, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8421084210842109, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x839930523fbe3368, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x83126e978d4fdf3c, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x828cbfbeb9a020a4, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8208208208208209, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x81848da8faf0d278, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8102040810204082, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xff00ff00ff00ff02, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe03f80fe03f80ff, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfd08e5500fd08e56, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfc0fc0fc0fc0fc11, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfb18856506ddaba7, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfa232cf252138ac1, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf92fb2211855a866, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf83e0f83e0f83e11, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf74e3fc22c700f76, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf6603d980f6603db, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf57403d5d00f5741, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf4898d5f85bb3951, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf3a0d52cba872337, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf2b9d6480f2b9d66, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf1d48bcee0d399fb, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf0f0f0f0f0f0f0f2, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf00f00f00f00f010, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xef2eb71fc4345239, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xee500ee500ee5010, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xed7303b5cc0ed731, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xec979118f3fc4da3, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xebbdb2a5c1619c8d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xeae56403ab959010, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xea0ea0ea0ea0ea10, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe939651fe2d8d35d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe865ac7b7603a198, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe79372e225fe30da, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe6c2b4481cd8568a, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe5f36cb00e5f36cc, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe525982af70c880f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe45932d7dc52100f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe38e38e38e38e38f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe2c4a6886a4c2e11, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe1fc780e1fc780e3, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe135a9c97500e137, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe070381c0e070383, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdfac1f74346c5760, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdee95c4ca037ba58, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xde27eb2c41f3d9d2, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdd67c8a60dd67c8b, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdca8f158c7f91ab9, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdbeb61eed19c5959, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdb2f171df770291a, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xda740da740da740f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd9ba4256c0366e92, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd901b2036406c80f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd84a598ec9151f44, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd79435e50d79435f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd6df43fca482f00e, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd62b80d62b80d62d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd578e97c3f5fe552, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd4c77b03531dec0e, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd4173289870ac52f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd3680d3680d3680e, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd2ba083b445250ac, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd20d20d20d20d20e, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd161543e28e50275, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd0b69fcbd2580d0c, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd00d00d00d00d00e, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcf6474a8819ec8ea, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcebcf8bb5b4169cc, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xce168a7725080ce2, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcd712752a886d243, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xccccccccccccccce, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcc29786c7607f9a0, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcb8727c065c393e1, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcae5d85f1bbd6c96, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xca4587e6b74f032a, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc9a633fcd967300e, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc907da4e871146ae, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc86a78900c86a78a, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc7ce0c7ce0c7ce0d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc73293d789b9f839, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc6980c6980c6980d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc5fe740317f9d00d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc565c87b5f9d4d1d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc4ce07b00c4ce07c, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc4372f855d824ca7, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc3a13de60495c774, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc30c30c30c30c30d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc2780613c0309e03, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc1e4bbd595f6e948, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc152500c152500c2, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc0c0c0c0c0c0c0c2, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc0300c0300c0300d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbfa02fe80bfa0300, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbf112a8ad278e8de, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbe82fa0be82fa0c0, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbdf59c91700bdf5b, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbd69104707661aa4, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbcdd535db1cc5b7c, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbc52640bc52640bd, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbbc8408cd63069a2, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbb3ee721a54d880d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbab656100bab6562, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xba2e8ba2e8ba2e8d, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb9a7862a0ff46589, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb92143fa36f5e02f, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb89bc36ce3e0453b, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb81702e05c0b8171, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb79300b79300b794, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb70fbb5a19be365a, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb68d31340e4307d9, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb60b60b60b60b60c, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb58a485518d1e7e5, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb509e68a9b948220, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb48a39d44685fe98, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb40b40b40b40b40c, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb38cf9b00b38cf9c, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb30f63528917c80c, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb2927c29da5519d0, 0x0}, ex: -1, sgn: 0},
}

var dintLog_logInv2 = [240]dint{
	{r: u128{0xb17217f7d1cf79ab, 0xc9e3b39803f2f6af}, ex: -1, sgn: 1},
	{r: u128{0xaf74155120c9011d, 0x46d235ee63073dc}, ex: -1, sgn: 1},
	{r: u128{0xad7a02e1b24efd32, 0x160864fd949b4bd3}, ex: -1, sgn: 1},
	{r: u128{0xab83d135dc633301, 0xffe6607ba902ef3b}, ex: -1, sgn: 1},
	{r: u128{0xa991713433c2b999, 0xba4aea614d05700}, ex: -1, sgn: 1},
	{r: u128{0xa7a2d41ad270c9d7, 0xcd362382a7688479}, ex: -1, sgn: 1},
	{r: u128{0xa5b7eb7cb860fb89, 0x7b6a62a0dec6e072}, ex: -1, sgn: 1},
	{r: u128{0xa3d0a93f45169a4b, 0x9594fab088c0d64}, ex: -1, sgn: 1},
	{r: u128{0xa1ecff97c91e267b, 0x1b7efae08e597e16}, ex: -1, sgn: 1},
	{r: u128{0xa00ce1092e5498c4, 0x69879c5a30cd1241}, ex: -1, sgn: 1},
	{r: u128{0x9e304061b5fda91a, 0x4603d87b6df81ac}, ex: -1, sgn: 1},
	{r: u128{0x9c5710b8cbb73a42, 0xaa554b2dd4619e63}, ex: -1, sgn: 1},
	{r: u128{0x9a81456cec642e10, 0x4d49f9aaea3cb5e0}, ex: -1, sgn: 1},
	{r: u128{0x98aed221a03458b6, 0x732f89321647b358}, ex: -1, sgn: 1},
	{r: u128{0x96dfaabd86fa1647, 0xd61188fbc94e2f14}, ex: -1, sgn: 1},
	{r: u128{0x9513c36876083696, 0xb5cbc416a2418011}, ex: -1, sgn: 1},
	{r: u128{0x934b1089a6dc93c2, 0xbf5bb3b60554e151}, ex: -1, sgn: 1},
	{r: u128{0x918586c5f5e4bf01, 0x9f92199ed1a4bab0}, ex: -1, sgn: 1},
	{r: u128{0x8fc31afe30b2c6de, 0xe300bf167e95da66}, ex: -1, sgn: 1},
	{r: u128{0x8e03c24d7300395a, 0xcddae1ccce247837}, ex: -1, sgn: 1},
	{r: u128{0x8c47720791e53314, 0x762ad19415fe25a5}, ex: -1, sgn: 1},
	{r: u128{0x8a8e1fb794b09134, 0x9eb628dba173c82d}, ex: -1, sgn: 1},
	{r: u128{0x88d7c11e3ad53cdc, 0x8a3111a707b6de2c}, ex: -1, sgn: 1},
	{r: u128{0x87244c308e670a66, 0x85e005d06dbfa8f7}, ex: -1, sgn: 1},
	{r: u128{0x8573b71682a7d21b, 0xb21f9f89c1ab80b2}, ex: -1, sgn: 1},
	{r: u128{0x83c5f8299e2b4091, 0xb8f6fafe8fbb68b8}, ex: -1, sgn: 1},
	{r: u128{0x821b05f3b01d6774, 0xdb0d58c3f7e2ea1e}, ex: -1, sgn: 1},
	{r: u128{0x8072d72d903d588c, 0x7dd1b09c70c40109}, ex: -1, sgn: 1},
	{r: u128{0xfd9ac57bd2442180, 0xaf05924d258c14c4}, ex: -2, sgn: 1},
	{r: u128{0xfa553f7018c966f4, 0x2780a545a1b54dce}, ex: -2, sgn: 1},
	{r: u128{0xf7150ab5a09f27f6, 0xa470250d40ebe8e}, ex: -2, sgn: 1},
	{r: u128{0xf3da161eed6b9ab1, 0x248d42f78d3e65d2}, ex: -2, sgn: 1},
	{r: u128{0xf0a450d139366ca7, 0x7c66eb6408ff6432}, ex: -2, sgn: 1},
	{r: u128{0xed73aa4264b0adeb, 0x5391cf4b33e42996}, ex: -2, sgn: 1},
	{r: u128{0xea481236f7d35bb2, 0x39a767a80d6d97e6}, ex: -2, sgn: 1},
	{r: u128{0xe72178c0323a1a0f, 0xcc4e1653e71d9973}, ex: -2, sgn: 1},
	{r: u128{0xe3ffce3a2aa64923, 0x8eadb651b49ac539}, ex: -2, sgn: 1},
	{r: u128{0xe0e30349fd1cec82, 0x3e8e1802aba24d5}, ex: -2, sgn: 1},
	{r: u128{0xddcb08dc0717d85c, 0x940a666c87842842}, ex: -2, sgn: 1},
	{r: u128{0xdab7d02231484a93, 0xbec20cca6efe2ac4}, ex: -2, sgn: 1},
	{r: u128{0xd7a94a92466e833c, 0xcd88bba7d0cee8df}, ex: -2, sgn: 1},
	{r: u128{0xd49f69e456cf1b7b, 0x7f53bd2e406e66e6}, ex: -2, sgn: 1},
	{r: u128{0xd19a201127d3c646, 0x279d79f51dcc7301}, ex: -2, sgn: 1},
	{r: u128{0xce995f50af69d863, 0x432f3f4f861ad6a8}, ex: -2, sgn: 1},
	{r: u128{0xcb9d1a189ab56e77, 0x7d7e9307c70c0667}, ex: -2, sgn: 1},
	{r: u128{0xc8a5431adfb44ca6, 0x48ce7c1a75e341a}, ex: -2, sgn: 1},
	{r: u128{0xc5b1cd44596fa51f, 0xf218fb8f9f9ef27f}, ex: -2, sgn: 1},
	{r: u128{0xc2c2abbb6e5fd570, 0x3337789d592e296}, ex: -2, sgn: 1},
	{r: u128{0xbfd7d1dec0a8df70, 0x37eda996244bccaf}, ex: -2, sgn: 1},
	{r: u128{0xbcf13343e7d9ec7f, 0x2afd17781bb3afea}, ex: -2, sgn: 1},
	{r: u128{0xba0ec3b633dd8b0b, 0x91dc60b2b059a609}, ex: -2, sgn: 1},
	{r: u128{0xb730773578cb90b3, 0xaa1116c3466beb6c}, ex: -2, sgn: 1},
	{r: u128{0xb45641f4e350a0d4, 0xe756eba00bc33976}, ex: -2, sgn: 1},
	{r: u128{0xb1801859d56249de, 0x98ce51fff99479cb}, ex: -2, sgn: 1},
	{r: u128{0xaeadeefacaf97d37, 0x9dd6e688ebb13b01}, ex: -2, sgn: 1},
	{r: u128{0xabdfba9e468fd6f9, 0x472ea07749ce6bd1}, ex: -2, sgn: 1},
	{r: u128{0xa9157039c51ebe72, 0xe164c759686a2207}, ex: -2, sgn: 1},
	{r: u128{0xa64f04f0b961df78, 0x54f5275c2d15c21e}, ex: -2, sgn: 1},
	{r: u128{0xa38c6e138e20d834, 0xd698298adddd7f30}, ex: -2, sgn: 1},
	{r: u128{0xa0cda11eaf46390e, 0x632438273918db7d}, ex: -2, sgn: 1},
	{r: u128{0x9e1293b9998c1dad, 0x3b035eae273a855c}, ex: -2, sgn: 1},
	{r: u128{0x9b5b3bb5f088b768, 0x5078bbe3d392be24}, ex: -2, sgn: 1},
	{r: u128{0x98a78f0e9ae71d87, 0x64dec34784707838}, ex: -2, sgn: 1},
	{r: u128{0x95f783e6e49a9cfc, 0x25004f3ef063312}, ex: -2, sgn: 1},
	{r: u128{0x934b1089a6dc93c2, 0xdf5bb3b60554e151}, ex: -2, sgn: 1},
	{r: u128{0x90a22b6875c6a1f8, 0x8e91aeba609c8876}, ex: -2, sgn: 1},
	{r: u128{0x8dfccb1ad35ca6ef, 0x9947bdb6ddcaf59a}, ex: -2, sgn: 1},
	{r: u128{0x8b5ae65d67db9acf, 0x7ba5168126a58b99}, ex: -2, sgn: 1},
	{r: u128{0x88bc74113f23def3, 0xbc5a0fe396f40f1c}, ex: -2, sgn: 1},
	{r: u128{0x86216b3b0b17188c, 0x363ceae88f720f1d}, ex: -2, sgn: 1},
	{r: u128{0x8389c3026ac3139d, 0x6adda9d2270fa1f3}, ex: -2, sgn: 1},
	{r: u128{0x80f572b1363487bc, 0xedbd0b5b3479d5f2}, ex: -2, sgn: 1},
	{r: u128{0xfcc8e3659d9bcbf1, 0x8a0cdf301431b60b}, ex: -3, sgn: 1},
	{r: u128{0xf7ad6f26e7ff2efc, 0x9cd2238f75f969ad}, ex: -3, sgn: 1},
	{r: u128{0xf29877ff38809097, 0x2b020fa1820c948d}, ex: -3, sgn: 1},
	{r: u128{0xed89ed86a44a01ab, 0x9d49f96cb88317a}, ex: -3, sgn: 1},
	{r: u128{0xe881bf932af3dac3, 0x2524848e3443e03f}, ex: -3, sgn: 1},
	{r: u128{0xe37fde37807b84e3, 0x5e9a750b6b68781c}, ex: -3, sgn: 1},
	{r: u128{0xde8439c1dec5687c, 0x9d57da945b5d0aa6}, ex: -3, sgn: 1},
	{r: u128{0xd98ec2bade71e53e, 0xd0a98f2ad65bee96}, ex: -3, sgn: 1},
	{r: u128{0xd49f69e456cf1b7a, 0x5f53bd2e406e66e7}, ex: -3, sgn: 1},
	{r: u128{0xcfb6203844b3209b, 0x18cb02f33f79c16b}, ex: -3, sgn: 1},
	{r: u128{0xcad2d6e7b80bf915, 0xcc507fb7a3d0bf69}, ex: -3, sgn: 1},
	{r: u128{0xc5f57f59c7f46156, 0x9a8b6997a402bf30}, ex: -3, sgn: 1},
	{r: u128{0xc11e0b2a8d1e0de1, 0xda631e830fd308fe}, ex: -3, sgn: 1},
	{r: u128{0xbc4c6c2a226399f6, 0x276ebcfb2016a433}, ex: -3, sgn: 1},
	{r: u128{0xb780945bab55dcea, 0xb4c7bc3d32750fd9}, ex: -3, sgn: 1},
	{r: u128{0xb2ba75f46099cf8f, 0x243c2e77904afa76}, ex: -3, sgn: 1},
	{r: u128{0xadfa035aa1ed8fdd, 0x549767e410316d2b}, ex: -3, sgn: 1},
	{r: u128{0xa93f2f250dac67d5, 0x9ad2fb8d48054add}, ex: -3, sgn: 1},
	{r: u128{0xa489ec199dab06f4, 0x59fb6cf0ecb411b7}, ex: -3, sgn: 1},
	{r: u128{0x9fda2d2cc9465c52, 0x6b2b9565f5355180}, ex: -3, sgn: 1},
	{r: u128{0x9b2fe580ac80b182, 0x11a5b944aca8705}, ex: -3, sgn: 1},
	{r: u128{0x968b08643409ceb9, 0xd5c0da506a088482}, ex: -3, sgn: 1},
	{r: u128{0x91eb89524e100d28, 0xbfd3df5c52d67e77}, ex: -3, sgn: 1},
	{r: u128{0x8d515bf11fb94f22, 0xa0713268840cbcbb}, ex: -3, sgn: 1},
	{r: u128{0x88bc74113f23def7, 0x9c5a0fe396f40f19}, ex: -3, sgn: 1},
	{r: u128{0x842cc5acf1d0344b, 0x6fecdfa819b96092}, ex: -3, sgn: 1},
	{r: u128{0xff4489cedeab2ca6, 0xe17bd40d8d9291ec}, ex: -4, sgn: 1},
	{r: u128{0xf639cc185088fe62, 0x5066e87f2c0f733d}, ex: -4, sgn: 1},
	{r: u128{0xed393b1c22351281, 0xff4e2e660317d55f}, ex: -4, sgn: 1},
	{r: u128{0xe442c00de2591b4c, 0xe96ab34ce0bccd10}, ex: -4, sgn: 1},
	{r: u128{0xdb56446d6ad8df09, 0x28112e35a60e636f}, ex: -4, sgn: 1},
	{r: u128{0xd273b2058de1bd4b, 0x36bbf837b4d320c6}, ex: -4, sgn: 1},
	{r: u128{0xc99af2eaca4c457b, 0xeaf51f66692844b2}, ex: -4, sgn: 1},
	{r: u128{0xc0cbf17a071f80e9, 0x396ffdf76a147cc2}, ex: -4, sgn: 1},
	{r: u128{0xb8069857560707a7, 0xa677b4c8bec22e0}, ex: -4, sgn: 1},
	{r: u128{0xaf4ad26cbc8e5bef, 0x9e8b8b88a14ff0c9}, ex: -4, sgn: 1},
	{r: u128{0xa6988ae903f562f1, 0x7e858f08597b3a68}, ex: -4, sgn: 1},
	{r: u128{0x9defad3e8f732186, 0x476d3b5b45f6ca02}, ex: -4, sgn: 1},
	{r: u128{0x9550252238bd2468, 0x658e5a0b811c596d}, ex: -4, sgn: 1},
	{r: u128{0x8cb9de8a32ab3694, 0x97c9859530a4514c}, ex: -4, sgn: 1},
	{r: u128{0x842cc5acf1d0344c, 0x1fecdfa819b96094}, ex: -4, sgn: 1},
	{r: u128{0xf7518e0035c3dd92, 0x606d89093278a931}, ex: -5, sgn: 1},
	{r: u128{0xe65b9e6eed965c4f, 0x609f5fe2058d5ff2}, ex: -5, sgn: 1},
	{r: u128{0xd5779687d887e0ee, 0x49dda17056e45ebb}, ex: -5, sgn: 1},
	{r: u128{0xc4a550a4fd9a19bb, 0x3e97660a23cc5402}, ex: -5, sgn: 1},
	{r: u128{0xb3e4a796a5dac213, 0x7cca0bcc06c2f8e}, ex: -5, sgn: 1},
	{r: u128{0xa33576a16f1f4c79, 0x121016bd904dc95a}, ex: -5, sgn: 1},
	{r: u128{0x9297997c68c1f4e6, 0x610db3d4dd423bc9}, ex: -5, sgn: 1},
	{r: u128{0x820aec4f3a222397, 0xb9e3aea6c444eef6}, ex: -5, sgn: 1},
	{r: u128{0xe31e9760a5578c6d, 0xf9eb2f284f31c35a}, ex: -6, sgn: 1},
	{r: u128{0xc24929464655f482, 0xda5f3cc0b3251da6}, ex: -6, sgn: 1},
	{r: u128{0xa195492cc0660519, 0x4a18dff7cdb4ae33}, ex: -6, sgn: 1},
	{r: u128{0x8102b2c49ac23a86, 0x91d082dce3ddcd08}, ex: -6, sgn: 1},
	{r: u128{0xc122451c45155150, 0xb16137f09a002b0e}, ex: -7, sgn: 1},
	{r: u128{0x8080abac46f389c4, 0x662d417ced0079c9}, ex: -7, sgn: 1},
	{r: u128{0x0, 0x0}, ex: 127, sgn: 0},
	{r: u128{0x0, 0x0}, ex: 127, sgn: 0},
	{r: u128{0xff805515885e014e, 0x435ab4da6a5bb50f}, ex: -9, sgn: 0},
	{r: u128{0xff015358833c4762, 0xbb481c8ee1416999}, ex: -8, sgn: 0},
	{r: u128{0xbee23afc0853b6a8, 0xa89782c20df350c2}, ex: -7, sgn: 0},
	{r: u128{0xfe054587e01f1e2b, 0xf6d3a69bd5eab72f}, ex: -7, sgn: 0},
	{r: u128{0x9e75221a352ba751, 0x452b7ea62f2198ea}, ex: -6, sgn: 0},
	{r: u128{0xbdc8d83ead88d518, 0x7faa638b5e00ee90}, ex: -6, sgn: 0},
	{r: u128{0xdcfe013d7c8cbfc5, 0x632dbac46f30d009}, ex: -6, sgn: 0},
	{r: u128{0xfc14d873c1980236, 0xc7e09e3de453f5fc}, ex: -6, sgn: 0},
	{r: u128{0x8d86cc491ecbfe03, 0xf1776453b7e82558}, ex: -5, sgn: 0},
	{r: u128{0x9cf43dcff5eafd2f, 0x2ad90155c8a7236a}, ex: -5, sgn: 0},
	{r: u128{0xac52dd7e4726a456, 0xa47a963a91bb3018}, ex: -5, sgn: 0},
	{r: u128{0xbba2c7b196e7e224, 0xe7950f7252c163cf}, ex: -5, sgn: 0},
	{r: u128{0xcae41876471f5bde, 0x91d00a417e330f8e}, ex: -5, sgn: 0},
	{r: u128{0xda16eb88cb8df5fb, 0x28a63ecfb66e94c0}, ex: -5, sgn: 0},
	{r: u128{0xe93b5c56d85a9083, 0xce2992bfea38e76b}, ex: -5, sgn: 0},
	{r: u128{0xf85186008b1532f9, 0xe64b8b7759978998}, ex: -5, sgn: 0},
	{r: u128{0x83acc1acc7238978, 0x5a5333c45b7f442e}, ex: -4, sgn: 0},
	{r: u128{0x8b29b7751bd7073b, 0x2e0b9ee992f2372}, ex: -4, sgn: 0},
	{r: u128{0x929fb17850a0b7be, 0x5b4d3807660516a4}, ex: -4, sgn: 0},
	{r: u128{0x9a0ebcb0de8e848e, 0x2c1bb082689ba814}, ex: -4, sgn: 0},
	{r: u128{0xa176e5f5323781d2, 0xdcf935996c92e8d4}, ex: -4, sgn: 0},
	{r: u128{0xa8d839f830c1fb40, 0x4c7343517c8ac264}, ex: -4, sgn: 0},
	{r: u128{0xb032c549ba861d83, 0x774e27bc92ce3373}, ex: -4, sgn: 0},
	{r: u128{0xb78694572b5a5cd3, 0x24cdcf68cdb2067c}, ex: -4, sgn: 0},
	{r: u128{0xbed3b36bd8966419, 0x7c0644d7d9ed08b4}, ex: -4, sgn: 0},
	{r: u128{0xc61a2eb18cd907a1, 0xe5a1532f6d5a1ac1}, ex: -4, sgn: 0},
	{r: u128{0xcd5a1231019d66d7, 0x761e3e7b171e44b2}, ex: -4, sgn: 0},
	{r: u128{0xd49369d256ab1b1f, 0x9e9154e1d5263cda}, ex: -4, sgn: 0},
	{r: u128{0xdbc6415d876d0839, 0x3e33c0c9f8824f54}, ex: -4, sgn: 0},
	{r: u128{0xe2f2a47ade3a18a8, 0xa0bf7c0b0d8bb4ef}, ex: -4, sgn: 0},
	{r: u128{0xea189eb3659aeaeb, 0x93b2a3b21f448259}, ex: -4, sgn: 0},
	{r: u128{0xf1383b7157972f48, 0x543fff0ff4f0aaf1}, ex: -4, sgn: 0},
	{r: u128{0xf85186008b153302, 0x5e4b8b7759978993}, ex: -4, sgn: 0},
	{r: u128{0xff64898edf55d548, 0x428ccfc99271dffa}, ex: -4, sgn: 0},
	{r: u128{0x8338a89652cb714a, 0xb247eb86498c2ce7}, ex: -3, sgn: 0},
	{r: u128{0x86bbf3e68472cb2f, 0xb8bd20615747126}, ex: -3, sgn: 0},
	{r: u128{0x8a3c2c233a156341, 0x9027c74fe0e6f64f}, ex: -3, sgn: 0},
	{r: u128{0x8db956a97b3d0143, 0xf023472cd739f9e1}, ex: -3, sgn: 0},
	{r: u128{0x913378c852d65be6, 0x977e3013d10f7525}, ex: -3, sgn: 0},
	{r: u128{0x94aa97c0ffa91a5d, 0x4ee3880fb7d34429}, ex: -3, sgn: 0},
	{r: u128{0x981eb8c723fe97f2, 0x1f1c134fb702d433}, ex: -3, sgn: 0},
	{r: u128{0x9b8fe100f47ba1d8, 0x4b62af189fcba0d}, ex: -3, sgn: 0},
	{r: u128{0x9efe158766314e4f, 0x4d71827efe892fc8}, ex: -3, sgn: 0},
	{r: u128{0xa2695b665be8f338, 0x4eca87c3f0f06211}, ex: -3, sgn: 0},
	{r: u128{0xa5d1b79cd2af2aca, 0x8837986ceabfbed6}, ex: -3, sgn: 0},
	{r: u128{0xa9372f1d0da1bd10, 0x580eb71e58cd36e5}, ex: -3, sgn: 0},
	{r: u128{0xac99c6ccc1042e94, 0x3dd557528315838d}, ex: -3, sgn: 0},
	{r: u128{0xaff983853c9e9e40, 0x5f105039091dd7f5}, ex: -3, sgn: 0},
	{r: u128{0xb3566a13956a86f4, 0x471b1e1574d9fd55}, ex: -3, sgn: 0},
	{r: u128{0xb6b07f38ce90e463, 0x7bb2e265d0de37e1}, ex: -3, sgn: 0},
	{r: u128{0xba07c7aa01bd2648, 0x43f9d57b324bd05f}, ex: -3, sgn: 0},
	{r: u128{0xbd5c481086c848db, 0xbb596b5030403242}, ex: -3, sgn: 0},
	{r: u128{0xc0ae050a1abf56ad, 0x2f7f8c5fa9c50d76}, ex: -3, sgn: 0},
	{r: u128{0xc3fd03290648847d, 0x30480bee4cbbd698}, ex: -3, sgn: 0},
	{r: u128{0xc74946f4436a054e, 0xf4f5cb531201c0d3}, ex: -3, sgn: 0},
	{r: u128{0xca92d4e7a2b5a3ad, 0xc983a9c5c4b3b135}, ex: -3, sgn: 0},
	{r: u128{0xcdd9b173efdc1aaa, 0x8863e007c184a1e7}, ex: -3, sgn: 0},
	{r: u128{0xd11de0ff15ab18c6, 0xd88d83d4cc613f21}, ex: -3, sgn: 0},
	{r: u128{0xd45f67e44178c612, 0x5486e73c615158b4}, ex: -3, sgn: 0},
	{r: u128{0xd79e4a7405ff96c3, 0x1300c9be67ae5da0}, ex: -3, sgn: 0},
	{r: u128{0xdada8cf47dad236d, 0xdffb833c3409ee7e}, ex: -3, sgn: 0},
	{r: u128{0xde1433a16c66b14c, 0xde744870f54f0f18}, ex: -3, sgn: 0},
	{r: u128{0xe14b42ac60c60512, 0x4e38eb8092a01f06}, ex: -3, sgn: 0},
	{r: u128{0xe47fbe3cd4d10d5b, 0x2ec0f797fdcd125c}, ex: -3, sgn: 0},
	{r: u128{0xe7b1aa704e2ee240, 0xb40faab6d2ad0841}, ex: -3, sgn: 0},
	{r: u128{0xeae10b5a7ddc8ad8, 0x806b2fc9a8038790}, ex: -3, sgn: 0},
	{r: u128{0xee0de5055f63eb01, 0x90a33316df83ba5a}, ex: -3, sgn: 0},
	{r: u128{0xf1383b7157972f4a, 0xb43fff0ff4f0aaf1}, ex: -3, sgn: 0},
	{r: u128{0xf460129552d2ff41, 0xe62e3201bb2bbdce}, ex: -3, sgn: 0},
	{r: u128{0xf7856e5ee2c9b28a, 0x76f2a1b84190a7dc}, ex: -3, sgn: 0},
	{r: u128{0xfaa852b25bd9b833, 0xa6dbfa03186e0666}, ex: -3, sgn: 0},
	{r: u128{0xfdc8c36af1f15468, 0xa3361bca696504a}, ex: -3, sgn: 0},
	{r: u128{0x8073622d6a80e631, 0xe897009015316073}, ex: -2, sgn: 0},
	{r: u128{0x82012ca5a68206d5, 0x8fde85afdd2bc88a}, ex: -2, sgn: 0},
	{r: u128{0x838dc2fe6ac868e7, 0x1a3fcbdef40100cb}, ex: -2, sgn: 0},
	{r: u128{0x851927139c871af8, 0x67bd00c38061c51f}, ex: -2, sgn: 0},
	{r: u128{0x86a35abcd5ba5901, 0x5481c3cbd925ccd2}, ex: -2, sgn: 0},
	{r: u128{0x882c5fcd7256a8c1, 0x39055a6598e7c29e}, ex: -2, sgn: 0},
	{r: u128{0x89b438149d4582f5, 0x34531dba493eb5a6}, ex: -2, sgn: 0},
	{r: u128{0x8b3ae55d5d30701a, 0xc63eab8837170480}, ex: -2, sgn: 0},
	{r: u128{0x8cc0696ea11b7b36, 0x94361c9a28d38a6a}, ex: -2, sgn: 0},
	{r: u128{0x8e44c60b4ccfd7dc, 0x1473aa01c7778679}, ex: -2, sgn: 0},
	{r: u128{0x8fc7fcf24517946a, 0x380cbe769f2c6793}, ex: -2, sgn: 0},
	{r: u128{0x914a0fde7bcb2d0e, 0xc429ed3aea197a60}, ex: -2, sgn: 0},
	{r: u128{0x92cb0086fbb1cf75, 0xa29d47c50b1182d0}, ex: -2, sgn: 0},
	{r: u128{0x944ad09ef4351af1, 0xa49827e081cb16ba}, ex: -2, sgn: 0},
	{r: u128{0x95c981d5c4e924ea, 0x45404f5aa577d6b4}, ex: -2, sgn: 0},
	{r: u128{0x974715d708e984dd, 0x6648d42840d9e6fb}, ex: -2, sgn: 0},
	{r: u128{0x98c38e4aa20c27d2, 0x846767ec990d7333}, ex: -2, sgn: 0},
	{r: u128{0x9a3eecd4c3eaa6ae, 0xdb3a7f6e6087b947}, ex: -2, sgn: 0},
	{r: u128{0x9bb93315fec2d790, 0x7f589fba0865790f}, ex: -2, sgn: 0},
	{r: u128{0x9d3262ab4a2f4e37, 0xa1ae6ba06846fae0}, ex: -2, sgn: 0},
	{r: u128{0x9eaa7d2e0fb87c35, 0xff472bc6ce648a7d}, ex: -2, sgn: 0},
	{r: u128{0xa0218434353f1de4, 0xd493efa632530acc}, ex: -2, sgn: 0},
	{r: u128{0xa197795027409daa, 0x1dd1d4a6df960357}, ex: -2, sgn: 0},
	{r: u128{0xa30c5e10e2f613e4, 0x9bd9bd99e39a20b3}, ex: -2, sgn: 0},
	{r: u128{0xa4803402004e865c, 0x31cbe0e8824116cd}, ex: -2, sgn: 0},
	{r: u128{0xa5f2fcabbbc506d8, 0x68ca4fb7ec323d74}, ex: -2, sgn: 0},
	{r: u128{0xa764b99300134d79, 0xd04d10474301862}, ex: -2, sgn: 0},
	{r: u128{0xa8d56c396fc1684c, 0x1eb067d578c4756}, ex: -2, sgn: 0},
	{r: u128{0xaa45161d6e93167b, 0x9b081cf72249f5b2}, ex: -2, sgn: 0},
	{r: u128{0xabb3b8ba2ad362a1, 0x1db6506cc17a01f5}, ex: -2, sgn: 0},
	{r: u128{0xad215587a67f0cdf, 0xe890422cb86b7cb1}, ex: -2, sgn: 0},
	{r: u128{0xae8dedfac04e5282, 0xac707b8ffc22b3e8}, ex: -2, sgn: 0},
	{r: u128{0xaff983853c9e9e3f, 0xc5105039091dd7f8}, ex: -2, sgn: 0},
	{r: u128{0xb1641795ce3ca978, 0xfaf915300e517393}, ex: -2, sgn: 0},
	{r: u128{0xb2cdab981f0f940b, 0xc857c77dc1df600f}, ex: -2, sgn: 0},
	{r: u128{0xb43640f4d8a5761f, 0xf5f080a71c34b25d}, ex: -2, sgn: 0},
	{r: u128{0xb59dd911aca1ec48, 0x1d2664cf09a0c1bf}, ex: -2, sgn: 0},
	{r: u128{0xb70475515d0f1c5e, 0x4c98c6b8be17818d}, ex: -2, sgn: 0},
	{r: u128{0xb86a1713c491aeaa, 0xd37ee2872a6f1cd6}, ex: -2, sgn: 0},
}

var dintLog_P2 = [13]dint{
	{r: u128{0x99df88a0430813ca, 0xa1cffb6e966a70f6}, ex: -4, sgn: 0},
	{r: u128{0xaaa02d43f696c3e4, 0x4dbe754667b6bc48}, ex: -4, sgn: 1},
	{r: u128{0xba2e7a1eaf856174, 0x70e5c5a5ebbe0226}, ex: -4, sgn: 0},
	{r: u128{0xccccccb9ec017492, 0xf934e28d924e76d4}, ex: -4, sgn: 1},
	{r: u128{0xe38e38e3807cfa4b, 0xc976e6cbd22e203f}, ex: -4, sgn: 0},
	{r: u128{0xfffffffffff924cc, 0x5b308e39fa7dfb5}, ex: -4, sgn: 1},
	{r: u128{0x924924924924911d, 0x862bc3d33abb3649}, ex: -3, sgn: 0},
	{r: u128{0xaaaaaaaaaaaaaaaa, 0x6637fd4b19743eec}, ex: -3, sgn: 1},
	{r: u128{0xcccccccccccccccc, 0xccc2ca18b08fe343}, ex: -3, sgn: 0},
	{r: u128{0xffffffffffffffff, 0xffffff2245823ae0}, ex: -3, sgn: 1},
	{r: u128{0xaaaaaaaaaaaaaaaa, 0xaaaaaaaaa5c48b54}, ex: -2, sgn: 0},
	{r: u128{0xffffffffffffffff, 0xffffffffffffebd8}, ex: -2, sgn: 1},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
}

// ============================================================================
// dint operations and tables for Pow (from pow/dint.h)
// ============================================================================

var (
	dintPow_one     = dint{r: u128{0x8000000000000000, 0}, ex: 0, sgn: 0}
	dintPow_mOne    = dint{r: u128{0x8000000000000000, 0}, ex: 0, sgn: 1}
	dintPow_log2    = dint{r: u128{0xb17217f7d1cf79ab, 0xc9e3b39803f2f6af}, ex: -1, sgn: 0}
	dintPow_log2Inv = dint{r: u128{0xb8aa3b295c17f0bc, 0}, ex: 12, sgn: 0}
	dintPow_zero    = dint{r: u128{0, 0}, ex: -1076, sgn: 0}
)

func dintPow_cmpAbs(a, b *dint) int {
	if a.r.hi == 0 {
		if b.r.hi == 0 {
			return 0
		}
		return -1
	}
	if b.r.hi == 0 {
		return 1
	}
	if c := dint_cmpI64(a.ex, b.ex); c != 0 {
		return c
	}
	return u128Cmp(a.r, b.r)
}

func dintPow_cmp11(a, b *dint) int {
	if c := dint_cmpI64(a.ex, b.ex); c != 0 {
		return c
	}
	return dint_cmpU64(a.r.hi, b.r.hi)
}

func dintPow_add(a, b *dint) dint {
	if (a.r.hi | a.r.lo) == 0 {
		return *b
	}
	switch dintPow_cmpAbs(a, b) {
	case 0:
		if (a.sgn ^ b.sgn) != 0 {
			return dintPow_zero
		}
		res := *a
		res.ex++
		return res
	case -1:
		a, b = b, a
	}

	A, B := a.r, b.r
	k := uint64(a.ex - b.ex)
	if k > 0 {
		if k < 128 {
			B = u128Shr(B, uint(k))
		} else {
			B = u128{}
		}
	}

	var C u128
	sgn := a.sgn
	rex := a.ex

	if (a.sgn ^ b.sgn) != 0 {
		C = u128Sub(A, B)
		var ex uint
		if C.hi != 0 {
			ex = uint(bits.LeadingZeros64(C.hi))
		} else {
			ex = 64 + uint(bits.LeadingZeros64(C.lo))
		}
		if ex > 0 {
			if k == 1 {
				C = u128Sub(u128Shl(A, ex), u128Shl(b.r, ex-1))
			} else {
				C = u128Sub(u128Shl(A, ex), u128Shl(B, ex))
			}
			rex -= int64(ex)
			ex = uint(bits.LeadingZeros64(C.hi))
		}
		C = u128Shl(C, ex)
		rex -= int64(ex)
	} else {
		var cy uint64
		C, cy = dint_u128AddCarry(A, B)
		if cy != 0 {
			C = u128Shr(C, 1)
			C.hi |= 1 << 63
			rex++
		}
	}

	return dint{r: C, ex: rex, sgn: sgn}
}

func dintPow_add11(r, a, b *dint) {
	if a.r.hi == 0 {
		*r = *b
		return
	}
	if b.r.hi == 0 {
		*r = *a
		return
	}
	switch dintPow_cmp11(a, b) {
	case 0:
		if (a.sgn ^ b.sgn) != 0 {
			*r = dintPow_zero
			return
		}
		*r = *a
		r.ex++
		return
	case -1:
		a, b = b, a
	}

	A, B := a.r.hi, b.r.hi
	if a.ex > b.ex {
		k := uint64(a.ex - b.ex)
		if k < 64 {
			B >>= uint(k)
		} else {
			B = 0
		}
	}

	var C uint64
	sgn := a.sgn
	rex := a.ex

	if (a.sgn ^ b.sgn) != 0 {
		C = A - B
		ex := uint(bits.LeadingZeros64(C))
		if ex > 0 {
			C = (A << ex) - (B << ex)
			rex -= int64(ex)
			ex = uint(bits.LeadingZeros64(C))
		}
		C <<= ex
		rex -= int64(ex)
	} else {
		C = A + B
		if C < A {
			C = (uint64(1) << 63) | (C >> 1)
			rex++
		}
	}

	r.sgn = sgn
	r.r.hi = C
	r.ex = rex
}

func dintPow_mul(a, b *dint) dint {
	bh, bl := b.r.hi, b.r.lo
	m1 := u128Mul64(a.r.hi, bl)
	m2 := u128Mul64(a.r.lo, bh)
	rr := u128Mul64(a.r.hi, bh)
	rr = u128Add(rr, u128Add(u128{0, m1.hi}, u128{0, m2.hi}))

	ex := rr.hi >> 63
	rr = u128Shl(rr, uint(1-ex))
	return dint{
		r:   rr,
		ex:  a.ex + b.ex + int64(ex),
		sgn: a.sgn ^ b.sgn,
	}
}

func dintPow_mul21(a, b *dint) dint {
	bh := b.r.hi
	hi := u128Mul64(a.r.hi, bh)
	lo := u128Mul64(a.r.lo, bh)
	rr := u128Add64(hi, lo.hi)

	ex := rr.hi >> 63
	rr = u128Shl(rr, uint(1-ex))
	return dint{
		r:   rr,
		ex:  a.ex + b.ex + int64(ex),
		sgn: a.sgn ^ b.sgn,
	}
}

func dintPow_mul11(a, b *dint) dint {
	rr := u128Mul64(a.r.hi, b.r.hi)
	ex := rr.hi >> 63
	rr = u128Shl(rr, uint(1-ex))
	return dint{
		r:   rr,
		ex:  a.ex + b.ex + int64(ex),
		sgn: a.sgn ^ b.sgn,
	}
}

func dintPow_mulInt64(a *dint, b int64) dint {
	if b == 0 {
		return dintPow_zero
	}
	var c uint64
	sgn := a.sgn
	if b < 0 {
		c = uint64(-b)
		sgn ^= 1
	} else {
		c = uint64(b)
	}

	rr := u128Mul64(a.r.hi, c)
	m := 64
	if rr.hi != 0 {
		m = bits.LeadingZeros64(rr.hi)
	}
	rr = u128Shl(rr, uint(m))
	rex := a.ex + 64 - int64(m)

	l := u128Mul64(a.r.lo, c)
	l = u128Shr(u128Shl(l, uint(m-1)), 63)

	var cy uint64
	rr, cy = dint_u128AddCarry(rr, l)
	if cy != 0 {
		rr = u128Shr(rr, 1)
		rr.hi |= 1 << 63
		rex++
	}
	return dint{r: rr, ex: rex, sgn: sgn}
}

func dintPow_toInt64(a *dint) int64 {
	if a.ex < 0 {
		return 0
	}
	r := int64(a.r.hi >> uint(63-a.ex))
	if a.sgn != 0 {
		return -r
	}
	return r
}

func dintPow_toFloat64Subnormal(a *dint) float64 {
	ex := uint64(-(1011 + a.ex)) // ex >= 12
	if ex >= 64 {
		rb := a.r.hi >> 63
		sb := (a.r.hi << 1) | a.r.lo
		ret := 0.0
		if ex == 64 && rb != 0 && sb != 0 {
			ret = 0x1p-1074
		}
		if a.sgn != 0 {
			ret = f64FromBits(f64Bits(ret) | (1 << 63))
		}
		return ret
	}

	hi := a.r.hi >> uint(ex)
	rb := (a.r.hi >> uint(ex-1)) & 1
	var sb uint64
	if (a.r.hi<<uint(65-ex)) != 0 || a.r.lo != 0 {
		sb = 1
	}
	if sb != 0 {
		hi += rb
	} else {
		hi += hi & rb
	}
	return f64FromBits(hi | (a.sgn << 63))
}

func dintPow_toFloat64(a *dint) float64 {
	if a.ex < -1022 {
		return dintPow_toFloat64Subnormal(a)
	}
	r := f64FromBits((a.r.hi >> 11) | (uint64(0x3ff) << 52) | (a.sgn << 63))
	rd := 0.0
	if ((a.r.hi >> 10) & 1) != 0 {
		rd += 0x1p-53
	}
	if (a.r.hi&0x3ff) != 0 || a.r.lo != 0 {
		rd += 0x1p-54
	}
	if a.sgn != 0 {
		rd = -rd
	}
	r += rd

	var e float64
	if a.ex > 1023 {
		if a.ex == 1024 {
			r = float64(r * 0x1p+1)
			e = 0x1p+1023
		} else {
			r = 0x1.fffffffffffffp+1023
			e = 0x1.fffffffffffffp+1023
		}
	} else {
		e = f64FromBits(uint64((a.ex+1023)&0x7ff) << 52)
	}
	return float64(r * e)
}

var dintPow_inverse21 = [92]dint{
	{r: u128{0xb500000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb300000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xb100000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xaf00000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xad80000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xab80000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xaa00000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa800000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa680000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa480000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa300000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa180000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xa000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9e80000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9d00000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9b80000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9a00000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9880000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9700000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9580000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9480000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9300000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9180000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x9080000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8f00000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8e00000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8c80000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8b80000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8a80000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8900000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8800000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8700000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8580000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8480000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8380000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8280000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8180000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xfd00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfb00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf900000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf780000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf580000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf380000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf200000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xf000000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xee80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xec80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xeb00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe900000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe780000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe600000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe480000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe300000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xe100000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdf80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xde00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdc80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xdb00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd980000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd880000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd700000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd580000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd400000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd280000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd180000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xd000000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xce80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcd80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcc00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xcb00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc980000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc880000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc700000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc600000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc500000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc380000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc280000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc180000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xc000000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbf00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbe00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbd00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xbc00000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xba80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb980000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb880000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb780000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb680000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb580000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xb480000000000000, 0x0}, ex: -1, sgn: 0},
}

var dintPow_inverse22 = [129]dint{
	{r: u128{0x8100000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80fc000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80f8000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80f4000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80f0000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80ec000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80e8000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80e4000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80e0000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80dc000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80d8000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80d4000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80d0000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80cc000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80c8000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80c4000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80c0000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80bc000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80b8000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80b4000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80b0000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80ac000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80a8000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80a4000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80a0000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x809c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8098000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8094000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8090000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x808c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8088000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8084000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8080000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x807c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8078000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8074000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8070000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x806c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8068000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8064000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8060000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x805c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8058000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8054000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8050000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x804c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8048000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8044000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8040000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x803c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8038000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8034000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8030000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x802c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8028000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8024000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8020000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x801c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8018000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8014000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8010000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x800c000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8008000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0xfff4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffec000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffe4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffdc000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffd4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffcc000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffc4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffbc000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffb4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffac000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xffa4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff9c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff94000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff8c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff84000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff7c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff74000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff6c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff64000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff5c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff54000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff4c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff44000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff3c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff34000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff2c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff24000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff1c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff14000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff0c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xff04000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfefc000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfef4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfeec000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfee4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfedc000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfed4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfecc000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfec4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfebc000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfeb4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfeac000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfea4000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe9c000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe98000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe90000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe88000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe80000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe78000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe70000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe68000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe60000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe58000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe50000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe48000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe40000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe38000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe30000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe28000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe20000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe18000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe10000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe08000000000000, 0x0}, ex: -1, sgn: 0},
	{r: u128{0xfe00000000000000, 0x0}, ex: -1, sgn: 0},
}

var dintPow_logInv21 = [92]dint{
	{r: u128{0xb1641795ce3ca97b, 0x7af915300e517391}, ex: -2, sgn: 1},
	{r: u128{0xabb3b8ba2ad362a4, 0xd5b6506cc17a01f1}, ex: -2, sgn: 1},
	{r: u128{0xa5f2fcabbbc506da, 0x64ca4fb7ec323d73}, ex: -2, sgn: 1},
	{r: u128{0xa0218434353f1de8, 0x6093efa632530ac8}, ex: -2, sgn: 1},
	{r: u128{0x9bb93315fec2d792, 0xa7589fba0865790e}, ex: -2, sgn: 1},
	{r: u128{0x95c981d5c4e924ed, 0x29404f5aa577d6b2}, ex: -2, sgn: 1},
	{r: u128{0x914a0fde7bcb2d12, 0x1429ed3aea197a5d}, ex: -2, sgn: 1},
	{r: u128{0x8b3ae55d5d30701c, 0xe63eab883717047e}, ex: -2, sgn: 1},
	{r: u128{0x86a35abcd5ba5903, 0xec81c3cbd925cccf}, ex: -2, sgn: 1},
	{r: u128{0x8073622d6a80e634, 0x6a97009015316071}, ex: -2, sgn: 1},
	{r: u128{0xf7856e5ee2c9b290, 0xc6f2a1b84190a7d7}, ex: -3, sgn: 1},
	{r: u128{0xee0de5055f63eb06, 0x98a33316df83ba57}, ex: -3, sgn: 1},
	{r: u128{0xe47fbe3cd4d10d61, 0x2ec0f797fdcd1257}, ex: -3, sgn: 1},
	{r: u128{0xdada8cf47dad2374, 0x4ffb833c3409ee78}, ex: -3, sgn: 1},
	{r: u128{0xd11de0ff15ab18c9, 0xb88d83d4cc613f20}, ex: -3, sgn: 1},
	{r: u128{0xc74946f4436a0552, 0xc4f5cb531201c0d1}, ex: -3, sgn: 1},
	{r: u128{0xbd5c481086c848df, 0x1b596b5030403240}, ex: -3, sgn: 1},
	{r: u128{0xb3566a13956a86f6, 0xff1b1e1574d9fd54}, ex: -3, sgn: 1},
	{r: u128{0xa9372f1d0da1bd17, 0x200eb71e58cd36de}, ex: -3, sgn: 1},
	{r: u128{0x9efe158766314e54, 0xc571827efe892fc4}, ex: -3, sgn: 1},
	{r: u128{0x981eb8c723fe97f4, 0xa31c134fb702d432}, ex: -3, sgn: 1},
	{r: u128{0x8db956a97b3d0148, 0x3023472cd739f9de}, ex: -3, sgn: 1},
	{r: u128{0x8338a89652cb7150, 0xc647eb86498c2ce1}, ex: -3, sgn: 1},
	{r: u128{0xf85186008b15330b, 0xe64b8b775997898d}, ex: -4, sgn: 1},
	{r: u128{0xe2f2a47ade3a18ae, 0xb0bf7c0b0d8bb4ed}, ex: -4, sgn: 1},
	{r: u128{0xd49369d256ab1b28, 0x5e9154e1d5263cd5}, ex: -4, sgn: 1},
	{r: u128{0xbed3b36bd8966422, 0x240644d7d9ed08af}, ex: -4, sgn: 1},
	{r: u128{0xb032c549ba861d8e, 0xf74e27bc92ce336a}, ex: -4, sgn: 1},
	{r: u128{0xa176e5f5323781dd, 0xd4f935996c92e8cc}, ex: -4, sgn: 1},
	{r: u128{0x8b29b7751bd70743, 0x12e0b9ee992f236d}, ex: -4, sgn: 1},
	{r: u128{0xf85186008b15330b, 0xe64b8b775997898d}, ex: -5, sgn: 1},
	{r: u128{0xda16eb88cb8df614, 0x68a63ecfb66e94ac}, ex: -5, sgn: 1},
	{r: u128{0xac52dd7e4726a463, 0x547a963a91bb3012}, ex: -5, sgn: 1},
	{r: u128{0x8d86cc491ecbfe16, 0x51776453b7e8254d}, ex: -5, sgn: 1},
	{r: u128{0xdcfe013d7c8cbfde, 0xa32dbac46f30cfff}, ex: -6, sgn: 1},
	{r: u128{0x9e75221a352ba779, 0xa52b7ea62f2198d0}, ex: -6, sgn: 1},
	{r: u128{0xbee23afc0853b6e9, 0x289782c20df350a1}, ex: -7, sgn: 1},
	{r: u128{0x0, 0x0}, ex: 127, sgn: 1},
	{r: u128{0x0, 0x0}, ex: 127, sgn: 1},
	{r: u128{0xc122451c45155104, 0xb16137f09a002b3c}, ex: -7, sgn: 0},
	{r: u128{0xa195492cc06604e6, 0x4a18dff7cdb4ae5c}, ex: -6, sgn: 0},
	{r: u128{0xe31e9760a5578c63, 0xf9eb2f284f31c35c}, ex: -6, sgn: 0},
	{r: u128{0x8a4f1f2002d46756, 0x5be970314148c645}, ex: -5, sgn: 0},
	{r: u128{0xab8ae2601e777722, 0x3b89d7f254f8d4d}, ex: -5, sgn: 0},
	{r: u128{0xcd0c3dab9ef3dd1b, 0x13b26f298aa357c8}, ex: -5, sgn: 0},
	{r: u128{0xe65b9e6eed965c36, 0xe09f5fe2058d6006}, ex: -5, sgn: 0},
	{r: u128{0x842cc5acf1d03445, 0x1fecdfa819b96098}, ex: -4, sgn: 0},
	{r: u128{0x9103dae3c2a4ec67, 0xe0863df62ab5671a}, ex: -4, sgn: 0},
	{r: u128{0xa242f01edefd6a37, 0x469355b78dc796e3}, ex: -4, sgn: 0},
	{r: u128{0xaf4ad26cbc8e5be7, 0xe8b8b88a14ff0ce}, ex: -4, sgn: 0},
	{r: u128{0xc0cbf17a071f80dc, 0xf96ffdf76a147ccc}, ex: -4, sgn: 0},
	{r: u128{0xce06196a692a41fb, 0xbe3ccc15326765f}, ex: -4, sgn: 0},
	{r: u128{0xdb56446d6ad8deff, 0xa8112e35a60e6375}, ex: -4, sgn: 0},
	{r: u128{0xe8bcbc410c9b219d, 0xaf7df76ad29e5b60}, ex: -4, sgn: 0},
	{r: u128{0xf639cc185088fe5d, 0x4066e87f2c0f7340}, ex: -4, sgn: 0},
	{r: u128{0x842cc5acf1d03445, 0x1fecdfa819b96098}, ex: -3, sgn: 0},
	{r: u128{0x8b064012593d85a5, 0x52013c7a80ad089b}, ex: -3, sgn: 0},
	{r: u128{0x91eb89524e100d23, 0x8fd3df5c52d67e7b}, ex: -3, sgn: 0},
	{r: u128{0x98dcca69d27c263b, 0x8e94203f336fc8c5}, ex: -3, sgn: 0},
	{r: u128{0x9fda2d2cc9465c4f, 0x32b9565f5355182}, ex: -3, sgn: 0},
	{r: u128{0xa6e3dc4bde0e3cdb, 0x570ff874170d2a9}, ex: -3, sgn: 0},
	{r: u128{0xab9be6480c66ea9e, 0x9ae21fd871b8d27c}, ex: -3, sgn: 0},
	{r: u128{0xb2ba75f46099cf8b, 0x2c3c2e77904afa78}, ex: -3, sgn: 0},
	{r: u128{0xb9e5c83a7e8a655b, 0xcbffe9661fe72421}, ex: -3, sgn: 0},
	{r: u128{0xc11e0b2a8d1e0ddb, 0x9a631e830fd30904}, ex: -3, sgn: 0},
	{r: u128{0xc8636dcfe5e6ca0a, 0x88e72835b3292d50}, ex: -3, sgn: 0},
	{r: u128{0xcd43bc6f5d51c3e8, 0xfbfb0e3f0fd23074}, ex: -3, sgn: 0},
	{r: u128{0xd49f69e456cf1b79, 0x5f53bd2e406e66e7}, ex: -3, sgn: 0},
	{r: u128{0xdc08b985c11e9068, 0x3b9cd767c3b1ac53}, ex: -3, sgn: 0},
	{r: u128{0xe1014558bfcda3e2, 0x35470a74be1230ec}, ex: -3, sgn: 0},
	{r: u128{0xe881bf932af3dac0, 0xc524848e3443e040}, ex: -3, sgn: 0},
	{r: u128{0xed89ed86a44a01aa, 0x11d49f96cb88317b}, ex: -3, sgn: 0},
	{r: u128{0xf52224f82557a459, 0x8dcca8d7f17fa2a9}, ex: -3, sgn: 0},
	{r: u128{0xfa3a589a6f9146d8, 0x388212895529a6fb}, ex: -3, sgn: 0},
	{r: u128{0x80f572b1363487b9, 0xf5bd0b5b3479d5f4}, ex: -2, sgn: 0},
	{r: u128{0x8389c3026ac3139b, 0x62dda9d2270fa1f4}, ex: -2, sgn: 0},
	{r: u128{0x86216b3b0b17188b, 0x163ceae88f720f1e}, ex: -2, sgn: 0},
	{r: u128{0x8a0b3f79b3bc180f, 0x49b55ea7d3730d7}, ex: -2, sgn: 0},
	{r: u128{0x8cab69dcde17d2f7, 0x3ad1aa142b94f16a}, ex: -2, sgn: 0},
	{r: u128{0x8f4f0b3c44cfa2a2, 0x586e9343c9cfdbac}, ex: -2, sgn: 0},
	{r: u128{0x934b1089a6dc93c1, 0xdf5bb3b60554e152}, ex: -2, sgn: 0},
	{r: u128{0x95f783e6e49a9cfa, 0x4a5004f3ef063313}, ex: -2, sgn: 0},
	{r: u128{0x98a78f0e9ae71d85, 0x2cdec34784707839}, ex: -2, sgn: 0},
	{r: u128{0x9b5b3bb5f088b766, 0xd878bbe3d392be25}, ex: -2, sgn: 0},
	{r: u128{0x9e1293b9998c1daa, 0x5b035eae273a855f}, ex: -2, sgn: 0},
	{r: u128{0xa22c8f029cfa45a9, 0xdb5b709e0b69e773}, ex: -2, sgn: 0},
	{r: u128{0xa4ed3f9de620f666, 0x9b5e973353638c11}, ex: -2, sgn: 0},
	{r: u128{0xa7b1bf5dd4c07d4e, 0x699db68db75e9a7f}, ex: -2, sgn: 0},
	{r: u128{0xaa7a18dbdf0d44aa, 0x604884a8dd76d08a}, ex: -2, sgn: 0},
	{r: u128{0xad4656ddf6fd070c, 0x9ea10260fe452ba2}, ex: -2, sgn: 0},
	{r: u128{0xb0168457848f5f48, 0xbb6f9fb246068d52}, ex: -2, sgn: 0},
	{r: u128{0xb2eaac6a67005513, 0xf4b716f6fec8156b}, ex: -2, sgn: 0},
}

var dintPow_logInv22 = [129]dint{
	{r: u128{0xff015358833c47e1, 0xbb481c8ee141695a}, ex: -8, sgn: 1},
	{r: u128{0xfb0933b732572a6d, 0x214cca3dd1d4796a}, ex: -8, sgn: 1},
	{r: u128{0xf710f492711d9d26, 0xfbc7b38b17b2019}, ex: -8, sgn: 1},
	{r: u128{0xf31895e84b1a6be6, 0xb76782b9e88c84cb}, ex: -8, sgn: 1},
	{r: u128{0xef2017b6cba9cf9a, 0x2dc85881664025b5}, ex: -8, sgn: 1},
	{r: u128{0xeb2779fbfdf96874, 0xce4ab4e678d0ed03}, ex: -8, sgn: 1},
	{r: u128{0xe72ebcb5ed08382b, 0xb60585f4c4bb6062}, ex: -8, sgn: 1},
	{r: u128{0xe335dfe2a3a69c2b, 0x59bcffe9d5650564}, ex: -8, sgn: 1},
	{r: u128{0xdf3ce3802c7647cd, 0x3602021fa93b1e18}, ex: -8, sgn: 1},
	{r: u128{0xdb43c78c91ea3e8c, 0x9944002534d09b3d}, ex: -8, sgn: 1},
	{r: u128{0xd74a8c05de46ce3a, 0x87aa95782311a277}, ex: -8, sgn: 1},
	{r: u128{0xd35130ea1ba18930, 0xb88be10313a1303d}, ex: -8, sgn: 1},
	{r: u128{0xcf57b63753e14083, 0xad54bc31433dddba}, ex: -8, sgn: 1},
	{r: u128{0xcb5e1beb90bdfe33, 0xe1b7d813e3f825e1}, ex: -8, sgn: 1},
	{r: u128{0xc7646204dbc0ff5e, 0x14f8c1be7370f219}, ex: -8, sgn: 1},
	{r: u128{0xc36a88813e44ae6a, 0xac27c5a6139cd30c}, ex: -8, sgn: 1},
	{r: u128{0xbf708f5ec1749d3c, 0x2d23a0744e00f594}, ex: -8, sgn: 1},
	{r: u128{0xbb76769b6e4d7f5c, 0xd235e25fb9644c31}, ex: -8, sgn: 1},
	{r: u128{0xb77c3e354d9d242b, 0x361ee0bcb5db0449}, ex: -8, sgn: 1},
	{r: u128{0xb381e62a68027106, 0x18660815da3d7963}, ex: -8, sgn: 1},
	{r: u128{0xaf876e78c5ed5b77, 0x39c357b6bfdf81b5}, ex: -8, sgn: 1},
	{r: u128{0xab8cd71e6f9ee35d, 0x5076c62c951204f6}, ex: -8, sgn: 1},
	{r: u128{0xa79220196d290d15, 0x146244d643f7fa2b}, ex: -8, sgn: 1},
	{r: u128{0xa3974967c66edba1, 0x62bb0f3208d9a1bb}, ex: -8, sgn: 1},
	{r: u128{0x9f9c530783244ad2, 0x7926e92808bd580d}, ex: -8, sgn: 1},
	{r: u128{0x9ba13cf6aace496c, 0x4819e620d5fcc068}, ex: -8, sgn: 1},
	{r: u128{0x97a6073344c2b34b, 0xdc494943d427214e}, ex: -8, sgn: 1},
	{r: u128{0x93aab1bb58284b8b, 0xdf0805c4161e404c}, ex: -8, sgn: 1},
	{r: u128{0x8faf3c8cebf6b6a8, 0x2d615caaa0514c3c}, ex: -8, sgn: 1},
	{r: u128{0x8bb3a7a606f674a0, 0x85c60c12eca0aedc}, ex: -8, sgn: 1},
	{r: u128{0x87b7f304afc0db1a, 0x4c207a522524f8de}, ex: -8, sgn: 1},
	{r: u128{0x83bc1ea6ecc00f81, 0x64243e02c6215a4f}, ex: -8, sgn: 1},
	{r: u128{0xff805515885e0250, 0x435ab4da6a5bb48d}, ex: -9, sgn: 1},
	{r: u128{0xf7882d5c7832c6cc, 0x9e06fc84b6ea5e24}, ex: -9, sgn: 1},
	{r: u128{0xef8fc61eb4b74f6e, 0x91ab122ee427cfb5}, ex: -9, sgn: 1},
	{r: u128{0xe7971f584945efae, 0x5f832513e3211643}, ex: -9, sgn: 1},
	{r: u128{0xdf9e390540da5fbe, 0x5e7b48cfeeb85aa8}, ex: -9, sgn: 1},
	{r: u128{0xd7a51321a611b0c1, 0xb36a9f58eb4ccd08}, ex: -9, sgn: 1},
	{r: u128{0xcfabada9832a4101, 0x3360751e43c7af35}, ex: -9, sgn: 1},
	{r: u128{0xc7b20898e203b01e, 0x6fab78aca91193cb}, ex: -9, sgn: 1},
	{r: u128{0xbfb823ebcc1ed344, 0xeb432409cffdad8d}, ex: -9, sgn: 1},
	{r: u128{0xb7bdff9e4a9da959, 0x793b5acf3a336462}, ex: -9, sgn: 1},
	{r: u128{0xafc39bac66434f27, 0xc3ea2cd93f316b34}, ex: -9, sgn: 1},
	{r: u128{0xa7c8f8122773f38d, 0xfc679a28e9d9f212}, ex: -9, sgn: 1},
	{r: u128{0x9fce14cb9634cba6, 0xb20f215bd3b58c61}, ex: -9, sgn: 1},
	{r: u128{0x97d2f1d4ba2c06f0, 0xd1aacedcefe9d377}, ex: -9, sgn: 1},
	{r: u128{0x8fd78f299aa0c375, 0xcbef6fac33691e95}, ex: -9, sgn: 1},
	{r: u128{0x87dbecc63e7b01ed, 0xe2f1775134c8da75}, ex: -9, sgn: 1},
	{r: u128{0xffc0154d588733c5, 0x3c742a7c76356396}, ex: -10, sgn: 1},
	{r: u128{0xefc7d18dd4485b9e, 0xca47c52b7d7ffce2}, ex: -10, sgn: 1},
	{r: u128{0xdfcf0e45fbce3e80, 0x7e4cfbd830393b88}, ex: -10, sgn: 1},
	{r: u128{0xcfd5cb6dd9ef05dd, 0x7370ae83f9e72748}, ex: -10, sgn: 1},
	{r: u128{0xbfdc08fd78c229b9, 0xe6dbb624f9739782}, ex: -10, sgn: 1},
	{r: u128{0xafe1c6ece1a058dd, 0x97fa2fd0c9dc723e}, ex: -10, sgn: 1},
	{r: u128{0x9fe705341d236102, 0x7199cd06ae5d39b3}, ex: -10, sgn: 1},
	{r: u128{0x8febc3cb332616ff, 0x7b6d1248c3e1fd40}, ex: -10, sgn: 1},
	{r: u128{0xffe0055455887de0, 0x26828c92649a3a39}, ex: -11, sgn: 1},
	{r: u128{0xdfe7839214b4e8ae, 0xda6959f7f0e01bf0}, ex: -11, sgn: 1},
	{r: u128{0xbfee023faf0c2480, 0xb47505bfa5a03b06}, ex: -11, sgn: 1},
	{r: u128{0x9ff3814d2e4a36b2, 0xa8740b91c95df537}, ex: -11, sgn: 1},
	{r: u128{0xfff0015535588833, 0x3c56c598c659c2a3}, ex: -12, sgn: 1},
	{r: u128{0xbff7008ff5e0c257, 0x379eba7e6465ff63}, ex: -12, sgn: 1},
	{r: u128{0xfff8005551558885, 0xde026e271ee0549d}, ex: -13, sgn: 1},
	{r: u128{0x0, 0x0}, ex: 127, sgn: 1},
	{r: u128{0x0, 0x0}, ex: 127, sgn: 1},
	{r: u128{0xc004802401440c26, 0xdfeb485085f6f454}, ex: -13, sgn: 0},
	{r: u128{0xa00640535a37a37a, 0x6bc1e20eac8448b4}, ex: -12, sgn: 0},
	{r: u128{0xe00c40e4bd6e4efd, 0xc72446cc1bf728bd}, ex: -12, sgn: 0},
	{r: u128{0x900a20f319a3e273, 0x569b26aaa485ea5c}, ex: -11, sgn: 0},
	{r: u128{0xb00f21bbe3e388ee, 0x5f69768284463b9b}, ex: -11, sgn: 0},
	{r: u128{0xd01522dcc4f87991, 0x14d9d76196d8043a}, ex: -11, sgn: 0},
	{r: u128{0xf01c2465c5e61b6f, 0x661e135f49a47c40}, ex: -11, sgn: 0},
	{r: u128{0x881213337898871e, 0x9a31ba0cbc030353}, ex: -10, sgn: 0},
	{r: u128{0x98169478296fad41, 0x7ad1e9c315328f7e}, ex: -10, sgn: 0},
	{r: u128{0xa81b9608fc3c50ec, 0xf105b66ec4703ede}, ex: -10, sgn: 0},
	{r: u128{0xb82117edf8832797, 0xd6aef30cd312169a}, ex: -10, sgn: 0},
	{r: u128{0xc8271a2f2689e388, 0xe6e2acf8f4d4c24a}, ex: -10, sgn: 0},
	{r: u128{0xd82d9cd48f574c00, 0x28bb3cd9f2a65fb5}, ex: -10, sgn: 0},
	{r: u128{0xe8349fe63cb35564, 0x224a96f5a7471c46}, ex: -10, sgn: 0},
	{r: u128{0xf83c236c39273972, 0xd462b63756c87e80}, ex: -10, sgn: 0},
	{r: u128{0x842213b747fec7bb, 0x3ff51287882500ed}, ex: -9, sgn: 0},
	{r: u128{0x8c2655faa6a1323f, 0x1ab9679b55f78a6b}, ex: -9, sgn: 0},
	{r: u128{0x942ad8843ee1a9cd, 0x17e4b7ac6c600cb4}, ex: -9, sgn: 0},
	{r: u128{0x9c2f9b581787cf0d, 0xfd1a09c848e3950e}, ex: -9, sgn: 0},
	{r: u128{0xa4349e7a37bc21ed, 0x318b2ddd9d0a33b4}, ex: -9, sgn: 0},
	{r: u128{0xac39e1eea7080dbc, 0x9dd91e52c79fd070}, ex: -9, sgn: 0},
	{r: u128{0xb43f65b96d55f55a, 0x72de1d99ce252efd}, ex: -9, sgn: 0},
	{r: u128{0xbc4529de92f13f58, 0xd7bd1d62ef25480d}, ex: -9, sgn: 0},
	{r: u128{0xc44b2e6220866227, 0x7f921124f1ecb59e}, ex: -9, sgn: 0},
	{r: u128{0xcc5173481f22f03f, 0x271ee1cd6d5cdf9e}, ex: -9, sgn: 0},
	{r: u128{0xd457f8949835a44e, 0xfad0cc8b5faea8cc}, ex: -9, sgn: 0},
	{r: u128{0xdc5ebe4b958e6d6b, 0xe57a0acb9d5cd4df}, ex: -9, sgn: 0},
	{r: u128{0xe465c471215e7b41, 0xc81bb5a8d789f444}, ex: -9, sgn: 0},
	{r: u128{0xec6d0b0946384a46, 0x9b1beb40437575f5}, ex: -9, sgn: 0},
	{r: u128{0xf47492180f0fafef, 0x7944509046652d99}, ex: -9, sgn: 0},
	{r: u128{0xfc7c59a18739e6e7, 0x94e51ebff53a2f15}, ex: -9, sgn: 0},
	{r: u128{0x824230d4dd36cda4, 0x8bbc7f765b13ebbe}, ex: -8, sgn: 0},
	{r: u128{0x8646551a5a617b6b, 0xf61305ef7390939c}, ex: -8, sgn: 0},
	{r: u128{0x8a4a99a34159d69f, 0x3abc32a78afd4b7b}, ex: -8, sgn: 0},
	{r: u128{0x8e4efe71988d8426, 0x17596a598cb29436}, ex: -8, sgn: 0},
	{r: u128{0x92538387669afa1b, 0x1c890bee9a9d743c}, ex: -8, sgn: 0},
	{r: u128{0x965828e6b25185ec, 0xeaafbd07b543145d}, ex: -8, sgn: 0},
	{r: u128{0x9a5cee9182b15280, 0x6517bc4112d64b17}, ex: -8, sgn: 0},
	{r: u128{0x9e61d489deeb6e53, 0xdb94a1dfd653d3a5}, ex: -8, sgn: 0},
	{r: u128{0xa266dad1ce61d1a3, 0x2ada01ce7ed36080}, ex: -8, sgn: 0},
	{r: u128{0xa66c016b58a7648c, 0xd3b36c029ea7bb5d}, ex: -8, sgn: 0},
	{r: u128{0xaa71485885800538, 0x94c529f32403828}, ex: -8, sgn: 0},
	{r: u128{0xae76af9b5ce08dfb, 0xb6b6676248bba139}, ex: -8, sgn: 0},
	{r: u128{0xb27c3735e6eedb86, 0x7bdd0c2a9c7a679a}, ex: -8, sgn: 0},
	{r: u128{0xb47f0724b1906935, 0x23deb274e953a259}, ex: -8, sgn: 0},
	{r: u128{0xb884bf4697559ffa, 0xdae7e343fa859415}, ex: -8, sgn: 0},
	{r: u128{0xbc8a97c544fdd5eb, 0x17759bff5c717993}, ex: -8, sgn: 0},
	{r: u128{0xc09090a2c35aa070, 0x52e7e4dde874dace}, ex: -8, sgn: 0},
	{r: u128{0xc496a9e11b6eb30c, 0xa88971f8277a4d11}, ex: -8, sgn: 0},
	{r: u128{0xc89ce382566de587, 0x269de85f0df92588}, ex: -8, sgn: 0},
	{r: u128{0xcca33d887dbd3a1a, 0x180d255422c3377c}, ex: -8, sgn: 0},
	{r: u128{0xd0a9b7f59af2e3a2, 0x46da70925ee85c05}, ex: -8, sgn: 0},
	{r: u128{0xd4b052cbb7d64bcf, 0x37968ceafaf7b453}, ex: -8, sgn: 0},
	{r: u128{0xd8b70e0cde601954, 0x5dfba4cfdd38a059}, ex: -8, sgn: 0},
	{r: u128{0xdcbde9bb18ba361b, 0x4ae21abe75d5a19b}, ex: -8, sgn: 0},
	{r: u128{0xe0c4e5d8713fd576, 0xd3bd4fd98a1e6fe5}, ex: -8, sgn: 0},
	{r: u128{0xe4cc0266f27d7a57, 0x33cf7d5ebfb93ad3}, ex: -8, sgn: 0},
	{r: u128{0xe8d33f68a730fd7f, 0x2743c805a4928087}, ex: -8, sgn: 0},
	{r: u128{0xecda9cdf9a4993ba, 0x5dbeb9795455a5}, ex: -8, sgn: 0},
	{r: u128{0xf0e21acdd6e7d412, 0xb6ed80852ae6fd63}, ex: -8, sgn: 0},
	{r: u128{0xf4e9b935685dbe0b, 0xf237cff1acb306b3}, ex: -8, sgn: 0},
	{r: u128{0xf8f178185a2ebfd9, 0xd81648249cece4c}, ex: -8, sgn: 0},
	{r: u128{0xfcf95778b80fbc98, 0x176cd56887ac7fe9}, ex: -8, sgn: 0},
	{r: u128{0x8080abac46f38946, 0x662d417ced007a46}, ex: -7, sgn: 0},
}

var dintPow_T12 = [64]dint{
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x8164d1f3bc030773, 0x7be56527bd14def5}, ex: 0, sgn: 0},
	{r: u128{0x82cd8698ac2ba1d7, 0x3e2a475b46520bff}, ex: 0, sgn: 0},
	{r: u128{0x843a28c3acde4046, 0x1af92eca13fd1582}, ex: 0, sgn: 0},
	{r: u128{0x85aac367cc487b14, 0xc5c95b8c2154c1b2}, ex: 0, sgn: 0},
	{r: u128{0x871f61969e8d1010, 0x3a1727c57b52a956}, ex: 0, sgn: 0},
	{r: u128{0x88980e8092da8527, 0x5df8d76c98c67563}, ex: 0, sgn: 0},
	{r: u128{0x8a14d575496efd9a, 0x80ca1d92c3680c2}, ex: 0, sgn: 0},
	{r: u128{0x8b95c1e3ea8bd6e6, 0xfbe4628758a53c90}, ex: 0, sgn: 0},
	{r: u128{0x8d1adf5b7e5ba9e5, 0xb4c7b4968e41ad36}, ex: 0, sgn: 0},
	{r: u128{0x8ea4398b45cd53c0, 0x2dc0144c8783d4c6}, ex: 0, sgn: 0},
	{r: u128{0x9031dc431466b1dc, 0x775814a8494e87e2}, ex: 0, sgn: 0},
	{r: u128{0x91c3d373ab11c336, 0xfd6d8e0ae5ac9d8}, ex: 0, sgn: 0},
	{r: u128{0x935a2b2f13e6e92b, 0xd339940e9d924ee7}, ex: 0, sgn: 0},
	{r: u128{0x94f4efa8fef70961, 0x2e8afad12551de54}, ex: 0, sgn: 0},
	{r: u128{0x96942d3720185a00, 0x48ea9b683a9c22c5}, ex: 0, sgn: 0},
	{r: u128{0x9837f0518db8a96f, 0x46ad23182e42f6f6}, ex: 0, sgn: 0},
	{r: u128{0x99e0459320b7fa64, 0xe43086cb34b5fcaf}, ex: 0, sgn: 0},
	{r: u128{0x9b8d39b9d54e5538, 0xa2a817a2a3cc3f1f}, ex: 0, sgn: 0},
	{r: u128{0x9d3ed9a72cffb750, 0xde494cf050e99b0b}, ex: 0, sgn: 0},
	{r: u128{0x9ef5326091a111ad, 0xa0911f09ebb9fdd1}, ex: 0, sgn: 0},
	{r: u128{0xa0b0510fb9714fc2, 0x192dc79edb0fd9a9}, ex: 0, sgn: 0},
	{r: u128{0xa27043030c496818, 0x9b7a04ef80cfdea8}, ex: 0, sgn: 0},
	{r: u128{0xa43515ae09e6809e, 0xd1db4831781e1ef}, ex: 0, sgn: 0},
	{r: u128{0xa5fed6a9b15138ea, 0x1cbd7f621710701b}, ex: 0, sgn: 0},
	{r: u128{0xa7cd93b4e9653569, 0x9ec5b4d5039f72af}, ex: 0, sgn: 0},
	{r: u128{0xa9a15ab4ea7c0ef8, 0x541e24ec3531fa73}, ex: 0, sgn: 0},
	{r: u128{0xab7a39b5a93ed337, 0x658023b2759e0079}, ex: 0, sgn: 0},
	{r: u128{0xad583eea42a14ac6, 0x4980a8c8f59a2ec4}, ex: 0, sgn: 0},
	{r: u128{0xaf3b78ad690a4374, 0xdf26101ccbb35033}, ex: 0, sgn: 0},
	{r: u128{0xb123f581d2ac258f, 0x87d037e96d215d8e}, ex: 0, sgn: 0},
	{r: u128{0xb311c412a9112489, 0x3ecf14dc798a519c}, ex: 0, sgn: 0},
	{r: u128{0xb504f333f9de6484, 0x597d89b3754abe9f}, ex: 0, sgn: 0},
	{r: u128{0xb6fd91e328d17791, 0x7165f0ddd541a5a}, ex: 0, sgn: 0},
	{r: u128{0xb8fbaf4762fb9ee9, 0x1b879778566b65a2}, ex: 0, sgn: 0},
	{r: u128{0xbaff5ab2133e45fb, 0x74d519d24593838c}, ex: 0, sgn: 0},
	{r: u128{0xbd08a39f580c36be, 0xa8811fb66d0faf7a}, ex: 0, sgn: 0},
	{r: u128{0xbf1799b67a731082, 0xe815d0abcbf0b851}, ex: 0, sgn: 0},
	{r: u128{0xc12c4cca66709456, 0x7c457d59a50087b5}, ex: 0, sgn: 0},
	{r: u128{0xc346ccda24976407, 0x20ec856128b83a42}, ex: 0, sgn: 0},
	{r: u128{0xc5672a115506dadd, 0x3e2ad0c964dd9f37}, ex: 0, sgn: 0},
	{r: u128{0xc78d74c8abb9b15c, 0xc13a2e3976c0277e}, ex: 0, sgn: 0},
	{r: u128{0xc9b9bd866e2f27a2, 0x80e1f92a0511697e}, ex: 0, sgn: 0},
	{r: u128{0xcbec14fef2727c5c, 0xf4907c8f45ebf6dd}, ex: 0, sgn: 0},
	{r: u128{0xce248c151f8480e3, 0xe235838f95f2c6ed}, ex: 0, sgn: 0},
	{r: u128{0xd06333daef2b2594, 0xd6d45c6559a4d502}, ex: 0, sgn: 0},
	{r: u128{0xd2a81d91f12ae45a, 0x12248e57c3de4028}, ex: 0, sgn: 0},
	{r: u128{0xd4f35aabcfedfa1f, 0x5921deffa6262c5b}, ex: 0, sgn: 0},
	{r: u128{0xd744fccad69d6af4, 0x39a68bb9902d3fde}, ex: 0, sgn: 0},
	{r: u128{0xd99d15c278afd7b5, 0xfe873deca3e12bac}, ex: 0, sgn: 0},
	{r: u128{0xdbfbb797daf23755, 0x3d840d5a9e29aa64}, ex: 0, sgn: 0},
	{r: u128{0xde60f4825e0e9123, 0xdd07a2d9e8466859}, ex: 0, sgn: 0},
	{r: u128{0xe0ccdeec2a94e111, 0x65895048dd333ca}, ex: 0, sgn: 0},
	{r: u128{0xe33f8972be8a5a51, 0x9bfe90795980eed}, ex: 0, sgn: 0},
	{r: u128{0xe5b906e77c8348a8, 0x1e5e8f4a4edbb0ed}, ex: 0, sgn: 0},
	{r: u128{0xe8396a503c4bdc68, 0x791790d0ac70c7de}, ex: 0, sgn: 0},
	{r: u128{0xeac0c6e7dd24392e, 0xd02d75b3706e54fb}, ex: 0, sgn: 0},
	{r: u128{0xed4f301ed9942b84, 0x600d2db6a64bfb12}, ex: 0, sgn: 0},
	{r: u128{0xefe4b99bdcdaf5cb, 0x46561cf6948db913}, ex: 0, sgn: 0},
	{r: u128{0xf281773c59ffb139, 0xe8980a9cc8f47a4b}, ex: 0, sgn: 0},
	{r: u128{0xf5257d152486cc2c, 0x7b9d0c7aed980fc3}, ex: 0, sgn: 0},
	{r: u128{0xf7d0df730ad13bb8, 0xfe90d496d60fb6eb}, ex: 0, sgn: 0},
	{r: u128{0xfa83b2db722a033a, 0x7c25bb14315d7fcd}, ex: 0, sgn: 0},
	{r: u128{0xfd3e0c0cf486c174, 0x853f3a5931e0ee03}, ex: 0, sgn: 0},
}

var dintPow_T22 = [64]dint{
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
	{r: u128{0x80058baf7fee3b5d, 0x1c718b38e549cb93}, ex: 0, sgn: 0},
	{r: u128{0x800b179c82028fd0, 0x945e54e2ae18f2f0}, ex: 0, sgn: 0},
	{r: u128{0x8010a3c708e73282, 0x2b96d62d51c15a07}, ex: 0, sgn: 0},
	{r: u128{0x8016302f17467628, 0x3690dfe44d11d008}, ex: 0, sgn: 0},
	{r: u128{0x801bbcd4afcacb08, 0xe23a986bd3e626f0}, ex: 0, sgn: 0},
	{r: u128{0x802149b7d51ebefb, 0x7bdbadbc888aeb29}, ex: 0, sgn: 0},
	{r: u128{0x8026d6d889ecfd69, 0xb904bbfb40d3a2b7}, ex: 0, sgn: 0},
	{r: u128{0x802c6436d0e04f50, 0xff8ce94a6797b3ce}, ex: 0, sgn: 0},
	{r: u128{0x8031f1d2aca39b43, 0xad9db772901d96b6}, ex: 0, sgn: 0},
	{r: u128{0x80377fac1fe1e56a, 0x61cd0bffd7cfc683}, ex: 0, sgn: 0},
	{r: u128{0x803d0dc32d464f85, 0x43456f71b96affd4}, ex: 0, sgn: 0},
	{r: u128{0x80429c17d77c18ed, 0x49fc841afba9c3c6}, ex: 0, sgn: 0},
	{r: u128{0x80482aaa212e9e95, 0x86f7b54f6c45c85e}, ex: 0, sgn: 0},
	{r: u128{0x804db97a0d095b0c, 0x6c9f1f7d1efcfe68}, ex: 0, sgn: 0},
	{r: u128{0x805348879db7e67d, 0x171eb1ceef1d1f28}, ex: 0, sgn: 0},
	{r: u128{0x8058d7d2d5e5f6b0, 0x94d589f608ee4aa2}, ex: 0, sgn: 0},
	{r: u128{0x805e675bb83f5f0f, 0x2ed38ab8472b2144}, ex: 0, sgn: 0},
	{r: u128{0x8063f722477010a1, 0xb1652de1378af1a1}, ex: 0, sgn: 0},
	{r: u128{0x8069872686241a12, 0xb4ad9233a0390cad}, ex: 0, sgn: 0},
	{r: u128{0x806f17687707a7af, 0xe54ec5f966eb1872}, ex: 0, sgn: 0},
	{r: u128{0x8074a7e81cc7036b, 0x4d204ecfc11f4aab}, ex: 0, sgn: 0},
	{r: u128{0x807a38a57a0e94dc, 0x9bf3ef4d9be2d1e4}, ex: 0, sgn: 0},
	{r: u128{0x807fc9a0918ae142, 0x7068ab2230585d13}, ex: 0, sgn: 0},
	{r: u128{0x80855ad965e88b83, 0xa0cc0a49c10ea66b}, ex: 0, sgn: 0},
	{r: u128{0x808aec4ff9d45430, 0x84099bf6830f2768}, ex: 0, sgn: 0},
	{r: u128{0x80907e044ffb1984, 0x3aa8b9cbbc65a8ab}, ex: 0, sgn: 0},
	{r: u128{0x80960ff66b09d765, 0xf7d88c0928ba3947}, ex: 0, sgn: 0},
	{r: u128{0x809ba2264dada76a, 0x4a8a4f44bb703db6}, ex: 0, sgn: 0},
	{r: u128{0x80a13493fa93c0d4, 0x6699dc50dd96b774}, ex: 0, sgn: 0},
	{r: u128{0x80a6c73f74697897, 0x6e0472ed4ccfa2e0}, ex: 0, sgn: 0},
	{r: u128{0x80ac5a28bddc4157, 0xba2dc7e0c72e51ba}, ex: 0, sgn: 0},
	{r: u128{0x80b1ed4fd999ab6c, 0x25335719b6e6fd20}, ex: 0, sgn: 0},
	{r: u128{0x80b780b4ca4f64df, 0x534dfa7417846aa4}, ex: 0, sgn: 0},
	{r: u128{0x80bd145792ab3970, 0xfc41c5c2d5336ccc}, ex: 0, sgn: 0},
	{r: u128{0x80c2a838355b1297, 0x34dc28baed8f3fde}, ex: 0, sgn: 0},
	{r: u128{0x80c83c56b50cf77f, 0xb880575ea03548c1}, ex: 0, sgn: 0},
	{r: u128{0x80cdd0b3146f0d11, 0x32c1f98704428c71}, ex: 0, sgn: 0},
	{r: u128{0x80d3654d562f95ec, 0x890e222a5eb95372}, ex: 0, sgn: 0},
	{r: u128{0x80d8fa257cfcf26e, 0x24628efd9ca9d59b}, ex: 0, sgn: 0},
	{r: u128{0x80de8f3b8b85a0af, 0x3b13310f5ad57fb1}, ex: 0, sgn: 0},
	{r: u128{0x80e4248f84783c87, 0x1a9dfefaeb616564}, ex: 0, sgn: 0},
	{r: u128{0x80e9ba216a837f8c, 0x718d1151d109bf98}, ex: 0, sgn: 0},
	{r: u128{0x80ef4ff140564116, 0x996709da2e25f04c}, ex: 0, sgn: 0},
	{r: u128{0x80f4e5ff089f763e, 0xe0adc640acaa6b0b}, ex: 0, sgn: 0},
	{r: u128{0x80fa7c4ac60e31e1, 0xd4eb5edc6b341283}, ex: 0, sgn: 0},
	{r: u128{0x810012d47b51a4a0, 0x8ccd7223820719e3}, ex: 0, sgn: 0},
	{r: u128{0x8105a99c2b191ce1, 0xf24ebd6eb9ca4292}, ex: 0, sgn: 0},
	{r: u128{0x810b40a1d81406d4, 0xcef03ab14a66550}, ex: 0, sgn: 0},
	{r: u128{0x8110d7e584f1ec6d, 0x4bf94297d1519822}, ex: 0, sgn: 0},
	{r: u128{0x81166f673462756d, 0xd0d8372f966cf15e}, ex: 0, sgn: 0},
	{r: u128{0x811c0726e9156760, 0xb97931db7b7be2ec}, ex: 0, sgn: 0},
	{r: u128{0x81219f24a5baa59d, 0x6abd3b0eab9c7048}, ex: 0, sgn: 0},
	{r: u128{0x812737606d023148, 0xdaf888e96508151a}, ex: 0, sgn: 0},
	{r: u128{0x812ccfda419c2956, 0xdc8046821f46122e}, ex: 0, sgn: 0},
	{r: u128{0x813268922638ca8b, 0x6846ad73a8d9027f}, ex: 0, sgn: 0},
	{r: u128{0x813801881d886f7b, 0xe885724f14131287}, ex: 0, sgn: 0},
	{r: u128{0x813d9abc2a3b9090, 0x83768490519df895}, ex: 0, sgn: 0},
	{r: u128{0x8143342e4f02c405, 0x661b22b45e25de18}, ex: 0, sgn: 0},
	{r: u128{0x8148cdde8e8ebdec, 0xf11430fef78c6ee}, ex: 0, sgn: 0},
	{r: u128{0x814e67cceb90502c, 0x99775205944eadc4}, ex: 0, sgn: 0},
	{r: u128{0x815401f968b86a87, 0x7de463a40d18261}, ex: 0, sgn: 0},
	{r: u128{0x81599c6408b81a94, 0x8f4a0b6748df7960}, ex: 0, sgn: 0},
	{r: u128{0x815f370cce408bc8, 0xe2404468cfe5ab9f}, ex: 0, sgn: 0},
}

var dintPow_P2 = [9]dint{
	{r: u128{0xe38e3954a09e560e, 0x0}, ex: -4, sgn: 0},
	{r: u128{0x800000399d09d767, 0x0}, ex: -3, sgn: 1},
	{r: u128{0x9249249249248676, 0x0}, ex: -3, sgn: 0},
	{r: u128{0xaaaaaaaaaaaa9fdd, 0x0}, ex: -3, sgn: 1},
	{r: u128{0xcccccccccccccccc, 0xcccdc5fe0ef93b8d}, ex: -3, sgn: 0},
	{r: u128{0x8000000000000000, 0x600135b960d8}, ex: -2, sgn: 1},
	{r: u128{0xaaaaaaaaaaaaaaaa, 0xaaaaaaaaaaa77b5e}, ex: -2, sgn: 0},
	{r: u128{0xffffffffffffffff, 0xfffffffffffe33ca}, ex: -2, sgn: 1},
	{r: u128{0x8000000000000000, 0x0}, ex: 0, sgn: 0},
}

var dintPow_Q2 = [8]dint{
	{r: u128{0xd00d00cd98416862, 0x0}, ex: -13, sgn: 0},
	{r: u128{0xb60b60b932146a54, 0x0}, ex: -10, sgn: 0},
	{r: u128{0x8888888888888897, 0x0}, ex: -7, sgn: 0},
	{r: u128{0xaaaaaaaaaaaaaaa3, 0x0}, ex: -5, sgn: 0},
	{r: u128{0xaaaaaaaaaaaaaaaa, 0xaaaaaa6a1e0776ae}, ex: -3, sgn: 0},
	{r: u128{0x8000000000000000, 0xc06f3cd29}, ex: -1, sgn: 0},
	{r: u128{0x8000000000000000, 0x88}, ex: 0, sgn: 0},
	{r: u128{0xffffffffffffffff, 0xffffffffffffffd0}, ex: -1, sgn: 0},
}
