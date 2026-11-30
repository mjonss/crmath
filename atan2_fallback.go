// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package crmath

import (
	"math"
	"math/bits"
)

// bf512 is a non-negative 512-bit normalized binary floating-point value stored
// purely on the stack (zero heap allocations).
// When !zero, limbs[7] >= 1<<63 and the represented value is:
//   (sum_{i=0..7} limbs[i] * 2^(64*i)) * 2^(exp - 512).
type bf512 struct {
	limbs [8]uint64
	exp   int32
	zero  bool
}

var (
	bf512Zero = bf512{zero: true}

	bf512One = bf512{
		limbs: [8]uint64{0, 0, 0, 0, 0, 0, 0, 1 << 63},
		exp:   1,
	}

	bf512ThreeHalves = bf512{
		limbs: [8]uint64{0, 0, 0, 0, 0, 0, 0, 0xc000000000000000},
		exp:   1,
	}

	bf512Pi = bf512{
		limbs: [8]uint64{
			0x4fe1356d6d51c246,
			0x302b0a6df25f1437,
			0xef9519b3cd3a431b,
			0x514a08798e3404dd,
			0x020bbea63b139b22,
			0x29024e088a67cc74,
			0xc4c6628b80dc1cd1,
			0xc90fdaa22168c234,
		},
		exp: 2,
	}

	bf512PiHalf = bf512{
		limbs: bf512Pi.limbs,
		exp:   1,
	}
)

func bf512FromAbsFloat64(v float64) bf512 {
	b := f64Bits(v) & 0x7fffffffffffffff
	if b == 0 {
		return bf512Zero
	}
	rawExp := int32(b >> 52)
	frac := b & ((uint64(1) << 52) - 1)
	var mant uint64
	var e int32
	if rawExp == 0 {
		mant = frac
		e = -1074
	} else {
		mant = (uint64(1) << 52) | frac
		e = rawExp - 1023 - 52
	}
	lz := bits.LeadingZeros64(mant)
	var out bf512
	out.limbs[7] = mant << uint(lz)
	out.exp = e + 64 - int32(lz)
	return out
}

func (a *bf512) approxFloat64() float64 {
	if a.zero {
		return 0.0
	}
	m := float64(a.limbs[7] >> 11)
	base := float64(m * 0x1p-53)
	scale := f64FromBits(uint64(1023+a.exp) << 52)
	return float64(base * scale)
}

func bf512Cmp(a, b *bf512) int {
	if a.zero && b.zero {
		return 0
	}
	if a.zero {
		return -1
	}
	if b.zero {
		return 1
	}
	if a.exp != b.exp {
		if a.exp < b.exp {
			return -1
		}
		return 1
	}
	for i := 7; i >= 0; i-- {
		if a.limbs[i] != b.limbs[i] {
			if a.limbs[i] < b.limbs[i] {
				return -1
			}
			return 1
		}
	}
	return 0
}

func bf512ShrLimbs(limbs *[8]uint64, shift uint) [8]uint64 {
	var out [8]uint64
	if shift >= 512 {
		return out
	}
	ws := int(shift / 64)
	bs := shift % 64
	for i := 0; i < 8-ws; i++ {
		lo := limbs[i+ws] >> bs
		var hi uint64
		if bs != 0 && i+ws+1 < 8 {
			hi = limbs[i+ws+1] << (64 - bs)
		}
		out[i] = lo | hi
	}
	return out
}

func bf512Normalize(limbs [8]uint64, exp int32) bf512 {
	top := 7
	for limbs[top] == 0 {
		if top == 0 {
			return bf512Zero
		}
		top--
	}
	ws := 7 - top
	if ws > 0 {
		for i := 7; i >= ws; i-- {
			limbs[i] = limbs[i-ws]
		}
		for i := 0; i < ws; i++ {
			limbs[i] = 0
		}
		exp -= int32(ws) * 64
	}
	lz := uint(bits.LeadingZeros64(limbs[7]))
	if lz > 0 {
		for i := 7; i >= 1; i-- {
			limbs[i] = (limbs[i] << lz) | (limbs[i-1] >> (64 - lz))
		}
		limbs[0] <<= lz
		exp -= int32(lz)
	}
	return bf512{limbs: limbs, exp: exp}
}

func bf512Add(a, b *bf512) bf512 {
	if a.zero {
		return *b
	}
	if b.zero {
		return *a
	}
	big, small := a, b
	if a.exp < b.exp {
		big, small = b, a
	}
	shift := uint(big.exp - small.exp)
	if shift >= 512 {
		return *big
	}
	s := bf512ShrLimbs(&small.limbs, shift)
	var out [8]uint64
	var carry uint64
	for i := 0; i < 8; i++ {
		out[i], carry = bits.Add64(big.limbs[i], s[i], carry)
	}
	exp := big.exp
	if carry != 0 {
		for i := 0; i < 7; i++ {
			out[i] = (out[i] >> 1) | (out[i+1] << 63)
		}
		out[7] = (out[7] >> 1) | (uint64(1) << 63)
		exp++
	}
	return bf512{limbs: out, exp: exp}
}

// bf512Sub computes a - b assuming a >= b.
func bf512Sub(a, b *bf512) bf512 {
	if b.zero {
		return *a
	}
	shift := uint(a.exp - b.exp)
	if shift >= 512 {
		return *a
	}
	s := bf512ShrLimbs(&b.limbs, shift)
	var out [8]uint64
	var borrow uint64
	for i := 0; i < 8; i++ {
		out[i], borrow = bits.Sub64(a.limbs[i], s[i], borrow)
	}
	return bf512Normalize(out, a.exp)
}

func bf512Mul(a, b *bf512) bf512 {
	if a.zero || b.zero {
		return bf512Zero
	}
	var prod [16]uint64
	for i := 0; i < 8; i++ {
		var carry uint64
		ai := a.limbs[i]
		for j := 0; j < 8; j++ {
			hi, lo := bits.Mul64(ai, b.limbs[j])
			var c1, c2 uint64
			lo, c1 = bits.Add64(lo, prod[i+j], 0)
			lo, c2 = bits.Add64(lo, carry, 0)
			prod[i+j] = lo
			carry = hi + c1 + c2
		}
		prod[i+8] = carry
	}
	exp := a.exp + b.exp
	var out [8]uint64
	var roundUp bool
	if (prod[15] >> 63) != 0 {
		copy(out[:], prod[8:16])
		roundUp = (prod[7] >> 63) != 0
	} else {
		for i := 0; i < 8; i++ {
			out[i] = (prod[i+8] << 1) | (prod[i+7] >> 63)
		}
		exp--
		roundUp = ((prod[7] >> 62) & 1) != 0
	}
	if roundUp {
		var c uint64 = 1
		for i := 0; i < 8; i++ {
			out[i], c = bits.Add64(out[i], 0, c)
		}
		if c != 0 {
			out[7] = uint64(1) << 63
			exp++
		}
	}
	return bf512{limbs: out, exp: exp}
}

func bf512Div(a, b *bf512) bf512 {
	if a.zero {
		return bf512Zero
	}
	var rem [9]uint64
	copy(rem[:8], a.limbs[:])
	div := b.limbs

	ge := func() bool {
		if rem[8] != 0 {
			return true
		}
		for i := 7; i >= 0; i-- {
			if rem[i] != div[i] {
				return rem[i] > div[i]
			}
		}
		return true
	}
	subInPlace := func() {
		var borrow uint64
		for i := 0; i < 8; i++ {
			rem[i], borrow = bits.Sub64(rem[i], div[i], borrow)
		}
		rem[8] -= borrow
	}
	shl1 := func() {
		var carry uint64
		for i := 0; i < 9; i++ {
			next := rem[i] >> 63
			rem[i] = (rem[i] << 1) | carry
			carry = next
		}
	}

	exp := a.exp - b.exp
	if ge() {
		exp++
	} else {
		shl1()
	}

	var q [8]uint64
	for bit := 511; bit >= 0; bit-- {
		if ge() {
			subInPlace()
			q[bit/64] |= uint64(1) << uint(bit%64)
		}
		shl1()
	}
	if ge() {
		var c uint64 = 1
		for i := 0; i < 8; i++ {
			q[i], c = bits.Add64(q[i], 0, c)
		}
		if c != 0 {
			q[7] = uint64(1) << 63
			exp++
		}
	}
	return bf512{limbs: q, exp: exp}
}

func bf512DivU64(a *bf512, d uint64) bf512 {
	if a.zero {
		return bf512Zero
	}
	var q [8]uint64
	var rem uint64
	for i := 7; i >= 0; i-- {
		q[i], rem = bits.Div64(rem, a.limbs[i], d)
	}
	res := bf512Normalize(q, a.exp)
	shift := uint(a.exp - res.exp)
	if shift > 0 && shift < 64 {
		// extra = (rem << shift) / d using 128-by-64 division
		hi := rem >> (64 - shift)
		lo := rem << shift
		extra, _ := bits.Div64(hi, lo, d)
		res.limbs[0] |= extra
	}
	return res
}

// bf512SqrtUnit computes sqrt(a) for a in [1, 2] using Newton-Raphson inverse
// square root (4 iterations from 53-bit f64 reach >512 bits).
func bf512SqrtUnit(a *bf512) bf512 {
	y := bf512FromAbsFloat64(1.0 / math.Sqrt(a.approxFloat64()))
	for i := 0; i < 4; i++ {
		y2 := bf512Mul(&y, &y)
		halfAY2 := bf512Mul(a, &y2)
		halfAY2.exp--
		factor := bf512Sub(&bf512ThreeHalves, &halfAY2)
		y = bf512Mul(&y, &factor)
	}
	return bf512Mul(a, &y)
}

func (a *bf512) toFloat64RN(neg bool) float64 {
	var sign uint64
	if neg {
		sign = uint64(1) << 63
	}
	if a.zero || a.exp <= -1075 {
		return f64FromBits(sign)
	}
	if a.exp >= 1025 {
		return f64FromBits(sign | 0x7ff0000000000000)
	}
	lowerNonZero := (a.limbs[0] | a.limbs[1] | a.limbs[2] | a.limbs[3] | a.limbs[4] | a.limbs[5] | a.limbs[6]) != 0
	if a.exp >= -1021 {
		mant := a.limbs[7] >> 11
		roundBit := (a.limbs[7] >> 10) & 1
		sticky := ((a.limbs[7] & 0x3ff) != 0) || lowerNonZero
		exp := a.exp
		if roundBit == 1 && (sticky || (mant&1) == 1) {
			mant++
			if mant == (uint64(1) << 53) {
				mant >>= 1
				exp++
				if exp >= 1025 {
					return f64FromBits(sign | 0x7ff0000000000000)
				}
			}
		}
		biased := uint64((exp - 1) + 1023)
		return f64FromBits(sign | (biased << 52) | (mant & ((uint64(1) << 52) - 1)))
	}
	// Subnormal: -1074 <= exp <= -1022
	sh := uint(-1021 - a.exp) // 1..=53
	total := 11 + sh          // 12..=64
	var mant, roundBit uint64
	var sticky bool
	if total == 64 {
		mant = 0
		roundBit = a.limbs[7] >> 63
		sticky = ((a.limbs[7] & ((uint64(1) << 63) - 1)) != 0) || lowerNonZero
	} else {
		mant = a.limbs[7] >> total
		roundBit = (a.limbs[7] >> (total - 1)) & 1
		smask := (uint64(1) << (total - 1)) - 1
		sticky = ((a.limbs[7] & smask) != 0) || lowerNonZero
	}
	if roundBit == 1 && (sticky || (mant&1) == 1) {
		mant++
	}
	return f64FromBits(sign | mant)
}

// bf512Atan computes atan(t) for 0 < t <= 1 to ~500 bits of precision.
func bf512Atan(t bf512) bf512 {
	var k int32
	for !t.zero && t.exp > -5 {
		t2 := bf512Mul(&t, &t)
		onePlusT2 := bf512Add(&bf512One, &t2)
		sq := bf512SqrtUnit(&onePlusT2)
		denom := bf512Add(&bf512One, &sq)
		t = bf512Div(&t, &denom)
		k++
	}

	t2 := bf512Mul(&t, &t)
	power := t
	sum := t
	denom := uint64(3)
	subNext := true
	for {
		power = bf512Mul(&power, &t2)
		term := bf512DivU64(&power, denom)
		if term.zero || term.exp < sum.exp-500 {
			break
		}
		if subNext {
			sum = bf512Sub(&sum, &term)
		} else {
			sum = bf512Add(&sum, &term)
		}
		subNext = !subNext
		denom += 2
	}
	sum.exp += k
	return sum
}

// atan2_fallback512 resolves extreme >130-bit-tie worst cases where 192-bit
// tint is insufficient (the 26 entries in upstream atan2.wc where C cr_atan2
// calls exit(1)). Uses purely stack-allocated 512-bit arithmetic (0 heap
// allocations) matching tidb-geo's Rust crmath-core fallback bit-for-bit.
func atan2_fallback512(y, x float64) float64 {
	negY := (f64Bits(y) >> 63) != 0
	negX := (f64Bits(x) >> 63) != 0
	ay := bf512FromAbsFloat64(y)
	ax := bf512FromAbsFloat64(x)

	var res bf512
	if bf512Cmp(&ay, &ax) <= 0 {
		t := bf512Div(&ay, &ax)
		a := bf512Atan(t)
		if negX {
			res = bf512Sub(&bf512Pi, &a)
		} else {
			res = a
		}
	} else {
		t := bf512Div(&ax, &ay)
		a := bf512Atan(t)
		if negX {
			res = bf512Add(&bf512PiHalf, &a)
		} else {
			res = bf512Sub(&bf512PiHalf, &a)
		}
	}
	return res.toFloat64RN(negY)
}
