// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package crmath

import (
	"math"
	"math/bits"
)

// dd represents a double-double (unevaluated sum hi + lo).
type dd struct {
	hi, lo float64
}

// fastTwoSum computes s + e = x + y assuming |x| >= |y| (or x == 0).
func fastTwoSum(x, y float64) (s, e float64) {
	s = x + y
	e = (x - s) + y
	return s, e
}

// twoSum computes s + e = x + y without magnitude assumptions.
func twoSum(x, y float64) (s, e float64) {
	s = x + y
	v := s - x
	e = (x - (s - v)) + (y - v)
	return s, e
}

// mulExact computes h + l = a * b exactly using FMA.
func mulExact(a, b float64) (h, l float64) {
	h = float64(a * b)
	l = math.FMA(a, b, -h)
	return h, l
}

// u128 represents an unsigned 128-bit integer (hi*2^64 + lo).
type u128 struct {
	hi, lo uint64
}

func u128From64(x uint64) u128 {
	return u128{0, x}
}

func u128Add(a, b u128) u128 {
	lo, c := bits.Add64(a.lo, b.lo, 0)
	hi, _ := bits.Add64(a.hi, b.hi, c)
	return u128{hi, lo}
}

func u128Add64(a u128, b uint64) u128 {
	lo, c := bits.Add64(a.lo, b, 0)
	return u128{a.hi + c, lo}
}

func u128Sub(a, b u128) u128 {
	lo, br := bits.Sub64(a.lo, b.lo, 0)
	hi, _ := bits.Sub64(a.hi, b.hi, br)
	return u128{hi, lo}
}

func u128Mul64(a, b uint64) u128 {
	hi, lo := bits.Mul64(a, b)
	return u128{hi, lo}
}

func u128Mul128Lo(a, b u128) u128 {
	hi, lo := bits.Mul64(a.lo, b.lo)
	hi += a.hi*b.lo + a.lo*b.hi
	return u128{hi, lo}
}

func u128Shl(a u128, n uint) u128 {
	if n == 0 {
		return a
	}
	if n >= 128 {
		return u128{}
	}
	if n >= 64 {
		return u128{a.lo << (n - 64), 0}
	}
	return u128{(a.hi << n) | (a.lo >> (64 - n)), a.lo << n}
}

func u128Shr(a u128, n uint) u128 {
	if n == 0 {
		return a
	}
	if n >= 128 {
		return u128{}
	}
	if n >= 64 {
		return u128{0, a.hi >> (n - 64)}
	}
	return u128{a.hi >> n, (a.lo >> n) | (a.hi << (64 - n))}
}

func u128Cmp(a, b u128) int {
	if a.hi != b.hi {
		if a.hi < b.hi {
			return -1
		}
		return 1
	}
	if a.lo != b.lo {
		if a.lo < b.lo {
			return -1
		}
		return 1
	}
	return 0
}

func u128Neg(a u128) u128 {
	return u128Sub(u128{}, a)
}

func u128Clz(a u128) int {
	if a.hi != 0 {
		return bits.LeadingZeros64(a.hi)
	}
	return 64 + bits.LeadingZeros64(a.lo)
}

// roundEvenFinite rounds a finite float64 to the nearest integer, ties to even.
// Equivalent to CORE-MATH roundeven_finite.
func roundEvenFinite(x float64) float64 {
	return math.RoundToEven(x)
}

// f64Bits returns the IEEE 754 binary representation of f.
func f64Bits(f float64) uint64 {
	return math.Float64bits(f)
}

// f64FromBits returns the float64 corresponding to IEEE 754 bit pattern b.
func f64FromBits(b uint64) float64 {
	return math.Float64frombits(b)
}
