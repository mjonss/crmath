// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package main

import (
	"encoding/binary"
	"fmt"
	"hash/fnv"
	"math"
	"runtime"

	"github.com/mjonss/crmath"
)

type splitMix64 struct {
	state uint64
}

func (r *splitMix64) next() uint64 {
	r.state += 0x9e3779b97f4a7c15
	z := r.state
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
	z = (z ^ (z >> 27)) * 0x94d049bb133111eb
	return z ^ (z >> 31)
}

func (r *splitMix64) nextRange(minExp, maxExp int, signed bool) float64 {
	u := r.next()
	span := uint64(maxExp - minExp + 1)
	exp := uint64(minExp+1023) + (u % span)
	mant := r.next() & ((1 << 52) - 1)
	sign := uint64(0)
	if signed && (u&(1<<63)) != 0 {
		sign = 1 << 63
	}
	return math.Float64frombits(sign | (exp << 52) | mant)
}

func (r *splitMix64) nextAnyFinite() float64 {
	for {
		u := r.next()
		if (u & 0x7ff0000000000000) != 0x7ff0000000000000 {
			return math.Float64frombits(u)
		}
	}
}

func canonBits(x float64) uint64 {
	if math.IsNaN(x) {
		return 0x7ff8000000000000
	}
	return math.Float64bits(x)
}

func hashUnary(name string, fn func(float64) float64, minExp, maxExp int, signed bool, n int) uint64 {
	h := fnv.New64a()
	var buf [8]byte
	add := func(x float64) {
		binary.LittleEndian.PutUint64(buf[:], canonBits(fn(x)))
		h.Write(buf[:])
	}
	specials := []float64{
		0, math.Copysign(0, -1), math.SmallestNonzeroFloat64, -math.SmallestNonzeroFloat64,
		1e-300, -1e-300, 0.25, -0.25, 0.5, -0.5, 1.0, -1.0,
		math.Nextafter(1.0, 0), math.Nextafter(1.0, 2),
		math.Pi / 4, math.Pi / 2, math.Pi, -math.Pi, 2 * math.Pi,
		10.0, -10.0, 709.782712893384, -745.1332191019412,
		1e20, -1e20, 1e100, math.MaxFloat64, -math.MaxFloat64,
		math.Inf(1), math.Inf(-1), math.NaN(),
	}
	for _, x := range specials {
		add(x)
	}
	rng := splitMix64{state: 0x243f6a8885a308d3 ^ uint64(len(name))}
	for i := 0; i < n; i++ {
		add(rng.nextRange(minExp, maxExp, signed))
	}
	for i := 0; i < n/4; i++ {
		add(rng.nextAnyFinite())
	}
	return h.Sum64()
}

func hashSincos(n int) uint64 {
	h := fnv.New64a()
	var buf [16]byte
	add := func(x float64) {
		s, c := crmath.Sincos(x)
		binary.LittleEndian.PutUint64(buf[0:8], canonBits(s))
		binary.LittleEndian.PutUint64(buf[8:16], canonBits(c))
		h.Write(buf[:])
	}
	specials := []float64{
		0, math.Copysign(0, -1), math.SmallestNonzeroFloat64, -math.SmallestNonzeroFloat64,
		math.Pi / 4, math.Pi / 2, math.Pi, 1e20, 1e100, math.MaxFloat64, math.Inf(1), math.NaN(),
	}
	for _, x := range specials {
		add(x)
	}
	rng := splitMix64{state: 0x13198a2e03707344}
	for i := 0; i < n; i++ {
		add(rng.nextRange(-60, 40, true))
	}
	for i := 0; i < n/4; i++ {
		add(rng.nextAnyFinite())
	}
	return h.Sum64()
}

func hashBinary(name string, fn func(float64, float64) float64, xMin, xMax int, xSigned bool, yMin, yMax int, ySigned bool, n int) uint64 {
	h := fnv.New64a()
	var buf [8]byte
	add := func(a, b float64) {
		binary.LittleEndian.PutUint64(buf[:], canonBits(fn(a, b)))
		h.Write(buf[:])
	}
	grid := []float64{
		0, math.Copysign(0, -1), math.SmallestNonzeroFloat64, -math.SmallestNonzeroFloat64,
		0.5, -0.5, 1.0, -1.0, 2.0, -2.0, 3.0, -3.0,
		math.MaxFloat64, -math.MaxFloat64, math.Inf(1), math.Inf(-1), math.NaN(),
	}
	for _, a := range grid {
		for _, b := range grid {
			add(a, b)
		}
	}
	rng := splitMix64{state: 0xa4093822299f31d0 ^ uint64(len(name))}
	for i := 0; i < n; i++ {
		add(rng.nextRange(xMin, xMax, xSigned), rng.nextRange(yMin, yMax, ySigned))
	}
	for i := 0; i < n/4; i++ {
		add(rng.nextAnyFinite(), rng.nextAnyFinite())
	}
	return h.Sum64()
}

func main() {
	const N = 200000
	fmt.Printf("# %s/%s %s\n", runtime.GOOS, runtime.GOARCH, runtime.Version())
	results := []struct {
		name string
		hash uint64
	}{
		{"Sin", hashUnary("Sin", crmath.Sin, -60, 40, true, N)},
		{"Cos", hashUnary("Cos", crmath.Cos, -60, 40, true, N)},
		{"Sincos", hashSincos(N)},
		{"Tan", hashUnary("Tan", crmath.Tan, -60, 40, true, N)},
		{"Asin", hashUnary("Asin", crmath.Asin, -60, -1, true, N)},
		{"Acos", hashUnary("Acos", crmath.Acos, -60, -1, true, N)},
		{"Atan", hashUnary("Atan", crmath.Atan, -60, 40, true, N)},
		{"Atan2", hashBinary("Atan2", crmath.Atan2, -60, 40, true, -60, 40, true, N)},
		{"Atanh", hashUnary("Atanh", crmath.Atanh, -60, -1, true, N)},
		{"Exp", hashUnary("Exp", crmath.Exp, -60, 9, true, N)},
		{"Log", hashUnary("Log", crmath.Log, -60, 60, false, N)},
		{"Log2", hashUnary("Log2", crmath.Log2, -60, 60, false, N)},
		{"Log10", hashUnary("Log10", crmath.Log10, -60, 60, false, N)},
		{"Pow", hashBinary("Pow", crmath.Pow, -10, 10, true, -6, 6, true, N)},
	}
	var combined uint64 = 14695981039346656037
	for _, r := range results {
		fmt.Printf("%-8s %016x\n", r.name, r.hash)
		combined ^= r.hash
		combined *= 1099511628211
	}
	fmt.Printf("ALL      %016x\n", combined)
}
