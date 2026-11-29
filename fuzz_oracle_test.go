// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

//go:build cmath_oracle

package crmath

import (
	"math"
	"testing"
)

func FuzzOracleUnary(f *testing.F) {
	seedFuzzFloats(f)
	f.Fuzz(func(t *testing.T, u uint64) {
		x := math.Float64frombits(u)
		pairs := []struct {
			name string
			got  float64
			want float64
		}{
			{"Sin", Sin(x), refSin(x)},
			{"Cos", Cos(x), refCos(x)},
			{"Tan", Tan(x), refTan(x)},
			{"Asin", Asin(x), refAsin(x)},
			{"Acos", Acos(x), refAcos(x)},
			{"Atan", Atan(x), refAtan(x)},
			{"Atanh", Atanh(x), refAtanh(x)},
			{"Exp", Exp(x), refExp(x)},
			{"Log", Log(x), refLog(x)},
			{"Log2", Log2(x), refLog2(x)},
			{"Log10", Log10(x), refLog10(x)},
		}
		for _, p := range pairs {
			if !sameFloat(p.got, p.want) {
				t.Fatalf("%s(%016x): got %016x, want %016x", p.name, u, math.Float64bits(p.got), math.Float64bits(p.want))
			}
		}
		gs, gc := Sincos(x)
		ws, wc := refSincos(x)
		if !sameFloat(gs, ws) || !sameFloat(gc, wc) {
			t.Fatalf("Sincos(%016x): got (%016x,%016x), want (%016x,%016x)", u, math.Float64bits(gs), math.Float64bits(gc), math.Float64bits(ws), math.Float64bits(wc))
		}
	})
}

func FuzzOracleBinary(f *testing.F) {
	f.Add(uint64(0x3ff0000000000000), uint64(0x4000000000000000))
	f.Add(uint64(0xbff0000000000000), uint64(0x4008000000000000))
	f.Fuzz(func(t *testing.T, u1, u2 uint64) {
		a := math.Float64frombits(u1)
		b := math.Float64frombits(u2)
		if g, w := Atan2(a, b), refAtan2Safe(a, b); !sameFloat(g, w) {
			t.Fatalf("Atan2(%016x,%016x): got %016x, want %016x", u1, u2, math.Float64bits(g), math.Float64bits(w))
		}
		if g, w := Pow(a, b), refPow(a, b); !sameFloat(g, w) {
			t.Fatalf("Pow(%016x,%016x): got %016x, want %016x", u1, u2, math.Float64bits(g), math.Float64bits(w))
		}
	})
}
