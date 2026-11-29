// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

//go:build cmath_oracle

package crmath

import "testing"

func BenchmarkSin_CGO_Oracle(b *testing.B)   { benchUnary(b, &benchTrigX, refSin) }
func BenchmarkCos_CGO_Oracle(b *testing.B)   { benchUnary(b, &benchTrigX, refCos) }
func BenchmarkTan_CGO_Oracle(b *testing.B)   { benchUnary(b, &benchTrigX, refTan) }
func BenchmarkAsin_CGO_Oracle(b *testing.B)  { benchUnary(b, &benchUnitX, refAsin) }
func BenchmarkAcos_CGO_Oracle(b *testing.B)  { benchUnary(b, &benchUnitX, refAcos) }
func BenchmarkAtan_CGO_Oracle(b *testing.B)  { benchUnary(b, &benchAtanX, refAtan) }
func BenchmarkAtanh_CGO_Oracle(b *testing.B) { benchUnary(b, &benchUnitX, refAtanh) }
func BenchmarkExp_CGO_Oracle(b *testing.B)   { benchUnary(b, &benchExpX, refExp) }
func BenchmarkLog_CGO_Oracle(b *testing.B)   { benchUnary(b, &benchLogX, refLog) }
func BenchmarkLog2_CGO_Oracle(b *testing.B)  { benchUnary(b, &benchLogX, refLog2) }
func BenchmarkLog10_CGO_Oracle(b *testing.B) { benchUnary(b, &benchLogX, refLog10) }

func BenchmarkAtan2_CGO_Oracle(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += refAtan2(benchAtan2Y[idx], benchAtan2X[idx])
	}
	benchSink = acc
}

func BenchmarkPow_CGO_Oracle(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += refPow(benchPowX[idx], benchPowY[idx])
	}
	benchSink = acc
}
