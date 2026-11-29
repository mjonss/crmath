// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

package crmath

import (
	"math"
	"testing"
)

const benchN = 4096

var (
	benchSink  float64
	benchSink2 float64

	benchTrigX  [benchN]float64 // [-pi, pi] (realistic geo/SQL range)
	benchUnitX  [benchN]float64 // [-0.99, 0.99] (asin, acos, atanh)
	benchAtanX  [benchN]float64 // [-10, 10]
	benchAtan2Y [benchN]float64
	benchAtan2X [benchN]float64
	benchExpX   [benchN]float64 // [-50, 50]
	benchLogX   [benchN]float64 // [1e-6, 1e6]
	benchPowX   [benchN]float64 // [0.1, 100]
	benchPowY   [benchN]float64 // [-5, 5]

	// Realistic WGS84 coordinate pairs (radians) for geo benchmarks.
	benchLat1 [benchN]float64
	benchLon1 [benchN]float64
	benchLat2 [benchN]float64
	benchLon2 [benchN]float64
)

func init() {
	// Deterministic LCG/SplitMix64 for reproducible benchmark datasets.
	var s uint64 = 0x9e3779b97f4a7c15
	nextU := func() float64 {
		s += 0x9e3779b97f4a7c15
		z := s
		z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
		z = (z ^ (z >> 27)) * 0x94d049bb133111eb
		z ^= z >> 31
		return float64(z>>11) * 0x1p-53 // [0, 1)
	}
	for i := 0; i < benchN; i++ {
		benchTrigX[i] = (nextU()*2 - 1) * math.Pi
		benchUnitX[i] = (nextU()*2 - 1) * 0.99
		benchAtanX[i] = (nextU()*2 - 1) * 10.0
		benchAtan2Y[i] = (nextU()*2 - 1) * 10.0
		benchAtan2X[i] = (nextU()*2 - 1) * 10.0
		benchExpX[i] = (nextU()*2 - 1) * 50.0
		benchLogX[i] = math.Exp((nextU()*2 - 1) * 13.8)
		benchPowX[i] = 0.1 + nextU()*99.9
		benchPowY[i] = (nextU()*2 - 1) * 5.0

		benchLat1[i] = (nextU()*2 - 1) * (85.0 * math.Pi / 180.0)
		benchLon1[i] = (nextU()*2 - 1) * math.Pi
		benchLat2[i] = (nextU()*2 - 1) * (85.0 * math.Pi / 180.0)
		benchLon2[i] = (nextU()*2 - 1) * math.Pi
	}
}

func benchUnary(b *testing.B, data *[benchN]float64, fn func(float64) float64) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		acc += fn(data[i&(benchN-1)])
	}
	benchSink = acc
}

func BenchmarkSin_CRMath(b *testing.B)   { benchUnary(b, &benchTrigX, Sin) }
func BenchmarkSin_Stdlib(b *testing.B)   { benchUnary(b, &benchTrigX, math.Sin) }
func BenchmarkCos_CRMath(b *testing.B)   { benchUnary(b, &benchTrigX, Cos) }
func BenchmarkCos_Stdlib(b *testing.B)   { benchUnary(b, &benchTrigX, math.Cos) }
func BenchmarkTan_CRMath(b *testing.B)   { benchUnary(b, &benchTrigX, Tan) }
func BenchmarkTan_Stdlib(b *testing.B)   { benchUnary(b, &benchTrigX, math.Tan) }
func BenchmarkAsin_CRMath(b *testing.B)  { benchUnary(b, &benchUnitX, Asin) }
func BenchmarkAsin_Stdlib(b *testing.B)  { benchUnary(b, &benchUnitX, math.Asin) }
func BenchmarkAcos_CRMath(b *testing.B)  { benchUnary(b, &benchUnitX, Acos) }
func BenchmarkAcos_Stdlib(b *testing.B)  { benchUnary(b, &benchUnitX, math.Acos) }
func BenchmarkAtan_CRMath(b *testing.B)  { benchUnary(b, &benchAtanX, Atan) }
func BenchmarkAtan_Stdlib(b *testing.B)  { benchUnary(b, &benchAtanX, math.Atan) }
func BenchmarkAtanh_CRMath(b *testing.B) { benchUnary(b, &benchUnitX, Atanh) }
func BenchmarkAtanh_Stdlib(b *testing.B) { benchUnary(b, &benchUnitX, math.Atanh) }
func BenchmarkExp_CRMath(b *testing.B)   { benchUnary(b, &benchExpX, Exp) }
func BenchmarkExp_Stdlib(b *testing.B)   { benchUnary(b, &benchExpX, math.Exp) }
func BenchmarkLog_CRMath(b *testing.B)   { benchUnary(b, &benchLogX, Log) }
func BenchmarkLog_Stdlib(b *testing.B)   { benchUnary(b, &benchLogX, math.Log) }
func BenchmarkLog2_CRMath(b *testing.B)  { benchUnary(b, &benchLogX, Log2) }
func BenchmarkLog2_Stdlib(b *testing.B)  { benchUnary(b, &benchLogX, math.Log2) }
func BenchmarkLog10_CRMath(b *testing.B) { benchUnary(b, &benchLogX, Log10) }
func BenchmarkLog10_Stdlib(b *testing.B) { benchUnary(b, &benchLogX, math.Log10) }

func BenchmarkSincos_CRMath(b *testing.B) {
	var a, c float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		s, co := Sincos(benchTrigX[i&(benchN-1)])
		a += s
		c += co
	}
	benchSink, benchSink2 = a, c
}

func BenchmarkSincos_Stdlib(b *testing.B) {
	var a, c float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		s, co := math.Sincos(benchTrigX[i&(benchN-1)])
		a += s
		c += co
	}
	benchSink, benchSink2 = a, c
}

func BenchmarkAtan2_CRMath(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += Atan2(benchAtan2Y[idx], benchAtan2X[idx])
	}
	benchSink = acc
}

func BenchmarkAtan2_Stdlib(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += math.Atan2(benchAtan2Y[idx], benchAtan2X[idx])
	}
	benchSink = acc
}

func BenchmarkPow_CRMath(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += Pow(benchPowX[idx], benchPowY[idx])
	}
	benchSink = acc
}

func BenchmarkPow_Stdlib(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += math.Pow(benchPowX[idx], benchPowY[idx])
	}
	benchSink = acc
}

// Haversine (ST_Distance_Sphere) using crmath with unfused outer arithmetic.
func stDistanceSphereCRMath(lat1, lon1, lat2, lon2 float64) float64 {
	const r = 6370986.0
	dLat := float64(lat2-lat1) * 0.5
	dLon := float64(lon2-lon1) * 0.5
	sdLat := Sin(dLat)
	sdLon := Sin(dLon)
	cLat1 := Cos(lat1)
	cLat2 := Cos(lat2)
	a := float64(sdLat*sdLat) + float64(float64(cLat1*cLat2)*float64(sdLon*sdLon))
	if a > 1.0 {
		a = 1.0
	}
	return float64(2.0*r) * Asin(math.Sqrt(a))
}

func stDistanceSphereStdlib(lat1, lon1, lat2, lon2 float64) float64 {
	const r = 6370986.0
	dLat := (lat2 - lat1) * 0.5
	dLon := (lon2 - lon1) * 0.5
	sdLat := math.Sin(dLat)
	sdLon := math.Sin(dLon)
	a := sdLat*sdLat + math.Cos(lat1)*math.Cos(lat2)*sdLon*sdLon
	if a > 1.0 {
		a = 1.0
	}
	return 2.0 * r * math.Asin(math.Sqrt(a))
}

// Andoyer WGS84 ellipsoidal distance using crmath (unfused outer arithmetic).
func andoyerCRMath(lat1, lon1, lat2, lon2 float64) float64 {
	const (
		a = 6378137.0
		f = 1.0 / 298.257223563
	)
	if lat1 == lat2 && lon1 == lon2 {
		return 0.0
	}
	F := float64(lat1+lat2) * 0.5
	G := float64(lat1-lat2) * 0.5
	L := float64(lon1-lon2) * 0.5
	sinF, cosF := Sincos(F)
	sinG, cosG := Sincos(G)
	sinL, cosL := Sincos(L)

	sinG2 := float64(sinG * sinG)
	cosG2 := float64(cosG * cosG)
	sinF2 := float64(sinF * sinF)
	cosF2 := float64(cosF * cosF)
	sinL2 := float64(sinL * sinL)
	cosL2 := float64(cosL * cosL)

	S := float64(sinG2*cosL2) + float64(cosF2*sinL2)
	C := float64(cosG2*cosL2) + float64(sinF2*sinL2)
	if S == 0.0 {
		return 0.0
	}
	if C == 0.0 {
		return math.Pi * a
	}
	omega := Atan(math.Sqrt(S / C))
	R := math.Sqrt(float64(S*C)) / omega
	D := float64(2.0*omega) * a
	H1 := float64(float64(3.0*R)-1.0) / float64(2.0*C)
	H2 := float64(float64(3.0*R)+1.0) / float64(2.0*S)
	corr := 1.0 + float64(f*float64(float64(H1*float64(sinF2*cosG2))-float64(H2*float64(cosF2*sinG2))))
	return D * corr
}

func andoyerStdlib(lat1, lon1, lat2, lon2 float64) float64 {
	const (
		a = 6378137.0
		f = 1.0 / 298.257223563
	)
	if lat1 == lat2 && lon1 == lon2 {
		return 0.0
	}
	F := (lat1 + lat2) * 0.5
	G := (lat1 - lat2) * 0.5
	L := (lon1 - lon2) * 0.5
	sinF, cosF := math.Sincos(F)
	sinG, cosG := math.Sincos(G)
	sinL, cosL := math.Sincos(L)

	S := sinG*sinG*cosL*cosL + cosF*cosF*sinL*sinL
	C := cosG*cosG*cosL*cosL + sinF*sinF*sinL*sinL
	if S == 0.0 {
		return 0.0
	}
	if C == 0.0 {
		return math.Pi * a
	}
	omega := math.Atan(math.Sqrt(S / C))
	R := math.Sqrt(S*C) / omega
	D := 2.0 * omega * a
	H1 := (3.0*R - 1.0) / (2.0 * C)
	H2 := (3.0*R + 1.0) / (2.0 * S)
	return D * (1.0 + f*(H1*sinF*sinF*cosG*cosG-H2*cosF*cosF*sinG*sinG))
}

func BenchmarkGeo_Sphere_CRMath(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += stDistanceSphereCRMath(benchLat1[idx], benchLon1[idx], benchLat2[idx], benchLon2[idx])
	}
	benchSink = acc
}

func BenchmarkGeo_Sphere_Stdlib(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += stDistanceSphereStdlib(benchLat1[idx], benchLon1[idx], benchLat2[idx], benchLon2[idx])
	}
	benchSink = acc
}

func BenchmarkGeo_Andoyer_CRMath(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += andoyerCRMath(benchLat1[idx], benchLon1[idx], benchLat2[idx], benchLon2[idx])
	}
	benchSink = acc
}

func BenchmarkGeo_Andoyer_Stdlib(b *testing.B) {
	var acc float64
	b.ResetTimer()
	for i := 0; i < b.N; i++ {
		idx := i & (benchN - 1)
		acc += andoyerStdlib(benchLat1[idx], benchLon1[idx], benchLat2[idx], benchLon2[idx])
	}
	benchSink = acc
}
