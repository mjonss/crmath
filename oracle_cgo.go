// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

//go:build cmath_oracle

package crmath

/*
#cgo LDFLAGS: ${SRCDIR}/ref-obj/libcoremath_ref.a -lm

double cr_sin(double);
double cr_cos(double);
void cr_sincos(double, double*, double*);
double cr_tan(double);
double cr_asin(double);
double cr_acos(double);
double cr_atan(double);
double cr_atan2(double, double);
double cr_atanh(double);
double cr_exp(double);
double cr_log(double);
double cr_log2(double);
double cr_log10(double);
double cr_pow(double, double);

static inline void call_cr_sincos(double x, double *s, double *c) {
	cr_sincos(x, s, c);
}
*/
import "C"

func refSin(x float64) float64   { return float64(C.cr_sin(C.double(x))) }
func refCos(x float64) float64   { return float64(C.cr_cos(C.double(x))) }
func refTan(x float64) float64   { return float64(C.cr_tan(C.double(x))) }
func refAsin(x float64) float64  { return float64(C.cr_asin(C.double(x))) }
func refAcos(x float64) float64  { return float64(C.cr_acos(C.double(x))) }
func refAtan(x float64) float64  { return float64(C.cr_atan(C.double(x))) }
func refAtanh(x float64) float64 { return float64(C.cr_atanh(C.double(x))) }
func refExp(x float64) float64   { return float64(C.cr_exp(C.double(x))) }
func refLog(x float64) float64   { return float64(C.cr_log(C.double(x))) }
func refLog2(x float64) float64  { return float64(C.cr_log2(C.double(x))) }
func refLog10(x float64) float64 { return float64(C.cr_log10(C.double(x))) }

func refAtan2(y, x float64) float64 { return float64(C.cr_atan2(C.double(y), C.double(x))) }
func refPow(x, y float64) float64   { return float64(C.cr_pow(C.double(x), C.double(y))) }

func refSincos(x float64) (float64, float64) {
	var s, c C.double
	C.call_cr_sincos(C.double(x), &s, &c)
	return float64(s), float64(c)
}
