// Copyright (c) 2026 Mattias Jonsson
// SPDX-License-Identifier: MIT

// Package crmath provides pure-Go, correctly rounded (0.5 ULP, round-to-nearest-even)
// IEEE 754 binary64 elementary mathematical functions ported from the MIT-licensed
// CORE-MATH project (https://core-math.gitlabpages.inria.fr/).
//
// Unlike Go's standard math package, which does not guarantee bit-identical results
// across CPU architectures, crmath produces bit-identical results across arm64,
// amd64 (GOAMD64=v1 and GOAMD64=v3), and software math.FMA targets, with zero
// external dependencies, zero cgo, and zero heap allocations on fast and normal
// accurate paths.
package crmath
