# crmath

Pure-Go, correctly rounded (0.5 ULP, IEEE 754 round-to-nearest-even) `float64` (IEEE 754 `binary64`) elementary math library ported from the MIT-licensed [CORE-MATH](https://core-math.gitlabpages.inria.fr/) project (commit `b464d7d`).

- **Zero dependencies, `CGO_ENABLED=0`**
- **Bit-identical everywhere:** `cmd/verify` evaluates all 14 functions on 3.5M deterministic inputs and produces the same 64-bit FNV-1a checksum (`ALL d7df64f83b8903ae`) over all raw output bit patterns on `arm64` (Apple M3 Max, Cortex-A76, Cortex-A55), 32-bit `arm` (`GOARM=5`, `6`, `7`) and `amd64` (`GOAMD64=v1` and `v3`; Intel Raptor Lake P and E cores, AMD Zen 4, Intel Ivy Bridge without FMA), with optimizations off (`-gcflags=all=-N -l`) and with software `math.FMA`. Results match upstream C CORE-MATH bit for bit
- **Zero heap allocations** (`0 B/op`, `0 allocs/op`) on every path, including accurate and extreme worst-case paths
- **Compact footprint:** 146 KB of lookup tables and 86 KB of code; a stripped `linux/amd64` binary calling all 14 functions is 296 KB larger than with `math` (Go 1.27.3)
- **Speed (needs hardware FMA):** faster than `math` on `Atanh`, `Exp`, `Log`, `Log2`, `Log10` and `Pow` on Apple M3 Max, Intel i7-13700 (P and E cores), AMD Zen 4 and Arm Cortex-A76 (`Pow` 1.8 to 2.1 times); slower on `Tan` (1.6 to 2.3 times) and `Atan`. On targets that do not emit FMA (`GOARCH=386`, `wasm`) or `amd64` CPUs without FMA (Intel before Haswell, AMD before Piledriver), `math.FMA` runs in software and `crmath` is slower on every function, up to 35 times. See [Benchmarks](#benchmarks)

## Functions

Drop-in `math`-compatible signatures for 14 `float64` (`binary64`) functions (round-to-nearest-even only):

- **Trigonometric:** `Sin`, `Cos`, `Sincos`, `Tan`
- **Inverse trig & hyperbolic:** `Asin`, `Acos`, `Atan`, `Atan2`, `Atanh`
- **Exponential & logarithmic:** `Exp`, `Log`, `Log2`, `Log10`, `Pow`

```go
package main

import (
	"fmt"
	"github.com/mjonss/crmath"
)

func main() {
	s, c := crmath.Sincos(1.0)
	fmt.Printf("sin(1)=%x cos(1)=%x pow(2,3.5)=%x\n", s, c, crmath.Pow(2, 3.5))
}
```

## Compared with Go's `math`, C and Rust

Measured on random inputs (100,000 per function; Go's `math`: 2,000,000), against `crmath`:

| Library | Inputs not correctly rounded | Largest error found | Same results on every CPU and build |
| --- | --- | --- | --- |
| `crmath` | 0 | 0 ULP | Yes |
| C CORE-MATH (`b464d7d`) | 0 | 0 ULP | Yes, bit-identical to `crmath` |
| Go `math` (1.27.3) | 0.1% (`Log`) to 87% (`Pow`) | 25,216,051 ULP (`Acos(1-2^-52)`) | No: depends on `GOARCH`, `GOAMD64`, FMA hardware and optimization flags |
| glibc 2.34 to 2.43 | 0 to 0.25% (`atanh` 18% before 2.43) | 2 ULP | No: depends on the CPU's FMA support and the glibc version |
| Apple libm (macOS 27) | 0 to 41% (`tan`) | 3 ULP | Not compared across Macs |
| Rust `f64` methods (1.99) | as the C library, except `atanh`: 38% | 11,695 ULP (`atanh`) | Follows the C library |
| Rust `libm` crate 0.2.16 | 0.007% (`log10`) to 18% (`atan2`, `atanh`) | 2 ULP | Yes on the 7 CPUs tested |

- Go's `math` returns different results for `Log`, `Log2`, `Log10`, `Pow` and `Atanh` on `arm64` when built with optimizations off (`-gcflags=all=-N -l`, as `dlv debug` does).
- The same glibc 2.34 returns different results for 10 of 13 functions depending on whether the CPU has FMA.

## Verification

1. **Upstream CORE-MATH `.wc` worst-case sweep:** All **7,259,015** worst-case entries across all 14 `.wc` files verified with **0 mismatches** on `linux/amd64` (`GOAMD64=v1` and `GOAMD64=v3`).
   - 7,229,814 entries (13 functions) + 29,175 `atan2.wc` entries matched compiled upstream C CORE-MATH bit-for-bit.
   - 26 extreme 151-bit-tie entries in `atan2.wc` (where upstream C `cr_atan2` at `b464d7d` aborts with `exit(1)`) are resolved via a stack-allocated, zero-allocation 512-bit fallback (`atan2_fallback512`) and verified with 0 mismatches against independent 300-digit decimal arithmetic.
2. **Cross-architecture bit-identity:** `TestCrossArchBitHash` and `cmd/verify` check 3.5M deterministic inputs (`ALL d7df64f83b8903ae`) on `darwin/arm64` (Apple M3 Max), `darwin/amd64` (Rosetta, software `math.FMA`), `linux/arm64` (Cortex-A76, Cortex-A55), `linux/arm` (`GOARM=5`, `6`, `7`, and `7` with `GODEBUG=cpu.vfpv4=off`) and `linux/amd64` (`GOAMD64=v1` and `v3`; Intel Raptor Lake P and E cores, AMD Zen 4, Intel Ivy Bridge without FMA), and with `-gcflags=all=-N -l` on `arm64` and `amd64`.
3. **FMA contraction verification (AST + compiled code):**
   - `TestNoUnintendedFMAContraction` uses `go/ast` + `go/types` to require every runtime `float64` multiplication (`*` and `*=`) to be guarded by `float64(...)`.
   - `TestCompiledCodeNoUnintendedFMA` compiles with `go build -gcflags=-S` for both `arm64` and `amd64` (`GOAMD64=v3`) and verifies every emitted hardware fused instruction matches an explicit `math.FMA(...)` call site (0 unintended fused instructions).
4. **Fuzzing:** Pure-Go identity/symmetry/no-panic fuzz tests in `fuzz_test.go` plus C CORE-MATH differential fuzz targets in `fuzz_oracle_test.go` (`-tags cmath_oracle`).
5. **Against C CORE-MATH on 7 CPUs:** 1.3M random inputs (100,000 per function) give bit-identical results to upstream C CORE-MATH on Apple M3 Max, Intel i7-13700 (P and E cores), AMD Zen 4, Cortex-A76, Cortex-A55 and Intel i5-3320M (no FMA).

### Running Tests

```bash
# Pure-Go tests (3.5M bit-hash check, FMA AST lint, compiled-code FMA check, special values, 0-alloc check)
CGO_ENABLED=0 go test -v ./...

# Fuzzing (pure Go)
go test -run='^$' -fuzz='^FuzzTrigIdentities$' -fuzztime=10s .

# Cross-architecture hash tool
CGO_ENABLED=0 go run ./cmd/verify

# Optional C CORE-MATH differential oracle + full 7.26M .wc sweep (requires ref-obj/libcoremath_ref.a)
# Note: the 26 extreme 151-bit-tie entries in atan2.wc where upstream C cr_atan2 (b464d7d)
# calls exit(1) are checked against 300-digit-verified IEEE 754 bit patterns so the sweep completes cleanly.
COREMATH_WC_DIR=/path/to/core-math/src/binary64 go test -tags cmath_oracle -v .
```

## Benchmarks

`crmath` time / `math` time (below 1 means `crmath` is faster), from `go test -run '^$' -bench . -count=10`: median of 10, Go 1.27.3, `GOAMD64=v1`, pinned to one core with `taskset` (not on macOS), 4,096-element input tables, all `0 B/op`, `0 allocs/op`. benchstat agrees with every faster or slower call.

| Function | M3 Max | i7-13700 P | i7-13700 E | Zen 4 | Cortex-A76 | Cortex-A55 | i5-3320M (no FMA) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Sin` | 0.92 | 0.67 | 0.66 | 1.24 | 0.92 | 1.46 | 4.17 |
| `Cos` | 1.10 | 0.98 | 0.78 | 1.21 | 1.03 | 1.59 | 4.78 |
| `Sincos` | 1.46 | 1.02 | 0.86 | 1.59 | 1.07 | 1.68 | 6.35 |
| `Tan` | 2.12 | 2.08 | 1.60 | 2.34 | 1.70 | 2.11 | 34.66 |
| `Asin` | 0.98 | 1.35 | 0.85 | 0.98 | 0.98 | 1.10 | 2.69 |
| `Acos` | 0.97 | 1.33 | 0.81 | 0.97 | 0.97 | 1.07 | 2.64 |
| `Atan` | 1.66 | 1.58 | 1.12 | 1.53 | 1.19 | 1.21 | 3.38 |
| `Atan2` | 0.98 | 0.72 | 0.87 | 1.22 | 0.97 | 1.17 | 2.58 |
| `Atanh` | 0.77 | 0.65 | 0.64 | 0.82 | 0.69 | 1.08 | 3.45 |
| `Exp` | 0.62 | 0.95 | 0.59 | 0.73 | 0.66 | 0.98 | 2.21 |
| `Log` | 0.66 | 0.88 | 0.83 | 0.73 | 0.67 | 0.77 | 11.26 |
| `Log2` | 0.39 | 0.78 | 0.65 | 0.57 | 0.68 | 0.81 | 1.67 |
| `Log10` | 0.74 | 0.99 | 0.91 | 0.83 | 0.79 | 0.91 | 15.17 |
| `Pow` | 0.56 | 0.55 | 0.47 | 0.48 | 0.48 | 0.72 | 7.71 |
| crmath faster | 10 of 14 | 9 of 14 | 12 of 14 | 8 of 14 | 10 of 14 | 5 of 14 | 0 of 14 |

- **Hardware FMA:** Go uses FMA instructions on `arm64`, on `amd64` CPUs that have them (Intel since Haswell, AMD since Piledriver) and on 32-bit `arm` with VFPv4. On targets where Go never emits FMA (`GOARCH=386`, `wasm`, `mips`) even on modern CPUs, or on older `amd64` CPUs without FMA, `math.FMA` runs in software: same results, 1.7 to 35 times slower than `math` (i5-3320M column).
- **In-order cores** such as the Cortex-A55 favour `math`: `crmath` is faster on 5 of 14.
- **Inputs and Go version matter:** on the M3 Max, Go 1.27 made `math.Log`, `Log10` and `Pow` 21 to 30% faster than Go 1.25 on these inputs. With wider `Pow` inputs (x from 2^-8 to 2^8, y from -60 to 60) `crmath.Pow` is 2.4 to 2.7 times faster than `math.Pow` on the same CPUs with FMA (3.3 with `GOAMD64=v3` on Zen 4, 1.6 on the Cortex-A55).
- Single results can move by up to 13% when unrelated code changes (seen for `Log` on the i7-13700 after an `Atan2`-only change).
- Measured 2026-11-30: M3 Max and i7-13700 P at `9236e7d`, the other columns at `b21487c` (the same Go code).

### Against C and Rust

Geometric mean over 13 functions (all except `Sincos`) of the time ratio, with the same 1,024 inputs and loop in each language (C: `-O2` with FMA enabled; system library glibc 2.34 to 2.43 or Apple libm; Rust 1.99):

| Time ratio | M3 Max | i7-13700 P | i7-13700 E | Zen 4 | Cortex-A76 | Cortex-A55 | i5-3320M (no FMA) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `crmath` / C CORE-MATH | 1.17 | 1.39 | 1.32 | 1.51 | 1.31 | 1.86 | 0.22 |
| `crmath` / system C library | 1.65 | 1.55 | 1.49 | 1.40 | 1.55 | 2.04 | 7.59 |
| Go `math` / system C library | 1.77 | 1.29 | 1.50 | 1.42 | 1.67 | 1.81 | 1.51 |
| `crmath` / Rust `libm` crate | 0.95 | 1.41 | 1.32 | 1.25 | 1.16 | 1.41 | 7.41 |

Without FMA hardware (i5-3320M), C CORE-MATH calls glibc's software `fma()`, which is slower than Go's software `math.FMA`.

## License

MIT License. See [LICENSE](LICENSE). Based on algorithms and tables from the [CORE-MATH](https://core-math.gitlabpages.inria.fr/) project (Alexei Sibidanov, Paul Zimmermann, Stéphane Glondu, Tom Hubrecht, Vincent Lefèvre, Inria, CERN).
