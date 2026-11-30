# crmath

Pure-Go, correctly rounded (0.5 ULP, IEEE 754 round-to-nearest-even) binary64 elementary math library ported from the MIT-licensed [CORE-MATH](https://core-math.gitlabpages.inria.fr/) project (commit `b464d7d`).

- **Zero dependencies, `CGO_ENABLED=0`**
- **Bit-identical across architectures:** verified identical across `arm64`, `amd64` (`GOAMD64=v1` and `GOAMD64=v3`), and software `math.FMA`
- **Zero heap allocations** (`0 B/op`, `0 allocs/op`) on every path, including accurate and extreme worst-case paths
- **Compact footprint:** ~203 KB total (53 KB code + 150 KB lookup tables)
- **Fast:** faster than Go's standard `math` package on 11 of 14 functions on Apple M3 Max and on `Sin`, `Cos`, `Atan2`, `Atanh`, `Exp`, `Log`, `Log2`, `Pow` on x86-64 (even under `GOAMD64=v1`)

## Functions

Drop-in `math`-compatible signatures for 14 binary64 functions (round-to-nearest-even only):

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

## Verification

1. **Upstream CORE-MATH `.wc` worst-case sweep:** All **7,259,015** worst-case entries across all 14 `.wc` files verified with **0 mismatches** on `linux/amd64` (`GOAMD64=v1` and `GOAMD64=v3`).
   - 7,229,814 entries (13 functions) + 29,175 `atan2.wc` entries matched compiled upstream C CORE-MATH bit-for-bit.
   - 26 extreme 151-bit-tie entries in `atan2.wc` (where upstream C `cr_atan2` at `b464d7d` aborts with `exit(1)`) are resolved via a stack-allocated, zero-allocation 512-bit fallback (`atan2_fallback512`) and verified with 0 mismatches against independent 300-digit decimal arithmetic.
2. **Cross-architecture bit-identity:** `TestCrossArchBitHash` and `cmd/verify` check 3.5M deterministic inputs across `darwin/arm64`, `darwin/amd64` (software `math.FMA`), `linux/amd64 GOAMD64=v1`, and `linux/amd64 GOAMD64=v3` (`ALL d7df64f83b8903ae`).
3. **FMA contraction verification (AST + compiled code):**
   - `TestNoUnintendedFMAContraction` uses `go/ast` + `go/types` to require every runtime `float64` multiplication (`*` and `*=`) to be guarded by `float64(...)`.
   - `TestCompiledCodeNoUnintendedFMA` compiles with `go build -gcflags=-S` for both `arm64` and `amd64` (`GOAMD64=v3`) and verifies every emitted hardware fused instruction matches an explicit `math.FMA(...)` call site (0 unintended fused instructions).
4. **Fuzzing:** Pure-Go identity/symmetry/no-panic fuzz tests in `fuzz_test.go` plus C CORE-MATH differential fuzz targets in `fuzz_oracle_test.go` (`-tags cmath_oracle`).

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

Median `ns/op` (`-benchmem`, all `0 B/op`, `0 allocs/op`) over 4,096-element input tables:

| Function | M3 Max `crmath` | M3 Max `math` | i7-13700 `v1` `crmath` | i7-13700 `v1` `math` | i7-13700 `v3` `crmath` | i7-13700 `v3` `math` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `Sin` | 4.61 | 5.68 | 6.69 | 10.08 | 6.56 | 10.38 |
| `Cos` | 4.55 | 5.45 | 6.81 | 9.30 | 6.70 | 9.32 |
| `Sincos` | 7.29 | 5.60 | 10.35 | 10.45 | 10.34 | 10.47 |
| `Tan` | 9.79 | 5.27 | 17.70 | 8.81 | 16.79 | 9.28 |
| `Asin` | 4.68 | 4.74 | 8.56 | 6.63 | 7.18 | 6.76 |
| `Acos` | 4.65 | 4.71 | 8.26 | 6.69 | 7.95 | 6.77 |
| `Atan` | 6.24 | 3.86 | 6.28 | 4.49 | 6.19 | 4.44 |
| `Atan2` | 5.96 | 6.22 | 8.60 | 10.88 | 8.28 | 11.00 |
| `Atanh` | 6.23 | 8.37 | 9.78 | 14.81 | 8.44 | 16.04 |
| `Exp` | 3.58 | 5.65 | 4.20 | 4.35 | 4.11 | 4.35 |
| `Log` | 3.31 | 6.72 | 4.32 | 4.80 | 3.76 | 4.82 |
| `Log2` | 4.23 | 11.10 | 5.04 | 6.80 | 5.15 | 6.81 |
| `Log10` | 3.79 | 6.86 | 5.16 | 5.04 | 4.22 | 5.05 |
| `Pow` | 13.33 | 32.14 | 19.50 | 33.98 | 14.61 | 33.96 |

## License

MIT License. See [LICENSE](LICENSE). Based on algorithms and tables from the [CORE-MATH](https://core-math.gitlabpages.inria.fr/) project (Alexei Sibidanov, Paul Zimmermann, Stéphane Glondu, Tom Hubrecht, Vincent Lefèvre, Inria, CERN).
