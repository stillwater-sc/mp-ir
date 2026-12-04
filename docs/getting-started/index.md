# Getting started

mp-ir is header-only C++20. It composes two header-only sister libraries:

- [MTL5](https://github.com/stillwater-sc/mtl5) for linear algebra;
- [Universal](https://github.com/stillwater-sc/universal) for parameterized
  number systems (`cfloat`, `posit`, ...).

MTL5 deliberately has no dependency on Universal: it is the general
linear-algebra layer, and it already ships a Universal-free sparse
`iterative_refine` core. mp-ir is the integration layer where MTL5's dense LU
and Universal's number types meet.

## Build

```bash
git clone https://github.com/stillwater-sc/mp-ir.git
cd mp-ir
cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

CMake looks for an installed Universal and an installed MTL5 through
`find_package`. When it does not find one, it fetches that library's headers
from `main` with FetchContent.

| option | default | builds |
|---|---|---|
| `MPIR_BUILD_APPLICATIONS` | ON | the demonstration programs under `applications/` |
| `MPIR_BUILD_TESTS` | ON | the self-checking tests under `tests/` |
| `MPIR_BUILD_BENCHMARKS` | ON | the accuracy and performance studies under `benchmarks/` |

## Use local MTL5 and Universal checkouts

To build against local checkouts instead of fetching from GitHub:

```bash
cmake -B build \
  -DFETCHCONTENT_SOURCE_DIR_MTL5=../mtl5 \
  -DFETCHCONTENT_SOURCE_DIR_UNIVERSAL=../universal
```

## Run the programs

```bash
# Refined-vs-unrefined residual across precisions (optional arg: problem size)
./build/applications/dense_lu/lu_ir_precision/lu_ir_precision 8

# Factor/refine timing and steps to the residual floor (optional arg: problem size)
./build/benchmarks/dense_lu/lu_ir_benchmark 64
```

The other applications are `luir` (the three-precision LU iterative-refinement
driver migrated from Universal) under `applications/dense_lu/luir/`, and the
squeeze studies `round_and_replace`, `scale_and_round` and
`two_sided_scale_and_round` under `applications/scaling/`. Each takes a test
matrix name and a problem size as its first two optional arguments.

## Layout

The repo is organized by iterative-refinement category: **dense_lu** (LU factor
+ refine), **scaling** (round-and-replace / scale-and-round squeeze strategies),
and **sparse** (sparse direct factor + refine, driving MTL5's core).

```
include/sw/mp_ir/     header-only composition (namespace sw::mp_ir)
  lu_iterative_refinement.hpp   re-exports MTL5 core (mtl::lu_iterative_refine)
  squeeze.hpp                   squeeze / scaling strategies
applications/         demonstration programs, by refinement category
benchmarks/           accuracy and performance studies
tests/                self-checking executables
docs/                 this site's content
docs-site/            the Astro/Starlight site that publishes it
```
