---
title: Installation
description: How to build mp-ir and integrate it into your project
---

mp-ir is a header-only C++20 library. Its two dependencies,
[MTL5](https://github.com/stillwater-sc/mtl5) (linear algebra) and
[Universal](https://github.com/stillwater-sc/universal) (number types), are
header-only too. CMake looks for installed copies through `find_package` and,
when it does not find one, fetches that library's headers from GitHub with
FetchContent -- you do not need to install them separately.

## Requirements

| Requirement | Minimum version |
|-------------|----------------|
| C++ standard | C++20 |
| CMake | 3.22 |

CI builds with GCC and Clang on Linux, MSVC on Windows, and Apple Clang on
macOS.

## Clone and build

```bash
git clone https://github.com/stillwater-sc/mp-ir.git
cd mp-ir

cmake -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

## Run the tests

```bash
ctest --test-dir build --output-on-failure
```

## Build options

| Option | Default | Builds |
|--------|---------|--------|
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

## Using in your own CMake project

mp-ir installs a CMake package config (`sw::mp_ir`). Its config file does not
locate MTL5 or Universal itself, so find those first:

```cmake
find_package(universal CONFIG REQUIRED)
find_package(MTL5 CONFIG REQUIRED)
find_package(mp_ir CONFIG REQUIRED)
target_link_libraries(your_target PRIVATE sw::mp_ir MTL5::mtl5 universal::universal)
```

## Repository layout

The repository is organized by iterative-refinement category: **dense_lu** (LU
factor + refine), **scaling** (round-and-replace / scale-and-round squeeze
strategies), and **sparse** (sparse direct factor + refine, driving MTL5's
core).

```
include/sw/mp_ir/
  lu_iterative_refinement.hpp    # re-exports MTL5 core (mtl::lu_iterative_refine)
  squeeze.hpp                    # squeeze / scaling strategies
applications/
  dense_lu/                      # lu_ir_precision, luir
  scaling/                       # round_and_replace, scale_and_round, two_sided_scale_and_round
benchmarks/
  dense_lu/                      # factor/refine timing + steps-to-floor
tests/                           # self-checking executables
docs-site/                       # this site
```
