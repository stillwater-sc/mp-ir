---
title: Roadmap
description: mp-ir milestones and the migration plan for the Universal iterative-refinement study
---

## Milestone 0: composition layer bootstrapped (done)

- CMake scaffold replicated from [mp-iterative](https://github.com/stillwater-sc/mp-iterative):
  INTERFACE library `sw::mp_ir`, find_package → FetchContent fallback for MTL5 +
  Universal, config-package install, CI matrix (MSVC/GCC/Clang/AppleClang).
- Thin driver `include/sw/mp_ir/lu_iterative_refinement.hpp`: re-exports MTL5's
  Universal-free core `mtl::lu_iterative_refine<Working>` (factor in a low
  Working precision, refine with a higher-precision residual) and
  `mtl::normwise_backward_error` under `sw::mp_ir`. The reusable algorithm lives
  in MTL5; mp-ir supplies the Universal number systems and experiments.
- Smoke test: LU-IR on a diagonally dominant dense system stored in `double`
  with the factorization in `double` / `float` / `cfloat<16,5>` / `posit<16,2>`
  — refined residual beats the plain low-precision solve.
- Demo application `lu_ir_precision` (refined-vs-unrefined table) and benchmark
  `lu_ir_benchmark` (factor/refine timing + steps to floor).
- Repo organized by refinement category: `dense_lu/` (LU factor + refine),
  `scaling/` (round-and-replace / scale-and-round), `sparse/` (sparse direct +
  refine).
- Exact-quire residuals: pass `quire<T>` as the MTL5 accumulator directly.
  Universal defines the quire's `accumulator_*` functions and MTL5's
  `accumulator_traits` finds them by argument-dependent lookup, so neither
  library includes the other. This replaced the `quire_accumulator.hpp` bridge
  header formerly copied into this repo (stillwater-sc/mtl5#582).

## Milestone 1: migrate the Universal iterative-refinement study (done)

Migrated from Universal `applications/performance/ir/` (author James Quinlan),
re-expressed on the MTL5 dense LU core + Universal precisions:

- [x] `luir` — the three-precision LU iterative-refinement driver, on
  `mtl::lu_iterative_refine` (Universal-free core in MTL5; posit/precision
  experiment in `applications/dense_lu/luir/`).
- [x] `roundAndReplace`, `scaleAndRound`, `twoSidedScaleAndRound` — the squeeze /
  scaling strategies (`include/sw/mp_ir/squeeze.hpp`, migrated from Universal
  `blas/squeeze.hpp`) with a low-precision sweep study each under
  `applications/scaling/`, plus `tests/scaling/test_squeeze.cpp`.
- [x] Normwise backward error (`mtl::normwise_backward_error`, Higham Thm 7.1) as
  the quality metric.

Remaining: migrate the Universal embedded test-matrix suite
(`blas/matrices/testsuite.hpp`, ~40 matrices) so the studies can run on the same
problems as the originals (currently they use MTL5's generators).

## Milestone 2: mixed-precision refinement studies

- Precision of the residual vs the factorization: how low can the working
  precision go before refinement stalls, per condition number.
- Quire (exact dot product) accumulation of the residual $r = b - Ax$ via the
  `accumulator_traits` bridge, vs naive / fma residuals.
- Sparse direct factor + refinement: drive MTL5's Universal-free
  `sparse/iterative_refine.hpp` with Universal working/residual precisions
  (`sparse/` category), connecting with mp-spice's KLU work.
- SuiteSparse / Matrix Market driver for realistically conditioned problems.
