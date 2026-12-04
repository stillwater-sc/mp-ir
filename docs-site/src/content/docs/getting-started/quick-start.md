---
title: Quick Start
description: Solve a linear system with LU iterative refinement in a Universal working precision
---

This guide walks through the core workflow: build a system in a high
precision, factor it in a low Working precision, and refine the solution with
a higher-precision residual.

## The model

`sw::mp_ir::lu_iterative_refine<Working>(A, b, x, opt)` re-exports MTL5's
Universal-free core. $A$, $b$ and $x$ are stored in the higher **Residual**
precision, which is deduced from $A$. The **Working** precision, given as the
explicit template argument, is used only for the factorization and the
correction solves:

$$
\begin{aligned}
&\text{factor} && A \approx PLU && \text{(Working)} \\
&\text{solve}  && x = U^{-1} L^{-1} P b && \text{(Working)} \\
&\text{repeat} && r = b - Ax && \text{(Residual)} \\
&              && d = U^{-1} L^{-1} P r && \text{(Working)} \\
&              && x \leftarrow x + d && \text{(Residual)}
\end{aligned}
$$

The function returns the best iterate found, so a long `max_iter` never
degrades the result.

| Option (`ir_options`) | Default | Meaning |
|--------|---------|---------|
| `max_iter` | 20 | maximum correction steps |
| `rel_tol` | 0 | stop when $\lVert r\rVert_\infty / \lVert b\rVert_\infty \le$ `rel_tol` (0 disables) |
| `scaled` | false | normalize the residual before each correction solve |
| `patience` | 3 | stop after this many consecutive non-improving steps |

The result (`ir_result`) reports `iters`, the best `rel_residual`
$\lVert r\rVert_\infty / \lVert b\rVert_\infty$, and `converged`.

## Minimal example

Factor a diagonally dominant system stored in `double` with a 16-bit posit,
and refine with a `double` residual. This is the setup of mp-ir's smoke test
(`tests/dense_lu/test_lu_ir_smoke.cpp`):

```cpp
#include <cstddef>
#include <iostream>

#include <mtl/mat/dense2D.hpp>
#include <mtl/vec/dense_vector.hpp>

#include <sw/mp_ir/lu_iterative_refinement.hpp>
#include <universal/number/posit/posit.hpp>

int main() {
    constexpr std::size_t n = 8;

    // A, b and x live in the Residual precision (double).
    mtl::mat::dense2D<double> A(n, n);
    mtl::vec::dense_vector<double> b(n, 1.0), x;
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j < n; ++j)
            A(i, j) = (i == j) ? double(n) : 1.0 / double(i + j + 2);

    sw::mp_ir::ir_options opt;
    opt.max_iter = 30;

    // Factor in posit<16,2>, refine with a double residual.
    using Working = sw::universal::posit<16, 2>;
    auto res = sw::mp_ir::lu_iterative_refine<Working>(A, b, x, opt);

    std::cout << "iterations: " << res.iters
              << "  relative residual: " << res.rel_residual << '\n';
    return 0;
}
```

Link the program against `sw::mp_ir`, which carries the MTL5 and Universal
include paths:

```cmake
add_executable(quick_start quick_start.cpp)
target_link_libraries(quick_start PRIVATE sw::mp_ir)
```

Swap `Working` for `float`, `sw::universal::cfloat<16, 5>` (from
`<universal/number/cfloat/cfloat.hpp>`) or another Universal type to compare
working precisions.

## Run the studies

The repository's programs sweep these choices for you:

```bash
# Refined-vs-unrefined residual across precisions (optional arg: problem size)
./build/applications/dense_lu/lu_ir_precision/lu_ir_precision 8

# Factor/refine timing and steps to the residual floor (optional arg: problem size)
./build/benchmarks/dense_lu/lu_ir_benchmark 64
```

`luir` (the three-precision LU iterative-refinement driver migrated from
Universal) and the squeeze studies `round_and_replace`, `scale_and_round` and
`two_sided_scale_and_round` each take a test matrix name and a problem size as
their first two optional arguments:

```bash
./build/applications/dense_lu/luir/luir minij 8
./build/applications/scaling/scale_and_round/scale_and_round minij 8
```

## Next steps

- Measure solution quality with `sw::mp_ir::normwise_backward_error`
  (Higham, Theorem 7.1).
- Precondition a hard matrix for the low precision with the squeeze strategies
  in `<sw/mp_ir/squeeze.hpp>`.
- See the [roadmap](/mp-ir/roadmap/) for the planned mixed-precision studies.
