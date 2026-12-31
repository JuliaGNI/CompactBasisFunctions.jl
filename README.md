# CompactBasisFunctions

[![Stable Docs](https://img.shields.io/badge/docs-stable-blue.svg)](https://JuliaGNI.github.io/CompactBasisFunctions.jl/stable)
[![Latest Docs](https://img.shields.io/badge/docs-latest-blue.svg)](https://JuliaGNI.github.io/CompactBasisFunctions.jl/latest)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE.md)
[![PkgEval Status](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/C/CompactBasisFunctions.svg)](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/C/CompactBasisFunctions.html)
[![Build Status](https://github.com/JuliaGNI/CompactBasisFunctions.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/JuliaGNI/CompactBasisFunctions.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/JuliaGNI/CompactBasisFunctions.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/JuliaGNI/CompactBasisFunctions.jl)
[![DOI](https://zenodo.org/badge/doi/10.5281/zenodo.4317806.svg)](https://doi.org/10.5281/zenodo.4317806)

**CompactBasisFunctions.jl** implements polynomial basis functions on the reference interval $[0, 1]$ as [ContinuumArrays.jl](https://github.com/JuliaApproximation/ContinuumArrays.jl) `Basis` subtypes (`PolynomialBasis{T} <: Basis{T}`), split into `NodalBasis{T}` and `ModalBasis{T}`. Bases behave like arrays with a continuous first axis `Inclusion(0..1)` and support scalar or vector evaluation (`b[x, j]`, `b(x, j)`, `b[x, :]`, `b[X, j]`, `b[X, :]`), lazy first-order differentiation via `Derivative(axes(b, 1)) * b` or `b'`, arbitrary-precision element types, and ecosystem-shared accessors from [GeometricBase.jl](https://github.com/JuliaGNI/GeometricBase.jl) and ContinuumArrays.jl.

## Installation

Install CompactBasisFunctions.jl from the Julia Pkg REPL:

```julia
]add CompactBasisFunctions
```

CompactBasisFunctions.jl requires Julia 1.12 or newer.

## Basis Families

All four families span the polynomials of degree at most $p = n - 1$ on $[0, 1]$ and extrapolate outside $[0, 1]$. Evaluation uses `promote_type(eltype(b), typeof(x))` as the starting arithmetic type, preserving floating-point types such as `Float32`, `Float64`, and `BigFloat` (integer and rational inputs can promote to floating point under `/` or `sqrt`).

| Family | Constructors | Supertype | Indexing | Key properties |
|---|---|---|---|---|
| **Lagrange** | `Lagrange(x)`, `LagrangeGauß(n)`, `LagrangeLobatto(n)` | `NodalBasis` | 1-based | Cardinal functions ($\ell_j(x_i) = \delta_{ij}$) and partition of unity; interpolation coefficients equal function values at the nodes. |
| **Chebyshev** | `ChebyshevT(n)`, `ChebyshevU(n)`, `Chebyshev{kind}(T, n)` | `NodalBasis` | 0-based | Shifted first- and second-kind Chebyshev polynomials with ascending Chebyshev nodes from [QuadratureRules.jl](https://github.com/JuliaGNI/QuadratureRules.jl). |
| **Legendre** | `Legendre(n)`, `Legendre(T, n)` | `ModalBasis` | 0-based | Shifted orthonormal Legendre polynomials on $[0, 1]$ ($\int_0^1 L_i(x) L_j(x)\,dx = \delta_{ij}$); the mass matrix is the identity. |
| **Bernstein** | `Bernstein(n)`, `Bernstein(T, n)` | `ModalBasis` | 0-based | Non-negative on $[0, 1]$, partition of unity, and convex-hull property; coefficients are Bézier control values. |

Shared accessors `nbasis`, `order`, `degree`, and `basis` apply to every `PolynomialBasis`. The node accessors `nodes`, `nnodes`, and `grid` apply to `NodalBasis` subtypes and throw an error on `ModalBasis` subtypes. Because `Bernstein`, `Chebyshev`, and `Legendre` use 0-based `IdOffsetRange` indexing while `Lagrange` uses 1-based indexing, `eachindex(b)` writes family-independent loops.

## Basic Usage

Construct a basis, inspect its size, and evaluate it at a point or across a vector of points:

```julia
using CompactBasisFunctions

b = Legendre(3)
nbasis(b), order(b), degree(b)        # (3, 3, 2)

b[0.5, 0], b[0.5, 1], b[0.5, 2]       # (1.0, 0.0, -1.118033988749895)
b(0.5, 1)                             # 0.0
b[0.5, :]                             # 0-based OffsetVector over indices 0:2
b[[0.0, 0.5, 1.0], :]                 # 3×3 OffsetMatrix over indices 1:3 × 0:2
```

Differentiate lazily with ContinuumArrays' `Derivative` operator or the adjoint shorthand `b'`, returning a family-specific `PolynomialBasisDerivative` (`LagrangeDerivative`, `ChebyshevDerivative`, `ChebyshevTDerivative`, `ChebyshevUDerivative`, `LegendreDerivative`, or `BernsteinDerivative`):

```julia
d = Derivative(axes(b, 1))
db = d * b                            # equivalent to b'
db[0.5, 1], db[1.0, 2]                # (3.4641016151377544, 13.416407864998739)
```

For a cardinal `Lagrange` basis such as `LagrangeLobatto`, interpolation requires no linear solve because the expansion coefficients are the function values at `nodes(l)`:

```julia
l = LagrangeLobatto(3)
f(x) = 1 + x^2
c = [f(x) for x in nodes(l)]
sum(c[j] * l[0.3, j] for j in eachindex(l)) ≈ f(0.3)   # true
```

## Documentation

Full guides and API documentation are published in the [stable documentation](https://JuliaGNI.github.io/CompactBasisFunctions.jl/stable) and the [latest documentation](https://JuliaGNI.github.io/CompactBasisFunctions.jl/latest):

- **Polynomial Approximation**: interpolation versus projection, nodal versus modal bases, the reference interval $[0, 1]$, and node selection.
- **Basis Functions**: mathematical definitions, recurrences, and properties for Lagrange, Chebyshev, Legendre, and Bernstein bases.
- **Usage**: constructors, all four indexing forms, accessors, lazy derivatives, expansions, arbitrary-precision evaluation, and interoperability with QuadratureRules.jl and ContinuumArrays.jl.
- **Library**: API reference for the type hierarchy, accessors, basis and derivative types, and the unexported Vandermonde helpers (`CompactBasisFunctions.vandermonde_matrix` and `CompactBasisFunctions.vandermonde_matrix_inverse`).

## References

If you use CompactBasisFunctions.jl in your work, please consider citing it by

```bibtex
@misc{Kraus:2020:CompactBasisFunctions,
  title={CompactBasisFunctions.jl: Compactly supported basis functions in Julia},
  author={Kraus, Michael},
  year={2020},
  howpublished={\url{https://github.com/JuliaGNI/CompactBasisFunctions.jl}},
  doi={10.5281/zenodo.4317806}
}
```

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md) for git hooks.
