# Changelog

All notable changes to CompactBasisFunctions.jl are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html). Releases before v0.3.0 are
not covered here; see the git history for those.


## [Unreleased]

### Added

- **ExplicitImports.jl quality checks.** `test/quality/explicit_imports.jl` runs `test_explicit_imports(CompactBasisFunctions; ...)` in the `core` group, checking stale explicit imports, owner provenance and public-symbol usage, with documented `ignore` lists for the non-public `ContinuumArrays`, `ArrayLayouts` and `QuasiArrays` symbols required by `@simplify` and `QMul2`. `ExplicitImports = "1.15"` joins `test/Project.toml`.

### Changed

- **Test allocation checks take the minimum of five warm readings through `min_allocated`.** `test/helpers/allocations.jl` defines `min_allocated([n = 5,] f, args...; kw...)`, and `test/basis.jl` routes all seven scalar allocation checks through it under the existing `check_bounds == 0` guard alongside a positive control and unit tests for the helper. Tests only: no source file changes.


## [0.4.5] — 2026-12-17

### Changed

- **`nbasis` extends the generic function of GeometricBase**, as `basis`, `degree`, `nnodes`, `nodes` and `order` already do, and is no longer a function of this package. `CompactBasisFunctions.nbasis === GeometricBase.nbasis`, and the methods and the export are unchanged. A package that loads CompactBasisFunctions together with another package that extends GeometricBase's `nbasis`, such as SimpleSplines from its next release, gets one `nbasis` instead of two exported functions that clash. The GeometricBase floor rises to 0.15.7, the first release with `nbasis`.

### Fixed

- **The `Julia min` CI job passes again.** `test/basis.jl` asserted that `isapprox` of every basis allocates nothing, which holds only from Julia 1.13: on Julia 1.12, LinearAlgebra's `isapprox` of two arrays forms `x - y`, so `isapprox` of a `Chebyshev` basis, whose nodes are a `Vector`, allocates 96 bytes there. The test now asserts the exact comparisons `hash`, `==` and `isequal` allocation-free on every version, `isapprox` of a basis allocation-free from Julia 1.13 on, and on every version that it allocates no more than `isapprox` of the basis's own nodes. No source changes; K5 in `KNOWN_ISSUES.md` records the Julia 1.12 allocation.


## [0.4.4] — 2026-11-14

### Changed

- **The floors rise so that the Downgrade job resolves and passes at them.** In the root `Project.toml`, `StaticArrays` becomes `"1.5.17"`, because StaticArrays below 1.5.17 allows only Julia up to 1.10. In `test/Project.toml`, `Aqua` becomes `"0.8.14"`, because Aqua below 0.8.14 reads the method table field `Core.TypeName.mt` that Julia 1.12 removes, and its piracy test errors. `JET` gets the bound `"0.10, 0.11, 0.12"`: 0.10 is the first JET series that allows Julia 1.12.


## [0.4.3] — 2026-10-24

### Changed

- **Julia 1.12 is the floor** (`[compat] julia = "1.12"`, from 1.11). A patch release, because no API changes: a caller on Julia 1.11 can no longer install this version. The product over the other nodes in the evaluation of a `Lagrange` basis is a `foldl` and no longer a written-out loop: the loop worked around a closure capturing the element type being inferred as `Any` on Julia 1.10, and on Julia 1.12 the folded form infers and passes the type-stability tests of `test/basis.jl`.
- **CI uploads coverage from the `Julia 1 - ubuntu-latest` job.** It no longer uploads from `Julia min`, and a test job saves the Julia cache only when it succeeds.
- `Pkg.test()` no longer runs the doctests. `test/quality/doctests.jl` is now the group `doctests`, which an empty `ARGS` does not run; `Pkg.test(test_args = ["doctests"])` runs it. In CI the Doctests job stays their runner, so the test matrix no longer runs them a second time.


## [0.4.2]

### Changed

- **The floors rise to Julia 1.11, GeometricBase 0.15.0 and QuadratureRules 0.2.2.** In the root `Project.toml`, `julia` becomes `"1.11"`, `GeometricBase` becomes `"0.15.0"` and `QuadratureRules` becomes `"0.2.2"`, because GeometricBase 0.15 declares its stubs public and requires Julia 1.11. No code changes.
- **Test suite reorganized for maintainability.** Test dependencies move to a dedicated `test/Project.toml`; test files mirror the source structure with `basis.jl`, `bernstein.jl`, `chebyshev.jl`, `lagrange.jl`, `legendre.jl`, `vandermonde_matrix.jl`, and `quality/aqua.jl`; each test file is self-contained with its own `using` statements and fixed seed; `runtests.jl` runs each file in a `SafeTestsets` testset, selected by group (`core` and `slow`) from the test arguments; the docstring and manual doctests run from `test/quality/doctests.jl` in the `slow` group.
- **JET analysis of the hot path.** `test/quality/jet.jl` runs in the `core` group after Aqua and checks with `JET.report_opt` that the functions `test/basis.jl` asserts allocation-free — scalar evaluation of a basis and of its derivative, `Derivative * b`, `nbasis`, `order`, `degree`, `eachindex`, `hash`, `==`, `isequal` and `isapprox` — have no runtime dispatch in this package, for each of the six bases of `Float64`. On a Julia where JET does not work the file records one skipped test. JET joins the test dependencies without a compat bound.
- **The test and docs environments no longer repeat the package's own compat bounds.** `test/Project.toml` drops its `[compat]` entries for `ContinuumArrays`, `GeometricBase`, `LinearAlgebra`, `OffsetArrays` and `QuadratureRules`, and `docs/Project.toml` drops its entry for `QuadratureRules`. The rule: a dependency of the package takes its bound from the root `Project.toml` only, so a copy can neither drift from it nor narrow it. The test-only and docs-only bounds stay.


## [0.4.1]

### Changed

- **`ContinuumArrays` 0.21 is now allowed.** The `[compat]` entry becomes
  `0.18, 0.19, 0.20, 0.21`. This is a compat widening only: no source file changes, and the
  package's behaviour is identical under either version. The full CI matrix passes with the new
  bound in place.


## [0.4.0]

**This release is breaking.** The internal shape of every basis changes: none of them stores its
basis functions any more, so each loses the type parameter that described that store, and
`Chebyshev` loses a second one besides. A `ContinuumArrays.Basis` subtype defined elsewhere that
omits an accessor now gets the standard `MethodError` rather than this package's `ErrorException`.
One numerical result changes, and it is a fix: a `Legendre` basis evaluated at an argument wider
than its own element type was accurate only to that element type.

### Breaking Changes

- **Every basis type loses a type parameter.** No basis stores its basis functions any more, so
  each drops the parameter that described that store, and `Chebyshev` drops a second one besides.
  `Bernstein` and `Legendre` now hold a single `Int`, and `Lagrange` its nodes, denominators and
  cached node differences. Code that spells a basis type with its parameters, or reaches into a
  field, has to be updated; the constructors and the documented interface are unchanged.

- **The generic accessor fallbacks are removed.** `basis`, `nodes`, `nnodes`, `order` and `degree`
  were methods on `ContinuumArrays.Basis`, which this package does not own. A `Basis` subtype
  defined elsewhere that does not implement an accessor now raises the ordinary `MethodError`
  instead of this package's `ErrorException`. Implement the accessor for that type. The modal
  bases' own message, which names the basis and says it is modal, is unchanged.

- **`Legendre` returns different values at a widened argument.** A `Float64` basis evaluated at a
  `BigFloat` point was accurate only to `Float64`; it is now correct in the wider type. Values at
  matching precision are unchanged. A one-node `Lagrange` basis likewise returns its result in
  the promoted type. Both are fixes, detailed under **Fixed**.

- **`basis(b)` builds its callables on each call** instead of returning a stored array. The
  returned functions behave as before — `basis(b)[j](x) == b[x,j]` — but the array is new each
  time, so code that compared the result by identity, or held it expecting a shared object, has
  to keep its own copy.

### Added

- **A type hierarchy replaces four families of identical code.** `PolynomialBasis{T} <: Basis{T}`
  is the common base; it splits into `NodalBasis{T}` (Chebyshev, Lagrange) and `ModalBasis{T}`
  (Bernstein, Legendre). All four are exported and documented, as is `PolynomialBasisDerivative`,
  the supertype of the four per-family derivative types. The accessors (`basis`, `nbasis`,
  `order`, `degree`, `nodes`, `nnodes`, `grid`), the four indexing forms of a basis and of a
  derivative, `eachindex`, `axes`, `adjoint`, the `@simplify` derivative product, and
  `hash`/`==`/`isequal`/`isapprox` are each now defined once on the appropriate supertype instead
  of once per family. Each family's own file keeps only what is peculiar to it: the recurrence,
  the constructor, the derivative formula.

  A basis supplies **one** internal method, evaluating one basis function at one point, and the
  data that method needs — `n` for a modal basis, the nodes for a nodal one. It no longer stores
  its basis functions: they were an array of closures, built for every basis whether or not
  anything asked for them, and the only mechanism by which a basis could be evaluated. A basis
  and its derivative now evaluate through the same one, and the bounds check on the index is
  likewise shared rather than written out four times.

  What a caller notices is the cost of building one. `Bernstein(10)` and `Legendre(10)` allocate
  **nothing at all**, against 224 and 144 bytes, and `Lagrange` on ten nodes allocates 1808 bytes
  against 3520. Evaluation is unchanged, to the resolution of the measurement: 989 evaluations of
  a Lagrange derivative at 20 nodes take 166.0 µs against 166.2 µs before.

  `src/` holds 276 lines of code where it held 394, and 567 lines of documentation where it held
  523.

- **Aqua.jl joins the test suite** (`test/aqua_tests.jl`, `Aqua = "0.8"` in `[compat]`), checking
  piracy, method ambiguities, stale and duplicated dependencies, undefined exports, unbound type
  parameters and Project.toml validity. All pass.

- **Test coverage expanded:** the type hierarchy and the shared indexing; the expansion `b * c`,
  which the README leads with and nothing covered; cross-family equality, hash and `isapprox`,
  and what a tolerance means for each family; `BoundsError` at both ends for every basis and
  every derivative type; the
  documented `InexactError` for an integer `Chebyshev` element type and the `n ≥ 2` requirement
  of the second kind; any `Integer` accepted as a basis size; and for the Vandermonde matrices
  their documented meaning (`V*c` are values, `V⁻¹*y` and `V\y` are monomial coefficients),
  element-type propagation through `Float32`, `Rational` and `BigFloat`, and the one-node case.

- **Evaluation is asserted to be type stable and allocation-free.** `@inferred` on `b[x,j]` and
  `(d*b)[x,j]`, and a zero-allocation assertion covering those two, `Derivative(axes(b,1)) * b`,
  the counting accessors and the four comparisons, for every basis. The stability assertions now
  also test with a widened argument, `wide = BigFloat(3)/10` under `setprecision(BigFloat, 256)`,
  ensuring type stability across element-type promotion. Nothing on the scalar surface allocates;
  the array-returning indexing forms allocate their result and are not covered. The allocation
  assertions are skipped where a run forces `--check-bounds=yes`, under which the counts mean
  nothing.

### Fixed

- **A `Legendre` basis evaluated at a wider argument was accurate only to its own element type.**
  The normalisation factor `√(2j+1)` was formed in the basis's `T` and the recurrence in the
  promoted type, so a `Float64` basis asked about a 256-bit `BigFloat` point returned a
  `BigFloat` wrong in the 17th digit:

  ```julia
  setprecision(BigFloat, 256) do
      Legendre(6)[BigFloat(3)/10, 5] == Legendre(BigFloat, 6)[BigFloat(3)/10, 5]
  end                                     # false before, true now
  ```

  Its derivative formed the same factor in the promoted type and was already exact, so a basis
  and its own derivative disagreed about how much precision they carried. This is the remainder
  of the promotion fixed in 0.3.1, which moved the recurrences and left the constant factor
  behind. Values at matching precision are unchanged, and the three other families were already
  exact — the suite now asserts it for all four.

- **A `Lagrange` basis evaluated at a wider argument was type-unstable.** The cardinal function is
  built as the product of factors `(x - L.x[i])` over all nodes except `j`, with the skipped
  position taking the neutral element `one(T)` in the basis's element type `T`. Every other factor
  promoted to the wider of the basis's type and the argument's, so inference saw a union:

  ```julia
  Base.return_types(getindex, (typeof(LagrangeGauß(4)), BigFloat, Int))
  # before:  Union{Float64, BigFloat}
  # after:   BigFloat
  ```

  The fix forms that neutral element in the promoted type, matching the other four families'
  approach. This is a pre-existing defect, not introduced by this branch — `main` infers the same
  union. It is fixed here because this branch made the evaluation code shared. A one-node basis now
  returns its result in the promoted type; for bases with two or more nodes, numeric values are
  unchanged. This is the same class of promotion fix as the `Legendre` entry above.

### Changed

- **The generic accessors are no longer type piracy.** The old fallbacks `basis`, `nodes`,
  `nnodes`, `order`, `degree` were methods on ContinuumArrays' `Basis` for generics owned by
  GeometricBase. They are now real implementations on `PolynomialBasis`, `NodalBasis` and
  `ModalBasis`. Consequence for a caller: a `ContinuumArrays.Basis` subtype defined elsewhere
  that does not implement an accessor now gets the ordinary `MethodError` rather than this
  package's informative `ErrorException`. The modal bases' own error message — naming the basis
  and explaining that it is modal and has no nodes — is unchanged.

- **Equality is defined once.** A basis is identified by its family together with the data that
  family is built from. Cross-family comparison now goes through the same path, so
  `Lagrange(nodes(ChebyshevU(3))) != ChebyshevU(3)` is asserted rather than falling out of the
  absence of a method. Semantics per family are unchanged, including that `isapprox` applies a
  tolerance to the nodes of a nodal basis and none to the function count of a modal one:
  `Bernstein(3) ≈ Bernstein(5)` is false at any `atol`.

- **A basis size and a basis index may be any `Integer`, not only an `Int`.** `ChebyshevT(Int32(3))`
  used to raise a `MethodError`.

- **`basis(b)` builds its callables on each call**, rather than handing out a stored array. It
  is documented as the rare path — `basis(b)[j](x) == b[x,j]` now holds by construction rather
  than by keeping two mechanisms in step — and indexing `b` directly is unaffected.

- **Housekeeping.** The two Chebyshev evaluation kernels collapse into one, the kinds differing
  only in the seed, `T₁ = x` against `U₁ = 2x`; `vandermonde_matrix_inverse` loses the
  special-cased first row and first column that its general formulas already produce — its results
  are bit-identical to the previous implementation, checked for `n = 1` to `8`. `Lagrange` keeps
  its cached matrix of node differences: removing it costs ~20 % on the derivative at 20 nodes
  and more above, which the comment there now records.

- **The bounds check on a derivative index is explicit in every family.** It lived in three of
  the four derivative evaluators; the fourth, `LagrangeDerivative`, let the index fall off the
  matrix of node differences it caches, so the `BoundsError` named that matrix instead of the
  basis. The check now sits in the shared `getindex`, which covers the vector form
  `(d*b)[X, j]` as well.


## [0.3.1]

### Fixed

- **An evaluation now runs in the wider of the basis's element type and the argument's.** A basis
  of extended precision reported a precision it did not carry:

  ```julia
  b = Legendre(BigFloat, 6)
  b[0.3, 5] == b[BigFloat(0.3), 5]        # false before, true now
  ```

  `Legendre` widened only the trailing `√(2j+1)` factor and ran Bonnet's recurrence in the type of
  the argument, so a `BigFloat` basis evaluated at a `Float64` point returned a `BigFloat` correct
  to `1.3e-16` relative and no further. `Bernstein` and `Chebyshev` did not widen at all and
  returned a `Float64` outright — although their derivative evaluators already promoted, so a
  basis and its derivative disagreed about their own element type. This is the same class of bug
  as the `Lagrange` buffer allocation fixed in 0.3.0.

  All six evaluators now convert the argument first. The three that already promoted —
  `Legendre`'s derivative and both of `Chebyshev`'s — did so only after the shift `2x-1` onto
  ``[-1,1]``, which left the shift itself running at the argument's precision and then recorded
  its rounding in more digits; the conversion now precedes the shift everywhere. That omission
  is invisible for `x ≥ 0.25`, where `2x-1` is exact in `Float64`, so it takes a point such as
  `0.1` to see it. `Lagrange` needed no change; it promotes elementwise against its own nodes.

  The promotion only ever widens, so an argument more precise than the basis is untouched and
  every value at matching precision is unchanged. What changes is the return type of `Bernstein`
  and `Chebyshev` where `T` is wider than the argument, and the accuracy of `Legendre` there.

- **`Lagrange` accepted node sets whose differences are degenerate.** The check used `allunique`,
  which compares with `isequal`, and so asked a different question from the one that matters:

  ```julia
  allunique([0.0, -0.0])      # true — yet 0.0 - (-0.0) is 0.0
  Lagrange([0.0, -0.0])       # accepted, denominators Inf
  Lagrange([0.0, NaN, 1.0])   # accepted, every value NaN
  ```

  It now tests the differences that each denominator is built from, rejecting a vanishing one as
  a repeated node and a non-finite node as such. Their product has to be representable too, and
  distinct finite nodes can still overflow or underflow it — `Lagrange([0.0, 1e160, 2e160,
  3e160])`, which used to come out with every denominator `0`, now says that the nodes are sound
  and the product is not, and suggests rescaling them. Repeated nodes still throw as before,
  repeated `NaN` still throws, and `-0.0` is still a perfectly good node among distinct ones.

### Changed

- `docs/Project.toml` drops its `[sources]` block: the documentation workflow already develops the
  package from the checkout, and `[sources]` is understood only by Pkg 1.11 and later while this
  package supports Julia 1.10. The root `Project.toml` dropped its own in 0.3.0 for the same
  reason.


## [0.3.0]

**This release is breaking.** Three numerical results change: the Chebyshev basis now lives on
`[0,1]` instead of `[-1,+1]`, so every Chebyshev node, basis function and derivative value is
different; the Legendre derivative gains the normalisation factor it was missing; and the
`ChebyshevU` derivative returns finite values at the endpoints instead of `NaN`. The accessors
`basis`, `degree`, `nodes`, `nnodes` and `order` are now extended from `GeometricBase` rather than
defined here, the `FastTransforms` dependency is gone, and the lower bounds on Julia,
`ContinuumArrays` and `QuadratureRules` all move up.

### Added

- **A manual.** The documentation was a single `index.md` containing `@autodocs`, which produced
  almost nothing, because only the four basis structs carried docstrings — one line each — and the
  accessors carried none. There are now a conceptual page on polynomial approximation, a page per
  basis family, a usage page, a generated API reference and a bibliography, with every example a
  `jldoctest` so the build verifies it. Docstrings are written for everything exported, for the six
  derivative types and for the Vandermonde functions.

- **This changelog.**

### Fixed

- **The Legendre derivative was missing the `√(2j+1)` normalisation** that its basis functions
  carry, so `(d*Legendre(n))[x,j]` was not the derivative of `Legendre(n)[x,j]` — it was wrong by
  exactly that factor for every `j > 0`:

  ```julia
  b = Legendre(4);  d = Derivative(axes(b,1))
  (d*b)[0.37, 1]                             # 2.0        — before
  (b[0.37+h, 1] - b[0.37-h, 1]) / 2h         # 3.4641… = 2√3
  ```

  The normalisation was introduced in v0.2.0 and the derivative was never updated with it.
  Nothing in the test suite related the two — the basis assertions used `√(2j+1)` and the
  derivative assertions used the unnormalised values, so each agreed with itself. The suite now
  checks every basis against a central difference taken in 256-bit `BigFloat`; the other three
  were already consistent.

  This changes results for anyone differentiating a Legendre basis, which includes the CGVI and
  DGVI integrators of GeometricIntegrators and NonlinearIntegrators.

- **`(d*ChebyshevU(n))[x, j]` returned `NaN` at `x = 0` and `x = 1`** — the whole boundary of the
  basis's own domain — for every `j`. The closed form
  `U'ᵢ = ((i+1)Tᵢ₊₁ - x̃ Uᵢ) / (x̃² - 1)` is `0/0` at `x̃ = ±1`, although the derivative is a
  polynomial and finite there. It is replaced by the differentiated recurrence
  `U'ᵢ = 2Uᵢ₋₁ + 2x̃ U'ᵢ₋₁ - U'ᵢ₋₂`, which has no division and so no singularity. Interior values
  are unchanged bit for bit, apart from cases that returned `-0.0` and now return `0.0`. The
  existing tests checked interior points only, with a comment saying why.

- **Every polynomial evaluator was exponential in the degree.** `_bernstein`, `_chebyshev`,
  `_legendre` and `_legendre_derivative` each recursed into two subproblems per step and
  recomputed shared subtrees. One evaluation, measured:

  | n | Bernstein (mid index) | Legendre | ChebyshevT |
  |---|---|---|---|
  | 10 | 2.3 µs | 0.36 µs | 0.21 µs |
  | 20 | 1.5 ms | 51 µs | 29 µs |
  | 25 | **45 ms** | 571 µs | 323 µs |

  Iterating the same recurrences upwards gives 120 ns, 196 ns and 119 ns at `n = 25`, growing
  linearly thereafter. For Chebyshev and Legendre the per-step arithmetic and its order are
  unchanged, so results are **bitwise identical**, verified over 840 values. Bernstein's
  recurrence has two indices, so it is evaluated from the closed form `C(p,j) xʲ (1-x)^(p-j)`
  instead; 241 of 1170 sampled values differ, by at most `4.7e-16` relative, and are on balance
  closer to exact than the recursion they replace. Accuracy was never the problem — only the cost.

- **`Lagrange` accepted duplicate nodes** and silently produced `Inf` in its denominators and
  `NaN` on evaluation. It now throws an `ArgumentError` naming the nodes.

- **`grid` on a modal basis** raised `MethodError: no method matching grid_axis(…)` from
  ContinuumArrays' internals, naming nothing a caller could act on. `nodes`, `nnodes` and `grid`
  now report that `Bernstein` and `Legendre` are modal bases and therefore have no nodes. The
  generic stubs in `basis.jl` name the offending type instead of saying `"Not implemented!"`.

- **`Lagrange` no longer loses precision above `Float64`.** The constructor allocated its buffers
  with `zeros(n)` and `zeros(n,n)`, i.e. in `Float64` regardless of `T`, so
  `diffs[i,j] = x[i] - x[j]` rounded every difference on assignment and `denom[i] = 1/p` rounded
  again; the `denom::XT` and `diffs::Matrix{T}` fields then widened those `Float64` values back up.
  A `Lagrange{BigFloat}` reported `BigFloat` while carrying only `Float64` precision, and since
  `L.diffs` also feeds the derivative evaluation, derivatives were affected too. The buffers are
  now allocated in `T`.

  On 256-bit Gauss-Legendre nodes the maximum deviation of the basis from the exact cardinal
  function drops from `2.7e-17` to below `1e-70`. `Float64` and `Float32` bases are unchanged in
  value; `eltype(L.denom)` and `eltype(L.diffs)` now follow `T`.

- **Precompilation on Julia 1.13.** `QuadratureRules` 0.1.8 dropped `GenericLinearAlgebra`, whose
  unconditional definition of `LinearAlgebra.eigencopy_oftype(::UpperHessenberg, S)` collides with
  the one Julia 1.13 provides, causing a method overwriting error. The `0.2` lower bound below
  picks that up.

- Regression tests for the numerical changes above, several of which no assertion covered: dropping
  a chain-rule factor, reverting the `zeros(T, …)` buffers, or omitting the Legendre normalisation
  all left the suite green. Chebyshev now asserts that the nodes lie inside `axes(C,1)`, are
  ascending and `n` in number, pins the two node vectors that changed, and checks basis and
  derivative values against their closed forms at the endpoints as well as inside. Lagrange asserts
  the cardinal property and the partition of unity, the latter to full `BigFloat` precision.
  Bernstein is checked against the recurrence it no longer uses, evaluated in `BigFloat`. Every
  basis is checked against a central difference, and each family has a cost guard at high degree.
  `runtests.jl` seeds the RNG, so the `rand()` draws several files rely on are reproducible and the
  Vandermonde tests cannot pass or fail by luck of the draw.

### Changed

- **The accessors are extended from `GeometricBase`.** `basis`, `degree`, `nodes`, `nnodes` and
  `order` were defined here, and independently in QuadratureRules, RungeKutta and the integrator
  packages, so they were distinct functions that happened to share a name. Loading two of them
  together made the name resolve to nothing:

  ```julia
  using QuadratureRules, CompactBasisFunctions
  order(Legendre(3))    # UndefVarError: `order` not defined
  ```

  which is the normal combination, since this package depends on QuadratureRules. All five are now
  imported from `GeometricBase`, which declares them method-free for exactly this purpose — the
  pattern `grid` already followed with `ContinuumArrays.grid`. Requires `GeometricBase` 0.14.8 and
  `QuadratureRules` 0.2.

  `nodes` and `nnodes` are exported now as well; `nbasis` remains this package's own, as nothing
  else in the ecosystem defines it.

  Note that `basis` still collides with `ContinuumArrays`, which exports its own and means
  something different by it: for a basis object ContinuumArrays returns the basis itself, where
  this package returns the vector of basis functions. Qualify or import explicitly when loading
  both.

- **`Lagrange` no longer stores `vdminv`.** Every constructor filled it with
  `vandermonde_matrix_inverse(x)` and nothing ever read it — not here, not in GeometricIntegrators,
  RungeKutta, NonlinearIntegrators or MultiSymplectic — so each basis inverted a Vandermonde matrix
  for nothing. The function itself stays.

- Out-of-range basis indices throw `BoundsError` rather than `AssertionError`, so the derivative and
  the basis agree on what an out-of-range index does.

- `Bernstein` and `Legendre` gain the `isapprox` that `Chebyshev` and `Lagrange` already had.

- `vandermonde_matrix_inverse` allocates in `T` rather than allocating `Float64` and converting —
  the same class of bug as the `Lagrange` element-type fix above — so integer node vectors now work
  instead of throwing `InexactError`.

- **The Chebyshev basis is defined on `[0,1]`.** `Base.axes(C::Chebyshev)` already returned
  `(Inclusion(0..1), eachindex(C))`, while the nodes and the basis functions lived on `[-1,+1]`,
  so `grid(C)` did not lie inside `axes(C,1)`. The declaration was the correct one and the values
  were wrong. The basis functions are now the Chebyshev polynomials evaluated at `2x-1`, and both
  derivatives carry the resulting chain-rule factor, i.e. `d/dx Tᵢ(2x-1) = 2i·U_{i-1}(2x-1)`. This
  follows the pattern `Legendre` already used, and makes all four bases agree on their domain.

  Any code that evaluates a `Chebyshev` basis, its derivative, or its nodes therefore gets
  different numbers. Where the old values are wanted, pull the argument back onto `[0,1]`:

  ```julia
  C = ChebyshevT(4)
  C[(x + 1) / 2, j]           # the value the old basis returned at x ∈ [-1,+1]
  2 .* nodes(C) .- 1          # the old node locations, up to their ordering
  ```

- **`nodes(C)` and `grid(C)` are in ascending order.** `FastTransforms.chebyshevpoints` returned
  the points in descending order, so this reverses them independently of the rescaling above. Code
  that indexes into the node vector, rather than iterating over it, is affected even after
  accounting for the change of domain.

- **`nodes(C)` and `grid(C)` return a `Vector{T}`** instead of the lazy
  `FastTransforms.ChebyshevGrid{kind,T}`, and the `XT` type parameter of `Chebyshev` changes with
  it. The node values themselves are slightly more accurate: `QuadratureRules.chebyshev_nodes`
  evaluates the closed form in `BigFloat` and rounds once to `T`, where `chebyshevpoints` computed
  in `T` throughout.

- **A `Chebyshev{kind,T}` whose nodes are not representable in `T` throws `InexactError` at
  construction** rather than on element access, because the conversion is no longer deferred by a
  lazy grid. In practice `T` must be a floating-point type; the exceptions are the cases where the
  nodes happen to be exact, such as `ChebyshevU(Integer, 2)`, whose nodes are `0` and `1`. This
  requirement is now documented on `Chebyshev`.

- `ChebyshevU(1)` still errors — Chebyshev points of the second kind need at least two points —
  but with an `ErrorException` from `QuadratureRules` in place of the old `ArgumentError` from
  `FastTransforms`.

- **Compat bounds.** Julia moves from `1.6` to `1.10`, and the CI matrix now covers `1.10`, `1.12`
  and `^1.13.0-0` plus nightly. The accreted `ContinuumArrays` list `0.8, 0.9, …, 0.20` is trimmed
  to `0.18, 0.19, 0.20`. `GeometricBase` is a new dependency at `0.14.8`, and `QuadratureRules`
  requires `0.2`, both for the shared accessors above. The missing `LinearAlgebra = "1"` and
  `Test = "1"` bounds are added, `Random` joins the test target, and `docs/Project.toml` gains
  `DocumenterCitations = "1"` and `QuadratureRules = "0.2"` alongside the `Documenter = "1"` it
  already carried.

- All node generation goes through the `*_nodes` functions of `QuadratureRules`, which as of its
  0.2 release return the nodes on `[0,1]` — the interval of every basis here — unless the
  `interval` keyword asks for `[-1,+1]` instead:

  ```
  chebyshevpoints(T, n, Val(kind))    ->  chebyshev_nodes(T, n, Val(kind))
  GaussLegendreQuadrature(n).nodes    ->  gauss_legendre_nodes(n)
  LobattoLegendreQuadrature(n).nodes  ->  lobatto_legendre_nodes(n)
  ```

  For `LagrangeGauß` and `LagrangeLobatto` this is a cleanup with no change in behaviour: the same
  values of the same type, without constructing the quadrature weights only to discard them.

- Docstrings added for `Chebyshev`, for both `_chebyshev` helpers and for both Chebyshev derivative
  evaluators, each stating the interval it applies to.

### Removed

- **`FastTransforms` is no longer a dependency.** It was pulled in for the single function
  `chebyshevpoints`. Dropping it also removes `FastTransforms_jll`, `FFTW`, `ToeplitzMatrices`,
  `GenericFFT` and `DSP` from the dependency tree.


[0.4.0]: https://github.com/JuliaGNI/CompactBasisFunctions.jl/compare/v0.3.1...main
[0.3.1]: https://github.com/JuliaGNI/CompactBasisFunctions.jl/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/JuliaGNI/CompactBasisFunctions.jl/compare/v0.2.15...v0.3.0
