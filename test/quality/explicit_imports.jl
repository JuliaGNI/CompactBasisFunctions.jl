using CompactBasisFunctions
using ExplicitImports
using Test

# `ContinuumArrays.@simplify` expands to an unqualified `QuasiAdjoint` in the calling module,
# so the import is load-bearing even though no source line mentions `QuasiAdjoint` directly.
const MACRO_REQUIRED_IMPORTS = (
    :QuasiAdjoint,  # QuasiArrays
)

# Transitive symbols imported via `ContinuumArrays`; their owning packages are not direct deps.
const NON_OWNER_IMPORTS = (
    :Mul,           # ArrayLayouts
    :QuasiAdjoint  # QuasiArrays
)

# Non-public symbols imported from `ContinuumArrays` (each comment names its owner).
const NON_PUBLIC_IMPORTS = (
    Symbol("@simplify"),  # ContinuumArrays
    :Mul,                 # ArrayLayouts
    :QMul2,               # ContinuumArrays
    :QuasiAdjoint        # QuasiArrays
)

test_explicit_imports(CompactBasisFunctions;
    no_implicit_imports = false,  # uses ContinuumArrays, LinearAlgebra and StaticArrays implicitly
    no_stale_explicit_imports = (; ignore = MACRO_REQUIRED_IMPORTS),
    all_explicit_imports_via_owners = (; ignore = NON_OWNER_IMPORTS),
    all_explicit_imports_are_public = (; ignore = NON_PUBLIC_IMPORTS))
