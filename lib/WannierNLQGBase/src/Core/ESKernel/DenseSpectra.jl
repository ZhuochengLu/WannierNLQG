module DenseSpectra

using LinearAlgebra
using LinearAlgebra.BLAS: @blasfunc, BlasInt, libblastrampoline

export hermitian_spectrum, hermitian_eigenvalues, generalized_hermitian_spectrum
export generalized_eigen_residual, metric_orthogonality
export HermitianEigenWorkspace, HermitianEigenvaluesWorkspace, GeneralizedHermitianEigenWorkspace
export hermitian_spectrum!, hermitian_eigenvalues!, generalized_hermitian_spectrum!
export generalized_eigen_residual!, metric_orthogonality!

# Phase 0 / Phase 1.5 cross-version LAPACK tiering (Julia 1.11.2 & 1.13.0):
# - Standard Hermitian: zheev for n <= 12 (fastest for small TB like Si n=8),
#   zheevr (MRRR) for 12 < n <= 20 (matches baseline eigen(Hermitian) exact LAPACK
#   algorithm for medium SOC systems like Fe n=18 while beating zheev), and
#   zheevd for n > 20 (fastest for n >= 36 and avoids MRRR Kramers degeneracy cliff).
# - Generalized Hermitian: zhegv for n <= 20, zhegvd for n > 20.
const _HEEV_DRIVER_CUTOFF = 12
const _SMALL_MATRIX_DRIVER_CUTOFF = 20

# Select default standard Hermitian LAPACK driver by matrix dimension tier.
@inline function _default_hermitian_driver(n::Int)
    n <= _HEEV_DRIVER_CUTOFF && return :heev
    n <= _SMALL_MATRIX_DRIVER_CUTOFF && return :heevr
    return :heevd
end

# Convert triangle selector to the single-byte LAPACK uplo flag.
@inline function _lapack_uplo(uplo::Symbol)
    uplo === :U && return UInt8('U')
    uplo === :L && return UInt8('L')
    throw(ArgumentError("uplo must be :U or :L; got $(repr(uplo))"))
end

# Validate a nonnegative integer matrix dimension without accepting Bool values.
@inline function _checked_dimension(n::Integer)
    !(n isa Bool) && n >= 0 ||
        throw(ArgumentError("matrix dimension must be a nonnegative integer"))
    return Int(n)
end

# Convert a LAPACK query scalar to a positive BlasInt clamped by the specification floor.
@inline function _clamped_lwork(queried::Real, minimum_size::Integer)
    isfinite(queried) || throw(ArgumentError("LAPACK workspace query returned nonfinite size"))
    return BlasInt(max(Int(minimum_size), ceil(Int, Float64(queried))))
end

# Raise standard Julia LAPACK/PosDef exceptions for nonzero LAPACK info codes.
function _check_lapack_info(info::BlasInt, n::Int, generalized::Bool)
    code = Int(info)
    code == 0 && return nothing
    code < 0 && throw(ArgumentError("LAPACK illegal argument $(-code)"))
    generalized && code > n && throw(PosDefException(code - n))
    throw(LAPACKException(code))
end

"""
Worker-private preallocated LAPACK workspace for standard `ComplexF64` Hermitian eigensystems.

Selects `zheev` for `n <= 12`, `zheevr` for `12 < n <= 20`, and `zheevd` for `n > 20` by default.
Caller matrices are copied into internal storage and never overwritten; returned `(values, vectors)`
alias workspace storage and remain valid until the next call on the same workspace.
Do not share one workspace concurrently across threads.
"""
mutable struct HermitianEigenWorkspace
    n::Int
    driver::Symbol
    a::Matrix{ComplexF64}
    z::Matrix{ComplexF64}
    w::Vector{Float64}
    isuppz::Vector{BlasInt}
    work::Vector{ComplexF64}
    lwork::BlasInt
    rwork::Vector{Float64}
    lrwork::BlasInt
    iwork::Vector{BlasInt}
    liwork::BlasInt
    m::Base.RefValue{BlasInt}
    info::Base.RefValue{BlasInt}
end

"""Allocate a worker-private `HermitianEigenWorkspace` for dimension `n`."""
function HermitianEigenWorkspace(
    n_input::Integer;
    driver::Symbol = _default_hermitian_driver(_checked_dimension(n_input)),
)
    n = _checked_dimension(n_input)
    driver in (:heev, :heevr, :heevd) ||
        throw(ArgumentError("driver must be :heev, :heevr, or :heevd; got $(repr(driver))"))
    a = Matrix{ComplexF64}(undef, n, n)
    z = driver === :heevr ? Matrix{ComplexF64}(undef, n, n) : Matrix{ComplexF64}(undef, 0, 0)
    w = Vector{Float64}(undef, n)
    isuppz = driver === :heevr ? Vector{BlasInt}(undef, max(1, 2 * n)) : Vector{BlasInt}(undef, 1)
    m_ref = Ref{BlasInt}(0)
    info = Ref{BlasInt}(0)
    if n == 0
        return HermitianEigenWorkspace(
            0,
            driver,
            a,
            z,
            w,
            isuppz,
            Vector{ComplexF64}(undef, 1),
            BlasInt(1),
            Vector{Float64}(undef, 1),
            BlasInt(1),
            Vector{BlasInt}(undef, 1),
            BlasInt(1),
            m_ref,
            info,
        )
    end
    bn = BlasInt(n)
    lda = max(BlasInt(1), bn)
    wq = Vector{ComplexF64}(undef, 1)
    if driver === :heev
        lrwork = BlasInt(max(1, 3 * n - 2))
        rwork = Vector{Float64}(undef, Int(lrwork))
        GC.@preserve a w wq rwork info begin
            ccall(
                (@blasfunc(zheev_), libblastrampoline),
                Cvoid,
                (
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                ),
                UInt8('V'),
                UInt8('U'),
                bn,
                a,
                lda,
                w,
                wq,
                BlasInt(-1),
                rwork,
                info,
                Clong(1),
                Clong(1),
            )
        end
        _check_lapack_info(info[], n, false)
        lwork = _clamped_lwork(real(wq[1]), max(1, 2 * n - 1))
        return HermitianEigenWorkspace(
            n,
            driver,
            a,
            z,
            w,
            isuppz,
            Vector{ComplexF64}(undef, Int(lwork)),
            lwork,
            rwork,
            lrwork,
            Vector{BlasInt}(undef, 1),
            BlasInt(1),
            m_ref,
            info,
        )
    end
    rwq = Vector{Float64}(undef, 1)
    iwq = Vector{BlasInt}(undef, 1)
    if driver === :heevr
        GC.@preserve a z w isuppz wq rwq iwq m_ref info begin
            ccall(
                (@blasfunc(zheevr_), libblastrampoline),
                Cvoid,
                (
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ref{Float64},
                    Ref{Float64},
                    Ref{BlasInt},
                    Ref{BlasInt},
                    Ref{Float64},
                    Ptr{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                    Clong,
                ),
                UInt8('V'),
                UInt8('A'),
                UInt8('U'),
                bn,
                a,
                lda,
                0.0,
                0.0,
                BlasInt(0),
                BlasInt(0),
                -1.0,
                m_ref,
                w,
                z,
                lda,
                isuppz,
                wq,
                BlasInt(-1),
                rwq,
                BlasInt(-1),
                iwq,
                BlasInt(-1),
                info,
                Clong(1),
                Clong(1),
                Clong(1),
            )
        end
        _check_lapack_info(info[], n, false)
        min_lwork = max(1, 2 * n)
        min_lrwork = max(1, 24 * n)
        min_liwork = max(1, 10 * n)
        lwork = _clamped_lwork(real(wq[1]), min_lwork)
        lrwork = _clamped_lwork(rwq[1], min_lrwork)
        liwork = BlasInt(max(min_liwork, Int(iwq[1])))
        return HermitianEigenWorkspace(
            n,
            driver,
            a,
            z,
            w,
            isuppz,
            Vector{ComplexF64}(undef, Int(lwork)),
            lwork,
            Vector{Float64}(undef, Int(lrwork)),
            lrwork,
            Vector{BlasInt}(undef, Int(liwork)),
            liwork,
            m_ref,
            info,
        )
    end
    GC.@preserve a w wq rwq iwq info begin
        ccall(
            (@blasfunc(zheevd_), libblastrampoline),
            Cvoid,
            (
                Ref{UInt8},
                Ref{UInt8},
                Ref{BlasInt},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ref{BlasInt},
                Ptr{BlasInt},
                Ref{BlasInt},
                Ptr{BlasInt},
                Clong,
                Clong,
            ),
            UInt8('V'),
            UInt8('U'),
            bn,
            a,
            lda,
            w,
            wq,
            BlasInt(-1),
            rwq,
            BlasInt(-1),
            iwq,
            BlasInt(-1),
            info,
            Clong(1),
            Clong(1),
        )
    end
    _check_lapack_info(info[], n, false)
    min_lwork = n <= 1 ? 1 : 2 * n + n * n
    min_lrwork = n <= 1 ? 1 : 1 + 5 * n + 2 * n * n
    min_liwork = n <= 1 ? 1 : 3 + 5 * n
    lwork = _clamped_lwork(real(wq[1]), min_lwork)
    lrwork = _clamped_lwork(rwq[1], min_lrwork)
    liwork = BlasInt(max(min_liwork, Int(iwq[1])))
    return HermitianEigenWorkspace(
        n,
        driver,
        a,
        z,
        w,
        isuppz,
        Vector{ComplexF64}(undef, Int(lwork)),
        lwork,
        Vector{Float64}(undef, Int(lrwork)),
        lrwork,
        Vector{BlasInt}(undef, Int(liwork)),
        liwork,
        m_ref,
        info,
    )
end

"""
Worker-private preallocated LAPACK workspace for eigenvalues-only `ComplexF64` Hermitian solves.

Uses `zheevd('N', ...)` without computing or allocating eigenvectors. Caller matrices
are copied into internal storage and never overwritten; the returned eigenvalue vector
aliases workspace storage until the next call.
"""
mutable struct HermitianEigenvaluesWorkspace
    n::Int
    a::Matrix{ComplexF64}
    w::Vector{Float64}
    work::Vector{ComplexF64}
    lwork::BlasInt
    rwork::Vector{Float64}
    lrwork::BlasInt
    iwork::Vector{BlasInt}
    liwork::BlasInt
    info::Base.RefValue{BlasInt}
end

"""Allocate a worker-private `HermitianEigenvaluesWorkspace` for dimension `n`."""
function HermitianEigenvaluesWorkspace(n_input::Integer)
    n = _checked_dimension(n_input)
    a = Matrix{ComplexF64}(undef, n, n)
    w = Vector{Float64}(undef, n)
    info = Ref{BlasInt}(0)
    if n == 0
        return HermitianEigenvaluesWorkspace(
            0,
            a,
            w,
            Vector{ComplexF64}(undef, 1),
            BlasInt(1),
            Vector{Float64}(undef, 1),
            BlasInt(1),
            Vector{BlasInt}(undef, 1),
            BlasInt(1),
            info,
        )
    end
    bn = BlasInt(n)
    lda = max(BlasInt(1), bn)
    wq = Vector{ComplexF64}(undef, 1)
    rwq = Vector{Float64}(undef, 1)
    iwq = Vector{BlasInt}(undef, 1)
    GC.@preserve a w wq rwq iwq info begin
        ccall(
            (@blasfunc(zheevd_), libblastrampoline),
            Cvoid,
            (
                Ref{UInt8},
                Ref{UInt8},
                Ref{BlasInt},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ref{BlasInt},
                Ptr{BlasInt},
                Ref{BlasInt},
                Ptr{BlasInt},
                Clong,
                Clong,
            ),
            UInt8('N'),
            UInt8('U'),
            bn,
            a,
            lda,
            w,
            wq,
            BlasInt(-1),
            rwq,
            BlasInt(-1),
            iwq,
            BlasInt(-1),
            info,
            Clong(1),
            Clong(1),
        )
    end
    _check_lapack_info(info[], n, false)
    min_lwork = n <= 1 ? 1 : n + 1
    min_lrwork = max(1, n)
    lwork = _clamped_lwork(real(wq[1]), min_lwork)
    lrwork = _clamped_lwork(rwq[1], min_lrwork)
    liwork = BlasInt(max(1, Int(iwq[1])))
    return HermitianEigenvaluesWorkspace(
        n,
        a,
        w,
        Vector{ComplexF64}(undef, Int(lwork)),
        lwork,
        Vector{Float64}(undef, Int(lrwork)),
        lrwork,
        Vector{BlasInt}(undef, Int(liwork)),
        liwork,
        info,
    )
end

"""
Worker-private preallocated LAPACK workspace for generalized Hermitian solves `H C = S C E`.

Selects `zhegv` for `n <= 20` and `zhegvd` for `n > 20` by default. Caller matrices
are copied into internal storage and never overwritten; non-positive-definite `S`
raises `PosDefException`. Returned `(values, vectors)` alias workspace storage until
the next call on the same workspace.
"""
mutable struct GeneralizedHermitianEigenWorkspace
    n::Int
    driver::Symbol
    a::Matrix{ComplexF64}
    b::Matrix{ComplexF64}
    w::Vector{Float64}
    work::Vector{ComplexF64}
    lwork::BlasInt
    rwork::Vector{Float64}
    lrwork::BlasInt
    iwork::Vector{BlasInt}
    liwork::BlasInt
    info::Base.RefValue{BlasInt}
end

"""Allocate a worker-private `GeneralizedHermitianEigenWorkspace` for dimension `n`."""
function GeneralizedHermitianEigenWorkspace(
    n_input::Integer;
    driver::Symbol = (_checked_dimension(n_input) <= _SMALL_MATRIX_DRIVER_CUTOFF ? :hegv : :hegvd),
)
    n = _checked_dimension(n_input)
    driver in (:hegv, :hegvd) ||
        throw(ArgumentError("driver must be :hegv or :hegvd; got $(repr(driver))"))
    a = Matrix{ComplexF64}(undef, n, n)
    b = Matrix{ComplexF64}(undef, n, n)
    w = Vector{Float64}(undef, n)
    info = Ref{BlasInt}(0)
    if n == 0
        return GeneralizedHermitianEigenWorkspace(
            0,
            driver,
            a,
            b,
            w,
            Vector{ComplexF64}(undef, 1),
            BlasInt(1),
            Vector{Float64}(undef, 1),
            BlasInt(1),
            Vector{BlasInt}(undef, 1),
            BlasInt(1),
            info,
        )
    end
    bn = BlasInt(n)
    lda = max(BlasInt(1), bn)
    wq = Vector{ComplexF64}(undef, 1)
    if driver === :hegv
        lrwork = BlasInt(max(1, 3 * n - 2))
        rwork = Vector{Float64}(undef, Int(lrwork))
        GC.@preserve a b w wq rwork info begin
            ccall(
                (@blasfunc(zhegv_), libblastrampoline),
                Cvoid,
                (
                    Ref{BlasInt},
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                ),
                BlasInt(1),
                UInt8('V'),
                UInt8('U'),
                bn,
                a,
                lda,
                b,
                lda,
                w,
                wq,
                BlasInt(-1),
                rwork,
                info,
                Clong(1),
                Clong(1),
            )
        end
        _check_lapack_info(info[], n, true)
        lwork = _clamped_lwork(real(wq[1]), max(1, 2 * n - 1))
        return GeneralizedHermitianEigenWorkspace(
            n,
            driver,
            a,
            b,
            w,
            Vector{ComplexF64}(undef, Int(lwork)),
            lwork,
            rwork,
            lrwork,
            Vector{BlasInt}(undef, 1),
            BlasInt(1),
            info,
        )
    end
    rwq = Vector{Float64}(undef, 1)
    iwq = Vector{BlasInt}(undef, 1)
    GC.@preserve a b w wq rwq iwq info begin
        ccall(
            (@blasfunc(zhegvd_), libblastrampoline),
            Cvoid,
            (
                Ref{BlasInt},
                Ref{UInt8},
                Ref{UInt8},
                Ref{BlasInt},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ref{BlasInt},
                Ptr{BlasInt},
                Ref{BlasInt},
                Ptr{BlasInt},
                Clong,
                Clong,
            ),
            BlasInt(1),
            UInt8('V'),
            UInt8('U'),
            bn,
            a,
            lda,
            b,
            lda,
            w,
            wq,
            BlasInt(-1),
            rwq,
            BlasInt(-1),
            iwq,
            BlasInt(-1),
            info,
            Clong(1),
            Clong(1),
        )
    end
    _check_lapack_info(info[], n, true)
    min_lwork = n <= 1 ? 1 : 2 * n + n * n
    min_lrwork = n <= 1 ? 1 : 1 + 5 * n + 2 * n * n
    min_liwork = n <= 1 ? 1 : 3 + 5 * n
    lwork = _clamped_lwork(real(wq[1]), min_lwork)
    lrwork = _clamped_lwork(rwq[1], min_lrwork)
    liwork = BlasInt(max(min_liwork, Int(iwq[1])))
    return GeneralizedHermitianEigenWorkspace(
        n,
        driver,
        a,
        b,
        w,
        Vector{ComplexF64}(undef, Int(lwork)),
        lwork,
        Vector{Float64}(undef, Int(lrwork)),
        lrwork,
        Vector{BlasInt}(undef, Int(liwork)),
        liwork,
        info,
    )
end

"""
Solve the standard Hermitian eigensystem into caller-owned `workspace` without hot-path allocations.

Input `matrix` is not overwritten; only the triangle selected by `uplo` is read.
Returned `(values, vectors)` alias workspace storage (`workspace.w` and `workspace.z` for `:heevr`
or `workspace.a` for `:heev` / `:heevd`).
"""
function hermitian_spectrum!(
    workspace::HermitianEigenWorkspace,
    matrix::AbstractMatrix;
    uplo::Symbol = :U,
)
    n = workspace.n
    size(matrix) == (n, n) ||
        throw(DimensionMismatch("expected ($(n), $(n)) matrix, got $(size(matrix))"))
    uplo_byte = _lapack_uplo(uplo)
    if n == 0
        return (
            values = workspace.w,
            vectors = workspace.driver === :heevr ? workspace.z : workspace.a,
        )
    end
    copyto!(workspace.a, matrix)
    bn = BlasInt(n)
    lda = max(BlasInt(1), bn)
    workspace.info[] = BlasInt(0)
    if workspace.driver === :heev
        GC.@preserve workspace begin
            ccall(
                (@blasfunc(zheev_), libblastrampoline),
                Cvoid,
                (
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                ),
                UInt8('V'),
                uplo_byte,
                bn,
                workspace.a,
                lda,
                workspace.w,
                workspace.work,
                workspace.lwork,
                workspace.rwork,
                workspace.info,
                Clong(1),
                Clong(1),
            )
        end
        _check_lapack_info(workspace.info[], n, false)
        return (values = workspace.w, vectors = workspace.a)
    elseif workspace.driver === :heevr
        workspace.m[] = BlasInt(0)
        GC.@preserve workspace begin
            ccall(
                (@blasfunc(zheevr_), libblastrampoline),
                Cvoid,
                (
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ref{Float64},
                    Ref{Float64},
                    Ref{BlasInt},
                    Ref{BlasInt},
                    Ref{Float64},
                    Ptr{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                    Clong,
                ),
                UInt8('V'),
                UInt8('A'),
                uplo_byte,
                bn,
                workspace.a,
                lda,
                0.0,
                0.0,
                BlasInt(0),
                BlasInt(0),
                -1.0,
                workspace.m,
                workspace.w,
                workspace.z,
                lda,
                workspace.isuppz,
                workspace.work,
                workspace.lwork,
                workspace.rwork,
                workspace.lrwork,
                workspace.iwork,
                workspace.liwork,
                workspace.info,
                Clong(1),
                Clong(1),
                Clong(1),
            )
        end
        _check_lapack_info(workspace.info[], n, false)
        Int(workspace.m[]) == n || throw(LAPACKException(-1))
        return (values = workspace.w, vectors = workspace.z)
    else
        GC.@preserve workspace begin
            ccall(
                (@blasfunc(zheevd_), libblastrampoline),
                Cvoid,
                (
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                ),
                UInt8('V'),
                uplo_byte,
                bn,
                workspace.a,
                lda,
                workspace.w,
                workspace.work,
                workspace.lwork,
                workspace.rwork,
                workspace.lrwork,
                workspace.iwork,
                workspace.liwork,
                workspace.info,
                Clong(1),
                Clong(1),
            )
        end
        _check_lapack_info(workspace.info[], n, false)
        return (values = workspace.w, vectors = workspace.a)
    end
end

"""
Compute Hermitian eigenvalues into caller-owned `workspace` using `zheevd('N')` without allocations.

Input `matrix` is not overwritten; only the triangle selected by `uplo` is read.
The returned vector aliases `workspace.w`.
"""
function hermitian_eigenvalues!(
    workspace::HermitianEigenvaluesWorkspace,
    matrix::AbstractMatrix;
    uplo::Symbol = :U,
)
    n = workspace.n
    size(matrix) == (n, n) ||
        throw(DimensionMismatch("expected ($(n), $(n)) matrix, got $(size(matrix))"))
    uplo_byte = _lapack_uplo(uplo)
    n == 0 && return workspace.w
    copyto!(workspace.a, matrix)
    bn = BlasInt(n)
    lda = max(BlasInt(1), bn)
    workspace.info[] = BlasInt(0)
    GC.@preserve workspace begin
        ccall(
            (@blasfunc(zheevd_), libblastrampoline),
            Cvoid,
            (
                Ref{UInt8},
                Ref{UInt8},
                Ref{BlasInt},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ptr{ComplexF64},
                Ref{BlasInt},
                Ptr{Float64},
                Ref{BlasInt},
                Ptr{BlasInt},
                Ref{BlasInt},
                Ptr{BlasInt},
                Clong,
                Clong,
            ),
            UInt8('N'),
            uplo_byte,
            bn,
            workspace.a,
            lda,
            workspace.w,
            workspace.work,
            workspace.lwork,
            workspace.rwork,
            workspace.lrwork,
            workspace.iwork,
            workspace.liwork,
            workspace.info,
            Clong(1),
            Clong(1),
        )
    end
    _check_lapack_info(workspace.info[], n, false)
    return workspace.w
end

"""
Solve the generalized Hermitian eigensystem `H C = S C Diagonal(E)` into `workspace` without allocations.

Inputs `hamiltonian` and `overlap` are not overwritten; only the triangle selected by `uplo` is read.
Non-positive-definite `overlap` raises `PosDefException`. Returned `(values, vectors)` alias
`workspace.w` and `workspace.a`.
"""
function generalized_hermitian_spectrum!(
    workspace::GeneralizedHermitianEigenWorkspace,
    hamiltonian::AbstractMatrix,
    overlap::AbstractMatrix;
    uplo::Symbol = :U,
)
    n = workspace.n
    size(hamiltonian) == (n, n) ||
        throw(DimensionMismatch("expected ($(n), $(n)) hamiltonian, got $(size(hamiltonian))"))
    size(overlap) == (n, n) ||
        throw(DimensionMismatch("expected ($(n), $(n)) overlap, got $(size(overlap))"))
    uplo_byte = _lapack_uplo(uplo)
    n == 0 && return (values = workspace.w, vectors = workspace.a)
    copyto!(workspace.a, hamiltonian)
    copyto!(workspace.b, overlap)
    bn = BlasInt(n)
    lda = max(BlasInt(1), bn)
    workspace.info[] = BlasInt(0)
    if workspace.driver === :hegv
        GC.@preserve workspace begin
            ccall(
                (@blasfunc(zhegv_), libblastrampoline),
                Cvoid,
                (
                    Ref{BlasInt},
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                ),
                BlasInt(1),
                UInt8('V'),
                uplo_byte,
                bn,
                workspace.a,
                lda,
                workspace.b,
                lda,
                workspace.w,
                workspace.work,
                workspace.lwork,
                workspace.rwork,
                workspace.info,
                Clong(1),
                Clong(1),
            )
        end
    else
        GC.@preserve workspace begin
            ccall(
                (@blasfunc(zhegvd_), libblastrampoline),
                Cvoid,
                (
                    Ref{BlasInt},
                    Ref{UInt8},
                    Ref{UInt8},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ptr{ComplexF64},
                    Ref{BlasInt},
                    Ptr{Float64},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Ref{BlasInt},
                    Ptr{BlasInt},
                    Clong,
                    Clong,
                ),
                BlasInt(1),
                UInt8('V'),
                uplo_byte,
                bn,
                workspace.a,
                lda,
                workspace.b,
                lda,
                workspace.w,
                workspace.work,
                workspace.lwork,
                workspace.rwork,
                workspace.lrwork,
                workspace.iwork,
                workspace.liwork,
                workspace.info,
                Clong(1),
                Clong(1),
            )
        end
    end
    _check_lapack_info(workspace.info[], n, true)
    return (values = workspace.w, vectors = workspace.a)
end

"""Return the standard LAPACK eigensystem using the explicitly selected triangle.

Inputs are not overwritten. No phase fixing, degeneracy grouping, clipping,
normalization or physical acceptance threshold is imposed by this operation.
The caller validates its raw operator representation before selecting a triangle.
"""
function hermitian_spectrum(matrix::AbstractMatrix; uplo::Symbol = :U)
    eigen(Hermitian(matrix, uplo))
end

"""Return only Hermitian eigenvalues; do not allocate or compute eigenvectors.

This preserves metric-only callers which inspect positivity or conditioning
before a separate generalized solve. No spectrum regularization is performed.
"""
function hermitian_eigenvalues(matrix::AbstractMatrix; uplo::Symbol = :U)
    eigvals(Hermitian(matrix, uplo))
end

"""Solve H C = S C Diagonal(E) using the supplied Hermitian triangles.

The native generalized Hermitian solver requires positive-definite S. H and S
are not overwritten; native failures propagate. Spin blocks, phase choices,
raw-operator checks and any scientific qualification remain caller responsibilities.
"""
function generalized_hermitian_spectrum(
    hamiltonian::AbstractMatrix,
    overlap::AbstractMatrix;
    uplo::Symbol = :U,
)
    eigen(Hermitian(hamiltonian, uplo), Hermitian(overlap, uplo))
end

"""Return the operator-norm generalized residual using caller-owned scratch matrices without allocations.

Preserves the exact WN formula `norm(H*C - S*C*Diagonal(E)) / ((norm(H) + norm(S)*maximum(abs, E))*norm(C))`.
A zero denominator returns `0.0` for a zero numerator and `Inf` otherwise.
"""
function generalized_eigen_residual!(
    tmp_hc::Matrix{ComplexF64},
    tmp_sc::Matrix{ComplexF64},
    h::AbstractMatrix,
    s::AbstractMatrix,
    values::AbstractVector{<:Real},
    c::AbstractMatrix,
    ::Val{:operators},
)
    Base.require_one_based_indexing(tmp_hc, tmp_sc, h, s, values, c)
    m, k = size(c)
    size(h) == (m, m) ||
        throw(DimensionMismatch("expected ($(m), $(m)) hamiltonian, got $(size(h))"))
    size(s) == (m, m) || throw(DimensionMismatch("expected ($(m), $(m)) overlap, got $(size(s))"))
    length(values) == k ||
        throw(DimensionMismatch("expected $(k) eigenvalues, got $(length(values))"))
    size(tmp_hc) == (m, k) ||
        throw(DimensionMismatch("tmp_hc size $(size(tmp_hc)) != ($(m), $(k))"))
    size(tmp_sc) == (m, k) ||
        throw(DimensionMismatch("tmp_sc size $(size(tmp_sc)) != ($(m), $(k))"))
    (
        Base.mightalias(tmp_hc, tmp_sc) ||
        Base.mightalias(tmp_hc, h) ||
        Base.mightalias(tmp_hc, s) ||
        Base.mightalias(tmp_hc, values) ||
        Base.mightalias(tmp_hc, c) ||
        Base.mightalias(tmp_sc, h) ||
        Base.mightalias(tmp_sc, s) ||
        Base.mightalias(tmp_sc, values) ||
        Base.mightalias(tmp_sc, c)
    ) && throw(
        ArgumentError(
            "generalized_eigen_residual! scratch matrices must not alias each other or inputs",
        ),
    )
    mul!(tmp_hc, h, c)
    mul!(tmp_sc, s, c)
    max_abs_e = 0.0
    @inbounds for j in 1:k
        ej = Float64(values[j])
        aej = abs(ej)
        if aej > max_abs_e || isnan(aej)
            max_abs_e = aej
        end
        for i in 1:m
            tmp_hc[i, j] -= tmp_sc[i, j] * ej
        end
    end
    numerator = norm(tmp_hc)
    scale = (norm(h) + norm(s) * max_abs_e) * norm(c)
    return iszero(scale) ? (iszero(numerator) ? 0.0 : Inf) : numerator / scale
end

"""Return the operator-norm generalized residual used by the WN caller.

The denominator is (norm(H)+norm(S)*maximum(abs,E))*norm(C). A zero
denominator returns zero for a zero numerator and Inf otherwise. All matrix
products preserve the original order; no phase or band transformation is made.
"""
function generalized_eigen_residual(h, s, values, c, ::Val{:operators})
    scale = (norm(h) + norm(s) * maximum(abs, values)) * norm(c)
    numerator = norm(h * c - s * c * Diagonal(values))
    iszero(scale) ? (iszero(numerator) ? 0.0 : Inf) : numerator / scale
end

"""Return the Frobenius norm of `C† S C - I` using caller-owned scratch matrices without allocations."""
function metric_orthogonality!(
    tmp_sc::Matrix{ComplexF64},
    tmp_gram::Matrix{ComplexF64},
    s::AbstractMatrix,
    c::AbstractMatrix,
    ::Val{:frobenius},
)
    Base.require_one_based_indexing(tmp_sc, tmp_gram, s, c)
    m, k = size(c)
    size(s) == (m, m) || throw(DimensionMismatch("expected ($(m), $(m)) overlap, got $(size(s))"))
    size(tmp_sc) == (m, k) ||
        throw(DimensionMismatch("tmp_sc size $(size(tmp_sc)) != ($(m), $(k))"))
    size(tmp_gram) == (k, k) ||
        throw(DimensionMismatch("tmp_gram size $(size(tmp_gram)) != ($(k), $(k))"))
    (
        Base.mightalias(tmp_sc, tmp_gram) ||
        Base.mightalias(tmp_sc, s) ||
        Base.mightalias(tmp_sc, c) ||
        Base.mightalias(tmp_gram, s) ||
        Base.mightalias(tmp_gram, c)
    ) && throw(
        ArgumentError("metric_orthogonality! scratch matrices must not alias each other or inputs"),
    )
    mul!(tmp_sc, s, c)
    mul!(tmp_gram, adjoint(c), tmp_sc)
    @inbounds for i in 1:k
        tmp_gram[i, i] -= 1.0
    end
    return norm(tmp_gram)
end

"""Return the Frobenius norm of C† S C-I in the supplied coefficient basis.

This retains the WN expression and does not insert weights or renormalize C.
It does not assert validity of the supplied metric or physical operator.
"""
function metric_orthogonality(s, c, ::Val{:frobenius})
    norm(c' * s * c - I)
end

end
