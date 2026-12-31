const DS = ESKernel.DenseSpectra

@testset "Hermitian spectra and metric invariants" begin
    h = ComplexF64[2 im; -im 2]
    original = copy(h)
    result = DS.hermitian_spectrum(h)
    @test result.values ≈ [1.0, 3.0]
    @test norm(h * result.vectors - result.vectors * Diagonal(result.values)) < 1e-13
    @test DS.hermitian_eigenvalues(h) == eigvals(Hermitian(h, :U))
    @test h == original

    # A deliberately inconsistent unused triangle must not change the selected one.
    upper = ComplexF64[2 im; 90 2]
    @test DS.hermitian_spectrum(upper; uplo = :U).values == result.values

    # Two exactly repeated eigenvalues test an invariant subspace, not chosen vectors.
    s = Matrix(Diagonal(ComplexF64[1, 2, 4]))
    g = Matrix(Diagonal(ComplexF64[1, 2, 12]))
    saved_h, saved_s = copy(g), copy(s)
    answer = DS.generalized_hermitian_spectrum(g, s)
    @test answer.values ≈ [1.0, 1.0, 3.0]
    @test DS.generalized_eigen_residual(g, s, answer.values, answer.vectors, Val(:operators)) <
          1e-13
    @test DS.metric_orthogonality(s, answer.vectors, Val(:frobenius)) < 1e-13
    selected = answer.vectors[:, 1:2]
    expected_projector = Matrix(Diagonal(ComplexF64[1, 1, 0]))
    @test selected * selected' * s ≈ expected_projector atol = 1e-13
    @test g == saved_h && s == saved_s
    @test_throws PosDefException DS.generalized_hermitian_spectrum(
        g,
        Diagonal(ComplexF64[1, -1, 4]),
    )

    zero_h = zeros(ComplexF64, 2, 2)
    identity = Matrix{ComplexF64}(I, 2, 2)
    @test DS.generalized_eigen_residual(zero_h, identity, zeros(2), identity, Val(:operators)) ==
          0.0
    perturbed = copy(answer.vectors)
    # Scale a whole metric-normalized vector: a degenerate basis may have zero entries.
    perturbed[:, 1] .*= 2
    @test DS.metric_orthogonality(s, perturbed, Val(:frobenius)) > 1
end

@testset "Zero-allocation preallocated LAPACK workspaces" begin
    # Verify removed LO residual APIs are absent from DenseSpectra.
    @test !isdefined(DS, :hermitian_defect)

    # Measure hot-path allocations inside compiled local helpers so Julia 1.10/1.11
    # @testset macro-expansion scope boxing does not mask true 0-byte kernel calls.
    alloc_hermitian_spectrum!(ws, matrix) = @allocated DS.hermitian_spectrum!(ws, matrix)
    alloc_hermitian_spectrum!(ws, matrix, uplo::Symbol) =
        @allocated DS.hermitian_spectrum!(ws, matrix; uplo = uplo)
    alloc_hermitian_eigenvalues!(ws, matrix, uplo::Symbol) =
        @allocated DS.hermitian_eigenvalues!(ws, matrix; uplo = uplo)
    alloc_generalized_spectrum!(ws, h, s, uplo::Symbol) =
        @allocated DS.generalized_hermitian_spectrum!(ws, h, s; uplo = uplo)
    alloc_generalized_residual!(t1, t2, h, s, values, vectors) =
        @allocated DS.generalized_eigen_residual!(t1, t2, h, s, values, vectors, Val(:operators))
    alloc_metric_orthogonality!(t1, t2, s, vectors) =
        @allocated DS.metric_orthogonality!(t1, t2, s, vectors, Val(:frobenius))

    # Edge dimensions n = 0 and n = 1 across all drivers including :heevr
    for drv in (:heev, :heevr, :heevd)
        ws0 = DS.HermitianEigenWorkspace(0; driver = drv)
        r0 = DS.hermitian_spectrum!(ws0, zeros(ComplexF64, 0, 0))
        @test isempty(r0.values) && size(r0.vectors) == (0, 0)
        ws1 = DS.HermitianEigenWorkspace(1; driver = drv)
        h1 = fill(ComplexF64(3.5, 0.0), 1, 1)
        r1 = DS.hermitian_spectrum!(ws1, h1)
        @test r1.values == [3.5] && abs(r1.vectors[1, 1]) ≈ 1.0
        alloc_hermitian_spectrum!(ws1, h1)
        @test alloc_hermitian_spectrum!(ws1, h1) == 0
    end
    ev0 = DS.HermitianEigenvaluesWorkspace(0)
    @test isempty(DS.hermitian_eigenvalues!(ev0, zeros(ComplexF64, 0, 0)))
    gws0 = DS.GeneralizedHermitianEigenWorkspace(0)
    gr0 = DS.generalized_hermitian_spectrum!(gws0, zeros(ComplexF64, 0, 0), zeros(ComplexF64, 0, 0))
    @test isempty(gr0.values) && size(gr0.vectors) == (0, 0)

    gws1 = DS.GeneralizedHermitianEigenWorkspace(1)
    gr1 = DS.generalized_hermitian_spectrum!(
        gws1,
        fill(ComplexF64(6.0, 0.0), 1, 1),
        fill(ComplexF64(2.0, 0.0), 1, 1),
    )
    @test gr1.values ≈ [3.0]
    @test_throws PosDefException DS.generalized_hermitian_spectrum!(
        gws1,
        fill(ComplexF64(6.0, 0.0), 1, 1),
        fill(ComplexF64(-1.0, 0.0), 1, 1),
    )

    # Verify default driver tiering boundaries:
    # standard Hermitian: n <= 12 (:heev), 12 < n <= 20 (:heevr), n > 20 (:heevd)
    # generalized Hermitian: n <= 20 (:hegv), n > 20 (:hegvd)
    @test DS.HermitianEigenWorkspace(8).driver === :heev
    @test DS.HermitianEigenWorkspace(12).driver === :heev
    @test DS.HermitianEigenWorkspace(13).driver === :heevr
    @test DS.HermitianEigenWorkspace(18).driver === :heevr
    @test DS.HermitianEigenWorkspace(20).driver === :heevr
    @test DS.HermitianEigenWorkspace(21).driver === :heevd
    @test DS.GeneralizedHermitianEigenWorkspace(20).driver === :hegv
    @test DS.GeneralizedHermitianEigenWorkspace(21).driver === :hegvd
    @test_throws ArgumentError DS.HermitianEigenWorkspace(4; driver = :bogus)

    function make_test_pair(n::Int)
        a = Matrix{ComplexF64}(undef, n, n)
        b = Matrix{ComplexF64}(undef, n, n)
        for j in 1:n, i in 1:n
            a[i, j] = complex(sin(0.37 * i + 0.51 * j), cos(0.19 * i - 0.29 * j))
            b[i, j] = complex(0.05 * cos(0.23 * i + 0.41 * j), 0.03 * sin(0.13 * i - 0.31 * j))
        end
        H = 0.5 .* (a .+ a')
        S = 0.5 .* (b .+ b') .+ (2.0 * n) .* Matrix{ComplexF64}(I, n, n)
        return H, S
    end

    for n in (4, 18, 21, 36)
        H, S = make_test_pair(n)
        H_copy, S_copy = copy(H), copy(S)

        ws = DS.HermitianEigenWorkspace(n)
        ref = DS.hermitian_spectrum(H; uplo = :U)
        sol = DS.hermitian_spectrum!(ws, H; uplo = :U)
        @test H == H_copy
        @test maximum(abs, sol.values .- ref.values) <= 1e-12 * max(1.0, maximum(abs, ref.values))
        @test norm(H * sol.vectors - sol.vectors * Diagonal(sol.values)) /
              (norm(H) * norm(sol.vectors)) <= 1e-13
        @test norm(sol.vectors' * sol.vectors - I) <= 1e-13
        # Warmed hot-path allocation check: strictly 0 bytes
        alloc_hermitian_spectrum!(ws, H, :U)
        @test alloc_hermitian_spectrum!(ws, H, :U) == 0

        # Lower triangle invariance
        H_lower_bad_upper = copy(H)
        H_lower_bad_upper[1, n] += 100.0
        sol_L = DS.hermitian_spectrum!(ws, H_lower_bad_upper; uplo = :L)
        @test maximum(abs, sol_L.values .- ref.values) <= 1e-12 * max(1.0, maximum(abs, ref.values))

        # Explicit :heevr zero-alloc and exact parity with baseline eigen(Hermitian)
        ws_r = DS.HermitianEigenWorkspace(n; driver = :heevr)
        sol_r = DS.hermitian_spectrum!(ws_r, H; uplo = :U)
        @test H == H_copy
        @test sol_r.values == ref.values
        @test norm(H * sol_r.vectors - sol_r.vectors * Diagonal(sol_r.values)) /
              (norm(H) * norm(sol_r.vectors)) <= 1e-13
        @test sol_r.vectors == ref.vectors
        @test norm(sol_r.vectors' * sol_r.vectors - I) <= 1e-12
        alloc_hermitian_spectrum!(ws_r, H, :U)
        @test alloc_hermitian_spectrum!(ws_r, H, :U) == 0
        sol_rL = DS.hermitian_spectrum!(ws_r, H_lower_bad_upper; uplo = :L)
        @test maximum(abs, sol_rL.values .- ref.values) <=
              1e-12 * max(1.0, maximum(abs, ref.values))

        # Eigenvalues-only workspace
        ev_ws = DS.HermitianEigenvaluesWorkspace(n)
        ref_ev = DS.hermitian_eigenvalues(S; uplo = :U)
        got_ev = DS.hermitian_eigenvalues!(ev_ws, S; uplo = :U)
        @test S == S_copy
        @test maximum(abs, got_ev .- ref_ev) <= 1e-12 * max(1.0, maximum(abs, ref_ev))
        alloc_hermitian_eigenvalues!(ev_ws, S, :U)
        @test alloc_hermitian_eigenvalues!(ev_ws, S, :U) == 0

        # Generalized workspace + zero-alloc residual & metric orthogonality
        gws = DS.GeneralizedHermitianEigenWorkspace(n)
        gref = DS.generalized_hermitian_spectrum(H, S; uplo = :U)
        gsol = DS.generalized_hermitian_spectrum!(gws, H, S; uplo = :U)
        @test H == H_copy && S == S_copy
        @test maximum(abs, gsol.values .- gref.values) <=
              1e-12 * max(1.0, maximum(abs, gref.values))
        alloc_generalized_spectrum!(gws, H, S, :U)
        @test alloc_generalized_spectrum!(gws, H, S, :U) == 0

        tmp1 = Matrix{ComplexF64}(undef, n, n)
        tmp2 = Matrix{ComplexF64}(undef, n, n)
        res_alloc = DS.generalized_eigen_residual(H, S, gsol.values, gsol.vectors, Val(:operators))
        res_ws = DS.generalized_eigen_residual!(
            tmp1,
            tmp2,
            H,
            S,
            gsol.values,
            gsol.vectors,
            Val(:operators),
        )
        @test abs(res_ws - res_alloc) <= 1e-14
        @test res_ws <= 1e-13
        alloc_generalized_residual!(tmp1, tmp2, H, S, gsol.values, gsol.vectors)
        @test alloc_generalized_residual!(tmp1, tmp2, H, S, gsol.values, gsol.vectors) == 0

        orth_alloc = DS.metric_orthogonality(S, gsol.vectors, Val(:frobenius))
        orth_ws = DS.metric_orthogonality!(tmp1, tmp2, S, gsol.vectors, Val(:frobenius))
        @test abs(orth_ws - orth_alloc) <= 1e-14
        @test orth_ws <= 1e-13
        alloc_metric_orthogonality!(tmp1, tmp2, S, gsol.vectors)
        @test alloc_metric_orthogonality!(tmp1, tmp2, S, gsol.vectors) == 0
    end

    # Indefinite S raises PosDefException in preallocated workspace
    gws3 = DS.GeneralizedHermitianEigenWorkspace(3)
    @test_throws PosDefException DS.generalized_hermitian_spectrum!(
        gws3,
        Matrix(Diagonal(ComplexF64[1, 2, 12])),
        Matrix(Diagonal(ComplexF64[1, -1, 4])),
    )

    # Extreme-magnitude overflow/underflow safety for scaled Frobenius norms (P0-06)
    let tmp1 = Matrix{ComplexF64}(undef, 1, 1),
        tmp2 = Matrix{ComplexF64}(undef, 1, 1),
        one1 = fill(ComplexF64(1.0, 0.0), 1, 1),
        big_h = fill(ComplexF64(1.0e200, 0.0), 1, 1),
        tiny_h = fill(ComplexF64(1.0e-200, 0.0), 1, 1),
        vals0 = [0.0]

        res_big =
            DS.generalized_eigen_residual!(tmp1, tmp2, big_h, one1, vals0, one1, Val(:operators))
        res_tiny =
            DS.generalized_eigen_residual!(tmp1, tmp2, tiny_h, one1, vals0, one1, Val(:operators))
        @test isfinite(res_big) && res_big == 1.0
        @test isfinite(res_tiny) && res_tiny == 1.0
        @test res_big == DS.generalized_eigen_residual(big_h, one1, vals0, one1, Val(:operators))
        @test res_tiny == DS.generalized_eigen_residual(tiny_h, one1, vals0, one1, Val(:operators))
        alloc_generalized_residual!(tmp1, tmp2, big_h, one1, vals0, one1)
        @test alloc_generalized_residual!(tmp1, tmp2, big_h, one1, vals0, one1) == 0

        orth_big = DS.metric_orthogonality!(tmp1, tmp2, big_h, one1, Val(:frobenius))
        @test isfinite(orth_big) && orth_big ≈ 1.0e200
        alloc_metric_orthogonality!(tmp1, tmp2, big_h, one1)
        @test alloc_metric_orthogonality!(tmp1, tmp2, big_h, one1) == 0

        tmp1_2 = Matrix{ComplexF64}(undef, 2, 2)
        tmp2_2 = Matrix{ComplexF64}(undef, 2, 2)
        s_tiny_off = ComplexF64[1.0 1.0e-200; 1.0e-200 1.0]
        id2 = Matrix{ComplexF64}(I, 2, 2)
        orth_tiny = DS.metric_orthogonality!(tmp1_2, tmp2_2, s_tiny_off, id2, Val(:frobenius))
        @test isfinite(orth_tiny) && orth_tiny ≈ sqrt(2.0) * 1.0e-200
        @test orth_tiny == DS.metric_orthogonality(s_tiny_off, id2, Val(:frobenius))
        alloc_metric_orthogonality!(tmp1_2, tmp2_2, s_tiny_off, id2)
        @test alloc_metric_orthogonality!(tmp1_2, tmp2_2, s_tiny_off, id2) == 0
    end

    # Independent worker workspaces do not interfere under serial reuse
    H_a, _ = make_test_pair(12)
    H_b = 2.0 .* H_a .+ 3.0 .* Matrix{ComplexF64}(I, 12, 12)
    ws_a = DS.HermitianEigenWorkspace(12)
    ws_b = DS.HermitianEigenWorkspace(12)
    sol_a = DS.hermitian_spectrum!(ws_a, H_a)
    saved_a = copy(sol_a.values)
    sol_b = DS.hermitian_spectrum!(ws_b, H_b)
    @test sol_a.values == saved_a
    @test sol_b.values ≈ 2.0 .* saved_a .+ 3.0

    # Concurrent multi-threaded isolation across worker-private workspaces (P2-02)
    let dims = (8, 18, 24)
        for n_t in dims
            H1, S1 = make_test_pair(n_t)
            H2 = 1.7 .* H1 .+ 0.9 .* Matrix{ComplexF64}(I, n_t, n_t)
            S2 = 1.3 .* S1
            ref1 = DS.hermitian_spectrum(H1).values
            ref2 = DS.hermitian_spectrum(H2).values
            gref1 = DS.generalized_hermitian_spectrum(H1, S1).values
            gref2 = DS.generalized_hermitian_spectrum(H2, S2).values
            h_ws = [DS.HermitianEigenWorkspace(n_t) for _ in 1:2]
            g_ws = [DS.GeneralizedHermitianEigenWorkspace(n_t) for _ in 1:2]
            ev_ws = [DS.HermitianEigenvaluesWorkspace(n_t) for _ in 1:2]
            mats_H = (H1, H2)
            mats_S = (S1, S2)
            refs_H = (ref1, ref2)
            refs_G = (gref1, gref2)
            ok = fill(false, 2)
            observed_tids = zeros(Int, 2)
            Threads.@threads :static for tid in 1:2
                observed_tids[tid] = Threads.threadid()
                pass = true
                for _ in 1:25
                    s_h = DS.hermitian_spectrum!(h_ws[tid], mats_H[tid])
                    pass &= maximum(abs, s_h.values .- refs_H[tid]) <= 1e-11
                    s_ev = DS.hermitian_eigenvalues!(ev_ws[tid], mats_S[tid])
                    pass &= length(s_ev) == n_t && all(isfinite, s_ev)
                    s_g = DS.generalized_hermitian_spectrum!(g_ws[tid], mats_H[tid], mats_S[tid])
                    pass &= maximum(abs, s_g.values .- refs_G[tid]) <= 1e-11
                end
                ok[tid] = pass
            end
            println(
                "[DenseSpectraTests] n=",
                n_t,
                " nthreads=",
                Threads.nthreads(),
                " observed_threadids=",
                sort(unique(observed_tids)),
            )
            @test all(ok)
            if Threads.nthreads() >= 2
                @test length(unique(observed_tids)) >= 2
            end
        end
    end
end
