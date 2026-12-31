@testset "Retired model cannot reuse a populated Fourier cache" begin
    elements = WannierNLQG.MatrixElements
    model = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )
    plan = elements.compile_matrix_plan(
        elements.MatrixElementRequest(elements.SPECTRUM; spatial_dimension = 2),
    )
    workspace = elements.prepare_real_space!(elements.MatrixElementWorkspace(model, plan), model)
    cache = elements.SharedInterpolationCache()
    elements.begin_shared_interpolation!(cache)
    elements.with_shared_interpolation(cache) do
        elements.compute_kpoint!(workspace, model, [0.125, 0.25, 0.0])
        @test elements.shared_interpolation_stats(cache).diagonalizations == 1
        WannierNLQG.Core.invalidate_scientific_data!(model)
        @test_throws ArgumentError elements.compute_kpoint!(workspace, model, [0.125, 0.25, 0.0])
        @test_throws ArgumentError elements.compute_spectrum!(workspace, model, [0.25, 0.25, 0.0])
        @test_throws ArgumentError elements.compute_remaining!(workspace, model)
    end
    @test_throws ArgumentError elements.compute_spectrum!(workspace, model, [0.125, 0.25, 0.0])
    @test_throws ArgumentError elements.prepare_real_space!(workspace, model)
end

# Compare cached and uncached capability buffers recursively, including private source gauge.
function shared_interpolation_arrays_equal(left, right)
    typeof(left) === typeof(right) || return false
    left === nothing && return true
    left isa AbstractArray && return isequal(left, right)
    left isa Number && return isequal(left, right)
    return all(
        shared_interpolation_arrays_equal(getfield(left, field), getfield(right, field)) for
        field in fieldnames(typeof(left))
    )
end

@testset "task-local raw interpolation sharing" begin
    matrix_elements = WannierNLQG.MatrixElements
    model = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )
    request_kinds = (
        matrix_elements.VELOCITY_VERTICES,
        matrix_elements.INTERNAL_CONNECTION_DERIVATIVES,
        matrix_elements.HAMILTONIAN_SECOND_DERIVATIVES,
    )
    make_plan(eta) = matrix_elements.compile_matrix_plan(
        matrix_elements.MatrixElementRequest(
            request_kinds...;
            spatial_dimension = 2,
            denominator_regularization = eta,
            degeneracy_threshold = eta,
        ),
    )
    make_workspace(eta) = matrix_elements.prepare_real_space!(
        matrix_elements.MatrixElementWorkspace(model, make_plan(eta)),
        model,
    )
    point = [0.125, 0.25, 0.0]
    expected = [make_workspace(eta) for eta in (0.001, 0.03)]
    for workspace in expected
        matrix_elements.compute_kpoint!(workspace, model, point)
    end
    actual = [make_workspace(eta) for eta in (0.001, 0.03)]
    cache = matrix_elements.SharedInterpolationCache()
    matrix_elements.begin_shared_interpolation!(cache)
    matrix_elements.with_shared_interpolation(cache) do
        for workspace in actual
            matrix_elements.compute_kpoint!(workspace, model, point)
        end
    end
    for (reference, workspace) in zip(expected, actual)
        for field in (:spectrum, :hamiltonian, :position, :fourier_factors)
            @test shared_interpolation_arrays_equal(
                getfield(reference.data, field),
                getfield(workspace.data, field),
            )
        end
    end
    stats = matrix_elements.shared_interpolation_stats(cache)
    @test stats.diagonalizations == 1
    @test stats.spectrum_hits == 1
    @test stats.fourier_evaluations == 5
    @test stats.fourier_hits == 4
    @test actual[2].counts.diagonalizations == 0
    @test actual[1].data.spectrum !== actual[2].data.spectrum
    @test actual[1].data.position !== actual[2].data.position
    original = actual[2].data.spectrum.energies[1]
    actual[1].data.spectrum.energies[1] += 1.0
    @test actual[2].data.spectrum.energies[1] == original

    shifted = make_workspace(0.001)
    matrix_elements.with_shared_interpolation(cache) do
        matrix_elements.compute_kpoint!(shifted, model, point .+ [0.001, 0.0, 0.0])
    end
    @test matrix_elements.shared_interpolation_stats(cache).diagonalizations == 2
    periodic_image = make_workspace(0.001)
    matrix_elements.with_shared_interpolation(cache) do
        matrix_elements.compute_kpoint!(periodic_image, model, point .+ [1.0, 0.0, 0.0])
    end
    @test matrix_elements.shared_interpolation_stats(cache).diagonalizations == 3
    matrix_elements.begin_shared_interpolation!(cache)
    @test matrix_elements.shared_interpolation_stats(cache).entries == 0
    @test matrix_elements.shared_interpolation_stats(cache).generations == 2
    @test matrix_elements._shared_interpolation_cache() === nothing
    @test_throws ErrorException matrix_elements.with_shared_interpolation(cache) do
        error("intentional binding failure")
    end
    @test matrix_elements._shared_interpolation_cache() === nothing

    grid, _ = matrix_elements.mixed_fourier_grid(model, (2, 2); nkdiv = (1, 1), nkfft = (2, 2))
    mixed_point = [0.0, 0.0, 0.0]
    mixed_workspaces = [make_workspace(eta) for eta in (0.001, 0.03, 0.03)]
    try
        for workspace in mixed_workspaces
            matrix_elements.enable_mixed_fourier!(workspace, model, grid)
            matrix_elements.begin_mixed_kpoint!(workspace, mixed_point)
        end
        matrix_elements.compute_kpoint!(mixed_workspaces[3], model, mixed_point)
        matrix_elements.begin_shared_interpolation!(cache)
        before = matrix_elements.shared_interpolation_stats(cache)
        matrix_elements.with_shared_interpolation(cache) do
            matrix_elements.compute_kpoint!(mixed_workspaces[1], model, mixed_point)
            matrix_elements.compute_kpoint!(mixed_workspaces[2], model, mixed_point)
            direct = make_workspace(0.03)
            matrix_elements.compute_kpoint!(direct, model, mixed_point)
        end
        after = matrix_elements.shared_interpolation_stats(cache)
        @test after.diagonalizations - before.diagonalizations == 2
        @test after.spectrum_hits - before.spectrum_hits == 1
        @test after.fourier_hits - before.fourier_hits == 4
        for field in (:spectrum, :hamiltonian, :position, :fourier_factors)
            @test shared_interpolation_arrays_equal(
                getfield(mixed_workspaces[3].data, field),
                getfield(mixed_workspaces[2].data, field),
            )
        end
    finally
        foreach(matrix_elements.disable_mixed_fourier!, mixed_workspaces)
    end
    for mixed in (false, true)
        counter_only = matrix_elements.SharedInterpolationCache(reuse = false)
        matrix_elements.begin_shared_interpolation!(counter_only)
        isolated = [make_workspace(eta) for eta in (0.001, 0.03)]
        try
            if mixed
                for workspace in isolated
                    matrix_elements.enable_mixed_fourier!(workspace, model, grid)
                    matrix_elements.begin_mixed_kpoint!(workspace, mixed_point)
                end
            end
            matrix_elements.with_shared_interpolation(counter_only) do
                for workspace in isolated
                    matrix_elements.compute_kpoint!(workspace, model, mixed ? mixed_point : point)
                end
            end
            counts = matrix_elements.shared_interpolation_stats(counter_only)
            @test !counts.reuse_enabled
            @test counts.diagonalizations == 2
            @test counts.fourier_evaluations == 10
            @test counts.entries == counts.peak_entries == 0
            @test counts.spectrum_hits == counts.fourier_hits == 0
            reference = mixed ? mixed_workspaces[3] : expected[2]
            for field in (:spectrum, :hamiltonian, :position, :fourier_factors)
                @test shared_interpolation_arrays_equal(
                    getfield(reference.data, field),
                    getfield(isolated[2].data, field),
                )
            end
        finally
            foreach(matrix_elements.disable_mixed_fourier!, isolated)
        end
    end
end

@testset "spin primitive sharing preserves task-local Hermitization" begin
    matrix_elements = WannierNLQG.MatrixElements
    model = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )
    count = model.num_orbitals
    vectors = model.num_r_vectors
    values(dims...) = reshape(ComplexF64[sin(i) + im * cos(i / 3) for i in 1:prod(dims)], dims...)
    spin = matrix_elements.SpinRealSpaceData(values(count, count, 3, vectors))
    velocity = matrix_elements.SpinVelocityRealSpaceData(
        spin,
        values(count, count, 3, vectors),
        values(count, count, 3, 3, vectors),
        values(count, count, 3, 3, vectors),
        matrix_elements.SpinVelocityRealSpaceDiagnostics(0.0, 0.0, 0.0, 0.0),
    )
    sources = matrix_elements.MatrixElementSources(spin_velocity = velocity)
    make_workspace(kind) = matrix_elements.prepare_real_space!(
        matrix_elements.MatrixElementWorkspace(
            model,
            matrix_elements.compile_matrix_plan(
                matrix_elements.MatrixElementRequest(kind; spatial_dimension = 3),
            ),
            sources,
        ),
        model,
    )
    # Vary the smooth spin width at the same point; task-local derived data
    # and raw-spin restoration must not leak across eta changes.
    point_for_width = [0.125, 0.25, 0.0]
    seed_workspace = make_workspace(matrix_elements.SPIN_VELOCITY)
    matrix_elements.compute_kpoint!(seed_workspace, model, point_for_width)
    differences = seed_workspace.data.hamiltonian.energy_differences
    gap = maximum(abs, differences)
    @test gap > 0
    widths = (gap / 2, gap, nextfloat(gap), gap / 2)
    isolated = [make_workspace(matrix_elements.SPIN_VELOCITY) for _ in widths]
    shared = [make_workspace(matrix_elements.SPIN_VELOCITY) for _ in widths]
    for (workspace, width) in zip(isolated, widths)
        matrix_elements.compute_kpoint!(
            workspace,
            model,
            point_for_width;
            denominator_regularization = width,
        )
    end
    width_cache = matrix_elements.SharedInterpolationCache()
    matrix_elements.begin_shared_interpolation!(width_cache)
    matrix_elements.with_shared_interpolation(width_cache) do
        for (workspace, width) in zip(shared, widths)
            matrix_elements.compute_kpoint!(
                workspace,
                model,
                point_for_width;
                denominator_regularization = width,
            )
        end
        # Revisit a populated workspace after changing just its numerical control.
        matrix_elements.compute_kpoint!(
            shared[1],
            model,
            point_for_width;
            denominator_regularization = widths[3],
        )
        @test shared_interpolation_arrays_equal(
            shared[1].data.spin_velocity,
            isolated[3].data.spin_velocity,
        )
        matrix_elements.compute_kpoint!(
            shared[1],
            model,
            point_for_width;
            denominator_regularization = widths[1],
        )
    end
    for (reference, workspace, width) in zip(isolated, shared, widths)
        @test workspace.plan.denominator_regularization == width
        for field in (:spectrum, :hamiltonian, :position, :spin, :spin_velocity)
            @test shared_interpolation_arrays_equal(
                getfield(reference.data, field),
                getfield(workspace.data, field),
            )
        end
    end
    @test any(!iszero, isolated[2].data.spin_velocity.inverse_energy_differences)
    @test all(isfinite, isolated[3].data.spin_velocity.inverse_energy_differences)
    @test isolated[1].data.spin_velocity.inverse_energy_differences ==
          isolated[4].data.spin_velocity.inverse_energy_differences
    @test matrix_elements.shared_interpolation_stats(width_cache).diagonalizations == 1
    # The same invariant holds without sharing: the public spin buffers are
    # Hermitized after spin velocity, so a parameter change must reload raw spin.
    revisited = make_workspace(matrix_elements.SPIN_VELOCITY)
    for (width, reference) in zip(widths, isolated)
        matrix_elements.compute_kpoint!(
            revisited,
            model,
            point_for_width;
            denominator_regularization = width,
        )
        for field in fieldnames(typeof(reference.data.spin_velocity))
            @test getfield(revisited.data.spin_velocity, field) ==
                  getfield(reference.data.spin_velocity, field)
        end
        @test shared_interpolation_arrays_equal(revisited.data.spin, reference.data.spin)
    end

    kinds = (matrix_elements.SPIN, matrix_elements.SPIN_VELOCITY)
    point = [0.125, 0.25, 0.0]
    for mixed in (false, true)
        expected = [make_workspace(kind) for kind in kinds]
        actual = [make_workspace(kind) for kind in kinds]
        grid, _ = matrix_elements.mixed_fourier_grid(
            model,
            (2, 2, 1);
            nkdiv = (1, 1, 1),
            nkfft = (2, 2, 1),
        )
        try
            if mixed
                for workspace in (expected..., actual...)
                    matrix_elements.enable_mixed_fourier!(workspace, model, grid)
                    matrix_elements.begin_mixed_kpoint!(workspace, zeros(3), (0, 0, 0))
                end
            end
            for workspace in expected
                matrix_elements.compute_kpoint!(workspace, model, point)
            end
            cache = matrix_elements.SharedInterpolationCache()
            matrix_elements.begin_shared_interpolation!(cache)
            matrix_elements.with_shared_interpolation(cache) do
                for workspace in actual
                    matrix_elements.compute_kpoint!(workspace, model, point)
                end
            end
            for (reference, workspace) in zip(expected, actual)
                for field in (:spectrum, :hamiltonian, :position, :spin, :spin_velocity)
                    @test shared_interpolation_arrays_equal(
                        getfield(reference.data, field),
                        getfield(workspace.data, field),
                    )
                end
            end
            stats = matrix_elements.shared_interpolation_stats(cache)
            @test stats.diagonalizations == 1
            @test stats.spectrum_hits == 1
            @test stats.fourier_hits >= 1
        finally
            foreach(matrix_elements.disable_mixed_fourier!, (expected..., actual...))
        end
    end
end

@testset "Symmetric Hessian channels, preparation_binding and local cache recovery" begin
    M = WannierNLQG.MatrixElements
    C = WannierNLQG.Core
    model = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )

    # 1. Symmetric Hessian channel counts in 1D/2D/3D and ordered pair retention
    for (dim, expected_h_ch, expected_da_ch) in ((1, 1, 1), (2, 3, 4), (3, 6, 9))
        req = M.MatrixElementRequest(
            M.HAMILTONIAN_SECOND_DERIVATIVES,
            M.INTERNAL_CONNECTION_DERIVATIVES;
            spatial_dimension = dim,
        )
        plan = M.compile_matrix_plan(req)
        @test M._hessian_channel_count(plan) == expected_h_ch
        @test M._pair_channel_count(plan, M.INTERNAL_CONNECTION_DERIVATIVES) == expected_da_ch
        ws = M.MatrixElementWorkspace(model, plan)
        @test size(ws.scratch.hamiltonian.hessian_wannier, 3) == expected_h_ch
        @test size(ws.scratch.hamiltonian.hessian_real_space, 3) == expected_h_ch
        @test size(ws.scratch.position.gradient_wannier, 3) == expected_da_ch
        @test size(ws.scratch.position.gradient_real_space, 3) == expected_da_ch
    end

    # 2. Partial asymmetric pair (2, 1) only -> 1 canonical channel, exact Direct vs Mixed parity in Conv I & II
    for conv in (C.CONVENTION_I, C.CONVENTION_II)
        req_full = M.MatrixElementRequest(
            M.HAMILTONIAN_SECOND_DERIVATIVES,
            M.INTERNAL_CONNECTION_DERIVATIVES,
            M.WANNIER_CURVATURE;
            spatial_dimension = 3,
        )
        plan_full = M.compile_matrix_plan(req_full; wannier_center_convention = conv)
        dirs_partial = M.MatrixElementDirectionRequirements(3)
        dirs_partial = M._require_pairs(dirs_partial, M.HAMILTONIAN_SECOND_DERIVATIVES, ((2, 1),))
        plan_partial = M.compile_matrix_plan(
            M.MatrixElementRequest(M.HAMILTONIAN_SECOND_DERIVATIVES; spatial_dimension = 3),
            dirs_partial;
            wannier_center_convention = conv,
        )
        @test M._hessian_channel_count(plan_partial) == 1
        @test M._hessian_pair_for_channel(plan_partial, 1) == (1, 2)

        ws_direct = M.MatrixElementWorkspace(model, plan_full)
        ws_mixed = M.MatrixElementWorkspace(model, plan_full)
        ws_partial = M.MatrixElementWorkspace(model, plan_partial)
        M.prepare_real_space!(ws_direct, model)
        M.prepare_real_space!(ws_mixed, model)
        M.prepare_real_space!(ws_partial, model)
        grid, _ = M.mixed_fourier_grid(model, (2, 2, 2); nkdiv = (1, 1, 1), nkfft = (2, 2, 2))
        M.enable_mixed_fourier!(ws_mixed, model, grid)
        try
            k = [0.0, 0.5, 0.0]
            M.begin_mixed_kpoint!(ws_mixed, k, (0, 1, 0))
            M.compute_kpoint!(ws_direct, model, k)
            M.compute_kpoint!(ws_mixed, model, k)
            M.compute_kpoint!(ws_partial, model, k)
            @test ws_direct.data.hamiltonian.second_derivatives ≈
                  ws_mixed.data.hamiltonian.second_derivatives atol = 1e-13
            @test ws_direct.data.position.hamiltonian_curvature ≈
                  ws_mixed.data.position.hamiltonian_curvature atol = 1e-13
            for a in 1:3, b in 1:3
                @test ws_direct.data.hamiltonian.second_derivatives[:, :, a, b] ≈
                      ws_direct.data.hamiltonian.second_derivatives[:, :, b, a] atol = 1e-13
            end
            @test ws_partial.data.hamiltonian.second_derivatives[:, :, 2, 1] ≈
                  ws_direct.data.hamiltonian.second_derivatives[:, :, 2, 1] atol = 1e-13
        finally
            M.disable_mixed_fourier!(ws_mixed)
        end
    end

    # 3. preparation_binding rejects stale model swap and re-prepares cleanly
    model2 = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )
    model2.hamiltonian_r .*= 2.5
    plan_h = M.compile_matrix_plan(
        M.MatrixElementRequest(M.HAMILTONIAN_DERIVATIVES, M.HAMILTONIAN_SECOND_DERIVATIVES),
    )
    ws_bind = M.MatrixElementWorkspace(model, plan_h)
    M.prepare_real_space!(ws_bind, model)
    M.compute_spectrum!(ws_bind, model2, [0.1, 0.2, 0.3])
    @test_throws ErrorException M.compute_remaining!(ws_bind, model2)
    M.prepare_real_space!(ws_bind, model2)
    M.compute_kpoint!(ws_bind, model2, [0.1, 0.2, 0.3])
    ws_ref2 = M.MatrixElementWorkspace(model2, plan_h)
    M.prepare_real_space!(ws_ref2, model2)
    M.compute_kpoint!(ws_ref2, model2, [0.1, 0.2, 0.3])
    @test ws_bind.data.hamiltonian.derivatives ≈ ws_ref2.data.hamiltonian.derivatives atol = 1e-13
    @test ws_bind.data.hamiltonian.second_derivatives ≈ ws_ref2.data.hamiltonian.second_derivatives atol =
        1e-13

    # 4. SharedInterpolationCache local recovery guard handles mismatched cached entries safely
    cache = M.SharedInterpolationCache()
    M.begin_shared_interpolation!(cache)
    ws_guard = M.MatrixElementWorkspace(model, plan_h)
    M.prepare_real_space!(ws_guard, model)
    k_guard = [0.13, 0.27, 0.05]
    bad_spec_key = (:spectrum, M._shared_group_key(ws_guard, model, :H, k_guard))
    cache.entries[bad_spec_key] = (
        spectrum = M.KPointSpectrum(model.num_orbitals + 1),
        fourier_factors = zeros(ComplexF64, model.num_r_vectors + 1),
    )
    M.with_shared_interpolation(cache) do
        M.compute_kpoint!(ws_guard, model, k_guard)
    end
    @test all(isfinite, ws_guard.data.spectrum.energies)
    @test ws_guard.counts.diagonalizations == 1
end

@testset "Universal Mixed contiguous_pack unlock and low-memory fallback" begin
    M = WannierNLQG.MatrixElements
    model = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )
    req = M.MatrixElementRequest(
        M.HAMILTONIAN_SECOND_DERIVATIVES,
        M.INTERNAL_CONNECTION_DERIVATIVES;
        spatial_dimension = 3,
    )
    plan = M.compile_matrix_plan(req)
    @test !M._uses_position_curl(plan)
    grid, _ = M.mixed_fourier_grid(model, (2, 2, 2); nkdiv = (1, 1, 1), nkfft = (2, 2, 2))
    ws_direct = M.prepare_real_space!(M.MatrixElementWorkspace(model, plan), model)
    ws_fast = M.prepare_real_space!(M.MatrixElementWorkspace(model, plan), model)
    ws_low = M.prepare_real_space!(M.MatrixElementWorkspace(model, plan), model)
    est = M.mixed_fourier_buffer_estimate(grid, ws_fast, model)
    @test est.fixed_scratch_bytes == est.largest_group_bytes
    @test est.fixed_scratch_bytes > 0
    M.enable_mixed_fourier!(ws_fast, model, grid)
    # Tight memory limit: fits the largest group buffer (< 2x largest), forcing :original fallback.
    tight_limit = est.largest_group_bytes + div(est.largest_group_bytes, 2)
    M.enable_mixed_fourier!(ws_low, model, grid; memory_limit_bytes = tight_limit)
    try
        @test M.mixed_fourier_stats(ws_fast).packing_layout == :value_major_scratch
        @test M.mixed_fourier_stats(ws_low).packing_layout == :original
        k = [0.5, 0.0, 0.5]
        M.begin_mixed_kpoint!(ws_fast, k, (1, 0, 1))
        M.begin_mixed_kpoint!(ws_low, k, (1, 0, 1))
        M.compute_kpoint!(ws_direct, model, k)
        M.compute_kpoint!(ws_fast, model, k)
        M.compute_kpoint!(ws_low, model, k)
        @test ws_fast.data.hamiltonian.second_derivatives ≈
              ws_direct.data.hamiltonian.second_derivatives atol = 1e-13
        @test ws_low.data.hamiltonian.second_derivatives ≈
              ws_direct.data.hamiltonian.second_derivatives atol = 1e-13
        @test ws_fast.data.position.internal_connection_derivatives ≈
              ws_direct.data.position.internal_connection_derivatives atol = 1e-13
        @test ws_low.data.position.internal_connection_derivatives ≈
              ws_direct.data.position.internal_connection_derivatives atol = 1e-13
    finally
        M.disable_mixed_fourier!(ws_fast)
        M.disable_mixed_fourier!(ws_low)
    end
end

if !@isdefined(ZeroBasedTestArray)
    struct ZeroBasedTestArray{T, N} <: AbstractArray{T, N}
        parent::Array{T, N}
    end
    Base.size(a::ZeroBasedTestArray) = size(a.parent)
    Base.axes(a::ZeroBasedTestArray) = map(n -> 0:(n - 1), size(a.parent))
    Base.getindex(a::ZeroBasedTestArray{T, N}, I::Vararg{Int, N}) where {T, N} =
        a.parent[(i + 1 for i in I)...]
    Base.setindex!(a::ZeroBasedTestArray{T, N}, v, I::Vararg{Int, N}) where {T, N} =
        (a.parent[(i + 1 for i in I)...] = v)
end
if !@isdefined(OffsetAxis3TestArray)
    struct OffsetAxis3TestArray{T} <: AbstractArray{T, 4}
        parent::Array{T, 4}
    end
    Base.size(a::OffsetAxis3TestArray) = size(a.parent)
    Base.axes(a::OffsetAxis3TestArray) =
        (1:size(a.parent, 1), 1:size(a.parent, 2), 0:(size(a.parent, 3) - 1), 1:size(a.parent, 4))
    Base.getindex(a::OffsetAxis3TestArray, i1::Int, i2::Int, i3::Int, i4::Int) =
        a.parent[i1, i2, i3 + 1, i4]
    Base.setindex!(a::OffsetAxis3TestArray, v, i1::Int, i2::Int, i3::Int, i4::Int) =
        (a.parent[i1, i2, i3 + 1, i4] = v)
end

@testset "Phase 1.5 orthogonal workspace rebind, bounds, R-order H(k), and Fourier-factor guards" begin
    M = WannierNLQG.MatrixElements
    C = WannierNLQG.Core
    model_a = WannierNLQG.IO.read_wannier_tb(
        joinpath(@__DIR__, "..", "examples", "fixtures", "synthetic_runtime", "synthetic_tb.dat"),
    )
    nw = model_a.num_orbitals
    h_b = copy(model_a.hamiltonian_r) .* 1.35
    h_b[1:2, 1:2, 1] .+= ComplexF64[0.4 0.15im; -0.15im -0.25]
    r_b = copy(model_a.position_r) .* 0.85
    model_b = C.TightBindingModel(
        model_a.lattice,
        model_a.num_orbitals,
        model_a.num_r_vectors,
        copy(model_a.r_degeneracies),
        copy(model_a.r_vectors),
        h_b,
        r_b,
    )
    k0 = [0.17, 0.29, 0.11]
    dk = M.KPointOffset((1, 0, 0), 8)
    k_off = k0 .+ [0.125, 0.0, 0.0]

    # P0-01: _fourier_hamiltonian! matches exact scalar R-order accumulation bit-for-bit
    ff = zeros(ComplexF64, model_a.num_r_vectors)
    M._prepare_fourier_factors!(ff, model_a, k0)
    h_fast = zeros(ComplexF64, model_a.num_orbitals, model_a.num_orbitals)
    h_ref = zeros(ComplexF64, model_a.num_orbitals, model_a.num_orbitals)
    M._fourier_hamiltonian!(h_fast, ff, model_a)
    for r in 1:model_a.num_r_vectors, j in 1:model_a.num_orbitals, i in 1:model_a.num_orbitals
        h_ref[i, j] += ff[r] * model_a.hamiltonian_r[i, j, r]
    end
    @test h_fast == h_ref

    # P0-02: Rebinding A -> B at identical k must never hit stale spectrum (center & offset slots, Conv I & II)
    for conv in (M.CONVENTION_I, M.CONVENTION_II)
        req = M.MatrixElementRequest(
            M.HAMILTONIAN_DERIVATIVES,
            M.HAMILTONIAN_SECOND_DERIVATIVES,
            M.BERRY_CONNECTION;
            spatial_dimension = 3,
        )
        plan = M.compile_matrix_plan(req; wannier_center_convention = conv)
        ws = M.MatrixElementWorkspace(model_a, plan)
        M.prepare_real_space!(ws, model_a)
        M.compute_kpoint!(ws, model_a, k0)
        e_a = copy(ws.data.spectrum.energies)

        # Rebind via prepare_real_space! and evaluate same k0 on model_b
        M.prepare_real_space!(ws, model_b)
        @test ws.data.computed_mask == UInt64(0)
        M.compute_kpoint!(ws, model_b, k0)

        ws_fresh_b = M.prepare_real_space!(M.MatrixElementWorkspace(model_b, plan), model_b)
        M.compute_kpoint!(ws_fresh_b, model_b, k0)
        @test ws.data.spectrum.energies != e_a
        @test ws.data.spectrum.energies == ws_fresh_b.data.spectrum.energies
        @test ws.data.hamiltonian.derivatives ≈ ws_fresh_b.data.hamiltonian.derivatives atol = 1e-14
        @test ws.data.hamiltonian.second_derivatives ≈
              ws_fresh_b.data.hamiltonian.second_derivatives atol = 1e-14
        @test ws.data.position.berry_connection ≈ ws_fresh_b.data.position.berry_connection atol =
            1e-14

        # Batch offset slot revisit A(k_off) -> B(k_off) must also recompute fresh B
        batch = M.KPointBatchWorkspace(model_a, plan, [M.KPointOffset(), dk])
        M.prepare_real_space!(batch.matrix_elements, model_a)
        slot = M.matrix_data!(batch, dk)
        M.compute_kpoint!(slot, batch.matrix_elements, model_a, k_off)
        e_off_a = copy(slot.spectrum.energies)
        M.prepare_real_space!(batch.matrix_elements, model_b)
        # Calling compute_remaining! directly on stale slot under model_b must fail cleanly
        prev = batch.matrix_elements.data
        batch.matrix_elements.data = slot
        try
            @test_throws ErrorException M.compute_remaining!(batch.matrix_elements, model_b)
        finally
            batch.matrix_elements.data = prev
        end
        M.compute_kpoint!(slot, batch.matrix_elements, model_b, k_off)
        ws_off_b = M.prepare_real_space!(M.MatrixElementWorkspace(model_b, plan), model_b)
        M.compute_kpoint!(ws_off_b, model_b, k_off)
        @test slot.spectrum.energies != e_off_a
        @test slot.spectrum.energies == ws_off_b.data.spectrum.energies
        @test slot.hamiltonian.derivatives ≈ ws_off_b.data.hamiltonian.derivatives atol = 1e-14
    end

    # P0-03: Incompatible rebind throws DimensionMismatch without corrupting original workspace state
    req_full = M.MatrixElementRequest(
        M.HAMILTONIAN_DERIVATIVES,
        M.HAMILTONIAN_SECOND_DERIVATIVES,
        M.INTERNAL_CONNECTION_DERIVATIVES;
        spatial_dimension = 3,
    )
    plan_full = M.compile_matrix_plan(req_full)
    ws_keep = M.prepare_real_space!(M.MatrixElementWorkspace(model_a, plan_full), model_a)
    M.compute_kpoint!(ws_keep, model_a, k0)
    saved_binding = ws_keep.preparation_binding
    saved_energies = copy(ws_keep.data.spectrum.energies)

    nr_extra = model_a.num_r_vectors + 1
    rv_extra = hcat(model_a.r_vectors, [2; 0; 0])
    deg_extra = vcat(model_a.r_degeneracies, 1)
    h_extra = cat(model_a.hamiltonian_r, zeros(ComplexF64, nw, nw, 1); dims = 3)
    r_extra = cat(model_a.position_r, zeros(ComplexF64, nw, nw, 3, 1); dims = 4)
    model_more_r =
        C.TightBindingModel(model_a.lattice, nw, nr_extra, deg_extra, rv_extra, h_extra, r_extra)
    @test_throws DimensionMismatch M.prepare_real_space!(ws_keep, model_more_r)
    @test ws_keep.prepared
    @test ws_keep.preparation_binding == saved_binding

    nw_plus = nw + 1
    h_3orb = zeros(ComplexF64, nw_plus, nw_plus, model_a.num_r_vectors)
    h_3orb[1:nw, 1:nw, :] .= model_a.hamiltonian_r
    r_3orb = zeros(ComplexF64, nw_plus, nw_plus, 3, model_a.num_r_vectors)
    r_3orb[1:nw, 1:nw, :, :] .= model_a.position_r
    model_3orb = C.TightBindingModel(
        model_a.lattice,
        nw_plus,
        model_a.num_r_vectors,
        copy(model_a.r_degeneracies),
        copy(model_a.r_vectors),
        h_3orb,
        r_3orb,
    )
    @test_throws DimensionMismatch M.prepare_real_space!(ws_keep, model_3orb)
    @test ws_keep.prepared
    @test ws_keep.preparation_binding == saved_binding

    # Commit 1.5b: Bypassing prepare_real_space! directly into compute_spectrum! or _fourier_hamiltonian!
    # with same num_r_vectors but larger num_orbitals must throw DimensionMismatch without corrupting ws_keep.
    saved_mask = ws_keep.data.computed_mask
    saved_gen = ws_keep.data.generation
    @test_throws DimensionMismatch M.compute_spectrum!(ws_keep, model_3orb, k0)
    @test ws_keep.prepared
    @test ws_keep.preparation_binding == saved_binding
    @test ws_keep.data.computed_mask == saved_mask
    @test ws_keep.data.generation == saved_gen
    @test ws_keep.data.spectrum.energies == saved_energies

    # Also verify Convention I direct compute_spectrum! bypass rejects larger orbital count before center phase writes.
    plan_conv1_guard = M.compile_matrix_plan(
        M.MatrixElementRequest(M.SPECTRUM; spatial_dimension = 3);
        wannier_center_convention = M.CONVENTION_I,
    )
    ws_conv1_keep =
        M.prepare_real_space!(M.MatrixElementWorkspace(model_a, plan_conv1_guard), model_a)
    M.compute_spectrum!(ws_conv1_keep, model_a, k0)
    saved_conv1_energies = copy(ws_conv1_keep.data.spectrum.energies)
    @test_throws DimensionMismatch M.compute_spectrum!(ws_conv1_keep, model_3orb, k0)
    @test ws_conv1_keep.data.spectrum.energies == saved_conv1_energies

    # Direct _fourier_hamiltonian! dimension guards (output size and fourier_factors length)
    h_small = fill(ComplexF64(7.0, -3.0), nw, nw)
    @test_throws DimensionMismatch M._fourier_hamiltonian!(h_small, ff, model_3orb)
    @test all(==(ComplexF64(7.0, -3.0)), h_small)
    h_exact = zeros(ComplexF64, nw, nw)
    @test_throws DimensionMismatch M._fourier_hamiltonian!(h_exact, ff[1:(end - 1)], model_a)

    M.compute_kpoint!(ws_keep, model_a, k0)
    @test ws_keep.data.spectrum.energies == saved_energies

    # P1-04: _prepare_fourier_factors! and spin_r_to_wannier_gauge! reject non-3D kpoint
    @test_throws DimensionMismatch M._prepare_fourier_factors!(ff, model_a, [0.1, 0.2])
    @test_throws DimensionMismatch M._prepare_fourier_factors!(ff, model_a, [0.1, 0.2, 0.3, 0.4])
    spin_data = M.SpinRealSpaceData(zeros(ComplexF64, nw, nw, 3, model_a.num_r_vectors))
    spin_out = zeros(ComplexF64, nw, nw, 3)
    @test_throws DimensionMismatch M.spin_r_to_wannier_gauge!(
        spin_out,
        spin_data,
        model_a,
        [0.1, 0.2, 0.3, 0.4],
        ff,
    )

    # Commit 1.5c (P0-02/P0-03/New P0 #1/#4/P1-04/P2):
    # 1. Borrowed 4-arg offset spectrum must not leak offset Fourier factors or Conv I center phases into center compute_remaining!
    t_hop = 0.75
    r_1b = zeros(ComplexF64, 1, 1, 3, 3)
    r_1b[1, 1, 1, 2] = 0.25
    h_1b = zeros(ComplexF64, 1, 1, 3)
    h_1b[1, 1, 1] = t_hop
    h_1b[1, 1, 3] = t_hop
    model_1b = C.TightBindingModel(
        Matrix{Float64}(I, 3, 3),
        1,
        3,
        [1, 1, 1],
        [-1 0 1; 0 0 0; 0 0 0],
        h_1b,
        r_1b,
    )
    k_zero = [0.0, 0.0, 0.0]
    k_quarter = [0.25, 0.0, 0.0]
    for conv in (M.CONVENTION_I, M.CONVENTION_II)
        req_1b = M.MatrixElementRequest(
            M.HAMILTONIAN_DERIVATIVES,
            M.HAMILTONIAN_SECOND_DERIVATIVES,
            M.BERRY_CONNECTION;
            spatial_dimension = 3,
        )
        plan_1b = M.compile_matrix_plan(req_1b; wannier_center_convention = conv)
        ws_1b = M.prepare_real_space!(M.MatrixElementWorkspace(model_1b, plan_1b), model_1b)
        slot_off = M.KPointMatrixData(1, 3, plan_1b)
        M.compute_spectrum!(ws_1b, model_1b, k_zero)
        M.compute_spectrum!(slot_off, ws_1b, model_1b, k_quarter)
        M.compute_remaining!(ws_1b, model_1b)

        ws_ref_1b = M.prepare_real_space!(M.MatrixElementWorkspace(model_1b, plan_1b), model_1b)
        M.compute_kpoint!(ws_ref_1b, model_1b, k_zero)
        @test abs(ws_1b.data.hamiltonian.derivatives[1, 1, 1]) <= 1e-14
        @test ws_1b.data.hamiltonian.derivatives == ws_ref_1b.data.hamiltonian.derivatives
        @test ws_1b.data.hamiltonian.second_derivatives ==
              ws_ref_1b.data.hamiltonian.second_derivatives
        @test ws_1b.data.position.berry_connection ≈ ws_ref_1b.data.position.berry_connection atol =
            1e-14
    end

    # 2. Conv I direct compute_spectrum! with same num_orbitals, different num_r_vectors, different centers must not mutate A's centers
    plan_c1 = M.compile_matrix_plan(
        M.MatrixElementRequest(
            M.HAMILTONIAN_DERIVATIVES,
            M.BERRY_CONNECTION;
            spatial_dimension = 3,
        );
        wannier_center_convention = M.CONVENTION_I,
    )
    ws_c1 = M.prepare_real_space!(M.MatrixElementWorkspace(model_a, plan_c1), model_a)
    M.compute_spectrum!(ws_c1, model_a, k0)
    saved_centers = copy(ws_c1.scratch.wannier_centers_cartesian)
    saved_c_binding = ws_c1.scratch.centers_binding
    saved_c_phases = copy(ws_c1.scratch.center_phase_factors)

    r_extra_shifted = copy(r_extra)
    for o in 1:nw
        r_extra_shifted[o, o, 1, 1] += 0.37 * o
    end
    model_more_r_centers = C.TightBindingModel(
        model_a.lattice,
        nw,
        nr_extra,
        deg_extra,
        rv_extra,
        h_extra,
        r_extra_shifted,
    )
    @test_throws DimensionMismatch M.compute_spectrum!(
        ws_c1,
        model_more_r_centers,
        [0.31, 0.19, 0.41],
    )
    @test ws_c1.scratch.wannier_centers_cartesian == saved_centers
    @test ws_c1.scratch.centers_binding == saved_c_binding
    @test ws_c1.scratch.center_phase_factors == saved_c_phases
    M.compute_remaining!(ws_c1, model_a)
    ws_c1_ref = M.prepare_real_space!(M.MatrixElementWorkspace(model_a, plan_c1), model_a)
    M.compute_kpoint!(ws_c1_ref, model_a, k0)
    @test ws_c1.data.hamiltonian.derivatives == ws_c1_ref.data.hamiltonian.derivatives
    @test ws_c1.data.position.berry_connection == ws_c1_ref.data.position.berry_connection

    # 3. 0-based AbstractArray borrowed via copy_data=false must be rejected before @inbounds indexing
    h_zero = ZeroBasedTestArray(copy(model_a.hamiltonian_r))
    model_zero_h = C.TightBindingModel(
        model_a.lattice,
        nw,
        model_a.num_r_vectors,
        copy(model_a.r_degeneracies),
        copy(model_a.r_vectors),
        h_zero,
        copy(model_a.position_r);
        copy_data = false,
    )
    @test_throws ArgumentError M._fourier_hamiltonian!(zeros(ComplexF64, nw, nw), ff, model_zero_h)
    ws_zero = M.MatrixElementWorkspace(
        model_zero_h,
        M.compile_matrix_plan(M.MatrixElementRequest(M.SPECTRUM)),
    )
    @test_throws ArgumentError M.prepare_real_space!(ws_zero, model_zero_h)
    @test_throws ArgumentError M.compute_spectrum!(ws_zero, model_zero_h, k0)

    # 4. Spin entry output shape guard and AnalyticKModel 4D k rejection
    @test_throws DimensionMismatch M.spin_r_to_wannier_gauge!(
        zeros(ComplexF64, nw - 1, nw, 3),
        spin_data,
        model_a,
        k0,
        ff,
    )
    @test_throws DimensionMismatch M.spin_r_to_wannier_gauge!(
        zeros(ComplexF64, nw, nw - 1, 3),
        spin_data,
        model_a,
        k0,
        ff,
    )
    @test_throws DimensionMismatch M.spin_r_to_wannier_gauge!(
        zeros(ComplexF64, nw, nw, 2),
        spin_data,
        model_a,
        k0,
        ff,
    )
    an_input = C.AnalyticKInput(
        lattice = Matrix{Float64}(I, 3, 3),
        num_orbitals = 2,
        hamiltonian = (k, p) -> ComplexF64[cos(k[1]) 0.0; 0.0 -cos(k[1])],
        basis = :fixed_orthonormal,
    )
    an_model = C.AnalyticKModel(an_input)
    an_spin = M.SpinRealSpaceData(zeros(ComplexF64, 2, 2, 3, 0))
    an_out = zeros(ComplexF64, 2, 2, 3)
    an_ff = ComplexF64[]
    @test_throws DimensionMismatch M._prepare_fourier_factors!(
        an_ff,
        an_model,
        [0.1, 0.2, 0.3, 0.4],
    )
    @test_throws DimensionMismatch M.spin_r_to_wannier_gauge!(
        an_out,
        an_spin,
        an_model,
        [0.1, 0.2, 0.3, 0.4],
        an_ff,
    )

    # 5. Mixed pack scratch byte estimation never wraps signed Int on huge grids (P2)
    ws_huge = M.MatrixElementWorkspace(
        model_a,
        M.compile_matrix_plan(
            M.MatrixElementRequest(M.HAMILTONIAN_DERIVATIVES; spatial_dimension = 3),
        ),
    )
    # 2*total_block + largest overflow case (total_block = 2^62, largest = 3*2^60)
    nk1 = (1 << 18, 1 << 18, 1 << 16)
    g_huge1 = M.MixedFourierGrid(
        nk1,
        (1, 1, 1),
        nk1,
        :fixed,
        zeros(Int, 3, 1),
        [1.0],
        zeros(Float64, 3, 1),
    )
    @test M._mixed_pack_scratch_bytes(g_huge1, ws_huge, model_a, typemax(Int)) == 0
    # total_block accumulation overflow case (H = 2^61, dH = 3*2^61 -> sum = 2^63)
    nk2 = (1 << 18, 1 << 18, 1 << 17)
    g_huge2 = M.MixedFourierGrid(
        nk2,
        (1, 1, 1),
        nk2,
        :fixed,
        zeros(Int, 3, 1),
        [1.0],
        zeros(Float64, 3, 1),
    )
    @test M._mixed_pack_scratch_bytes(g_huge2, ws_huge, model_a, typemax(Int)) == 0

    # Commit 1.5d (§3.4 P0-03): Orthogonal failed-call atomicity on non-1-based H_r preserves prior A spectrum
    ws_atom = M.prepare_real_space!(M.MatrixElementWorkspace(model_a, plan_c1), model_a)
    M.compute_spectrum!(ws_atom, model_a, k0)
    saved_atom_gen = ws_atom.data.generation
    saved_atom_mask = ws_atom.data.computed_mask
    saved_atom_bind = ws_atom.data.spectrum_binding
    saved_atom_E = copy(ws_atom.data.spectrum.energies)
    saved_atom_ff = copy(ws_atom.data.fourier_factors)
    @test_throws ArgumentError M.compute_spectrum!(ws_atom, model_zero_h, [0.23, 0.11, 0.05])
    @test ws_atom.data.generation == saved_atom_gen
    @test ws_atom.data.computed_mask == saved_atom_mask
    @test ws_atom.data.spectrum_binding == saved_atom_bind
    @test ws_atom.data.spectrum.energies == saved_atom_E
    @test ws_atom.data.fourier_factors == saved_atom_ff
    M.compute_remaining!(ws_atom, model_a)
    @test ws_atom.data.hamiltonian.derivatives == ws_c1_ref.data.hamiltonian.derivatives
    @test ws_atom.data.position.berry_connection == ws_c1_ref.data.position.berry_connection

    # Commit 1.5d (§3.5 New P0): Borrowed position_r with non-1-based axis (0:2) rejected in Conv I & II
    pos_off3 = OffsetAxis3TestArray(copy(model_a.position_r))
    model_off_pos = C.TightBindingModel(
        model_a.lattice,
        nw,
        model_a.num_r_vectors,
        copy(model_a.r_degeneracies),
        copy(model_a.r_vectors),
        copy(model_a.hamiltonian_r),
        pos_off3;
        copy_data = false,
    )
    for conv in (M.CONVENTION_I, M.CONVENTION_II)
        req_pos = M.MatrixElementRequest(
            M.WANNIER_POSITION,
            M.INTERNAL_CONNECTION_DERIVATIVES;
            spatial_dimension = 3,
        )
        plan_pos = M.compile_matrix_plan(req_pos; wannier_center_convention = conv)
        ws_pos = M.MatrixElementWorkspace(model_off_pos, plan_pos)
        @test_throws ArgumentError M.prepare_real_space!(ws_pos, model_off_pos)
        @test_throws ArgumentError M.compute_spectrum!(ws_pos, model_off_pos, k0)
        @test_throws ArgumentError M.prepare_position_real_space!(
            ws_pos.scratch.position,
            model_off_pos,
            plan_pos;
            scratch_workspace = ws_pos.scratch,
        )
        req_curl = M.MatrixElementRequest(M.WANNIER_CURVATURE; spatial_dimension = 3)
        plan_curl = M.compile_matrix_plan(req_curl; wannier_center_convention = conv)
        ws_curl = M.MatrixElementWorkspace(model_off_pos, plan_curl)
        @test_throws ArgumentError M.prepare_real_space!(ws_curl, model_off_pos)
        @test_throws ArgumentError M.prepare_position_curl_real_space!(
            ws_curl.scratch.position,
            model_off_pos,
            plan_curl;
            scratch_workspace = ws_curl.scratch,
        )
    end

    # Commit 1.5d (§3.7 New P2): mixed_fourier_buffer_estimate throws OverflowError rather than Int64 wraparound
    @test_throws OverflowError M.mixed_fourier_buffer_estimate(g_huge2, ws_huge, model_a)

    # Commit 3.4: Exact 0.0 bitwise parity across 3D Array (:mpi_node_shared), unaligned mmap
    # ReinterpretArray (align8=2), and 4D legacy position_r in direct Fourier contractions.
    let n = model_a.num_orbitals, nr = model_a.num_r_vectors, nv = n * n
        ff_test = ComplexF64[cis(0.31 * r - 0.17) / model_a.r_degeneracies[r] for r in 1:nr]
        H_arr = Array{ComplexF64, 3}(model_a.hamiltonian_r)
        # Pack H_arr and 3 position components into a genuinely unaligned (align8=2) UInt8 view
        # plus a Vector{UInt8}-backed ReinterpretArray matching HDF5.readmmap's exact type.
        pad_elems = 3
        raw_elems = pad_elems + 4 * nv * nr
        raw_u8 = Vector{UInt8}(undef, 2 + raw_elems * sizeof(ComplexF64))
        fill!(raw_u8, 0x00)
        re_unaligned = reinterpret(ComplexF64, @view(raw_u8[3:end]))
        copyto!(re_unaligned, pad_elems + 1, vec(H_arr), 1, nv * nr)
        H_unaligned = reshape(@view(re_unaligned[(pad_elems + 1):(pad_elems + nv * nr)]), n, n, nr)
        payload_u8 = raw_u8[3:end]
        re_flat = reinterpret(ComplexF64, payload_u8)
        copyto!(re_flat, pad_elems + 1, vec(H_arr), 1, nv * nr)
        H_mmap = reshape(@view(re_flat[(pad_elems + 1):(pad_elems + nv * nr)]), n, n, nr)
        @test M._direct_fourier_contiguous_storage(H_unaligned, nv, nr) !== nothing
        @test M._direct_fourier_contiguous_storage(H_mmap, nv, nr) !== nothing
        pos4 = Array{ComplexF64, 4}(model_a.position_r)
        pos_comps_mmap = ntuple(3) do dir
            comp = copy(pos4[:, :, dir, :])
            off = pad_elems + dir * nv * nr
            copyto!(re_unaligned, off + 1, vec(comp), 1, nv * nr)
            copyto!(re_flat, off + 1, vec(comp), 1, nv * nr)
            reshape(@view(re_flat[(off + 1):(off + nv * nr)]), n, n, nr)
        end
        pos_comps_unaligned = ntuple(3) do dir
            off = pad_elems + dir * nv * nr
            reshape(@view(re_unaligned[(off + 1):(off + nv * nr)]), n, n, nr)
        end
        pos_comps_arr = ntuple(dir -> copy(pos4[:, :, dir, :]), 3)
        @test maximum(
            abs,
            M._direct_fourier_input_component!(
                zeros(ComplexF64, n, n),
                pos_comps_unaligned[1],
                ff_test,
            ) .-
            M._direct_fourier_input_component!(zeros(ComplexF64, n, n), pos_comps_arr[1], ff_test),
        ) == 0.0

        model_mmap = C.TightBindingModel(
            model_a.lattice,
            n,
            nr,
            copy(model_a.r_degeneracies),
            copy(model_a.r_vectors),
            H_mmap,
            WannierNLQG.IO.PackedCartesianOperator(
                1,
                Dict(
                    (Int8(1), Int8(0)) => pos_comps_mmap[1],
                    (Int8(2), Int8(0)) => pos_comps_mmap[2],
                    (Int8(3), Int8(0)) => pos_comps_mmap[3],
                ),
                (n, n, nr),
            );
            copy_data = false,
        )
        model_mpi_shared = C.TightBindingModel(
            model_a.lattice,
            n,
            nr,
            copy(model_a.r_degeneracies),
            copy(model_a.r_vectors),
            H_arr,
            WannierNLQG.IO.PackedCartesianOperator(
                1,
                Dict(
                    (Int8(1), Int8(0)) => pos_comps_arr[1],
                    (Int8(2), Int8(0)) => pos_comps_arr[2],
                    (Int8(3), Int8(0)) => pos_comps_arr[3],
                ),
                (n, n, nr),
            );
            copy_data = false,
        )
        # Direct H(k) parity
        h_out_mmap = zeros(ComplexF64, n, n)
        h_out_arr = zeros(ComplexF64, n, n)
        M._fourier_hamiltonian!(h_out_mmap, ff_test, model_mmap)
        M._fourier_hamiltonian!(h_out_arr, ff_test, model_mpi_shared)
        @test maximum(abs, h_out_mmap .- h_out_arr) == 0.0
        # Direct position component parity (3D mmap vs 3D Array)
        for dir in 1:3
            p_out_mmap = zeros(ComplexF64, n, n)
            p_out_arr = zeros(ComplexF64, n, n)
            M._direct_fourier_input_component!(p_out_mmap, pos_comps_mmap[dir], ff_test)
            M._direct_fourier_input_component!(p_out_arr, pos_comps_arr[dir], ff_test)
            @test maximum(abs, p_out_mmap .- p_out_arr) == 0.0
        end
        # End-to-end workspace parity across legacy 4D, mmap Packed, and MPI-shared Packed
        req_all = M.MatrixElementRequest(
            M.HAMILTONIAN_DERIVATIVES,
            M.WANNIER_POSITION,
            M.BERRY_CONNECTION,
            M.INTERNAL_CONNECTION_DERIVATIVES;
            spatial_dimension = 3,
        )
        plan_all = M.compile_matrix_plan(req_all)
        k_check = [0.17, -0.23, 0.41]
        ws_leg = M.prepare_real_space!(M.MatrixElementWorkspace(model_a, plan_all), model_a)
        ws_mmap = M.prepare_real_space!(M.MatrixElementWorkspace(model_mmap, plan_all), model_mmap)
        ws_mpi = M.prepare_real_space!(
            M.MatrixElementWorkspace(model_mpi_shared, plan_all),
            model_mpi_shared,
        )
        for (ws_cur, mod_cur) in
            ((ws_leg, model_a), (ws_mmap, model_mmap), (ws_mpi, model_mpi_shared))
            M.compute_spectrum!(ws_cur, mod_cur, k_check)
            M.compute_remaining!(ws_cur, mod_cur)
        end
        @test maximum(abs, ws_mmap.data.spectrum.energies .- ws_mpi.data.spectrum.energies) == 0.0
        @test maximum(abs, ws_leg.data.spectrum.energies .- ws_mpi.data.spectrum.energies) == 0.0
        @test maximum(
            abs,
            ws_mmap.data.position.berry_connection .- ws_mpi.data.position.berry_connection,
        ) == 0.0
        @test maximum(
            abs,
            ws_leg.data.position.berry_connection .- ws_mpi.data.position.berry_connection,
        ) == 0.0
        @test maximum(
            abs,
            ws_mmap.data.hamiltonian.derivatives .- ws_mpi.data.hamiltonian.derivatives,
        ) == 0.0
        @test maximum(
            abs,
            ws_leg.data.hamiltonian.derivatives .- ws_mpi.data.hamiltonian.derivatives,
        ) == 0.0
    end

    @testset "Commit 3.3 AnalyticKModel shared-cache lattice binding, PackedCartesianOperator bounds, and Fourier shape atomicity" begin
        struct _C33Off3D{T} <: AbstractArray{T, 3}
            data::Array{T, 3}
        end
        Base.size(a::_C33Off3D) = size(a.data)
        Base.axes(a::_C33Off3D) =
            (0:(size(a.data, 1) - 1), 0:(size(a.data, 2) - 1), 0:(size(a.data, 3) - 1))
        Base.getindex(a::_C33Off3D, i::Int, j::Int, k::Int) = a.data[i + 1, j + 1, k + 1]

        struct _C33OffMat2{T} <: AbstractMatrix{T}
            data::Matrix{T}
        end
        Base.size(a::_C33OffMat2) = size(a.data)
        Base.axes(a::_C33OffMat2) = (0:(size(a.data, 1) - 1), 0:(size(a.data, 2) - 1))
        Base.getindex(a::_C33OffMat2, i::Int, j::Int) = a.data[i + 1, j + 1]

        # 1. S-P1-07: AnalyticKModel shared interpolation cache must miss on in-place lattice mutation
        let
            lat = Matrix{Float64}(I, 3, 3)
            h_cb = (k, p) -> ComplexF64[cos(k[1]) 0.25; 0.25 -cos(k[1])]
            inp = WannierNLQG.Core.AnalyticKInput(
                hamiltonian = h_cb,
                lattice = lat,
                num_orbitals = 2,
                basis = :fixed_orthonormal,
            )
            amodel = WannierNLQG.Core.AnalyticKModel(inp)
            plan = M.compile_matrix_plan(M.MatrixElementRequest(M.SPECTRUM; spatial_dimension = 3))
            ws = M.prepare_real_space!(M.MatrixElementWorkspace(amodel, plan), amodel)
            kpt = [0.2, 0.0, 0.0]
            cache = M.SharedInterpolationCache()
            M.begin_shared_interpolation!(cache)
            e1 = M.with_shared_interpolation(cache) do
                copy(M.compute_spectrum!(ws, amodel, kpt).energies)
            end
            # Mutate amodel.lattice in-place without bumping generation
            amodel.lattice[1, 1] = 2.0
            e2 = M.with_shared_interpolation(cache) do
                copy(M.compute_spectrum!(ws, amodel, kpt).energies)
            end
            ws_fresh = M.prepare_real_space!(M.MatrixElementWorkspace(amodel, plan), amodel)
            e_ref = copy(M.compute_spectrum!(ws_fresh, amodel, kpt).energies)
            @test M.shared_interpolation_stats(cache).diagonalizations == 2
            @test maximum(abs, e2 .- e_ref) == 0.0
            @test maximum(abs, e2 .- e1) > 1e-2
            # Non-finite and 0-based lattice rejected
            @test_throws ArgumentError M._analytic_lattice_signature(
                Float64[NaN 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0],
            )
            @test_throws ArgumentError M._analytic_lattice_signature(
                _C33OffMat2(Matrix{Float64}(I, 3, 3)),
            )
            @test_throws DimensionMismatch M._analytic_lattice_signature(zeros(Float64, 2, 3))
        end

        # 2. S-P1-08: PackedCartesianOperator child 1-based and rank-2 Cartesian index validation
        let
            c_ok = ones(ComplexF64, 2, 2, 1)
            @test_throws ArgumentError WannierNLQG.IO.PackedCartesianOperator(
                1,
                Dict((1,) => _C33Off3D(c_ok)),
                (2, 2, 1),
            )
            @test_throws ArgumentError WannierNLQG.IO.PackedCartesianOperator(
                2,
                Dict((1, 4) => c_ok),
                (2, 2, 1),
            )
            @test_throws ArgumentError WannierNLQG.IO.PackedCartesianOperator(
                2,
                Dict((2, 0) => c_ok),
                (2, 2, 1),
            )
            p2 = WannierNLQG.IO.PackedCartesianOperator(2, Dict((2, 1) => c_ok), (2, 2, 1))
            @test p2[1, 1, 2, 1, 1] == 1.0 + 0.0im
            @test_throws BoundsError p2[1, 1, 1, 4, 1]
            @test_throws BoundsError p2[1, 1, 2, 0, 1]
            @test_throws BoundsError view(p2,:,:,1,4,:)
            @test_throws BoundsError view(p2,:,:,2,0,:)
            @test_throws ArgumentError p2[1, 1, 1, 1, 1]
        end

        # 3. S-P2-01: Direct Fourier helpers validate exact shape & aliasing before zeroing dest
        let
            dest = fill(ComplexF64(5.0, -2.0), 2, 2)
            dest_snap = copy(dest)
            ff = ComplexF64[1.0 + 0.0im, 0.5 + 0.0im]
            wrong_shape_same_len = ones(ComplexF64, 4, 1, 2)
            @test_throws DimensionMismatch M._direct_fourier_input_component!(
                dest,
                wrong_shape_same_len,
                ff,
            )
            @test dest == dest_snap
            @test_throws DimensionMismatch M._direct_fourier_gemv!(dest, wrong_shape_same_len, ff)
            @test dest == dest_snap
            # nr == 0 with inconsistent shape fails without clearing dest
            @test_throws DimensionMismatch M._direct_fourier_input_component!(
                dest,
                ones(ComplexF64, 2, 2, 1),
                ComplexF64[],
            )
            @test dest == dest_snap
            @test_throws DimensionMismatch M._direct_fourier_gemv!(
                dest,
                ones(ComplexF64, 2, 2, 1),
                ComplexF64[],
            )
            @test dest == dest_snap
        end
    end
end
