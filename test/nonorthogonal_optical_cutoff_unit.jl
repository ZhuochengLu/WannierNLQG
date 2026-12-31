"""Independent local normalized frame, evaluated off-center without source-jet formulas."""
function cutoff_test_local_frame(model, k, vectors, shift)
    f=nonorthogonal_operator_matrices(model, k+model.lattice*shift/(2pi))
    metric=vectors'*f.overlap*vectors
    decomposition=eigen(Hermitian(metric))
    values=decomposition.values
    u=decomposition.vectors
    p=u*Diagonal(inv.(sqrt.(values)))*u'
    h=vectors'*f.hamiltonian*vectors
    connections=[];
    gradients=[]
    for a in 1:3
        ds=u'*(vectors'*f.overlap_derivatives[:, :, a]*vectors)*u
        # Frechet divided differences use sums of positive square roots; repeated
        # metric eigenvalues are regular, without eigenvector derivatives.
        dp=u*[
            -ds[i, j]/(sqrt(values[i])*sqrt(values[j])*(sqrt(values[i])+sqrt(values[j]))) for
            i in eachindex(values), j in eachindex(values)
        ]*u'
        push!(
            connections,
            p*(
                vectors'*(f.position[:, :, a]+im*f.overlap_derivatives[:, :, a])*vectors
            )*p+im*p*metric*dp,
        )
        push!(gradients, dp*h*p+p*(vectors'*f.hamiltonian_derivatives[:, :, a]*vectors)*p+p*h*dp)
    end
    return (; hamiltonian = p*h*p, connections, gradients)
end

"""Request cutoff optics independently of the larger SHG response capability set."""
function cutoff_test_workspace(model, eta; dimension = 3)
    req=MatrixElementRequest(
        OPTICAL_CUTOFF_VERTICES,
        VELOCITY_VERTICES,
        WANNIER_CURVATURE;
        spatial_dimension = dimension,
        denominator_regularization = eta,
    )
    requirements=WannierNLQG.MatrixElements.MatrixElementDirectionRequirements(dimension)
    plan=compile_matrix_plan(req, requirements; source_gauge_required = false)
    workspace=MatrixElementWorkspace(model, plan)
    prepare_real_space!(workspace, model)
    return workspace
end

"""Run the normal seven-term kernel; no alternate contraction implementation is injected."""
function cutoff_test_shg(data, eta_sum)
    result=zeros(ComplexF64, 2, 18, 7, 2)
    WannierNLQG.Responses.second_harmonic_response!(
        result,
        data,
        [0.1, 0.3],
        WannierNLQG.Responses.SECOND_HARMONIC_COMPONENTS;
        fermi_energy = 0.0,
        temperature = 300.0,
        broadening = 0.025,
        low_frequency_broadening = 0.025,
        gaussian = false,
        intermediate_regularization = eta_sum,
        eta_correction = false,
        degeneracy_threshold = 0.002,
    )
    return result
end

@testset "Optional normalized cutoff optical capability" begin
    m=ComplexF64[1.2 0.3im; 0.1 0.9]
    k=[0.19, 0.31, 0.0]
    model=localized_dirac_plane(; moving = true, constant = m)
    old_req=MatrixElementRequest(
        BERRY_CONNECTION,
        INTERNAL_CONNECTION_DERIVATIVES,
        HAMILTONIAN_SECOND_DERIVATIVES,
        VELOCITY_VERTICES,
        WANNIER_CURVATURE;
        denominator_regularization = 0.001,
    )
    legacy=MatrixElementWorkspace(
        model,
        compile_matrix_plan(old_req; source_gauge_required = false),
    )
    @test legacy.data.position.optical_cutoff===nothing
    old=compute_kpoint!(legacy, model, k)
    retained=optical_position_vertices(old, 0.017, false)
    @test retained[1]===retained[2]===old.berry_connection
    @test retained[3]===old.position.generalized_derivatives
    @test_throws ArgumentError cutoff_optical_position_vertices(old, 0.017, false)
    ws=cutoff_test_workspace(model, 0.001)
    @test has_capability(ws.plan, INTERNAL_CONNECTION_DERIVATIVES)
    @test has_capability(ws.plan, HAMILTONIAN_SECOND_DERIVATIVES)
    @test_throws ArgumentError cutoff_optical_position_vertices(ws.data, 0.017, false)
    data=compute_kpoint!(ws, model, k)
    vertices=cutoff_optical_position_vertices(data, 0.017, false)
    for i in 1:4
        @test optical_position_vertices(data, 0.017, false)[i]==retained[i]
    end
    @test data.position.energy_second_derivatives==old.position.energy_second_derivatives
    @test data.velocity_vertices==old.velocity_vertices
    @test data.internal_connection_derivatives==old.internal_connection_derivatives
    @test_throws ArgumentError cutoff_optical_position_vertices(data, 0.017, true)
    for eta_sum in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError cutoff_optical_position_vertices(data, eta_sum, false)
    end
    @test all(vertices[i]==cutoff_optical_position_vertices(data, 0.039, false)[i] for i in 1:4)
    @test vertices[2]===data.berry_connection
    for a in 1:3, n in 1:2, l in 1:2
        n==l && continue
        @test vertices[2][n, l, a]≈data.berry_connection[n, l, a] atol=2e-12 rtol=2e-12
    end
    jet=data.position.optical_cutoff.source
    c=data.spectrum.eigenvectors
    center=cutoff_test_local_frame(model, k, c, zeros(3))
    @test jet.internal_connection≈cat(center.connections...; dims = 3) atol=2e-12 rtol=2e-12
    @test jet.hamiltonian_derivatives≈cat(center.gradients...; dims = 3) atol=2e-12 rtol=2e-12
    # Independent real-frame finite differences, rather than reusing the new
    # source Taylor identities as an expected-value implementation.
    errors_a=Float64[];
    errors_h=Float64[]
    for step in (1e-3, 5e-4)
        ea=0.0;
        eh=0.0
        for b in 1:2
            shift=zeros(3);
            shift[b]=step
            plus=cutoff_test_local_frame(model, k, c, shift)
            minus=cutoff_test_local_frame(model, k, c, -shift)
            for a in 1:2
                ea=max(
                    ea,
                    maximum(
                        abs,
                        (
                            plus.connections[a]-minus.connections[a]
                        )/(2step)-jet.internal_connection_derivatives[:, :, a, b],
                    ),
                )
                eh=max(
                    eh,
                    maximum(
                        abs,
                        (
                            plus.gradients[a]-minus.gradients[a]
                        )/(2step)-jet.hamiltonian_second_derivatives[:, :, a, b],
                    ),
                )
            end
        end
        push!(errors_a, ea);
        push!(errors_h, eh)
    end
    @test errors_a[2]<2e-6
    @test errors_h[2]<2e-6
    @test errors_a[2]<0.4errors_a[1]+2e-10
    @test errors_h[2]<0.4errors_h[1]+2e-10
    @test maximum(abs, jet.internal_connection[:, :, 1]-jet.internal_connection[:, :, 1]')<2e-12
    # Changing the response width does not overwrite geometry; a new geometry
    # width changes r_eta/Gcut, while the bare r0/D0 stay unchanged.
    other=cutoff_test_workspace(model, 0.05);
    d2=compute_kpoint!(other, model, k)
    v2=cutoff_optical_position_vertices(d2, 0.017, false)
    @test vertices[1]==v2[1]
    @test vertices[4]==v2[4]
    @test maximum(abs, vertices[2]-v2[2])>1e-7
    # With only two bands, endpoint-subtracted commutators have no remaining
    # intermediate state: Gcut is eta-independent even though r_eta changes.
    @test vertices[3]≈v2[3] atol=2e-12 rtol=2e-12
    @test cutoff_test_shg(data, 0.017)!=cutoff_test_shg(data, 0.039) ||
          all(iszero, cutoff_test_shg(data, 0.017)[:, :, 3, :]) # two-band case has no three-band term
    generation=data.generation
    before=copy(jet.internal_connection)
    compute_spectrum!(ws, model, k+[0.01, 0, 0])
    @test data.generation!=generation
    @test_throws ArgumentError cutoff_optical_position_vertices(data, 0.017, false)
    compute_remaining!(ws, model)
    @test jet.internal_connection!=before
    @test all(isfinite, cutoff_optical_position_vertices(data, 0.017, false)[3])
    saved=deepcopy(jet.internal_connection_derivatives)
    count=ws.counts.capability_computations[OPTICAL_CUTOFF_VERTICES]
    compute_remaining!(ws, model)
    @test jet.internal_connection_derivatives==saved
    @test ws.counts.capability_computations[OPTICAL_CUTOFF_VERTICES]==count
    # Numerical eta can change inside the existing capability layout; its
    # dependent bit is invalidated and the next access uses the new stamp.
    ws.plan=cutoff_test_workspace(model, 0.05).plan
    compute_remaining!(ws, model)
    @test data.position.optical_cutoff.geometric_regularization_ev==0.05
    @test cutoff_optical_position_vertices(data, 0.017, false)[2]===data.berry_connection
    # Optical tensors retain three Cartesian axes even for one/two-dimensional
    # sampling. Reject partial spatial layouts before allocating an inconsistent
    # tuple (the retained metric r_eta would otherwise have fewer axes).
    for dimension in (1, 2)
        @test_throws ArgumentError cutoff_test_workspace(model, 0.001; dimension)
    end
    @test_throws ArgumentError cutoff_test_workspace(model, 0.0)
end

@testset "Cutoff optics S=I seven terms and constant metric equivalence" begin
    base=metric_optical_doublet_model(Matrix{ComplexF64}(I, 4, 4))
    h=copy(base.hamiltonian_r);
    h[:, :, 1]=Diagonal([-0.3, -0.1, 0.0, 0.004])
    orth=WannierNLQG.Core.TightBindingModel(
        base.lattice,
        4,
        base.num_r_vectors,
        ones(Int, base.num_r_vectors),
        base.r_vectors,
        h,
        base.position_r,
    )
    transform=ComplexF64[1.2 0.1im 0.05 0; 0 0.9 0.1 0.03im; 0 0 1.1 0.08; 0 0 0 0.85]
    transformed=metric_optical_doublet_model(transform)
    metric=NonorthogonalLocalizedModel(
        lattice = base.lattice,
        r_vectors = base.r_vectors,
        hamiltonian_r = h,
        overlap_r = base.overlap_r,
        position_r = base.position_r,
    )
    constant_h=similar(h)
    for i in axes(h, 3)
        constant_h[:, :, i]=transform'*h[:, :, i]*transform
    end
    constant=NonorthogonalLocalizedModel(
        lattice = base.lattice,
        r_vectors = base.r_vectors,
        hamiltonian_r = constant_h,
        overlap_r = transformed.overlap_r,
        position_r = transformed.position_r,
    )
    for eta in (0.001, 0.05)
        ows=cutoff_test_workspace(orth, eta);
        od=compute_kpoint!(ows, orth, zeros(3))
        md=compute_kpoint!(cutoff_test_workspace(metric, eta), metric, zeros(3))
        cd=compute_kpoint!(cutoff_test_workspace(constant, eta), constant, zeros(3))
        @test WannierNLQG.MatrixElements._has_capability(od.computed_mask, OPTICAL_CUTOFF_VERTICES)
        expected=cutoff_test_shg(od, eta)
        @test cutoff_test_shg(md, eta)≈expected atol=2e-10 rtol=2e-12
        @test cutoff_test_shg(cd, eta)≈expected atol=2e-10 rtol=2e-12
        for i in (1, 3, 4)
            @test cutoff_optical_position_vertices(
                md,
                eta,
                false,
            )[i]==optical_position_vertices(od, eta, false)[i]
        end
        # The reused metric r_eta keeps its existing zero point diagonal.
        # SHG only consumes its off-diagonal links; Gcut independently uses
        # the full source Abar diagonal, already compared above.
        metric_regular=cutoff_optical_position_vertices(md, eta, false)[2]
        orthogonal_regular=optical_position_vertices(od, eta, false)[2]
        for a in 1:3, n in 1:4, m in 1:4
            n==m && continue
            @test metric_regular[n, m, a]==orthogonal_regular[n, m, a]
        end
        first=cutoff_optical_position_vertices(md, 0.017, false)
        second=cutoff_optical_position_vertices(md, 0.039, false)
        @test first==second
        a=cutoff_test_shg(md, 0.017);
        b=cutoff_test_shg(md, 0.039)
        for term in (1, 2, 4, 5, 6, 7)
            @test a[:, :, term, :]==b[:, :, term, :]
        end
        @test a[:, :, 3, :]!=b[:, :, 3, :]
        # An active outer-pair mask must not prune regular intermediate dipoles.
        mask=falses(4, 4);
        mask[1, 3]=true
        selected=cutoff_optical_position_vertices(md, eta, false; active_pairs = mask)
        @test selected[1]==first[1] && selected[2]==first[2]
        @test selected[3][1, 3, :, :]==first[3][1, 3, :, :]
        @test all(iszero, selected[3][3, 1, :, :])
    end
end

@testset "Normal metric SHG requests optional cutoff optics" begin
    model=metric_optical_doublet_model(Matrix{ComplexF64}(I, 4, 4))
    base=metric_optical_test_config(model)
    task=TaskSpec(
        id = "metric_shg_cutoff",
        quantity = "SHG",
        method = "Conventional",
        physics = SHGParameters(photon_energies = [0.73], fermi_energy = 0.0, temperature = 300.0),
        numerics = Numerics(
            denominator_regularization = 0.001,
            intermediate_regularization = 0.017,
            eta_correction = false,
        ),
        observable = KSliceSelection(component = TensorComponent(1, 1, 1), bands = BandSelection()),
    )
    cfg=TaskConfig(
        model = base.model,
        sampling = base.sampling,
        tasks = [task],
        execution = base.execution,
        output = base.output,
    )
    compiled=only(WannierNLQG.Runtime.compile_task_configs(cfg))
    @test compiled.denominator_regularization==0.001
    @test compiled.shg_intermediate_regularization==0.017
    result=WannierNLQG.run(cfg)
    @test !isempty(result.outputs) && all(isfile, result.outputs)
    metadata=read(
        joinpath(dirname(result.metadata_path), "metric_shg_cutoff", "metadata.txt"),
        String,
    )
    @test occursin("metric_optical_r0_r_eta_Gcut", metadata)
    @test occursin("retained_metric_BCD_and_Hessian", metadata)
end

@testset "Cutoff source cache binds the workspace convention" begin
    source=localized_dirac_plane(; moving = true)
    centers=zeros(3, 2);
    centers[:, 2]=[0.1, 0.2, 0.0]
    model=NonorthogonalLocalizedModel(
        lattice = source.lattice,
        r_vectors = source.r_vectors,
        hamiltonian_r = source.hamiltonian_r,
        overlap_r = source.overlap_r,
        position_r = source.position_r,
        orbital_centers_cartesian = centers,
    )
    request=MatrixElementRequest(OPTICAL_CUTOFF_VERTICES; denominator_regularization = 0.001)
    ws=MatrixElementWorkspace(
        model,
        compile_matrix_plan(
            request;
            source_gauge_required = false,
            wannier_center_convention = WannierNLQG.Core.CONVENTION_I,
        ),
    )
    data=compute_kpoint!(ws, model, [0.19, 0.31, 0.0])
    @test all(isfinite, cutoff_optical_position_vertices(data, 0.017, false)[3])
    ws.plan=compile_matrix_plan(
        request;
        source_gauge_required = false,
        wannier_center_convention = WannierNLQG.Core.CONVENTION_II,
    )
    @test_throws ArgumentError compute_remaining!(ws, model)
end

@testset "Phase 1.5 nonorthogonal rebind, layout validation, Mixed/Direct isolation, 2nd-order guard, and unmirrored curvature" begin
    base_no = localized_dirac_plane(; moving = true)
    centers = Float64[0.10 0.45; 0.20 0.35; 0.05 0.15]
    model_a = NonorthogonalLocalizedModel(
        lattice = base_no.lattice,
        r_vectors = copy(base_no.r_vectors),
        hamiltonian_r = copy(base_no.hamiltonian_r),
        overlap_r = copy(base_no.overlap_r),
        position_r = copy(base_no.position_r),
        orbital_centers_cartesian = copy(centers),
    )
    h_b = copy(model_a.hamiltonian_r) .* 1.4
    r0_idx = findfirst(j -> all(iszero, view(model_a.r_vectors, :, j)), 1:model_a.num_r_vectors)
    h_b[:, :, r0_idx] .+= ComplexF64[0.35 0.12im; -0.12im -0.20]
    model_b = NonorthogonalLocalizedModel(
        lattice = model_a.lattice,
        r_vectors = copy(model_a.r_vectors),
        hamiltonian_r = h_b,
        overlap_r = copy(model_a.overlap_r),
        position_r = copy(model_a.position_r),
        orbital_centers_cartesian = copy(centers),
    )
    k1 = [0.125, 0.25, 0.0]
    k2 = [0.375, 0.125, 0.0]
    dk = KPointOffset((1, 0, 0), 8)
    k_off = k1 .+ [0.125, 0.0, 0.0]

    # P0-02: Nonorthogonal rebind A -> B at same k (center & offset slots, Conv I & II)
    for conv in (WannierNLQG.Core.CONVENTION_I, WannierNLQG.Core.CONVENTION_II)
        req = MatrixElementRequest(
            HAMILTONIAN_DERIVATIVES,
            BERRY_CONNECTION,
            WANNIER_CURVATURE,
            INTERNAL_CONNECTION_DERIVATIVES;
            denominator_regularization = 1e-3,
        )
        plan = compile_matrix_plan(
            req;
            source_gauge_required = false,
            wannier_center_convention = conv,
        )
        ws = MatrixElementWorkspace(model_a, plan)
        compute_kpoint!(ws, model_a, k1)
        e_a = copy(ws.data.spectrum.energies)

        prepare_real_space!(ws, model_b)
        @test ws.data.computed_mask == UInt64(0)
        compute_kpoint!(ws, model_b, k1)
        ws_fresh_b = MatrixElementWorkspace(model_b, plan)
        compute_kpoint!(ws_fresh_b, model_b, k1)
        @test ws.data.spectrum.energies != e_a
        @test ws.data.spectrum.energies == ws_fresh_b.data.spectrum.energies
        @test ws.data.berry_connection ≈ ws_fresh_b.data.berry_connection atol = 1e-13
        @test ws.data.hamiltonian_curvature ≈ ws_fresh_b.data.hamiltonian_curvature atol = 1e-13

        # Multi-offset batch slot A(k_off) -> B(k_off)
        batch = KPointBatchWorkspace(model_a, plan, [KPointOffset(), dk])
        slot = matrix_data!(batch, dk)
        compute_kpoint!(slot, batch.matrix_elements, model_a, k_off)
        e_off_a = copy(slot.spectrum.energies)
        prepare_real_space!(batch.matrix_elements, model_b)
        compute_kpoint!(slot, batch.matrix_elements, model_b, k_off)
        ws_off_b = MatrixElementWorkspace(model_b, plan)
        compute_kpoint!(ws_off_b, model_b, k_off)
        @test slot.spectrum.energies != e_off_a
        @test slot.spectrum.energies == ws_off_b.data.spectrum.energies
        @test slot.berry_connection ≈ ws_off_b.data.berry_connection atol = 1e-13
    end

    # P0-03: Incompatible nonorthogonal rebinds throw before mutating state
    req_d = MatrixElementRequest(HAMILTONIAN_DERIVATIVES; denominator_regularization = 1e-3)
    plan_d = compile_matrix_plan(req_d; source_gauge_required = false)
    ws_spinless = MatrixElementWorkspace(model_a, plan_d)
    compute_kpoint!(ws_spinless, model_a, k1)
    saved_bind = ws_spinless.preparation_binding
    saved_e = copy(ws_spinless.data.spectrum.energies)

    # Incompatible spin_representation (:spinless -> :collinear)
    h_col = zeros(ComplexF64, 2, 2, model_a.num_r_vectors)
    s_col = zeros(ComplexF64, 2, 2, model_a.num_r_vectors)
    r_col = zeros(ComplexF64, 2, 2, 3, model_a.num_r_vectors)
    for r in 1:model_a.num_r_vectors
        h_col[1, 1, r] = model_a.hamiltonian_r[1, 1, r]
        h_col[2, 2, r] = model_a.hamiltonian_r[2, 2, r]
        s_col[1, 1, r] = model_a.overlap_r[1, 1, r]
        s_col[2, 2, r] = model_a.overlap_r[1, 1, r]
        for a in 1:3
            r_col[1, 1, a, r] = model_a.position_r[1, 1, a, r]
            r_col[2, 2, a, r] = model_a.position_r[1, 1, a, r]
        end
    end
    model_col = NonorthogonalLocalizedModel(
        lattice = model_a.lattice,
        r_vectors = copy(model_a.r_vectors),
        hamiltonian_r = h_col,
        overlap_r = s_col,
        position_r = r_col,
        spin_representation = :collinear,
        spin_ordering = :blocked,
    )
    @test_throws ArgumentError prepare_real_space!(ws_spinless, model_col)
    @test ws_spinless.prepared && ws_spinless.preparation_binding == saved_bind

    # Incompatible position_r presence (has_pos=true -> has_pos=false)
    model_nopos = NonorthogonalLocalizedModel(
        lattice = model_a.lattice,
        r_vectors = copy(model_a.r_vectors),
        hamiltonian_r = copy(model_a.hamiltonian_r),
        overlap_r = copy(model_a.overlap_r),
        position_r = nothing,
    )
    @test_throws ArgumentError prepare_real_space!(ws_spinless, model_nopos)
    @test ws_spinless.prepared && ws_spinless.preparation_binding == saved_bind
    compute_kpoint!(ws_spinless, model_a, k1)
    @test ws_spinless.data.spectrum.energies == saved_e

    # P0-04: Direct(k1) -> Mixed(k2) -> Direct(k1) isolation (Conv I & II + mid-extraction error)
    for conv in (WannierNLQG.Core.CONVENTION_I, WannierNLQG.Core.CONVENTION_II)
        req_m = MatrixElementRequest(
            HAMILTONIAN_DERIVATIVES,
            BERRY_CONNECTION,
            WANNIER_CURVATURE;
            denominator_regularization = 1e-3,
        )
        plan_m = compile_matrix_plan(
            req_m;
            source_gauge_required = false,
            wannier_center_convention = conv,
        )
        ws_rt = MatrixElementWorkspace(model_a, plan_m)
        ws_ref = MatrixElementWorkspace(model_a, plan_m)
        ref1 = compute_kpoint!(ws_ref, model_a, k1)
        ref_e1 = copy(ref1.spectrum.energies)
        ref_b1 = copy(ref1.berry_connection)
        ref_c1 = copy(ref1.hamiltonian_curvature)

        compute_kpoint!(ws_rt, model_a, k1)
        grid, _ = WannierNLQG.MatrixElements.mixed_fourier_grid(
            model_a,
            (8, 8, 1);
            nkdiv = (2, 2, 1),
            nkfft = (4, 4, 1),
        )
        WannierNLQG.MatrixElements.enable_mixed_fourier!(ws_rt, model_a, grid)
        try
            compute_kpoint!(ws_rt, model_a, k2)
            # Off-grid call errors mid-path; Direct cache must stay invalidated
            @test_throws ArgumentError compute_kpoint!(ws_rt, model_a, [0.13, 0.27, 0.0])
        finally
            WannierNLQG.MatrixElements.disable_mixed_fourier!(ws_rt)
        end
        got1 = compute_kpoint!(ws_rt, model_a, k1)
        @test got1.spectrum.energies == ref_e1
        @test got1.berry_connection ≈ ref_b1 atol = 1e-13
        @test got1.hamiltonian_curvature ≈ ref_c1 atol = 1e-13
    end

    # P1-01: 1st-order vs explicit 2nd-order capability bits, optical_position_vertices guard, Hessian diag
    req_first = MatrixElementRequest(
        HAMILTONIAN_DERIVATIVES,
        BERRY_CONNECTION,
        WANNIER_CURVATURE;
        denominator_regularization = 1e-3,
    )
    plan_first = compile_matrix_plan(req_first; source_gauge_required = false)
    ws_first = MatrixElementWorkspace(model_a, plan_first)
    d_first = compute_kpoint!(ws_first, model_a, k1)
    @test !WannierNLQG.MatrixElements._has_capability(
        d_first.computed_mask,
        INTERNAL_CONNECTION_DERIVATIVES,
    )
    @test_throws ArgumentError optical_position_vertices(d_first, 0.02, false)
    diag_first = nonorthogonal_metric_diagnostics(ws_first; scope = :point)
    @test diag_first.scalar_geometry.energy_hessian_antisymmetry_ev_angstrom2 === nothing
    mesh_first = nonorthogonal_metric_diagnostics(ws_first; scope = :workspace).measurements
    @test !haskey(mesh_first, :energy_hessian_antisymmetry_ev_angstrom2)

    req_second = MatrixElementRequest(
        HAMILTONIAN_DERIVATIVES,
        BERRY_CONNECTION,
        WANNIER_CURVATURE,
        INTERNAL_CONNECTION_DERIVATIVES;
        denominator_regularization = 1e-3,
    )
    plan_second = compile_matrix_plan(req_second; source_gauge_required = false)
    ws_second = MatrixElementWorkspace(model_a, plan_second)
    d_second = compute_kpoint!(ws_second, model_a, k1)
    @test WannierNLQG.MatrixElements._has_capability(
        d_second.computed_mask,
        INTERNAL_CONNECTION_DERIVATIVES,
    )
    v_second = optical_position_vertices(d_second, 0.02, false)
    @test all(isfinite, v_second[3]) && maximum(abs, v_second[3]) > 0
    diag_second = nonorthogonal_metric_diagnostics(ws_second; scope = :point)
    @test diag_second.scalar_geometry.energy_hessian_antisymmetry_ev_angstrom2 isa Float64

    # P2-01: Independent non-mirrored (a, b) vs (b, a) ambient curvature antisymmetry verification
    mats = nonorthogonal_operator_matrices(model_a, k1; convention = WannierNLQG.Core.CONVENTION_II)
    S_mat = Matrix(Hermitian(mats.overlap, :U))
    beta_ref =
        [S_mat \ (mats.position[:, :, a] .+ im .* mats.overlap_derivatives[:, :, a]) for a in 1:3]
    dbeta_ref = [
        S_mat \ (
            (
                mats.position_derivatives[:, :, a, b] .+
                im .* mats.overlap_second_derivatives[:, :, a, b]
            ) .- mats.overlap_derivatives[:, :, b] * beta_ref[a]
        ) for a in 1:3, b in 1:3
    ]
    c_vecs = d_first.spectrum.eigenvectors
    curv_ws = WannierNLQG.MatrixElements._nonorthogonal_ambient_curvature(mats, c_vecs)
    for a in 1:3, b in 1:3
        omega_ab_lower =
            S_mat * (
                dbeta_ref[b, a] - dbeta_ref[a, b] -
                im * (beta_ref[a] * beta_ref[b] - beta_ref[b] * beta_ref[a])
            )
        omega_ba_lower =
            S_mat * (
                dbeta_ref[a, b] - dbeta_ref[b, a] -
                im * (beta_ref[b] * beta_ref[a] - beta_ref[a] * beta_ref[b])
            )
        omega_ab = c_vecs' * omega_ab_lower * c_vecs
        omega_ba = c_vecs' * omega_ba_lower * c_vecs
        @test maximum(abs, omega_ab .+ omega_ba) <= 1e-13
        @test maximum(abs, omega_ab .- curv_ws.band[:, :, a, b]) <= 1e-13
    end

    # Commit 1.5c:
    # 1. Invalid kpoint in compute_spectrum! must throw before prepare_real_space! switches binding
    ws_invalid_k = MatrixElementWorkspace(model_a, plan_first)
    compute_kpoint!(ws_invalid_k, model_a, k1)
    saved_no_binding = ws_invalid_k.preparation_binding
    saved_no_spec_binding = ws_invalid_k.data.spectrum_binding
    saved_no_energies = copy(ws_invalid_k.data.spectrum.energies)
    @test_throws ArgumentError compute_spectrum!(ws_invalid_k, model_b, [NaN, 0.0, 0.0])
    @test_throws ArgumentError compute_spectrum!(ws_invalid_k, model_b, [0.1, 0.2, 0.3, 0.4])
    # Commit 1.5d (§3.4 P0-03): compute_checked_spectrum! & _nonorthogonal_direct_operators! also reject invalid k before prepare_real_space!
    @test_throws ArgumentError WannierNLQG.MatrixElements.compute_checked_spectrum!(
        ws_invalid_k,
        model_b,
        [NaN, 0.0, 0.0];
        hermiticity_tolerance = 1e-6,
    )
    @test_throws ArgumentError WannierNLQG.MatrixElements.compute_checked_spectrum!(
        ws_invalid_k,
        model_b,
        [0.1, 0.2, 0.3, 0.4];
        hermiticity_tolerance = 1e-6,
    )
    @test_throws ArgumentError WannierNLQG.MatrixElements._nonorthogonal_direct_operators!(
        ws_invalid_k,
        model_b,
        [NaN, 0.0, 0.0];
        full = false,
    )
    @test_throws ArgumentError WannierNLQG.MatrixElements._nonorthogonal_direct_operators!(
        ws_invalid_k,
        model_b,
        [0.1, 0.2, 0.3, 0.4];
        full = true,
    )
    @test ws_invalid_k.preparation_binding == saved_no_binding
    @test ws_invalid_k.data.spectrum_binding == saved_no_spec_binding
    @test ws_invalid_k.data.spectrum.energies == saved_no_energies

    # 2. Direct(off-grid k) -> enable_mixed_fourier! -> compute_spectrum!(off-grid k) must reject off-grid k
    k_offgrid = [0.13, 0.27, 0.0]
    ws_backend = MatrixElementWorkspace(model_a, plan_first)
    compute_spectrum!(ws_backend, model_a, k_offgrid)
    grid_b, _ = WannierNLQG.MatrixElements.mixed_fourier_grid(
        model_a,
        (8, 8, 1);
        nkdiv = (2, 2, 1),
        nkfft = (4, 4, 1),
    )
    WannierNLQG.MatrixElements.enable_mixed_fourier!(ws_backend, model_a, grid_b)
    try
        @test_throws ErrorException compute_remaining!(ws_backend, model_a)
        @test_throws ArgumentError compute_spectrum!(ws_backend, model_a, k_offgrid)
    finally
        WannierNLQG.MatrixElements.disable_mixed_fourier!(ws_backend)
    end

    # 3. Direct 2nd-order consumers (SHG one-band & shift current) reject 1st-order slot;
    #    ICD-only plan without BERRY/GAUGE & compute_kpoint! eta=0 override are rejected by optical_position_vertices.
    shg_out = zeros(ComplexF64, 1, 1, 7, 2)
    @test_throws ArgumentError WannierNLQG.Responses.second_harmonic_one_band!(
        shg_out,
        d_first,
        [0.5],
        [(1, 1, 1)],
        nothing;
        fermi_energy = d_first.spectrum.energies[1],
        temperature = 300.0,
        low_frequency_broadening = 0.05,
        gaussian = true,
        eta = 1e-3,
        degeneracy_threshold = 1e-4,
    )
    sc_kernel = zeros(ComplexF64, 1, 1, 3, 3, 3)
    sc_gen_buf = zeros(ComplexF64, model_a.num_orbitals, model_a.num_orbitals, 3, 3)
    @test_throws ArgumentError WannierNLQG.Responses.compute_conventional_shift_current_kernel!(
        sc_kernel,
        sc_gen_buf,
        d_first,
        Int64(1),
        Int64(model_a.num_orbitals),
        Int64(model_a.num_orbitals),
        Int64(3),
    )

    plan_icd_only = compile_matrix_plan(
        MatrixElementRequest(INTERNAL_CONNECTION_DERIVATIVES; denominator_regularization = 1e-3);
        source_gauge_required = false,
    )
    ws_icd_only = MatrixElementWorkspace(model_a, plan_icd_only)
    d_icd_only = compute_kpoint!(ws_icd_only, model_a, k1)
    @test_throws ArgumentError optical_position_vertices(d_icd_only, 0.02, false)

    ws_zero_eta = MatrixElementWorkspace(model_a, plan_second)
    d_zero_eta = compute_kpoint!(ws_zero_eta, model_a, k1; denominator_regularization = 0.0)
    @test_throws ArgumentError optical_position_vertices(d_zero_eta, 0.02, false)
end
