module NativeModelSymmetryFormat1Tests

using WannierNLQG, LinearAlgebra, Random, Test, JSON3, SHA, Printf

include(joinpath(@__DIR__, "support", "NativeModelSymmetryTestSupport.jl"))
using .NativeModelSymmetryTestSupport:
    _build_mm2prime_test_model,
    _build_pt_afm_test_model,
    _build_centrosym_nonmag_test_model,
    _read_dat_matrix,
    _read_sym_summary

const R = WannierNLQG.Runtime
const RR = WannierNLQG.WannierNLQGResponses.Runtime
const C = WannierNLQG.Core
const ROOT = dirname(dirname(pathof(WannierNLQG)))

struct _FaultInjectH3 <: AbstractArray{ComplexF64, 3}
    data::Array{ComplexF64, 3}
    countdown::Base.RefValue{Int}
    exc::Exception
end
Base.IndexStyle(::Type{_FaultInjectH3}) = IndexLinear()
Base.size(a::_FaultInjectH3) = size(a.data)
function Base.getindex(a::_FaultInjectH3, i::Int)
    if a.countdown[] <= 0
        throw(a.exc)
    end
    a.countdown[] -= 1
    return a.data[i]
end

@testset "Phase 2.5f-1 / 2.5g-1 Format-1 BCDC/BCQC (m'm'2), exception propagation, real-space derivative bounds, and P0-01 admission" begin
    C = WannierNLQG.Core
    RR = WannierNLQG.WannierNLQGResponses.Runtime
    p25f_root = mktempdir()

    _read_dat_25f(path) = begin
        rows = Vector{Vector{Float64}}()
        for line in eachline(path)
            s = strip(line)
            (isempty(s) || startswith(s, "#")) && continue
            push!(rows, parse.(Float64, split(s)))
        end
        reduce(vcat, (permutedims(r) for r in rows))
    end
    _read_summary_25f(res) = begin
        rr = isempty(res.task_results) ? res : only(res.task_results)
        JSON3.read(
            read(joinpath(rr.run_dir, "response_symmetry_summary.json"), String),
            Dict{String, Any},
        )
    end
    _p25f_geometry(n_orb::Int) = Dict(
        "wannier_center_policy" => "keep_input",
        "real_space_replica_policy" => "input",
        "production_eligible" => false,
        "minimum_distance_materialized" => false,
        "mp_grid" => [2, 2, 2],
        "wannier_center_tolerance" => 1.0e-8,
        "wigner_seitz_tolerance" => 1.0e-5,
        "wigner_seitz_search_size" => 3,
        "raw_wannier_centers_cartesian" => zeros(Float64, n_orb, 3),
        "raw_wannier_centers_fractional" => zeros(Float64, n_orb, 3),
        "final_wannier_centers_cartesian" => zeros(Float64, n_orb, 3),
        "final_wannier_centers_fractional" => zeros(Float64, n_orb, 3),
        "center_alignment_lattice_shifts" => zeros(Int, n_orb, 3),
        "replica_mapping_reference" => "INPUT_SUPPORT_UNMATERIALIZED",
    )
    _sha256_file_25f(p) =
        open(p, "r") do io
            bytes2hex(SHA.sha256(io))
        end
    _mat_rows_25f(m) = [[m[i, j] for j in axes(m, 2)] for i in axes(m, 1)]
    _make_f1_op(rf::Matrix{Int}, anti::Bool) = Dict(
        "rotation_fractional" => _mat_rows_25f(rf),
        "translation_fractional" => [0.0, 0.0, 0.0],
        "rotation_cartesian" => _mat_rows_25f(Float64.(rf)),
        "antiunitary" => anti,
    )
    _make_rep_op(
        rf::Matrix{Int},
        anti::Bool,
        dmat::Matrix{ComplexF64};
        shifts::Matrix{Int} = zeros(Int, 3, size(dmat, 1)),
    ) = begin
        ents = Any[]
        for c in axes(dmat, 2), r in axes(dmat, 1)
            v = dmat[r, c]
            abs(v) > 1.0e-14 && push!(ents, [r, c, real(v), imag(v)])
        end
        Dict(
            "rotation_fractional" => _mat_rows_25f(rf),
            "translation_fractional" => [0.0, 0.0, 0.0],
            "antiunitary" => anti,
            "wannier_shifts" => _mat_rows_25f(shifts),
            "entries" => ents,
        )
    end
    _write_f1_25f(
        path::String,
        model_sha::String,
        ops;
        rep = nothing,
        status::String = "PASS",
        residual::Union{Nothing, Float64} = 0.0,
        tol::Float64 = 1.0e-8,
        atom_pass::Bool = true,
    ) = begin
        cov = Dict{String, Any}("status" => status, "tolerance" => tol)
        residual !== nothing && (cov["maximum_relative_residual"] = residual)
        sym = Dict{String, Any}(
            "point_group_operations" => ops,
            "checks" => Dict(
                "identity" => true,
                "inverse" => true,
                "closure" => true,
                "atom_mapping" => Dict("pass" => atom_pass),
            ),
        )
        rep !== nothing && (sym["wannier_representation"] = rep)
        payload = Dict{String, Any}(
            "schema" => "wanniernlqg.response-symmetry/1.0",
            "provenance" => Dict(
                "model" => Dict("sha256" => model_sha),
                "structure" => Dict("sha256" => model_sha),
            ),
            "symmetry" => sym,
            "qualification" => Dict("integrand_covariance" => cov),
        )
        open(path, "w") do io
            JSON3.pretty(io, payload)
        end
        path
    end
    _assert_exact_dat_match(res_a, res_b) = begin
        fa_list = sort(filter(p -> endswith(p, ".dat"), res_a.outputs))
        fb_list = sort(filter(p -> endswith(p, ".dat"), res_b.outputs))
        @test length(fa_list) == length(fb_list) && !isempty(fa_list)
        for (fa, fb) in zip(fa_list, fb_list)
            @test basename(fa) == basename(fb)
            @test maximum(abs, _read_dat_25f(fa) .- _read_dat_25f(fb)) == 0.0
        end
    end

    # --- 1. New P0 (Phase 2.5g-1): External Format-1 BCDC & BCQC positive cases under 4-op magnetic group m'm'2 ---
    # Exact same 4-op magnetic point group m'm'2 = {E, C_{2z}, M_x T, M_y T} and 4-orbital model as Studio Class B!
    lat_bm = Matrix{Float64}(I, 3, 3) * 3.0
    r_list_bm = [(0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    nr_bm = length(r_list_bm)
    rv_bm = zeros(Int, 3, nr_bm)
    rmap_bm = Dict{NTuple{3, Int}, Int}()
    for (idx, rv3) in enumerate(r_list_bm)
        rv_bm[:, idx] .= collect(rv3)
        rmap_bm[rv3] = idx
    end
    rng_bm = MersenneTwister(20261210)
    h_raw_bm = zeros(ComplexF64, 4, 4, nr_bm)
    h_raw_bm[:, :, 1] =
        Diagonal([-1.7, -0.5, 0.6, 1.8]) + 0.15 * (randn(rng_bm, 4, 4) + im * randn(rng_bm, 4, 4))
    h_raw_bm[:, :, 1] = 0.5 * (h_raw_bm[:, :, 1] + h_raw_bm[:, :, 1]')
    for idx in 2:2:nr_bm
        blk = 0.19 * (randn(rng_bm, 4, 4) + im * randn(rng_bm, 4, 4))
        h_raw_bm[:, :, idx] .= blk
        h_raw_bm[:, :, idx + 1] .= blk'
    end
    rf_id = Matrix{Int}(I, 3, 3)
    d_id = Matrix{ComplexF64}(I, 2, 2)
    rf_c2z = Matrix(Diagonal(Int[-1, -1, 1]))
    rf_mx = Matrix(Diagonal(Int[-1, 1, 1]))
    rf_my = Matrix(Diagonal(Int[1, -1, 1]))
    u_id4 = Matrix{ComplexF64}(I, 4, 4)
    u_c2z4 = Matrix{ComplexF64}(Diagonal(ComplexF64[1, -1, 1, -1]))
    u_mx4 = Matrix{ComplexF64}(Diagonal(ComplexF64[1, 1, -1, -1]))
    u_my4 = u_mx4 * u_c2z4
    mm2p_ops_raw =
        ((rf_id, false, u_id4), (rf_c2z, false, u_c2z4), (rf_mx, true, u_mx4), (rf_my, true, u_my4))
    h_bm = zeros(ComplexF64, 4, 4, nr_bm)
    for (idx, rv3) in enumerate(r_list_bm)
        acc = zeros(ComplexF64, 4, 4)
        for (Rm, anti, Um) in mm2p_ops_raw
            rv_src = Tuple(Int.(Rm' * collect(rv3)))
            acc .+=
                anti ? (Um * conj.(h_raw_bm[:, :, rmap_bm[rv_src]]) * Um') :
                (Um * h_raw_bm[:, :, rmap_bm[rv_src]] * Um')
        end
        h_bm[:, :, idx] .= acc ./ length(mm2p_ops_raw)
    end
    for (idx, (rx, ry, rz)) in enumerate(r_list_bm)
        neg_idx = rmap_bm[(-rx, -ry, -rz)]
        if idx == neg_idx
            h_bm[:, :, idx] = 0.5 .* (h_bm[:, :, idx] .+ h_bm[:, :, idx]')
        elseif idx < neg_idx
            avg = 0.5 .* (h_bm[:, :, idx] .+ h_bm[:, :, neg_idx]')
            h_bm[:, :, idx] = avg
            h_bm[:, :, neg_idx] = avg'
        end
    end
    r_bm = zeros(ComplexF64, 4, 4, 3, nr_bm)
    h5_bm = joinpath(p25f_root, "f1_mm2p_bm.h5")
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_bm,
        lat_bm,
        ones(Int, nr_bm),
        Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_bm,
                h_bm,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_bm,
                r_bm,
            ),
        );
        geometry = _p25f_geometry(4),
    )
    bm_sha = _sha256_file_25f(h5_bm)
    bm_rep = Dict(
        "format" => "sparse_triplets_v1",
        "num_orbitals" => 4,
        "operations" => [_make_rep_op(Rm, anti, Um) for (Rm, anti, Um) in mm2p_ops_raw],
    )
    bm_art = _write_f1_25f(
        joinpath(p25f_root, "f1_mm2p_bm_sym.json"),
        bm_sha,
        [_make_f1_op(Rm, anti) for (Rm, anti, _) in mm2p_ops_raw];
        rep = bm_rep,
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
    )
    # Build standalone linear-algebra allowed/forbidden masks from {E, C_{2z}, M_x T, M_y T} (ZERO calls to RSP.response_symmetry_*!)
    _indep_kron_bm(R::AbstractMatrix{Float64}, rank::Int) = begin
        M = Matrix{Float64}(R)
        for _ in 2:rank
            M = kron(M, R)
        end
        M
    end
    _indep_perm_bm(tups, perm_fn) = begin
        idx = Dict(t => i for (i, t) in enumerate(tups))
        P = zeros(Float64, length(tups), length(tups))
        for (i, t) in enumerate(tups)
            P[i, idx[perm_fn(t)]] = 1.0
        end
        P
    end
    _indep_forb_bm(P::Matrix{Float64}) = [maximum(abs, @view P[i, :]) < 1.0e-9 for i in axes(P, 1)]
    _indep_bm_masks(rank::Int) = begin
        tups = [Tuple(reverse(Tuple(idx))) for idx in CartesianIndices(ntuple(_ -> 3, rank))]
        tidx = Dict(t => i for (i, t) in enumerate(tups))
        dim = length(tups)
        Id = Matrix{Float64}(I, dim, dim)
        if rank == 3
            S_mom = 0.5 .* (Id .- _indep_perm_bm(tups, t -> (t[2], t[1], t[3])))
            P_mom = zeros(Float64, dim, dim)
            for (Rm, _, _) in mm2p_ops_raw
                P_mom .+= S_mom * _indep_kron_bm(Float64.(Rm), 3) * S_mom
            end
            P_mom ./= length(mm2p_ops_raw)
            L_cond = zeros(Float64, dim, dim)
            for (row, (b, c, a)) in enumerate(tups)
                L_cond[row, tidx[(a, b, c)]] += 1.0
                L_cond[row, tidx[(a, c, b)]] += 1.0
            end
        else
            S12m = 0.5 .* (Id .- _indep_perm_bm(tups, t -> (t[2], t[1], t[3], t[4])))
            S34p = 0.5 .* (Id .+ _indep_perm_bm(tups, t -> (t[1], t[2], t[4], t[3])))
            S_mom = S12m * S34p
            P_mom = zeros(Float64, dim, dim)
            for (Rm, anti, _) in mm2p_ops_raw
                eta = anti ? -1.0 : 1.0
                P_mom .+= S_mom * (eta .* _indep_kron_bm(Float64.(Rm), 4)) * S_mom
            end
            P_mom ./= length(mm2p_ops_raw)
            L_cond = zeros(Float64, dim, dim)
            for (row, (b, c, d, a)) in enumerate(tups)
                L_cond[row, tidx[(a, b, c, d)]] += 1.0
                L_cond[row, tidx[(a, c, b, d)]] += 1.0
                L_cond[row, tidx[(a, d, b, c)]] += 1.0
            end
        end
        fm = _indep_forb_bm(P_mom)
        fc = _indep_forb_bm(L_cond * P_mom)
        return (
            mom_forb = Set{NTuple{rank, Int}}(tups[i] for i in 1:dim if fm[i]),
            cond_forb = Set{NTuple{rank, Int}}(tups[i] for i in 1:dim if fc[i]),
        )
    end
    _read_raw_tokens_bm(path::AbstractString) = [
        String.(split(strip(l))) for
        l in eachline(path) if !isempty(strip(l)) && !startswith(strip(l), "#")
    ]
    fmt16_bm = Printf.Format("%.16e")
    exp_mu_tok = Printf.format(fmt16_bm, -0.25)
    exp_temp_tok = Printf.format(fmt16_bm, 300.0)
    exp_tau_tok = Printf.format(fmt16_bm, 10.0)
    total_bm_allowed = 0
    total_bm_forbidden = 0

    for (
        qty_str,
        qty_sym,
        rank_bm,
        exp_m_shape,
        exp_c_shape,
        exp_m_unit,
        exp_c_unit,
        exp_m_ord,
        exp_c_ord,
        exp_m_hdr,
        exp_c_hdr,
        min_m_nz,
        min_c_nz,
        exp_m_allow,
        exp_m_forb,
        exp_c_allow,
        exp_c_forb,
        floor_m,
        ref_m,
        floor_c,
        ref_c,
    ) in (
        (
            "BCDC",
            :berry_curvature_dipole_conductivity,
            3,
            (27, 6),
            (27, 7),
            "# unit=dimensionless",
            "# unit=A/V^2",
            "# tensor_order=D[a,b;c]",
            "# tensor_order=sigma[b,c;a]",
            "# columns: mu_eV temperature_K a b c moment",
            "# columns: mu_eV temperature_K relaxation_time_fs b c a conductivity",
            1.0e-9,
            1.0e-9,
            4,
            23,
            6,
            21,
            1.0e-14,
            1.0e-3,
            1.0e-17,
            1.0e-5,
        ),
        (
            "BCQC",
            :berry_curvature_quadrupole_conductivity,
            4,
            (81, 7),
            (81, 8),
            "# unit=Angstrom",
            "# unit=A*m/V^3",
            "# tensor_order=Q[a,b;c,d]",
            "# tensor_order=sigma[b,c,d;a]",
            "# columns: mu_eV temperature_K a b c d moment",
            "# columns: mu_eV temperature_K relaxation_time_fs b c d a conductivity",
            1.0e-9,
            1.0e-14,
            14,
            67,
            20,
            61,
            1.0e-14,
            1.0e-3,
            1.0e-20,
            1.0e-10,
        ),
    )
        bm_masks = _indep_bm_masks(rank_bm)
        @test length(bm_masks.mom_forb) == exp_m_forb
        @test 3^rank_bm - length(bm_masks.mom_forb) == exp_m_allow
        @test length(bm_masks.cond_forb) == exp_c_forb
        @test 3^rank_bm - length(bm_masks.cond_forb) == exp_c_allow
        bm_spec = [
            TaskSpec(
                id = "f1_" * lowercase(qty_str),
                quantity = qty_str,
                method = "Conventional",
                physics = BerryMultipoleParameters(
                    fermi_energies = [-0.25],
                    temperature = 300.0,
                    relaxation_time_fs = 10.0,
                    integral_form = :fermi_sea,
                ),
                numerics = Numerics(derivative_backend = :analytic, degeneracy_threshold = 1.0e-4),
                observable = FullTensor(),
            ),
        ]
        res_full_bm = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_bm),
                sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
                tasks = bm_spec,
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = mktempdir(),
                    system_name = "Model",
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        res_red_bm = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_bm),
                sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
                tasks = bm_spec,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = bm_art,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    system_name = "Model",
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        s_bm = _read_summary_25f(res_red_bm)
        @test !s_bm["explanation_only"]
        @test s_bm["numerical_tensor_projection_applied"] === true
        @test s_bm["k_mesh"]["full_kpoint_count"] == 64
        @test s_bm["k_mesh"]["representative_count"] == 28
        full_dats = sort(filter(p -> endswith(p, ".dat"), res_full_bm.outputs))
        red_dats = sort(filter(p -> endswith(p, ".dat"), res_red_bm.outputs))
        @test length(full_dats) == 2 && length(red_dats) == 2
        stem_exp = "Model_" * lowercase(qty_str)
        @test basename.(red_dats) == [stem_exp * "_conductivity.dat", stem_exp * "_moments.dat"]
        @test basename.(full_dats) == basename.(red_dats)
        for (
            is_cond,
            fa,
            fb,
            exp_sh,
            exp_u,
            exp_ord,
            exp_h,
            min_nz,
            fset,
            exp_allow_cnt,
            exp_forb_cnt,
            abs_fl,
            ref_sc,
        ) in (
            (
                true,
                full_dats[1],
                red_dats[1],
                exp_c_shape,
                exp_c_unit,
                exp_c_ord,
                exp_c_hdr,
                min_c_nz,
                bm_masks.cond_forb,
                exp_c_allow,
                exp_c_forb,
                floor_c,
                ref_c,
            ),
            (
                false,
                full_dats[2],
                red_dats[2],
                exp_m_shape,
                exp_m_unit,
                exp_m_ord,
                exp_m_hdr,
                min_m_nz,
                bm_masks.mom_forb,
                exp_m_allow,
                exp_m_forb,
                floor_m,
                ref_m,
            ),
        )
            ha = [strip(l) for l in eachline(fa) if startswith(strip(l), "#")]
            hb = [strip(l) for l in eachline(fb) if startswith(strip(l), "#")]
            @test count(==(exp_u), ha) == 1 && count(==(exp_u), hb) == 1
            @test count(==(exp_ord), ha) == 1 && count(==(exp_ord), hb) == 1
            @test count(c -> occursin(r"\bunits?=", c), ha) == 1 &&
                  count(c -> occursin(r"\bunits?=", c), hb) == 1
            @test ha[end] == exp_h && hb[end] == exp_h
            ta = _read_raw_tokens_bm(fa)
            tb = _read_raw_tokens_bm(fb)
            @test length(ta) == exp_sh[1] && length(tb) == exp_sh[1]
            @test all(r -> length(r) == exp_sh[2], ta) && all(r -> length(r) == exp_sh[2], tb)
            ma = _read_dat_25f(fa)
            mb = _read_dat_25f(fb)
            @test size(ma) == exp_sh && size(mb) == exp_sh
            @test all(isfinite, ma) && all(isfinite, mb)
            ax_start = is_cond ? 4 : 3
            exp_float_toks =
                is_cond ? (exp_mu_tok, exp_temp_tok, exp_tau_tok) : (exp_mu_tok, exp_temp_tok)
            seen_tuples = Set{NTuple{rank_bm, Int}}()
            allow_vals_full = Float64[]
            allow_vals_red = Float64[]
            forb_vals_full = Float64[]
            forb_vals_red = Float64[]
            for r_i in 1:exp_sh[1]
                for (fc_i, exp_ftok) in enumerate(exp_float_toks)
                    @test ta[r_i][fc_i] == exp_ftok && tb[r_i][fc_i] == exp_ftok
                end
                int_vals = Vector{Int}(undef, rank_bm)
                for k_i in 1:rank_bm
                    tok_a = ta[r_i][ax_start + k_i - 1]
                    tok_b = tb[r_i][ax_start + k_i - 1]
                    va_i = tryparse(Int, tok_a)
                    vb_i = tryparse(Int, tok_b)
                    @test va_i !== nothing &&
                          vb_i !== nothing &&
                          va_i == vb_i &&
                          tok_a == tok_b &&
                          (1 <= va_i <= 3)
                    int_vals[k_i] = va_i
                end
                key_t = Tuple(int_vals)
                push!(seen_tuples, key_t)
                vf = ma[r_i, end]
                vr = mb[r_i, end]
                if key_t in fset
                    push!(forb_vals_full, vf)
                    push!(forb_vals_red, vr)
                else
                    push!(allow_vals_full, vf)
                    push!(allow_vals_red, vr)
                end
            end
            @test length(seen_tuples) == exp_sh[1]
            @test length(allow_vals_full) == exp_allow_cnt
            @test length(forb_vals_full) == exp_forb_cnt
            total_bm_allowed += length(allow_vals_full)
            total_bm_forbidden += length(forb_vals_full)
            max_allow_sig = maximum(abs, allow_vals_full)
            @test max_allow_sig > min_nz
            # Every independently classified forbidden slot MUST be IEEE-exact 0.0 on reduced arm and within full-mesh leakage bound!
            full_leak_limit = 100.0 * abs_fl + 1.0e-10 * max(max_allow_sig, ref_sc)
            for (vf, vr) in zip(forb_vals_full, forb_vals_red)
                @test vr === 0.0
                @test abs(vf) <= full_leak_limit
            end
            # Every independently classified allowed slot MUST satisfy the per-slot mixed gate!
            for (vf, vr) in zip(allow_vals_full, allow_vals_red)
                @test abs(vr - vf) <= abs_fl + 1.0e-10 * max(abs(vf), abs(vr))
            end
        end
    end
    @test total_bm_allowed == 44 && total_bm_forbidden == 172

    # --- 2. New P1 (Phase 2.5g-1 / 2.5h-1): Source-thrown ScientificDomainDegeneracyError + end-to-end public-entry exception type preservation ---
    ME_25h = WannierNLQG.MatrixElements
    @test RR._is_scientific_probe_rejection_error(
        ME_25h.ScientificDomainDegeneracyError(:THG_UNRESOLVED_DEGENERACY, "gap=0"),
    )
    @test RR._is_scientific_probe_rejection_error(
        ME_25h.ScientificDomainDegeneracyError(
            :GEOMETRY_SINGLE_BAND_SPECTRUM_NOT_ISOLATED,
            "gap=0",
        ),
    )
    @test !RR._is_scientific_probe_rejection_error(
        ArgumentError("THG_UNRESOLVED_DEGENERACY: gap=0"),
    )
    @test !RR._is_scientific_probe_rejection_error(
        ArgumentError("GEOMETRY_SINGLE_BAND_SPECTRUM_NOT_ISOLATED: gap=0"),
    )
    @test !RR._is_scientific_probe_rejection_error(MethodError(+, (1, "a")))
    @test !RR._is_scientific_probe_rejection_error(BoundsError([1], 2))
    @test !RR._is_scientific_probe_rejection_error(DimensionMismatch("bad shape"))
    @test !RR._is_scientific_probe_rejection_error(OutOfMemoryError())
    @test !RR._is_scientific_probe_rejection_error(InterruptException())
    @test !RR._is_scientific_probe_rejection_error(ArgumentError("ORBITAL_FINITE_MODEL_NOT_FLAT"))
    # Verify showerror preserves the exact legacy "CODE: message" contract.
    deg_err_sample = ME_25h.ScientificDomainDegeneracyError(
        :GEOMETRY_SINGLE_BAND_SPECTRUM_NOT_ISOLATED,
        "bands=(1,2), gap_ev=0.0, threshold_ev=0.0001",
    )
    @test sprint(showerror, deg_err_sample) ==
          "GEOMETRY_SINGLE_BAND_SPECTRUM_NOT_ISOLATED: bands=(1,2), gap_ev=0.0, threshold_ev=0.0001"

    # 2a) Real scientific degeneracy positive test (Phase 2.5h-1 §2.4):
    # 6-orbital m'm'2 model: orbitals 1..4 replicate the non-zero BCDC model; orbitals 5..6 form an exactly m'm'2-symmetric
    # pair E_{5,6}(k) = 10.0 +/- (cos(2*pi*k_x) - cos(2*pi*0.137)) that is strictly gapped (>= 0.696 eV) on the entire 4x4x4
    # uniform mesh yet has exact 0.0 gap at the off-mesh probe seed (0.137, 0.271, 0.389), genuinely triggering
    # OrthogonalBandDerivatives.geometry_isolated_spectrum_minimum_gap -> ScientificDomainDegeneracyError!
    h_bm_deg = zeros(ComplexF64, 6, 6, nr_bm)
    h_bm_deg[1:4, 1:4, :] .= h_bm
    c0_offmesh = cos(2.0 * pi * 0.137)
    h_bm_deg[5, 5, rmap_bm[(0, 0, 0)]] = 10.0 - c0_offmesh
    h_bm_deg[6, 6, rmap_bm[(0, 0, 0)]] = 10.0 + c0_offmesh
    h_bm_deg[5, 5, rmap_bm[(1, 0, 0)]] = 0.5
    h_bm_deg[5, 5, rmap_bm[(-1, 0, 0)]] = 0.5
    h_bm_deg[6, 6, rmap_bm[(1, 0, 0)]] = -0.5
    h_bm_deg[6, 6, rmap_bm[(-1, 0, 0)]] = -0.5
    r_bm_deg = zeros(ComplexF64, 6, 6, 3, nr_bm)
    h5_bm_deg = joinpath(p25f_root, "f1_mm2p_bm_deg6.h5")
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_bm_deg,
        lat_bm,
        ones(Int, nr_bm),
        Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_bm,
                h_bm_deg,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_bm,
                r_bm_deg,
            ),
        );
        geometry = _p25f_geometry(6),
    )
    bm_deg_sha = _sha256_file_25f(h5_bm_deg)
    u6_from_u4(u4) = begin
        u6 = Matrix{ComplexF64}(I, 6, 6)
        u6[1:4, 1:4] .= u4
        u6
    end
    bm_deg_rep = Dict(
        "format" => "sparse_triplets_v1",
        "num_orbitals" => 6,
        "operations" =>
            [_make_rep_op(Rm, anti, u6_from_u4(Um)) for (Rm, anti, Um) in mm2p_ops_raw],
    )
    bm_deg_art = _write_f1_25f(
        joinpath(p25f_root, "f1_mm2p_bm_deg6_sym.json"),
        bm_deg_sha,
        [_make_f1_op(Rm, anti) for (Rm, anti, _) in mm2p_ops_raw];
        rep = bm_deg_rep,
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
    )
    bcdc_deg_spec = [
        TaskSpec(
            id = "f1_bcdc_deg",
            quantity = "BCDC",
            method = "Conventional",
            physics = BerryMultipoleParameters(
                fermi_energies = [-0.25],
                temperature = 300.0,
                relaxation_time_fs = 10.0,
                integral_form = :fermi_sea,
            ),
            numerics = Numerics(derivative_backend = :analytic, degeneracy_threshold = 1.0e-4),
            observable = FullTensor(),
        ),
    ]
    res_deg_full = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_bm_deg),
            sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
            tasks = bcdc_deg_spec,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                system_name = "Model",
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    err_deg_strict = try
        WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_bm_deg),
                sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
                tasks = bcdc_deg_spec,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = bm_deg_art,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    system_name = "Model",
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        nothing
    catch e
        e
    end
    @test err_deg_strict isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_deg_strict))
    @test occursin("GEOMETRY_SINGLE_BAND_SPECTRUM_NOT_ISOLATED", sprint(showerror, err_deg_strict))
    res_deg_diag = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_bm_deg),
            sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
            tasks = bcdc_deg_spec,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = bm_deg_art,
                response_symmetry_policy = "diagnostic",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                system_name = "Model",
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    s_deg_diag = _read_summary_25f(res_deg_diag)
    @test s_deg_diag["explanation_only"] === true
    @test s_deg_diag["numerical_tensor_projection_applied"] === false
    _assert_exact_dat_match(res_deg_full, res_deg_diag)

    # 2b) Same-text plain ArgumentError negative tests on BOTH THG and BCDC/BCQC probe branches (Phase 2.5h-1 §2.4):
    # A plain ArgumentError whose message happens to contain "THG_UNRESOLVED_DEGENERACY" or
    # "GEOMETRY_SINGLE_BAND_SPECTRUM_NOT_ISOLATED" MUST NEVER be misclassified as a scientific rejection;
    # it must propagate unmodified as ArgumentError in BOTH strict and diagnostic modes via the public entry!
    for (branch_label, branch_tasks, plain_arg_msg) in (
        (
            "THG",
            [
                TaskSpec(
                    id = "inj_thg_plain_arg",
                    quantity = "THG",
                    method = "Conventional",
                    physics = THGParameters(
                        photon_energies = [0.6],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        formulation = :regrouped,
                    ),
                    numerics = Numerics(broadening = 0.08),
                    observable = FullTensor(),
                ),
            ],
            "THG_UNRESOLVED_DEGENERACY: plain_backend_error",
        ),
        (
            "BCDC",
            [
                TaskSpec(
                    id = "inj_bcdc_plain_arg",
                    quantity = "BCDC",
                    method = "Conventional",
                    physics = BerryMultipoleParameters(
                        fermi_energies = [-0.25],
                        temperature = 300.0,
                        relaxation_time_fs = 10.0,
                        integral_form = :fermi_sea,
                    ),
                    numerics = Numerics(
                        derivative_backend = :analytic,
                        degeneracy_threshold = 1.0e-4,
                    ),
                    observable = FullTensor(),
                ),
            ],
            "GEOMETRY_SINGLE_BAND_SPECTRUM_NOT_ISOLATED: plain_backend_error",
        ),
    )
        for policy_plain in ("strict", "diagnostic")
            tcfg_plain = TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_bm),
                sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
                tasks = branch_tasks,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = bm_art,
                    response_symmetry_policy = policy_plain,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            )
            ecfg_plain = only(RR.compile_task_configs(tcfg_plain))
            nspecs_plain = RR.validate_config(ecfg_plain)
            ctx_plain = RR.prepare_run_context(ecfg_plain, nspecs_plain)
            loaded_base_plain = RR.load_runtime_model_and_sources(ctx_plain, ecfg_plain)
            m_base_plain = loaded_base_plain.model
            h_copy_plain = Array(m_base_plain.hamiltonian_r)
            p_copy_plain = Array(m_base_plain.position_r)
            cd_plain = Ref(10^9)
            fh_plain = _FaultInjectH3(h_copy_plain, cd_plain, ArgumentError(plain_arg_msg))
            m_fault_plain = C.TightBindingModel(
                m_base_plain.lattice,
                m_base_plain.num_orbitals,
                m_base_plain.num_r_vectors,
                m_base_plain.r_degeneracies,
                m_base_plain.r_vectors,
                fh_plain,
                p_copy_plain;
                copy_data = false,
                _position_model = m_base_plain.position_model,
            )
            # Arm countdown to fire inside _verify_runtime_response_covariance AFTER Path A finishes reading hamiltonian_r.
            cd_plain[] = length(h_copy_plain)
            loaded_fault_plain = merge(loaded_base_plain, (; model = m_fault_plain))
            caught_plain = try
                RR.prepare_response_symmetry_execution_plan(
                    ecfg_plain,
                    ctx_plain,
                    nspecs_plain,
                    nothing;
                    loaded = loaded_fault_plain,
                )
                nothing
            catch e
                e
            end
            @test caught_plain isa ArgumentError
            @test caught_plain.msg == plain_arg_msg
        end
    end

    # Inject all 6 unexpected exception types through PUBLIC prepare_response_symmetry_execution_plan (serial mode)
    # under BOTH strict and diagnostic policies; verify exact original type is preserved (never flattened to ErrorException or swallowed)!
    for policy_inj in ("strict", "diagnostic")
        tcfg_inj = TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_bm),
            sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "inj_lor",
                    quantity = "LOR",
                    method = "Conventional",
                    physics = LinearOpticalResponseParameters(
                        photon_energies = [1.0],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        relaxation = SeparateRelaxation(
                            gamma_intra_ev = 0.08,
                            gamma_inter_ev = 0.08,
                        ),
                    ),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = bm_art,
                response_symmetry_policy = policy_inj,
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        )
        ecfg_inj = only(RR.compile_task_configs(tcfg_inj))
        nspecs_inj = RR.validate_config(ecfg_inj)
        ctx_inj = RR.prepare_run_context(ecfg_inj, nspecs_inj)
        loaded_base_inj = RR.load_runtime_model_and_sources(ctx_inj, ecfg_inj)
        m_base_inj = loaded_base_inj.model
        h_copy_inj = Array(m_base_inj.hamiltonian_r)
        p_copy_inj = Array(m_base_inj.position_r)
        for (exc_obj, exp_type) in (
            (MethodError(+, (1, "bad_probe")), MethodError),
            (BoundsError([1, 2], 9), BoundsError),
            (DimensionMismatch("injected_probe_dim"), DimensionMismatch),
            (OutOfMemoryError(), OutOfMemoryError),
            (InterruptException(), InterruptException),
            (ArgumentError("INJECTED_NON_SCIENTIFIC_ARG_ERR"), ArgumentError),
        )
            cd = Ref(10^9)
            fh = _FaultInjectH3(h_copy_inj, cd, exc_obj)
            m_fault = C.TightBindingModel(
                m_base_inj.lattice,
                m_base_inj.num_orbitals,
                m_base_inj.num_r_vectors,
                m_base_inj.r_degeneracies,
                m_base_inj.r_vectors,
                fh,
                p_copy_inj;
                copy_data = false,
                _position_model = m_base_inj.position_model,
            )
            # Arm countdown to fire right inside _verify_runtime_response_covariance AFTER Path A finishes reading hamiltonian_r!
            cd[] = length(h_copy_inj)
            loaded_fault = merge(loaded_base_inj, (; model = m_fault))
            caught_inj = try
                RR.prepare_response_symmetry_execution_plan(
                    ecfg_inj,
                    ctx_inj,
                    nspecs_inj,
                    nothing;
                    loaded = loaded_fault,
                )
                nothing
            catch e
                e
            end
            @test caught_inj isa exp_type
        end
    end

    # --- 3. P0-03: Codex exact RealSpaceTBInput eps=1e-11, N=100 3rd-order counterexample ---
    lat_1a = Matrix{Float64}(I, 3, 3) # 1 Angstrom
    N_far = 100
    eps_tiny = 1.0e-11
    A_unit = ComplexF64[0.0 1.0; 1.0 0.0]
    rv_far = Int[0 N_far -N_far 3*N_far -3*N_far; 0 0 0 0 0; 0 0 0 0 0]
    h_far = zeros(ComplexF64, 2, 2, 5)
    h_far[:, :, 1] = ComplexF64[-1.2 0.0; 0.0 1.4]
    # eps * sin^3(N * k_x) = (eps / (8i)) * (e^{3iNkx} - 3e^{iNkx} + 3e^{-iNkx} - e^{-3iNkx})
    h_far[:, :, 2] = (-3.0im * eps_tiny / 8.0) .* A_unit
    h_far[:, :, 3] = (3.0im * eps_tiny / 8.0) .* A_unit
    h_far[:, :, 4] = (1.0im * eps_tiny / 8.0) .* A_unit
    h_far[:, :, 5] = (-1.0im * eps_tiny / 8.0) .* A_unit
    far_tb = RealSpaceTBInput(
        lattice = lat_1a,
        r_vectors = rv_far,
        hamiltonian_r = h_far,
        orbital_positions = zeros(3, 2),
        position_model = :point_orbitals,
    )
    inv_ops_far = [
        PointOrbitalSymmetryOperation(rotation_fractional = rf_id, representation = d_id),
        PointOrbitalSymmetryOperation(rotation_fractional = -rf_id, representation = d_id),
    ]
    # Order-0 bound is 2e-11 <= 1e-10 (passes max_order=0 and reports exact max_order=0, NOT typemax(Int))
    cov0 = WannierNLQG.MatrixElements.validate_point_orbital_covariance(
        far_tb,
        inv_ops_far,
        Vector{Float64}[];
        max_order = 0,
        whole_domain = true,
    )
    @test cov0.status == "PASS"
    @test cov0.max_order == 0
    # Order-3 bound is 1.5e-4 >> 1e-10 (MUST fail!)
    @test_throws ArgumentError WannierNLQG.MatrixElements.validate_point_orbital_covariance(
        far_tb,
        inv_ops_far,
        Vector{Float64}[];
        max_order = 3,
        whole_domain = true,
    )
    far_art =
        write_native_response_symmetry(joinpath(p25f_root, "far_tb_inv.json"), far_tb, inv_ops_far)
    far_bcqc_task = [
        TaskSpec(
            id = "far_bcqc",
            quantity = "BCQC",
            method = "Conventional",
            physics = BerryMultipoleParameters(
                fermi_energies = [0.0],
                temperature = 0.0,
                relaxation_time_fs = 10.0,
                integral_form = :fermi_sea,
            ),
            numerics = Numerics(derivative_backend = :analytic, degeneracy_threshold = 1.0e-4),
            observable = FullTensor(),
        ),
    ]
    far_err = try
        WannierNLQG.run(
            TaskConfig(
                model = far_tb,
                sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                tasks = far_bcqc_task,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = far_art,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        nothing
    catch e
        e
    end
    @test far_err isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, far_err))
    res_far_ref = WannierNLQG.run(
        TaskConfig(
            model = far_tb,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = far_bcqc_task,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    res_far_diag = WannierNLQG.run(
        TaskConfig(
            model = far_tb,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = far_bcqc_task,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = far_art,
                response_symmetry_policy = "diagnostic",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    @test _read_summary_25f(res_far_diag)["explanation_only"] === true
    @test _read_summary_25f(res_far_diag)["numerical_tensor_projection_applied"] === false
    _assert_exact_dat_match(res_far_ref, res_far_diag)

    # --- 4. P0-01: Effective tolerance hard gate, bare Format-1 fail-closed, Codex blind-spot Fourier perturbation,
    #               symmetric-H broken-r, atom_mapping=false, missing residual (ALL strict reject + diagnostic 0.0),
    #               plus Path B sealed certificate positive & negative binding tests ---
    lor_25f = [
        TaskSpec(
            id = "p25f_lor",
            quantity = "LOR",
            method = "Conventional",
            physics = LinearOpticalResponseParameters(
                photon_energies = [1.2, 2.0],
                fermi_energy = 0.0,
                temperature = 300.0,
                relaxation = SeparateRelaxation(gamma_intra_ev = 0.1, gamma_inter_ev = 0.1),
            ),
            observable = FullTensor(),
        ),
    ]
    # 4a) Exact inversion-symmetric 2-band HDF5 model
    rv_inv = Int[0 1 -1 0 0; 0 0 0 1 -1; 0 0 0 0 0]
    h_inv_ok = zeros(ComplexF64, 2, 2, 5)
    h_inv_ok[:, :, 1] = ComplexF64[-1.0 0.25; 0.25 1.1]
    h_inv_ok[:, :, 2] = ComplexF64[0.2 0.15; 0.15 -0.2];
    h_inv_ok[:, :, 3] = h_inv_ok[:, :, 2]'
    h_inv_ok[:, :, 4] = ComplexF64[0.1 0.12; 0.12 -0.15];
    h_inv_ok[:, :, 5] = h_inv_ok[:, :, 4]'
    r_inv_ok = zeros(ComplexF64, 2, 2, 3, 5)
    h5_inv_ok = joinpath(p25f_root, "sym_inv_ok.h5")
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_inv_ok,
        lat_bm,
        ones(Int, 5),
        Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_inv,
                h_inv_ok,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_inv,
                r_inv_ok,
            ),
        );
        geometry = _p25f_geometry(2),
    )
    inv_ok_sha = _sha256_file_25f(h5_inv_ok)
    inv_ops_f1 = [_make_f1_op(rf_id, false), _make_f1_op(-rf_id, false)]
    inv_rep_f1 = Dict(
        "format" => "sparse_triplets_v1",
        "num_orbitals" => 2,
        "operations" => [_make_rep_op(rf_id, false, d_id), _make_rep_op(-rf_id, false, d_id)],
    )
    res_inv_ref = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_25f,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )

    # Subcase 4a-i: Declared PASS, residual = 0.01, tol = 100.0 even WITH valid D_g on symmetric model MUST reject!
    art_decl_exceed = _write_f1_25f(
        joinpath(p25f_root, "decl_0p01_tol100.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = inv_rep_f1,
        status = "PASS",
        residual = 0.01,
        tol = 100.0,
    )
    # Subcase 4a-ii: Bare Format-1 (no wannier_representation, not sealed) on non-trivial group MUST fail closed!
    art_bare_f1 = _write_f1_25f(
        joinpath(p25f_root, "bare_f1_no_rep.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = nothing,
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
    )
    # Subcase 4a-iii: atom_mapping=false and missing residual on symmetric model (verify diagnostic exact 0.0 too!)
    art_atom_f = _write_f1_25f(
        joinpath(p25f_root, "atom_f_diag0.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = inv_rep_f1,
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
        atom_pass = false,
    )
    art_miss_r = _write_f1_25f(
        joinpath(p25f_root, "miss_r_diag0.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = inv_rep_f1,
        status = "PASS",
        residual = nothing,
        tol = 1.0e-8,
    )
    for art_neg in (art_decl_exceed, art_bare_f1, art_atom_f, art_miss_r)
        err_s = try
            WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
                    sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                    tasks = lor_25f,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = art_neg,
                        response_symmetry_policy = "strict",
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
                ),
            )
            nothing
        catch e
            e
        end
        @test err_s isa ErrorException
        @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_s))
        res_d = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
                sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                tasks = lor_25f,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = art_neg,
                    response_symmetry_policy = "diagnostic",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        sd = _read_summary_25f(res_d)
        @test sd["explanation_only"] === true
        @test sd["numerical_tensor_projection_applied"] === false
        _assert_exact_dat_match(res_inv_ref, res_d)
    end

    # 4b) Codex blind-spot Fourier perturbation g(u) = sin(2pi u) * prod_{s in S} (cos(2pi u) - cos(2pi s))^2 * A
    # Collect the exact x-coordinates of all mesh & off-mesh probe seeds for (4,4,2) + inversion:
    # S = {0, 1/4, 1/2, 0.137} -> cos(2pi s) in {1, 0, -1, cos(2pi*0.137)}.
    # Build polynomial in z = e^{i 2pi u}: sin(2pi u) = (z - z^-1)/(2i), cos(2pi u) - c = (z + z^-1)/2 - c.
    # Multiply by z^0 with Dict{Int, ComplexF64} to get exact real-space Fourier coefficients c_r!
    poly = Dict{Int, ComplexF64}(1 => -0.5im, -1 => 0.5im) # sin(2pi u)
    for s_val in (0.0, 0.25, 0.5, 0.137)
        cs = cos(2 * pi * s_val)
        for _ in 1:2
            nxt = Dict{Int, ComplexF64}()
            for (deg, coeff) in poly
                nxt[deg + 1] = get(nxt, deg + 1, 0.0 + 0.0im) + 0.5 * coeff
                nxt[deg - 1] = get(nxt, deg - 1, 0.0 + 0.0im) + 0.5 * coeff
                nxt[deg] = get(nxt, deg, 0.0 + 0.0im) - cs * coeff
            end
            poly = nxt
        end
    end
    # Verify g(u) and g'(u) vanish at every probe seed s in S, while g(0.31) != 0!
    g_eval(u) = sum(real(c * exp(2im * pi * deg * u)) for (deg, c) in poly)
    dg_eval(u) = sum(real(c * (2im * pi * deg) * exp(2im * pi * deg * u)) for (deg, c) in poly)
    for s_val in (0.0, 0.25, 0.5, 0.75, 0.137, 1.0 - 0.137)
        @test abs(g_eval(s_val)) < 1.0e-14
        @test abs(dg_eval(s_val)) < 1.0e-13
    end
    @test abs(g_eval(0.31)) > 1.0e-3
    # Build HDF5 model = h_inv_ok + 2.0 * g(u_x) * A_even
    A_blind = ComplexF64[0.5 0.3; 0.3 -0.5]
    h_map_blind = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
    for ir in 1:5
        rk = (rv_inv[1, ir], rv_inv[2, ir], rv_inv[3, ir])
        h_map_blind[rk] = copy(h_inv_ok[:, :, ir])
    end
    for (deg, coeff) in poly
        abs(coeff) < 1.0e-15 && continue
        rk = (deg, 0, 0)
        hm = get!(h_map_blind, rk) do ;
            zeros(ComplexF64, 2, 2);
        end
        hm .+= (2.0 * coeff) .* A_blind
    end
    rkeys_blind = sort!(collect(keys(h_map_blind)))
    nr_blind = length(rkeys_blind)
    rv_blind = zeros(Int, 3, nr_blind)
    hr_blind = zeros(ComplexF64, 2, 2, nr_blind)
    rr_blind = zeros(ComplexF64, 2, 2, 3, nr_blind)
    for (idx, rk) in enumerate(rkeys_blind)
        rv_blind[1, idx] = rk[1];
        rv_blind[2, idx] = rk[2];
        rv_blind[3, idx] = rk[3]
        hr_blind[:, :, idx] .= h_map_blind[rk]
    end
    h5_blind = joinpath(p25f_root, "codex_blindspot_g.h5")
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_blind,
        lat_bm,
        ones(Int, nr_blind),
        Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_blind,
                hr_blind,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_blind,
                rr_blind,
            ),
        );
        geometry = _p25f_geometry(2),
    )
    blind_sha = _sha256_file_25f(h5_blind)
    res_blind_ref = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_blind),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_25f,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    art_blind_bare =
        _write_f1_25f(joinpath(p25f_root, "blind_bare.json"), blind_sha, inv_ops_f1; rep = nothing)
    art_blind_rep = _write_f1_25f(
        joinpath(p25f_root, "blind_rep.json"),
        blind_sha,
        inv_ops_f1;
        rep = inv_rep_f1,
    )
    for art_bl in (art_blind_bare, art_blind_rep)
        err_bl = try
            WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_blind),
                    sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                    tasks = lor_25f,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = art_bl,
                        response_symmetry_policy = "strict",
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
                ),
            )
            nothing
        catch e
            e
        end
        @test err_bl isa ErrorException
        @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_bl))
        res_bl_diag = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_blind),
                sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                tasks = lor_25f,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = art_bl,
                    response_symmetry_policy = "diagnostic",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        @test _read_summary_25f(res_bl_diag)["explanation_only"] === true
        _assert_exact_dat_match(res_blind_ref, res_bl_diag)
    end

    # 4c) Symmetric H + broken r with D_g: verify BOTH strict reject AND diagnostic exact 0.0 readback!
    r_broken_25f = zeros(ComplexF64, 2, 2, 3, 5)
    r_broken_25f[:, :, 1, 2] = ComplexF64[0.0 0.45; 0.45 0.0]
    r_broken_25f[:, :, 1, 3] = ComplexF64[0.0 0.45; 0.45 0.0]
    h5_rb25f = joinpath(p25f_root, "sym_h_broken_r_25f.h5")
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_rb25f,
        lat_bm,
        ones(Int, 5),
        Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_inv,
                h_inv_ok,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_inv,
                r_broken_25f,
            ),
        );
        geometry = _p25f_geometry(2),
    )
    rb25f_sha = _sha256_file_25f(h5_rb25f)
    art_rb25f = _write_f1_25f(
        joinpath(p25f_root, "rb25f_rep.json"),
        rb25f_sha,
        inv_ops_f1;
        rep = inv_rep_f1,
    )
    res_rb25f_ref = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_rb25f),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_25f,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    err_rb25f = try
        WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_rb25f),
                sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                tasks = lor_25f,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = art_rb25f,
                    response_symmetry_policy = "strict",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
            ),
        )
        nothing
    catch e
        e
    end
    @test err_rb25f isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_rb25f))
    res_rb25f_diag = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_rb25f),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_25f,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = art_rb25f,
                response_symmetry_policy = "diagnostic",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    @test _read_summary_25f(res_rb25f_diag)["explanation_only"] === true
    _assert_exact_dat_match(res_rb25f_ref, res_rb25f_diag)

    # 4d) Phase 2.5g-1 (Scheme A): Path B self-declared sealed certificate REMOVED!
    # Both the symmetric model and the blind-spot Fourier perturbation model paired with a hand-filled
    # sealed/PASS/evidence_sha256 certificate (lacking symmetry.wannier_representation) MUST fail closed:
    # strict rejects with RESPONSE_SYMMETRY_COVARIANCE_REJECTED; diagnostic falls back unprojected (diff == 0.0)!
    sealed_ops = [
        merge(
            _make_f1_op(rf, false),
            Dict(
                "rotation_cartesian_raw" => _mat_rows_25f(Float64.(rf)),
                "rotation_cartesian_effective" => _mat_rows_25f(Float64.(rf)),
                "cartesian_rotation_use" => "group_invariant_metric",
            ),
        ) for rf in (rf_id, -rf_id)
    ]
    for (tag_sb, h5_sb, sha_sb, ref_sb) in
        (("sym", h5_inv_ok, inv_ok_sha, res_inv_ref), ("blind", h5_blind, blind_sha, res_blind_ref))
        sealed_path = joinpath(p25f_root, "sealed_no_rep_$(tag_sb).json")
        open(sealed_path, "w") do io
            JSON3.pretty(
                io,
                Dict(
                    "schema" => "wanniernlqg.response-symmetry/1.0",
                    "provenance" => Dict(
                        "model" => Dict("sha256" => sha_sb),
                        "structure" => Dict("sha256" => sha_sb),
                        "cartesian_rotation_policy" => "group_invariant_metric",
                    ),
                    "symmetry" => Dict(
                        "point_group_operations" => sealed_ops,
                        "checks" => Dict(
                            "identity" => true,
                            "inverse" => true,
                            "closure" => true,
                            "space_group" => Dict("pass" => true),
                            "point_group" => Dict("pass" => true),
                            "atom_mapping" => Dict("pass" => true, "bijection" => true),
                            "cartesian_rotation" =>
                                Dict("pass" => true, "production_pass" => true),
                            "tolerance_stability" => Dict("pass" => true),
                        ),
                    ),
                    "qualification" => Dict(
                        "production_eligible" => true,
                        "seal" => Dict(
                            "sealed" => true,
                            "production_eligible" => true,
                            "evidence_sha256" => sha_sb,
                        ),
                        "gates" => Dict(
                            "structure_magnetic_symmetry" => Dict("status" => "PASS"),
                            "wannier_frame" => Dict("status" => "PASS"),
                            "hamiltonian_covariance" => Dict("status" => "PASS"),
                            "mmn_covariance" => Dict("status" => "PASS"),
                            "integrand_covariance" => Dict("status" => "PASS"),
                            "full_grid_consistency" => Dict("status" => "PASS"),
                        ),
                        "integrand_covariance" => Dict(
                            "status" => "PASS",
                            "maximum_relative_residual" => 1.0e-12,
                            "tolerance" => 1.0e-8,
                            "binding" => Dict(
                                "model_sha256" => sha_sb,
                                "k_mesh" => [4, 4, 2],
                                "tasks" => [
                                    Dict(
                                        "quantity" => "linear_optical_response",
                                        "method" => "conventional",
                                    ),
                                ],
                            ),
                        ),
                    ),
                ),
            )
        end
        err_sb = try
            WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_sb),
                    sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                    tasks = lor_25f,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = sealed_path,
                        response_symmetry_policy = "strict",
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
                ),
            )
            nothing
        catch e
            e
        end
        @test err_sb isa ErrorException
        @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_sb))
        res_sb_diag = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_sb),
                sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                tasks = lor_25f,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = sealed_path,
                    response_symmetry_policy = "diagnostic",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        sd_sb = _read_summary_25f(res_sb_diag)
        @test sd_sb["explanation_only"] === true
        @test sd_sb["numerical_tensor_projection_applied"] === false
        @test sd_sb["k_mesh"]["representative_count"] == sd_sb["k_mesh"]["full_kpoint_count"]
        _assert_exact_dat_match(ref_sb, res_sb_diag)
    end

    # 4d-ii) Phase 2.5g-1 Path A operation identity negative tests (Audit #2c counterexamples):
    #   (i) Active op declares half-lattice translation {-I | (0.5, 0, 0)}, rep table has ordinary {-I | (0, 0, 0)}
    #   (ii) Duplicate (rotation_fractional, antiunitary) key in wannier_representation.operations
    inv_ops_half_t = [
        _make_f1_op(rf_id, false),
        merge(_make_f1_op(-rf_id, false), Dict("translation_fractional" => [0.5, 0.0, 0.0])),
    ]
    art_half_t = _write_f1_25f(
        joinpath(p25f_root, "patha_half_translation_mismatch.json"),
        inv_ok_sha,
        inv_ops_half_t;
        rep = inv_rep_f1,
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
    )
    inv_rep_dup = Dict(
        "format" => "sparse_triplets_v1",
        "num_orbitals" => 2,
        "operations" => [
            _make_rep_op(rf_id, false, Matrix{ComplexF64}(I, 2, 2)),
            _make_rep_op(-rf_id, false, Matrix{ComplexF64}(I, 2, 2)),
            _make_rep_op(-rf_id, false, Matrix{ComplexF64}(Diagonal(ComplexF64[1.0, -1.0]))),
        ],
    )
    art_dup_key = _write_f1_25f(
        joinpath(p25f_root, "patha_duplicate_op_key.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = inv_rep_dup,
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
    )
    for (art_id_neg, exp_substr) in (
        (art_half_t, "disagrees with wannier_representation translation"),
        (art_dup_key, "duplicate (rotation_fractional, antiunitary) key"),
    )
        err_id = try
            WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
                    sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                    tasks = lor_25f,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = art_id_neg,
                        response_symmetry_policy = "strict",
                        response_symmetry_kmesh_mode = "reduced",
                    ),
                    output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
                ),
            )
            nothing
        catch e
            e
        end
        @test err_id isa ErrorException
        @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_id))
        @test occursin(exp_substr, sprint(showerror, err_id))
        res_id_diag = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
                sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                tasks = lor_25f,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = art_id_neg,
                    response_symmetry_policy = "diagnostic",
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        sd_id = _read_summary_25f(res_id_diag)
        @test sd_id["explanation_only"] === true
        @test sd_id["numerical_tensor_projection_applied"] === false
        _assert_exact_dat_match(res_inv_ref, res_id_diag)
    end
    # Positive integer-equivalent Seitz shift check: active op {-I | (1.0, -1.0, 0.0)} matches rep {-I | (0, 0, 0)} modulo Z^3!
    inv_ops_int_t = [
        _make_f1_op(rf_id, false),
        merge(_make_f1_op(-rf_id, false), Dict("translation_fractional" => [1.0, -1.0, 0.0])),
    ]
    art_int_t = _write_f1_25f(
        joinpath(p25f_root, "patha_int_equivalent_shift.json"),
        inv_ok_sha,
        inv_ops_int_t;
        rep = inv_rep_f1,
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
    )
    res_int_t = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_25f,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = art_int_t,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    @test !_read_summary_25f(res_int_t)["explanation_only"]
    @test _read_summary_25f(res_int_t)["numerical_tensor_projection_applied"] === true

    # 4e) SHA-256-bound sidecar wannier_representation: valid sidecar passes strict; tampered SHA hard-fails!
    sidecar_file = joinpath(p25f_root, "inv_rep_sidecar.json")
    open(sidecar_file, "w") do io
        JSON3.pretty(io, inv_rep_f1)
    end
    sidecar_sha = _sha256_file_25f(sidecar_file)
    art_sidecar_ok = _write_f1_25f(
        joinpath(p25f_root, "sidecar_ok.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = Dict("file" => basename(sidecar_file), "sha256" => sidecar_sha),
    )
    res_sidecar_ok = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_25f,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = art_sidecar_ok,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    @test !_read_summary_25f(res_sidecar_ok)["explanation_only"]
    @test _read_summary_25f(res_sidecar_ok)["numerical_tensor_projection_applied"] === true
    art_sidecar_bad = _write_f1_25f(
        joinpath(p25f_root, "sidecar_bad_sha.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = Dict("file" => basename(sidecar_file), "sha256" => repeat("0", 64)),
    )
    @test_throws ErrorException WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_25f,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = art_sidecar_bad,
                response_symmetry_policy = "diagnostic",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )

    # --- 5. Phase 2.5f-2 New P1: legacy shift_current + declared FAIL + all-forbidden + HAdaptiveCubature
    #        MUST execute actual adaptive integration (evaluations > 0), NOT sign analytic zero! ---
    art_sc_fail = _write_f1_25f(
        joinpath(p25f_root, "legacy_sc_fail_inv.json"),
        inv_ok_sha,
        inv_ops_f1;
        rep = nothing,
        status = "FAIL",
        residual = 1.0e-2,
        tol = 1.0e-10,
    )
    res_sc_fail_ad = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_inv_ok),
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "legacy_sc_fail_ad",
                    quantity = "SC",
                    method = "Conventional",
                    physics = OpticalParameters(
                        photon_energies = [1.5],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                    ),
                    numerics = Numerics(broadening = 0.05),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                integration_algorithm = HAdaptiveCubature(
                    rtol = 1.0e-2,
                    atol = 1.0e-4,
                    max_evaluations = 40,
                ),
                response_symmetry_file = art_sc_fail,
                response_symmetry_policy = "diagnostic",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    sc_diag_file = only(filter(p -> occursin("integration_diagnostics", p), res_sc_fail_ad.outputs))
    sc_diag_txt = read(sc_diag_file, String)
    @test !occursin("symmetry_forbidden_analytic_zero", sc_diag_txt)
    @test !occursin("evaluations=0", sc_diag_txt)
    m_ev = match(r"evaluations=(\d+)", sc_diag_txt)
    @test m_ev !== nothing && parse(Int, m_ev.captures[1]) > 0
end

end
