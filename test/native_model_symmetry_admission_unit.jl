module NativeModelSymmetryAdmissionTests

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

@testset "Phase 2.5a covariance admission, orbital completion, and native adaptive/3rd-order guards" begin
    p25a_root = mktempdir()
    _read_dat_mat(path) = begin
        rows = Vector{Vector{Float64}}()
        for line in eachline(path)
            s = strip(line)
            (isempty(s) || startswith(s, "#")) && continue
            push!(rows, parse.(Float64, split(s)))
        end
        reduce(vcat, (permutedims(r) for r in rows))
    end
    _read_summary(res) = begin
        leaf = isempty(res.task_results) ? res : only(res.task_results)
        JSON3.read(read(joinpath(leaf.run_dir, "response_symmetry_summary.json"), String))
    end
    _write_f1_art(
        path,
        model_sha,
        ops_list;
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
        atom_pass = true,
        include_residual = true,
    ) = begin
        cov_dict = Dict{String, Any}("status" => status, "tolerance" => tol)
        include_residual && (cov_dict["maximum_relative_residual"] = residual)
        payload = Dict{String, Any}(
            "schema" => "wanniernlqg.response-symmetry/1.0",
            "provenance" => Dict(
                "model" => Dict("sha256" => model_sha),
                "structure" => Dict("sha256" => repeat("0", 64)),
            ),
            "symmetry" => Dict(
                "point_group_operations" => ops_list,
                "checks" => Dict(
                    "identity" => true,
                    "inverse" => true,
                    "closure" => true,
                    "atom_mapping" => Dict("pass" => atom_pass),
                ),
            ),
            "qualification" => Dict("integrand_covariance" => cov_dict),
        )
        open(path, "w") do io
            JSON3.pretty(io, payload)
        end
        path
    end
    _id_op = Dict(
        "rotation_fractional" => [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        "translation_fractional" => [0.0, 0.0, 0.0],
        "rotation_cartesian" => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        "antiunitary" => false,
    )
    _inv_op = Dict(
        "rotation_fractional" => [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
        "translation_fractional" => [0.0, 0.0, 0.0],
        "rotation_cartesian" => [[-1.0, 0.0, 0.0], [0.0, -1.0, 0.0], [0.0, 0.0, -1.0]],
        "antiunitary" => false,
    )
    _tr_op = Dict(
        "rotation_fractional" => [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        "translation_fractional" => [0.0, 0.0, 0.0],
        "rotation_cartesian" => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        "antiunitary" => true,
    )

    # --- P0-01: Format-1 spoofed PASS/0.0/tol=100 MUST NOT penetrate strict on broken model ---
    # Write a genuine non-inversion-symmetric 2-band TB bundle (.h5) with asymmetric hopping (breaks E(-k)=E(k)).
    lat_b = Matrix{Float64}(I, 3, 3) * 3.0
    rv_b = Int[0 1 -1 0 0; 0 0 0 1 -1; 0 0 0 0 0]
    h_b = zeros(ComplexF64, 2, 2, 5)
    h_b[:, :, 1] = ComplexF64[-1.0 0.25; 0.25 1.1]
    h_b[:, :, 2] = ComplexF64[0.35 * im 0.2; 0.15 -0.25 * im] # odd sin(kx) diagonal breaks inversion!
    h_b[:, :, 3] = h_b[:, :, 2]'
    h_b[:, :, 4] = ComplexF64[0.1 0.12; 0.08 -0.15]
    h_b[:, :, 5] = h_b[:, :, 4]'
    r_b = zeros(ComplexF64, 2, 2, 3, 5)
    h5_broken = joinpath(p25a_root, "broken_inv.h5")
    ops_broken = Dict(
        C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
            C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
            rv_b,
            h_b,
        ),
        C.REAL_SPACE_POSITION => C.RealSpaceOperator(
            C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
            rv_b,
            r_b,
        ),
    )
    _p25a_geometry(n_orb::Int) = Dict(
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
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_broken,
        lat_b,
        ones(Int, 5),
        ops_broken;
        geometry = _p25a_geometry(2),
    )
    broken_sha = open(h5_broken, "r") do io
        bytes2hex(SHA.sha256(io))
    end
    spoof_art = _write_f1_art(
        joinpath(p25a_root, "spoof_pass.json"),
        broken_sha,
        [_id_op, _inv_op];
        status = "PASS",
        residual = 0.0,
        tol = 100.0,
        atom_pass = true,
    )
    lor_task_p25 = [
        TaskSpec(
            id = "p25_lor",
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
    res_broken_ref = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_broken),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_task_p25,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    spoof_err = try
        WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_broken),
                sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                tasks = lor_task_p25,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = spoof_art,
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
    @test spoof_err isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, spoof_err))
    res_spoof_diag = WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_broken),
            sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
            tasks = lor_task_p25,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = spoof_art,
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
    s_diag = _read_summary(res_spoof_diag)
    @test s_diag.explanation_only
    @test !s_diag.numerical_tensor_projection_applied
    @test s_diag.integrand_covariance.status == "FAIL"
    for (fa, fb) in zip(
        sort(filter(p -> endswith(p, ".dat"), res_broken_ref.outputs)),
        sort(filter(p -> endswith(p, ".dat"), res_spoof_diag.outputs)),
    )
        @test basename(fa) == basename(fb)
        @test isapprox(_read_dat_mat(fa), _read_dat_mat(fb); atol = 1e-12, rtol = 1e-12)
    end

    # Symmetric H(R) (eig_max_rel == 0.0) + inversion-breaking position operator r(R) MUST STILL be rejected for LOR/LT
    # (verifies LOR/LT runtime covariance probe normalizes by cell volume into physical S/m rather than letting 1e-3 floor mask ~1e-22 S*m^2!)
    h_sym_rbroken = zeros(ComplexF64, 2, 2, 5)
    h_sym_rbroken[:, :, 1] = ComplexF64[-1.0 0.25; 0.25 1.1]
    h_sym_rbroken[:, :, 2] = ComplexF64[0.2 0.15; 0.15 -0.2]
    h_sym_rbroken[:, :, 3] = h_sym_rbroken[:, :, 2]'
    h_sym_rbroken[:, :, 4] = ComplexF64[0.1 0.12; 0.12 -0.15]
    h_sym_rbroken[:, :, 5] = h_sym_rbroken[:, :, 4]'
    r_asym = zeros(ComplexF64, 2, 2, 3, 5)
    # Break inversion (r(R) should satisfy r(-R) = -r(R) under trivial U=I; set r(+x) = r(-x) = 0.45*sx so r(k) is even instead of odd!)
    r_asym[:, :, 1, 2] = ComplexF64[0.0 0.45; 0.45 0.0]
    r_asym[:, :, 1, 3] = ComplexF64[0.0 0.45; 0.45 0.0]
    r_asym[:, :, 2, 4] = ComplexF64[0.0 0.35im; -0.35im 0.0]
    r_asym[:, :, 2, 5] = r_asym[:, :, 2, 4]'
    h5_rbroken = joinpath(p25a_root, "sym_h_broken_r.h5")
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_rbroken,
        lat_b,
        ones(Int, 5),
        Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_b,
                h_sym_rbroken,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_b,
                r_asym,
            ),
        );
        geometry = _p25a_geometry(2),
    )
    rbroken_sha = open(h5_rbroken, "r") do io
        bytes2hex(SHA.sha256(io))
    end
    rbroken_art = _write_f1_art(
        joinpath(p25a_root, "spoof_rbroken.json"),
        rbroken_sha,
        [_id_op, _inv_op];
        status = "PASS",
        residual = 0.0,
        tol = 1.0e-8,
        atom_pass = true,
    )
    err_rb = try
        WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_rbroken),
                sampling = BZMesh(k_mesh = (4, 4, 2), spatial_dimension = 3),
                tasks = lor_task_p25,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = rbroken_art,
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
    @test err_rb isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_rb))

    # Format-1 atom_mapping.pass=false and missing residual MUST NOT penetrate strict (even on identity group)
    for (tag, atom_ok, inc_res) in (("atom_fail", false, true), ("missing_res", true, false))
        bad_decl = _write_f1_art(
            joinpath(p25a_root, "$(tag).json"),
            broken_sha,
            [_id_op];
            status = "PASS",
            residual = 0.0,
            tol = 1e-8,
            atom_pass = atom_ok,
            include_residual = inc_res,
        )
        err_d = try
            WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = h5_broken),
                    sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                    tasks = lor_task_p25,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = bad_decl,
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
        @test err_d isa ErrorException
        @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, err_d))
    end
    # Model SHA mismatch MUST remain a hard error even under diagnostic policy
    wrong_sha_art = _write_f1_art(joinpath(p25a_root, "wrong_sha.json"), repeat("f", 64), [_id_op];)
    @test_throws ErrorException WannierNLQG.run(
        TaskConfig(
            model = ModelInput(real_space_operator_bundle_file = h5_broken),
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = lor_task_p25,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = wrong_sha_art,
                response_symmetry_policy = "diagnostic",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )

    # --- P0-02: OrbitalMagnetization external completion & defined_finite_model flatness guard ---
    # Same TR-symmetric flat diagonal main model, two distinct external axial_energy_overlap[z] packs.
    rv_flat = zeros(Int, 3, 1)
    h_flat = reshape(ComplexF64[-1.0 0.0; 0.0 1.0], 2, 2, 1)
    r_flat = zeros(ComplexF64, 2, 2, 3, 1)
    econn_zero = zeros(ComplexF64, 2, 2, 3, 1)
    dov_zero = zeros(ComplexF64, 2, 2, 3, 3, 1)
    pack_paths = String[]
    pack_mz_refs = Float64[]
    for (label, ax_z) in (("packA", 0.6), ("packB", -0.35))
        ax_arr = zeros(ComplexF64, 2, 2, 3, 1)
        ax_arr[1, 1, 3, 1] = ComplexF64(ax_z, 0.0) # occupied orbital onsite axial_energy_overlap[z]
        p_path = joinpath(p25a_root, "om_$(label).h5")
        ops_om = Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_flat,
                h_flat,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_flat,
                r_flat,
            ),
            C.REAL_SPACE_HAMILTONIAN_WEIGHTED_CONNECTION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(
                    C.REAL_SPACE_HAMILTONIAN_WEIGHTED_CONNECTION,
                    1,
                    -1,
                    1,
                ),
                rv_flat,
                econn_zero,
            ),
            C.REAL_SPACE_HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(
                    C.REAL_SPACE_HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP,
                    1,
                    1,
                    -1,
                ),
                rv_flat,
                ax_arr,
            ),
            C.REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR, 2, 1, 1),
                rv_flat,
                dov_zero,
            ),
        )
        WannierNLQG.IO.write_real_space_operator_bundle(
            p_path,
            lat_b,
            [1],
            ops_om;
            geometry = _p25a_geometry(2),
        )
        push!(pack_paths, p_path)
        om_task = [
            TaskSpec(
                id = "om_" * label,
                quantity = "OM",
                method = "Conventional",
                physics = OrbitalMagnetizationParameters(
                    fermi_energies = [0.0],
                    temperature = 0.0,
                    input_semantics = :projected_energy_overlap,
                ),
                observable = FullTensor(),
            ),
        ]
        res_ref = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = p_path),
                sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                tasks = om_task,
                execution = ExecutionOptions(fourier_backend = "direct"),
                output = OutputOptions(
                    output_root = mktempdir(),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        tot_file =
            only(filter(p -> endswith(p, "orbital_magnetization_total.dat"), res_ref.outputs))
        mat_ref = _read_dat_mat(tot_file)
        mz_ref = mat_ref[1, 4] # columns: Efermi, M_x_re, M_y_re, M_z_re (or Re/Im pair)
        # Check nonzero magnetization along z across Re/Im columns
        max_z_ref = maximum(abs, mat_ref[1, 2:end])
        @test max_z_ref > 1e-6
        push!(pack_mz_refs, mat_ref[1, end - 1])
        p_sha = open(p_path, "r") do io
            bytes2hex(SHA.sha256(io))
        end
        tr_art = _write_f1_art(joinpath(p25a_root, "om_tr_$(label).json"), p_sha, [_id_op, _tr_op])
        # Strict MUST reject unqualified external orbital completion
        om_strict_err = try
            WannierNLQG.run(
                TaskConfig(
                    model = ModelInput(real_space_operator_bundle_file = p_path),
                    sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                    tasks = om_task,
                    execution = ExecutionOptions(
                        fourier_backend = "direct",
                        response_symmetry_file = tr_art,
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
        @test om_strict_err isa ErrorException
        @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, om_strict_err))
        # Diagnostic MUST fall back to unprojected full mesh and preserve nonzero external signal!
        res_diag_om = WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = p_path),
                sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                tasks = om_task,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = tr_art,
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
        @test _read_summary(res_diag_om).explanation_only
        @test !_read_summary(res_diag_om).numerical_tensor_projection_applied
        tot_diag =
            only(filter(p -> endswith(p, "orbital_magnetization_total.dat"), res_diag_om.outputs))
        @test isapprox(_read_dat_mat(tot_diag), mat_ref; atol = 1e-12, rtol = 1e-12)
    end
    @test abs(pack_mz_refs[1] - pack_mz_refs[2]) > 1e-6

    # Non-flat defined_finite_model under all-forbidden TR group MUST still trigger ORBITAL_FINITE_MODEL_NOT_FLAT
    r_nonflat = zeros(ComplexF64, 2, 2, 3, 5)
    # Non-commuting real symmetric r_x(R=0) and r_y(R=0) give nonzero orbital curvature [r_x, r_y] != 0 while preserving TR!
    r_nonflat[:, :, 1, 1] = ComplexF64[0.0 0.4; 0.4 0.0]
    r_nonflat[:, :, 2, 1] = ComplexF64[0.3 0.0; 0.0 -0.3]
    h_tr_nonflat = zeros(ComplexF64, 2, 2, 5)
    h_tr_nonflat[:, :, 1] = ComplexF64[-1.0 0.0; 0.0 1.0]
    h_tr_nonflat[:, :, 2] = ComplexF64[0.2 0.0; 0.0 -0.2]
    h_tr_nonflat[:, :, 3] = h_tr_nonflat[:, :, 2]'
    h5_nonflat = joinpath(p25a_root, "om_nonflat_tr.h5")
    WannierNLQG.IO.write_real_space_operator_bundle(
        h5_nonflat,
        lat_b,
        ones(Int, 5),
        Dict(
            C.REAL_SPACE_HAMILTONIAN => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
                rv_b,
                h_tr_nonflat,
            ),
            C.REAL_SPACE_POSITION => C.RealSpaceOperator(
                C.RealSpaceOperatorSymmetrySpec(C.REAL_SPACE_POSITION, 1, -1, 1),
                rv_b,
                r_nonflat,
            ),
        );
        geometry = _p25a_geometry(2),
    )
    nf_sha = open(h5_nonflat, "r") do io
        bytes2hex(SHA.sha256(io))
    end
    nf_tr_rep = Dict(
        "format" => "sparse_triplets_v1",
        "num_orbitals" => 2,
        "operations" => [
            Dict(
                "rotation_fractional" => [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                "translation_fractional" => [0.0, 0.0, 0.0],
                "antiunitary" => false,
                "wannier_shifts" => [[0, 0], [0, 0], [0, 0]],
                "entries" => [[1, 1, 1.0, 0.0], [2, 2, 1.0, 0.0]],
            ),
            Dict(
                "rotation_fractional" => [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
                "translation_fractional" => [0.0, 0.0, 0.0],
                "antiunitary" => true,
                "wannier_shifts" => [[0, 0], [0, 0], [0, 0]],
                "entries" => [[1, 1, 1.0, 0.0], [2, 2, 1.0, 0.0]],
            ),
        ],
    )
    nf_tr_art = joinpath(p25a_root, "om_nonflat_tr.json")
    open(nf_tr_art, "w") do io
        JSON3.pretty(
            io,
            Dict(
                "schema" => "wanniernlqg.response-symmetry/1.0",
                "provenance" => Dict(
                    "model" => Dict("sha256" => nf_sha),
                    "structure" => Dict("sha256" => nf_sha),
                ),
                "symmetry" => Dict(
                    "point_group_operations" => [_id_op, _tr_op],
                    "wannier_representation" => nf_tr_rep,
                    "checks" => Dict(
                        "identity" => true,
                        "inverse" => true,
                        "closure" => true,
                        "atom_mapping" => Dict("pass" => true, "bijection" => true),
                    ),
                ),
                "qualification" => Dict(
                    "integrand_covariance" => Dict(
                        "status" => "PASS",
                        "maximum_relative_residual" => 0.0,
                        "tolerance" => 1.0e-8,
                    ),
                ),
            ),
        )
    end
    nf_err = try
        WannierNLQG.run(
            TaskConfig(
                model = ModelInput(real_space_operator_bundle_file = h5_nonflat),
                sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "om_nf",
                        quantity = "OM",
                        method = "Conventional",
                        physics = OrbitalMagnetizationParameters(
                            fermi_energies = [0.0],
                            temperature = 0.0,
                            input_semantics = :defined_finite_model,
                        ),
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = nf_tr_art,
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
    @test nf_err !== nothing
    @test occursin("ORBITAL_FINITE_MODEL_NOT_FLAT", sprint(showerror, nf_err))

    # --- P0-03: Codex sin^3(2pi N u_x) A counterexample (off-grid adaptive & 3rd-order analytic BCQC) ---
    lat_c = Matrix{Float64}(I, 3, 3) * 3.0
    N_mesh = 2
    # Fractional u_x = k_x * 3 / (2pi) => 2pi N u_x = 3 N k_x = 6 k_x
    alpha_c = 3.0 * N_mesh
    A_even = ComplexF64[0.3 0.25; 0.25 -0.3]
    p_c_inv = (a = 3.0, alpha = alpha_c, A = A_even)
    function h_sin3(k, p)
        kx, ky, kz = k[1], k[2], k[3]
        T = Complex{promote_type(Float64, eltype(k))}
        h0 = T[
            -1.2 + 0.35 * cos(p.a * kx) + 0.2 * cos(p.a * ky) + 0.15 * cos(p.a * kz) 0.22 * cos(p.a * kx) + 0.18 * cos(p.a * ky);
            0.22 * cos(p.a * kx) + 0.18 * cos(p.a * ky) 1.3 - 0.30 * cos(p.a * kx) - 0.25 * cos(p.a * ky) - 0.1 * cos(p.a * kz)
        ]
        return h0 + (sin(p.alpha * kx)^3) * T.(p.A)
    end
    sin3_analytic = AnalyticKInput(
        hamiltonian = h_sin3,
        num_orbitals = 2,
        lattice = lat_c,
        orbital_positions = zeros(3, 2),
        parameters = p_c_inv,
        derivative_method = :automatic,
        source_file = @__FILE__,
    )
    inv_ops_native = [
        PointOrbitalSymmetryOperation(
            rotation_fractional = Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = -Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
        ),
    ]
    sin3_art = write_native_response_symmetry(
        joinpath(p25a_root, "sin3_analytic_inv.json"),
        sin3_analytic,
        inv_ops_native,
    )
    # 1) AnalyticKInput + HAdaptiveCubature: strict rejects uncertified adaptive off-grid; diagnostic falls back unprojected
    ad_alg_p25 = HAdaptiveCubature(rtol = 1e-2, atol = 1e-4, max_evaluations = 60)
    shg_task_p25 = [
        TaskSpec(
            id = "sin3_shg",
            quantity = "SHG",
            method = "Conventional",
            physics = SHGParameters(
                photon_energies = [1.5],
                fermi_energy = 0.0,
                temperature = 300.0,
            ),
            observable = FullTensor(),
        ),
    ]
    ad_err = try
        WannierNLQG.run(
            TaskConfig(
                model = sin3_analytic,
                sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
                tasks = shg_task_p25,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    integration_algorithm = ad_alg_p25,
                    response_symmetry_file = sin3_art,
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
    @test ad_err isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, ad_err))
    res_ad_ref = WannierNLQG.run(
        TaskConfig(
            model = sin3_analytic,
            sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
            tasks = shg_task_p25,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                integration_algorithm = ad_alg_p25,
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    res_ad_diag = WannierNLQG.run(
        TaskConfig(
            model = sin3_analytic,
            sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
            tasks = shg_task_p25,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                integration_algorithm = ad_alg_p25,
                response_symmetry_file = sin3_art,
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
    @test _read_summary(res_ad_diag).explanation_only
    @test !_read_summary(res_ad_diag).numerical_tensor_projection_applied
    for (fa, fb) in zip(
        sort(filter(p -> endswith(p, ".dat"), res_ad_ref.outputs)),
        sort(filter(p -> endswith(p, ".dat"), res_ad_diag.outputs)),
    )
        @test isapprox(_read_dat_mat(fa), _read_dat_mat(fb); atol = 1e-12, rtol = 1e-12)
    end

    # 2) AnalyticKInput + Uniform analytic Fermi-sea BCQC: passes 0/1/2nd derivatives on (2,2,2) mesh, MUST fail at 3rd order!
    bcqc_task_p25 = [
        TaskSpec(
            id = "sin3_bcqc",
            quantity = "BCQC",
            method = "Conventional",
            physics = BerryMultipoleParameters(
                fermi_energies = [0.0],
                temperature = 0.0,
                relaxation_time_fs = 10.0,
                integral_form = :fermi_sea,
            ),
            numerics = Numerics(derivative_backend = :analytic, degeneracy_threshold = 1e-4),
            observable = FullTensor(),
        ),
    ]
    bcqc3_err = try
        WannierNLQG.run(
            TaskConfig(
                model = sin3_analytic,
                sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
                tasks = bcqc_task_p25,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = sin3_art,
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
    @test bcqc3_err isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, bcqc3_err))
    @test occursin("order 3", sprint(showerror, bcqc3_err))
    res_bcqc_ref = WannierNLQG.run(
        TaskConfig(
            model = sin3_analytic,
            sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
            tasks = bcqc_task_p25,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    res_bcqc_diag = WannierNLQG.run(
        TaskConfig(
            model = sin3_analytic,
            sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
            tasks = bcqc_task_p25,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = sin3_art,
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
    @test _read_summary(res_bcqc_diag).explanation_only
    @test !_read_summary(res_bcqc_diag).numerical_tensor_projection_applied
    for (fa, fb) in zip(
        sort(filter(p -> endswith(p, ".dat"), res_bcqc_ref.outputs)),
        sort(filter(p -> endswith(p, ".dat"), res_bcqc_diag.outputs)),
    )
        @test isapprox(_read_dat_mat(fa), _read_dat_mat(fb); atol = 1e-12, rtol = 1e-12)
    end

    # 3) RealSpaceTBInput with sin^3(2pi N u_x) A: real-space Fourier validation catches it even on 1st-order LOR on (2,2,2)!
    # sin^3(theta) = (3*sin(theta) - sin(3*theta))/4 = (3/(8i))(e^{i*theta} - e^{-i*theta}) - (1/(8i))(e^{3i*theta} - e^{-3i*theta})
    rv_s3 = Int[
        0 1 -1 0 0 0 0 N_mesh -N_mesh 3*N_mesh -3*N_mesh;
        0 0 0 1 -1 0 0 0 0 0 0;
        0 0 0 0 0 1 -1 0 0 0 0
    ]
    h_s3 = zeros(ComplexF64, 2, 2, size(rv_s3, 2))
    h_s3[:, :, 1] = ComplexF64[-1.2 0.0; 0.0 1.3]
    h_s3[:, :, 2] = ComplexF64[0.175 0.11; 0.11 -0.15];
    h_s3[:, :, 3] = h_s3[:, :, 2]'
    h_s3[:, :, 4] = ComplexF64[0.10 0.09; 0.09 -0.125];
    h_s3[:, :, 5] = h_s3[:, :, 4]'
    h_s3[:, :, 6] = ComplexF64[0.075 0.0; 0.0 -0.05];
    h_s3[:, :, 7] = h_s3[:, :, 6]'
    h_s3[:, :, 8] = (-3.0im / 8.0) .* A_even
    h_s3[:, :, 9] = (3.0im / 8.0) .* A_even
    h_s3[:, :, 10] = (1.0im / 8.0) .* A_even
    h_s3[:, :, 11] = (-1.0im / 8.0) .* A_even
    sin3_tb = RealSpaceTBInput(
        lattice = lat_c,
        r_vectors = rv_s3,
        hamiltonian_r = h_s3,
        orbital_positions = zeros(3, 2),
        position_model = :point_orbitals,
    )
    sin3_tb_art = write_native_response_symmetry(
        joinpath(p25a_root, "sin3_tb_inv.json"),
        sin3_tb,
        inv_ops_native,
    )
    tb_s3_err = try
        WannierNLQG.run(
            TaskConfig(
                model = sin3_tb,
                sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
                tasks = lor_task_p25,
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = sin3_tb_art,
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
    @test tb_s3_err isa ErrorException
    @test occursin("RESPONSE_SYMMETRY_COVARIANCE_REJECTED", sprint(showerror, tb_s3_err))
    res_tb_ref = WannierNLQG.run(
        TaskConfig(
            model = sin3_tb,
            sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
            tasks = lor_task_p25,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    res_tb_diag = WannierNLQG.run(
        TaskConfig(
            model = sin3_tb,
            sampling = BZMesh(k_mesh = (N_mesh, N_mesh, N_mesh), spatial_dimension = 3),
            tasks = lor_task_p25,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = sin3_tb_art,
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
    @test _read_summary(res_tb_diag).explanation_only
    @test !_read_summary(res_tb_diag).numerical_tensor_projection_applied
    for (fa, fb) in zip(
        sort(filter(p -> endswith(p, ".dat"), res_tb_ref.outputs)),
        sort(filter(p -> endswith(p, ".dat"), res_tb_diag.outputs)),
    )
        @test isapprox(_read_dat_mat(fa), _read_dat_mat(fb); atol = 1e-12, rtol = 1e-12)
    end
end

@testset "Phase 2.5b Berry moment decoupling (432 chiral) and analytic subset planning (P0-04, P1-03)" begin
    p25b_root = mktempdir()
    _read_bm_table(path) = begin
        is_cond = endswith(path, "_conductivity.dat")
        start_col = is_cond ? 4 : 3
        axes_chars = ("x", "y", "z")
        rows = Tuple{String, Float64}[]
        for line in eachline(path)
            s = strip(line)
            (isempty(s) || startswith(s, "#")) && continue
            toks = split(s)
            label = join(axes_chars[parse(Int, t)] for t in toks[start_col:(end - 1)])
            push!(rows, (label, parse(Float64, toks[end])))
        end
        Dict(rows)
    end
    # --- P0-04: Chiral cubic point group 432 (24 proper rotations) ---
    # Conductivity D[a,b,c]+D[a,c,b] is identically zero under 432, whereas Levi-Civita moment D[x,y,z] = d != 0 is allowed!
    # Use 2-band spinless A1 (+) A2 representation (1D irreps of 432 => 100% isolated bands everywhere, incl. Gamma):
    #   d_z(k) = -1.1 + 0.3*(cos kx + cos ky + cos kz)            [A1, even]
    #   d_x(k) = 0.55*(cos(2kx)cos(ky) - cos(2kx)cos(kz) + cyc.)  [A2, even]
    #   d_y(k) = 0.65*sin(kx)*sin(ky)*sin(kz)                     [A2, odd]
    #   d_0(k) = 0.35*(cos kx + cos ky + cos kz)                  [A1, even]
    ops_432 = PointOrbitalSymmetryOperation[]
    for (p_idx, perm) in
        enumerate(((1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1))),
        s1 in (-1, 1),
        s2 in (-1, 1),
        s3 in (-1, 1)

        Rf = zeros(Int, 3, 3)
        Rf[1, perm[1]] = s1;
        Rf[2, perm[2]] = s2;
        Rf[3, perm[3]] = s3
        round(Int, det(Float64.(Rf))) == 1 || continue
        # Permutation parity: (1,2,3),(2,3,1),(3,1,2) are even (+1); others are odd (-1) => chi_A2(R)
        chi_a2 = perm in ((1, 2, 3), (2, 3, 1), (3, 1, 2)) ? 1.0 : -1.0
        push!(
            ops_432,
            PointOrbitalSymmetryOperation(
                rotation_fractional = Rf,
                representation = ComplexF64[1.0 0.0; 0.0 chi_a2],
            ),
        )
    end
    @test length(ops_432) == 24

    lat_432 = Matrix{Float64}(I, 3, 3) * 3.0
    h_dict_432 = Dict{NTuple{3, Int}, Matrix{ComplexF64}}()
    _add_h432!(key, mat) = begin
        cur = get!(h_dict_432, key) do
            zeros(ComplexF64, 2, 2)
        end
        cur .+= mat
    end
    sx = ComplexF64[0 1; 1 0]
    sy = ComplexF64[0 -im; im 0]
    sz = ComplexF64[1 0; 0 -1]
    id2 = ComplexF64[1 0; 0 1]
    _add_h432!((0, 0, 0), -1.1 * sz)
    for axis in 1:3, sgn in (-1, 1)
        key = ntuple(j -> j == axis ? sgn : 0, 3)
        _add_h432!(key, 0.5 * (0.35 * id2 + 0.30 * sz))
    end
    # d_x(k) = 0.55 * sum_{cyc} (cos(2 k_a) cos(k_b) - cos(2 k_a) cos(k_c))
    for (a, b, c) in ((1, 2, 3), (2, 3, 1), (3, 1, 2))
        for sa in (-2, 2), sb in (-1, 1)
            k_pos = ntuple(j -> j == a ? sa : (j == b ? sb : 0), 3)
            _add_h432!(k_pos, (0.55 / 4.0) * sx)
            k_neg = ntuple(j -> j == a ? sa : (j == c ? sb : 0), 3)
            _add_h432!(k_neg, -(0.55 / 4.0) * sx)
        end
    end
    # d_y(k) = 0.65 * sin(kx)*sin(ky)*sin(kz) = 0.65 * (1/(2i)^3) * sum_{s1,s2,s3 in +/-1} s1*s2*s3 * e^{i(s1 kx + s2 ky + s3 kz)}
    # 1/(2i)^3 = i/8
    for s1 in (-1, 1), s2 in (-1, 1), s3 in (-1, 1)
        _add_h432!((s1, s2, s3), (0.65 * im / 8.0) * (s1 * s2 * s3) * sy)
    end
    rkeys_432 = sort!(collect(keys(h_dict_432)))
    rv_432 = zeros(Int, 3, length(rkeys_432))
    h_432 = zeros(ComplexF64, 2, 2, length(rkeys_432))
    for (idx, rk) in enumerate(rkeys_432)
        rv_432[1, idx] = rk[1];
        rv_432[2, idx] = rk[2];
        rv_432[3, idx] = rk[3]
        h_432[:, :, idx] = h_dict_432[rk]
    end
    model_432 = RealSpaceTBInput(
        lattice = lat_432,
        r_vectors = rv_432,
        hamiltonian_r = h_432,
        orbital_positions = zeros(3, 2),
        position_model = :point_orbitals,
    )
    art_432 =
        write_native_response_symmetry(joinpath(p25b_root, "chiral_432.json"), model_432, ops_432)
    bcdc_432_task = [
        TaskSpec(
            id = "chiral_432_bcdc",
            quantity = "BCDC",
            method = "Conventional",
            physics = BerryMultipoleParameters(
                fermi_energies = [-1.1],
                temperature = 300.0,
                relaxation_time_fs = 10.0,
                integral_form = :fermi_surface,
            ),
            numerics = Numerics(degeneracy_threshold = 1e-4),
            observable = FullTensor(),
        ),
    ]
    res_432_full = WannierNLQG.run(
        TaskConfig(
            model = model_432,
            sampling = BZMesh(k_mesh = (6, 6, 6), spatial_dimension = 3),
            tasks = bcdc_432_task,
            execution = ExecutionOptions(fourier_backend = "direct"),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    res_432_red = WannierNLQG.run(
        TaskConfig(
            model = model_432,
            sampling = BZMesh(k_mesh = (6, 6, 6), spatial_dimension = 3),
            tasks = bcdc_432_task,
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = art_432,
                response_symmetry_report_enabled = true,
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    mom_full = _read_bm_table(only(filter(p -> endswith(p, "_moments.dat"), res_432_full.outputs)))
    mom_red = _read_bm_table(only(filter(p -> endswith(p, "_moments.dat"), res_432_red.outputs)))
    cond_red =
        _read_bm_table(only(filter(p -> endswith(p, "_conductivity.dat"), res_432_red.outputs)))
    # Nonzero Levi-Civita moment D_xyz MUST be preserved (NOT zeroed out by all-forbidden conductivity!)
    @test abs(mom_full["xyz"]) > 1e-5
    @test isapprox(mom_red["xyz"], mom_full["xyz"]; atol = 1e-12, rtol = 1e-10)
    @test isapprox(mom_red["yzx"], mom_red["xyz"]; atol = 1e-12, rtol = 1e-10)
    @test isapprox(mom_red["xzy"], -mom_red["xyz"]; atol = 1e-12, rtol = 1e-10)
    for (k, v) in mom_full
        @test isapprox(mom_red[k], v; atol = 1e-12, rtol = 1e-10)
    end
    # Every conductivity slot MUST still be exact 0.0 under 432
    @test all(v == 0.0 for v in values(cond_red))

    # --- P1-03: Analytic Fermi-sea BCDC and BCQC subset planning under identity and nontrivial groups ---
    lat_sub = Matrix{Float64}(I, 3, 3) * 3.0
    rv_sub = Int[0 1 -1 0 0 0 0; 0 0 0 1 -1 0 0; 0 0 0 0 0 1 -1]
    h_sub = zeros(ComplexF64, 2, 2, 7)
    h_sub[:, :, 1] = ComplexF64[-1.1 0.15; 0.15 1.2]
    h_sub[:, :, 2] = ComplexF64[0.22 0.18 + 0.12im; 0.14 - 0.09im -0.19];
    h_sub[:, :, 3] = h_sub[:, :, 2]'
    h_sub[:, :, 4] = ComplexF64[0.15 0.11 - 0.14im; 0.17 + 0.08im -0.13];
    h_sub[:, :, 5] = h_sub[:, :, 4]'
    h_sub[:, :, 6] = ComplexF64[0.12 0.07 + 0.05im; 0.09 - 0.06im -0.11];
    h_sub[:, :, 7] = h_sub[:, :, 6]'
    model_sub = RealSpaceTBInput(
        lattice = lat_sub,
        r_vectors = rv_sub,
        hamiltonian_r = h_sub,
        orbital_positions = zeros(3, 2),
        position_model = :point_orbitals,
    )
    id_op_sub = [
        PointOrbitalSymmetryOperation(
            rotation_fractional = Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
        ),
    ]
    id_art_sub =
        write_native_response_symmetry(joinpath(p25b_root, "id_sub.json"), model_sub, id_op_sub)
    for (qty, sub_comp, comp_label) in (("BCDC", (1, 1, 2), "xxy"), ("BCQC", (1, 1, 2, 1), "xxyx"))
        phys_sub = BerryMultipoleParameters(
            fermi_energies = [0.0],
            temperature = 0.0,
            relaxation_time_fs = 10.0,
            integral_form = :fermi_sea,
        )
        num_sub = Numerics(derivative_backend = :analytic, degeneracy_threshold = 1e-4)
        res_full_t = WannierNLQG.run(
            TaskConfig(
                model = model_sub,
                sampling = BZMesh(k_mesh = (3, 3, 3), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "full_" * lowercase(qty),
                        quantity = qty,
                        method = "Conventional",
                        physics = phys_sub,
                        numerics = num_sub,
                        observable = FullTensor(),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = id_art_sub,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        res_sub_t = WannierNLQG.run(
            TaskConfig(
                model = model_sub,
                sampling = BZMesh(k_mesh = (3, 3, 3), spatial_dimension = 3),
                tasks = [
                    TaskSpec(
                        id = "sub_" * lowercase(qty),
                        quantity = qty,
                        method = "Conventional",
                        physics = phys_sub,
                        numerics = num_sub,
                        observable = TensorComponents([sub_comp]),
                    ),
                ],
                execution = ExecutionOptions(
                    fourier_backend = "direct",
                    response_symmetry_file = id_art_sub,
                    response_symmetry_kmesh_mode = "reduced",
                ),
                output = OutputOptions(
                    output_root = mktempdir(),
                    response_output_digits = 16,
                    progress_enabled = false,
                ),
            ),
        )
        c_full =
            _read_bm_table(only(filter(p -> endswith(p, "_conductivity.dat"), res_full_t.outputs)))
        c_sub =
            _read_bm_table(only(filter(p -> endswith(p, "_conductivity.dat"), res_sub_t.outputs)))
        m_full = _read_bm_table(only(filter(p -> endswith(p, "_moments.dat"), res_full_t.outputs)))
        m_sub = _read_bm_table(only(filter(p -> endswith(p, "_moments.dat"), res_sub_t.outputs)))
        @test isapprox(c_sub[comp_label], c_full[comp_label]; atol = 1e-12, rtol = 1e-10)
        for (mk, mv) in m_sub
            @test isapprox(mv, m_full[mk]; atol = 1e-12, rtol = 1e-10)
        end
    end
    # Also test analytic subset BCDC under nontrivial rotation group (432 maps x->y->z, requiring axis z even though user asks only for (1,1,2)!)
    res_432_sub = WannierNLQG.run(
        TaskConfig(
            model = model_432,
            sampling = BZMesh(k_mesh = (3, 3, 3), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "sub_432_bcdc",
                    quantity = "BCDC",
                    method = "Conventional",
                    physics = BerryMultipoleParameters(
                        fermi_energies = [-0.65],
                        temperature = 0.0,
                        relaxation_time_fs = 10.0,
                        integral_form = :fermi_sea,
                    ),
                    numerics = Numerics(
                        derivative_backend = :analytic,
                        degeneracy_threshold = 1e-4,
                    ),
                    observable = TensorComponents([(1, 1, 2)]),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = art_432,
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(
                output_root = mktempdir(),
                response_output_digits = 16,
                progress_enabled = false,
            ),
        ),
    )
    c_432_sub =
        _read_bm_table(only(filter(p -> endswith(p, "_conductivity.dat"), res_432_sub.outputs)))
    @test c_432_sub["xxy"] == 0.0
end

@testset "Phase 2.5c Mixed IBZ canonical replay, multi-task IBZ, adaptive projection/all-forbidden, and metadata (P0-05, P1-01, P1-02, P1-04)" begin
    p25c_root = mktempdir()
    _read_dat_mat_25c(path) = begin
        rows = Vector{Vector{Float64}}()
        for line in eachline(path)
            s = strip(line)
            (isempty(s) || startswith(s, "#")) && continue
            push!(rows, parse.(Float64, split(s)))
        end
        reduce(vcat, (permutedims(r) for r in rows))
    end
    _read_summary_25c(res) = begin
        sfile = joinpath(dirname(first(res.outputs)), "response_symmetry_summary.json")
        JSON3.read(read(sfile, String), Dict{String, Any})
    end

    mm2_model, mm2_ops, _ = _build_mm2prime_test_model()
    mm2_art =
        write_native_response_symmetry(joinpath(p25c_root, "mm2_p25c.json"), mm2_model, mm2_ops)

    # --- P0-05: Exact cancellation counterexample (2^54, -2^54, 1.0) across 1/2/4 ranks (with empty rank) ---
    # 3 blocks along axis 1, 1 point per block, 3 representatives [1, 2, 3], unit multiplicities.
    lat_c = Matrix{Float64}(I, 3, 3) .* 4.0
    mgrid = first(
        WannierNLQG.MatrixElements.mixed_fourier_grid(
            mm2_model.model,
            (3, 1, 1);
            nkdiv = (3, 1, 1),
            nkfft = (1, 1, 1),
        ),
    )
    reps = [1, 2, 3]
    vals = ComplexF64[complex(2.0^54, 0.0), complex(-(2.0^54), 0.0), complex(1.0, 0.0)]
    lanes_c = RR._deterministic_integral_lane_count(length(reps))
    # Reference canonical lane sum (ascending eval_idx per lane, then sum lanes 1..lanes_c)
    ref_bufs = [zeros(ComplexF64, 1) for _ in 1:lanes_c]
    for l in 1:lanes_c, ei in RR._deterministic_integral_lane_range(length(reps), lanes_c, l)
        ref_bufs[l][1] += vals[ei]
    end
    ref_sum = sum(b[1] for b in ref_bufs)
    @test ref_sum == ComplexF64(1.0, 0.0)
    # 1-rank IBZ route (local_only = true)
    r1 = RR._ibz_block_route_plan(ComplexF64, mgrid, reps, 1, 0, 1, 1024 * 1024)
    @test r1 !== nothing && r1.local_only
    for (_, ei, _) in r1.units
        RR.response_route_record_scaled!(r1, ei, 1.0, [vals[ei]])
    end
    b1 = [zeros(ComplexF64, 1) for _ in 1:lanes_c]
    RR.response_route_finish!(r1, b1, length(reps), lanes_c, nothing)
    @test sum(b[1] for b in b1) == ref_sum
    # Simulated 2-rank and 4-rank (including rank 3 owning 0 blocks!) exchange + canonical replay
    for nr in (2, 4)
        routes = [
            RR._ibz_block_route_plan(ComplexF64, mgrid, reps, 1, rk, nr, 1024 * 1024) for
            rk in 0:(nr - 1)
        ]
        @test all(!isnothing, routes)
        if nr == 4
            @test any(rt -> isempty(rt.units), routes)
        end
        for rt in routes
            for (_, ei, _) in rt.units
                RR.response_route_record_scaled!(rt, ei, 1.0, [vals[ei]])
            end
            @test all(rt.written)
        end
        # Simulate exact MPI Alltoallv exchange across ranks
        for dst in 1:nr
            r_dst = routes[dst]
            recv_pos = 0
            for src in 1:nr
                r_src = routes[src]
                src_offset = sum(r_src.sendcounts[1:(dst - 1)]; init = 0)
                cnt = r_src.sendcounts[dst]
                @test cnt == r_dst.recvcounts[src]
                for k in 1:cnt
                    r_dst.recvvalues[recv_pos + k] = r_src.sendvalues[src_offset + k]
                end
                recv_pos += cnt
            end
            @test recv_pos == length(r_dst.recvvalues)
        end
        # Replay each rank's local lanes in ascending eval_idx order, then sum lanes 1..lanes_c
        rank_bufs = [[zeros(ComplexF64, 1) for _ in 1:lanes_c] for _ in 1:nr]
        for (rk_idx, rt) in enumerate(routes)
            for lane in rt.local_lanes
                for ei in RR._deterministic_integral_lane_range(length(reps), lanes_c, lane)
                    slot = rt.recvslots[ei]
                    rank_bufs[rk_idx][lane][1] += rt.recvvalues[slot]
                end
            end
        end
        reduced = ComplexF64(0.0)
        for lane in 1:lanes_c
            lane_val = sum(rank_bufs[rk_idx][lane][1] for rk_idx in 1:nr)
            reduced += lane_val
        end
        @test reduced == ref_sum
    end

    # --- P0-05 + P1-02: Real multi-task (LOR + LT) Mixed IBZ and bit-for-bit parity vs single-task ---
    lor_spec_c = TaskSpec(
        id = "lor_c",
        quantity = "LOR",
        method = "Conventional",
        physics = LinearOpticalResponseParameters(
            photon_energies = [0.6, 1.2],
            fermi_energy = 0.0,
            temperature = 300.0,
            relaxation = SeparateRelaxation(gamma_intra_ev = 0.05, gamma_inter_ev = 0.05),
        ),
        observable = FullTensor(),
    )
    lt_spec_c = TaskSpec(
        id = "lt_c",
        quantity = "LT",
        method = "Conventional",
        physics = LinearTransportParameters(
            fermi_energies = [0.0],
            temperature = 300.0,
            relaxation = SeparateRelaxation(gamma_intra_ev = 0.05, gamma_inter_ev = 0.05),
        ),
        observable = FullTensor(),
    )
    # Multi-task LOR + LT on shared Mixed IBZ mesh (previously threw "Block-local scheduling requires a single prepared task")
    res_multi = WannierNLQG.run(
        TaskConfig(
            model = mm2_model,
            sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
            tasks = [lor_spec_c, lt_spec_c],
            execution = ExecutionOptions(
                fourier_backend = "mixed",
                NKdiv = (2, 2, 2),
                NKFFT = (2, 2, 2),
                response_symmetry_file = mm2_art,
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
    res_lor_single = WannierNLQG.run(
        TaskConfig(
            model = mm2_model,
            sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
            tasks = [lor_spec_c],
            execution = ExecutionOptions(
                fourier_backend = "mixed",
                NKdiv = (2, 2, 2),
                NKFFT = (2, 2, 2),
                response_symmetry_file = mm2_art,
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
    res_lt_single = WannierNLQG.run(
        TaskConfig(
            model = mm2_model,
            sampling = BZMesh(k_mesh = (4, 4, 4), spatial_dimension = 3),
            tasks = [lt_spec_c],
            execution = ExecutionOptions(
                fourier_backend = "mixed",
                NKdiv = (2, 2, 2),
                NKFFT = (2, 2, 2),
                response_symmetry_file = mm2_art,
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
    # Multi-task LOR and LT must match single-task outputs bit-for-bit (0.0 diff — proves canonical replay == canonical lanes!)
    for (single_res, task_id) in ((res_lor_single, "lor_c"), (res_lt_single, "lt_c"))
        single_dats = sort(filter(p -> endswith(p, ".dat"), single_res.outputs))
        multi_dats =
            sort(filter(p -> endswith(p, ".dat") && occursin(task_id, p), res_multi.outputs))
        @test length(single_dats) == length(multi_dats) && !isempty(single_dats)
        for (fs, fm) in zip(single_dats, multi_dats)
            @test basename(fs) == basename(fm)
            @test maximum(abs, _read_dat_mat_25c(fs) .- _read_dat_mat_25c(fm)) == 0.0
        end
    end

    # --- P1-01(a): Direct operator parity for apply_response_symmetry! on identity group shift input (1,0)->(0.5,0.5) ---
    id_ops_rt = [
        RR.ResponseSymmetryOperation(
            Matrix{Int}(I, 3, 3),
            [0.0, 0.0, 0.0],
            Matrix{Float64}(I, 3, 3),
            false,
        ),
    ]
    tp_sc =
        RR._response_tensor_symmetry_plan(:shift_current, 3, id_ops_rt; numerical_reduction = true)
    plan_id_sc = RR.ResponseSymmetryExecutionPlan(
        "synthetic_id.json",
        "",
        "",
        false,
        false,
        "",
        "",
        :strict,
        :reduced,
        false,
        :COMPUTATION_READY,
        "PASS",
        0.0,
        1e-8,
        String[],
        id_ops_rt,
        [1],
        [1],
        1,
        [tp_sc],
    )
    spec_sc_op =
        RR.NormalizedTaskSpec(:shift_current, :conventional, :integral, :SC, (), "Shift_Current")
    gd = zeros(ComplexF64, 1, 3, 3, 3)
    gd[1, 1, 1, 2] = 1.0 + 0.0im   # (x,x,y) = 1.0, (x,y,x) = 0.0
    gd[1, 1, 2, 1] = 0.0 + 0.0im
    nc_adapt = size(tp_sc.basis, 2) + size(tp_sc.imaginary_basis, 2)
    st_adapt = RR.IntegralTaskAccumulator(
        spec_sc_op,
        String[],
        [zeros(ComplexF64, 1, 3, 3, 3)],
        zeros(ComplexF64, 1, 3, 3, 3),
        copy(gd),
        tp_sc,
        [zeros(ComplexF64, 1, nc_adapt)],
        zeros(ComplexF64, 1, nc_adapt),
        zeros(ComplexF64, 1, nc_adapt),
        [zeros(ComplexF64, 1, 3, 3, 3)],
    )
    RR.apply_response_symmetry!([st_adapt], plan_id_sc)
    @test isapprox(real(st_adapt.global_data[1, 1, 1, 2]), 0.5; atol = 1e-14)
    @test isapprox(real(st_adapt.global_data[1, 1, 2, 1]), 0.5; atol = 1e-14)
    @test imag(st_adapt.global_data[1, 1, 1, 2]) == 0.0
    @test imag(st_adapt.global_data[1, 1, 2, 1]) == 0.0

    # --- P1-01(b): Adaptive all-forbidden returns 0 evaluations (analytic zero) on SHG, Jerk, IntegralDriver ---
    # Centrosymmetric + TR TB model: SHG and ShiftCurrent are identically forbidden!
    cs_rv = Int[0 1 -1 0 0 0 0; 0 0 0 1 -1 0 0; 0 0 0 0 0 1 -1]
    cs_hr = zeros(ComplexF64, 2, 2, 7)
    cs_hr[:, :, 1] = ComplexF64[-1.0 0.0; 0.0 1.2]
    cs_hr[:, :, 2] = ComplexF64[0.2 0.15; 0.15 -0.2];
    cs_hr[:, :, 3] = cs_hr[:, :, 2]'
    cs_hr[:, :, 4] = ComplexF64[0.12 0.08; 0.08 -0.1];
    cs_hr[:, :, 5] = cs_hr[:, :, 4]'
    cs_hr[:, :, 6] = ComplexF64[0.09 0.0; 0.0 -0.07];
    cs_hr[:, :, 7] = cs_hr[:, :, 6]'
    cs_tb = RealSpaceTBInput(
        lattice = lat_c,
        r_vectors = cs_rv,
        hamiltonian_r = cs_hr,
        orbital_positions = zeros(3, 2),
        position_model = :point_orbitals,
    )
    cs_tr_ops = [
        PointOrbitalSymmetryOperation(
            rotation_fractional = Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
            antiunitary = false,
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = -Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
            antiunitary = false,
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
            antiunitary = true,
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = -Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
            antiunitary = true,
        ),
    ]
    cs_art =
        write_native_response_symmetry(joinpath(p25c_root, "cs_tr_p25c.json"), cs_tb, cs_tr_ops)
    ad_alg = HAdaptiveCubature(rtol = 1e-2, atol = 1e-6, max_evaluations = 500)
    # 1) Adaptive SHG (all forbidden under P)
    res_ad_shg = WannierNLQG.run(
        TaskConfig(
            model = cs_tb,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "ad_shg_zero",
                    quantity = "SHG",
                    method = "Conventional",
                    physics = SHGParameters(
                        photon_energies = [1.0],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                    ),
                    numerics = Numerics(broadening = 0.05),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                integration_algorithm = ad_alg,
                response_symmetry_file = cs_art,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    diag_shg_file = only(filter(p -> occursin("integration_diagnostics", p), res_ad_shg.outputs))
    diag_shg_txt = read(diag_shg_file, String)
    @test occursin("evaluations=0", diag_shg_txt)
    @test occursin("symmetry_forbidden_analytic_zero", diag_shg_txt)
    # 2) Adaptive ShiftCurrent (all forbidden under P, exercises IntegralDriver)
    res_ad_sc = WannierNLQG.run(
        TaskConfig(
            model = cs_tb,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "ad_sc_zero",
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
                integration_algorithm = ad_alg,
                response_symmetry_file = cs_art,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    diag_sc_file = only(filter(p -> occursin("integration_diagnostics", p), res_ad_sc.outputs))
    diag_sc_txt = read(diag_sc_file, String)
    @test occursin("evaluations=0", diag_sc_txt)
    @test occursin("symmetry_forbidden_analytic_zero", diag_sc_txt)
    # 3) Adaptive JerkCurrent :antisymmetric (imaginary part T-odd -> forbidden under {E, P, T, PT}, exercises ThirdOrderDriver)
    res_ad_jc = WannierNLQG.run(
        TaskConfig(
            model = cs_tb,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "ad_jc_zero",
                    quantity = "JC",
                    method = "Conventional",
                    physics = JerkParameters(
                        photon_energies = [1.5],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        projection = :antisymmetric,
                    ),
                    numerics = Numerics(broadening = 0.05),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                integration_algorithm = ad_alg,
                response_symmetry_file = cs_art,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    diag_jc_file = only(filter(p -> occursin("integration_diagnostics", p), res_ad_jc.outputs))
    diag_jc_txt = read(diag_jc_file, String)
    @test occursin("evaluations=0", diag_jc_txt)
    @test occursin("symmetry_forbidden_analytic_zero", diag_jc_txt)

    # --- P1-04: JSON & metadata readback for THG effective subgroup + full M classification, PDSC M(q), and SHG i/c vs final complex ---
    # 1) THG under mm2 magnetic group (4 ops: 2 unitary + 2 antiunitary)
    res_thg_meta = WannierNLQG.run(
        TaskConfig(
            model = mm2_model,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "thg_meta",
                    quantity = "THG",
                    method = "Conventional",
                    physics = THGParameters(
                        photon_energies = [0.8],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        formulation = :regrouped,
                    ),
                    numerics = Numerics(broadening = 0.05),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = mm2_art,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    thg_json = _read_summary_25c(res_thg_meta)
    @test thg_json["effective_constraint_subgroup"]["kind"] == "unitary_subgroup_H"
    @test thg_json["effective_constraint_subgroup"]["operation_count"] == 2
    @test thg_json["effective_constraint_subgroup"]["full_operation_count"] == 4
    @test haskey(thg_json, "third_harmonic_full_magnetic_classification")
    @test thg_json["third_harmonic_full_magnetic_classification"]["full_magnetic_group_order"] == 4
    @test thg_json["third_harmonic_full_magnetic_classification"]["i_type_independent_dimension"] >
          0
    thg_meta_txt = read(only(res_thg_meta.task_results).metadata_path, String)
    @test occursin("unitary_subgroup_H", thg_meta_txt)
    @test occursin("third_harmonic_full_magnetic_classification", thg_meta_txt)

    # 2) PhotonDragShiftCurrent with finite q along z: effective_constraint_subgroup must serialize q_little_cogroup and q_vectors_inv_ang
    q_vec = [0.0, 0.0, 0.01]
    res_pdsc_meta = WannierNLQG.run(
        TaskConfig(
            model = mm2_model,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "pdsc_meta",
                    quantity = "PDSC",
                    method = "Geometric_Loop",
                    physics = FiniteQOpticalParameters(
                        photon_energies = [1.0],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                        photon_momentum = Tuple(q_vec),
                    ),
                    numerics = Numerics(broadening = 0.05),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = mm2_art,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    pdsc_json = _read_summary_25c(res_pdsc_meta)
    @test pdsc_json["effective_constraint_subgroup"]["kind"] == "q_little_cogroup"
    @test pdsc_json["effective_constraint_subgroup"]["q_vectors_inv_ang"] == [q_vec]
    pdsc_meta_txt = read(only(res_pdsc_meta.task_results).metadata_path, String)
    @test occursin("q_little_cogroup", pdsc_meta_txt)
    @test occursin("0.01", pdsc_meta_txt)

    # 3) SHG under noncentrosymmetric gray group {E, T}: i-type allowed (18), c-type forbidden (0), final complex Re & Im ALL allowed (0 forbidden)!
    # Build a spinless noncentrosymmetric TR-invariant TB model (real off-diagonal asymmetric hopping breaks P, real H preserves T)
    nc_rv = Int[0 1 -1 0 0 0 0; 0 0 0 1 -1 0 0; 0 0 0 0 0 1 -1]
    nc_hr = zeros(ComplexF64, 2, 2, 7)
    nc_hr[:, :, 1] = ComplexF64[-1.0 0.1; 0.1 1.2]
    nc_hr[:, :, 2] = ComplexF64[0.2 0.35; 0.05 -0.2];
    nc_hr[:, :, 3] = nc_hr[:, :, 2]'
    nc_hr[:, :, 4] = ComplexF64[0.12 0.28; -0.04 -0.1];
    nc_hr[:, :, 5] = nc_hr[:, :, 4]'
    nc_hr[:, :, 6] = ComplexF64[0.09 0.22; 0.03 -0.07];
    nc_hr[:, :, 7] = nc_hr[:, :, 6]'
    nc_tb = RealSpaceTBInput(
        lattice = lat_c,
        r_vectors = nc_rv,
        hamiltonian_r = nc_hr,
        orbital_positions = Float64[0.0 0.7; 0.0 0.4; 0.0 0.2],
        position_model = :point_orbitals,
    )
    tr_only_ops = [
        PointOrbitalSymmetryOperation(
            rotation_fractional = Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
            antiunitary = false,
        ),
        PointOrbitalSymmetryOperation(
            rotation_fractional = Matrix{Int}(I, 3, 3),
            representation = Matrix{ComplexF64}(I, 2, 2),
            antiunitary = true,
        ),
    ]
    tr_only_art =
        write_native_response_symmetry(joinpath(p25c_root, "tr_only_p25c.json"), nc_tb, tr_only_ops)
    res_shg_gray = WannierNLQG.run(
        TaskConfig(
            model = nc_tb,
            sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
            tasks = [
                TaskSpec(
                    id = "shg_gray",
                    quantity = "SHG",
                    method = "Conventional",
                    physics = SHGParameters(
                        photon_energies = [1.0],
                        fermi_energy = 0.0,
                        temperature = 300.0,
                    ),
                    numerics = Numerics(broadening = 0.05),
                    observable = FullTensor(),
                ),
            ],
            execution = ExecutionOptions(
                fourier_backend = "direct",
                response_symmetry_file = tr_only_art,
                response_symmetry_policy = "strict",
                response_symmetry_kmesh_mode = "reduced",
            ),
            output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
        ),
    )
    shg_json = _read_summary_25c(res_shg_gray)
    shg_entry = shg_json["responses"]["second_harmonic_generation"]
    @test shg_entry["channel_decomposition"] == "pre_frequency_i_type_and_c_type"
    @test shg_entry["pre_frequency_i_type"]["independent_dimension"] == 18
    @test shg_entry["pre_frequency_c_type"]["independent_dimension"] == 0
    @test length(shg_entry["pre_frequency_c_type"]["forbidden"]) == 27
    @test isempty(shg_entry["final_complex_tensor_allowedness"]["forbidden"])
    @test length(shg_entry["final_complex_tensor_allowedness"]["allowed"]) == 27
    @test all(
        slot ->
            slot["real_part"] == "allowed" &&
            slot["imaginary_part"] == "allowed" &&
            slot["pre_frequency_i_type"] == "allowed" &&
            slot["pre_frequency_c_type"] == "forbidden",
        shg_entry["real_imaginary_components"],
    )
    shg_meta_txt = read(only(res_shg_gray.task_results).metadata_path, String)
    @test occursin("pre_frequency_c_type", shg_meta_txt)
    # Direct response_symmetry_metadata check on SHG gray plan
    shg_tcfg = TaskConfig(
        model = nc_tb,
        sampling = BZMesh(k_mesh = (2, 2, 2), spatial_dimension = 3),
        tasks = [
            TaskSpec(
                id = "shg_gray_meta",
                quantity = "SHG",
                method = "Conventional",
                physics = SHGParameters(
                    photon_energies = [1.0],
                    fermi_energy = 0.0,
                    temperature = 300.0,
                ),
                numerics = Numerics(broadening = 0.05),
                observable = FullTensor(),
            ),
        ],
        execution = ExecutionOptions(
            fourier_backend = "direct",
            response_symmetry_file = tr_only_art,
            response_symmetry_policy = "strict",
            response_symmetry_kmesh_mode = "reduced",
        ),
        output = OutputOptions(output_root = mktempdir(), progress_enabled = false),
    )
    shg_ecfg = only(RR.compile_task_configs(shg_tcfg))
    shg_nspecs = RR.validate_config(shg_ecfg)
    shg_ctx = RR.prepare_run_context(shg_ecfg, shg_nspecs)
    shg_plan = RR.prepare_response_symmetry_execution_plan(shg_ecfg, shg_ctx, shg_nspecs)
    shg_md = RR.response_symmetry_metadata(shg_plan)
    @test isempty(shg_md.forbidden_components["second_harmonic_generation"]["real_part"])
    @test isempty(shg_md.forbidden_components["second_harmonic_generation"]["imaginary_part"])
    @test length(
        shg_md.forbidden_components["second_harmonic_generation"]["pre_frequency_c_type"],
    ) == 27
    @test shg_md.effective_constraint_subgroup["kind"] == "full_magnetic_point_group"
end

end
