# Convert monotonic elapsed time to milliseconds.
_fast_elapsed_ms(started) = Float64(time_ns() - started) / 1e6

# Map nonfinite Float64 diagnostics to JSON null so failure summaries serialize cleanly.
_fast_json_float(value::Real) = isfinite(value) ? Float64(value) : nothing

# Observe an already-loaded MPI runtime without importing it into the standalone package.
function _fast_mpi_initialized()
    mpi_pkg = Base.PkgId(Base.UUID("da04e1cc-30fd-572f-bb4f-1f8673147195"), "MPI")
    mpi = get(Base.loaded_modules, mpi_pkg, nothing)
    return mpi !== nothing && Base.invokelatest(mpi.Initialized)
end

"""
    solve_wannier_functions_fast(input, eig, mmn, amn; ...)

Execute the ordinary SMV or magnetic SAWF Wannier engine directly from in-memory
`FastWannierInput`, `WannierEIG`, `WannierMMN`, and `WannierAMN` objects without
requiring a `.win` file on disk. When `output_dir === nothing`, no files are written
to disk and the accepted frames, centers, spreads, tight-binding operators, stencil,
and timings are returned in memory.
"""
function solve_wannier_functions_fast(
    input::FastWannierInput,
    eig::IO.WannierEIG,
    mmn::IO.WannierMMN,
    amn::IO.WannierAMN;
    output_dir::Union{Nothing, AbstractString} = nothing,
    case_name::AbstractString = "case",
    purpose::Symbol = :performance,
    band_representation::Union{Nothing, SymmetryFoundation.BandRepresentation} = nothing,
    symmetry_plan::Union{Nothing, SymmetryFoundation.WannierSymmetryPlan} = nothing,
    projection_basis::Union{Nothing, WannierProjection.WannierProjectionBasis} = nothing,
    num_iter::Union{Nothing, Integer} = nothing,
    conv_tol::Union{Nothing, Real} = nothing,
    conv_window::Union{Nothing, Integer} = nothing,
    dis_num_iter::Union{Nothing, Integer} = nothing,
    dis_conv_tol::Union{Nothing, Real} = nothing,
    dis_conv_window::Union{Nothing, Integer} = nothing,
    dis_win_min::Union{Nothing, Real} = nothing,
    dis_win_max::Union{Nothing, Real} = nothing,
    dis_froz_min::Union{Nothing, Real} = nothing,
    dis_froz_max::Union{Nothing, Real} = nothing,
    frozen_states::AbstractVector{Tuple{Int, Int}} = Tuple{Int, Int}[],
    band_block_labels::Union{Nothing, AbstractMatrix{<:Integer}} = nothing,
    dis_proj_min::Union{Nothing, Real} = nothing,
    dis_proj_max::Union{Nothing, Real} = nothing,
    dis_proj_auto::Bool = false,
    precomputed_windows = nothing,
    dis_mix_ratio::Union{Nothing, Real} = nothing,
    disentanglement_limit_policy::Symbol = :standard_continue,
    u_optimizer::Symbol = :fletcher_reeves,
    lbfgs_memory::Integer = 15,
    symmetry_tolerance::Real = 1.0e-8,
    covariance_tolerance::Real = 1.0e-9,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
    strict_trim_skew::Bool = true,
    strict_stencil::Bool = true,
    wigner_seitz_tolerance::Real = 1.0e-5,
    wigner_seitz_search_size::Integer = 3,
    compute_tb::Bool = true,
    write_model_h5::Bool = output_dir !== nothing,
    write_summary_json::Bool = output_dir !== nothing,
    checkpoint_writer = nothing,
    read_ms::Float64 = 0.0,
    total_started::UInt64 = time_ns(),
)
    purpose in (:performance, :qualification) || throw(ArgumentError("invalid fast-engine purpose"))
    disentanglement_limit_policy in (:standard_continue, :strict_hold) || throw(
        ArgumentError("disentanglement_limit_policy must be :standard_continue or :strict_hold"),
    )
    u_optimizer in (:fletcher_reeves, :lbfgs) ||
        throw(ArgumentError("u_optimizer must be :fletcher_reeves or :lbfgs, got :$(u_optimizer)"))
    lbfgs_mem = Int(lbfgs_memory)
    lbfgs_mem >= 1 || throw(ArgumentError("lbfgs_memory must be at least 1"))
    isfinite(Float64(symmetry_tolerance)) &&
    Float64(symmetry_tolerance) > 0 &&
    isfinite(Float64(covariance_tolerance)) &&
    Float64(covariance_tolerance) > 0 ||
        throw(ArgumentError("SAWF tolerances must be finite and positive"))
    purpose === :qualification &&
        checkpoint_writer === nothing &&
        throw(
            ArgumentError(
                "qualification checkpoint requires checkpoint_writer (or invoke via WannierNLQG.Wannierization.construct_wannier_functions_fast)",
            ),
        )
    isfinite(wigner_seitz_tolerance) && wigner_seitz_tolerance > 0 ||
        throw(ArgumentError("wigner_seitz_tolerance must be finite and positive"))
    wigner_seitz_search_size > 0 ||
        throw(ArgumentError("wigner_seitz_search_size must be positive"))
    (write_model_h5 || write_summary_json || purpose == :qualification) &&
        output_dir === nothing &&
        throw(ArgumentError("output_dir is required when writing model, summary, or checkpoint"))
    iterations = num_iter === nothing ? input.num_iter : Int(num_iter)
    tolerance = conv_tol === nothing ? input.conv_tol : Float64(conv_tol)
    raw_window = conv_window === nothing ? input.conv_window : Int(conv_window)
    dis_iterations = dis_num_iter === nothing ? input.dis_num_iter : Int(dis_num_iter)
    dis_tolerance = dis_conv_tol === nothing ? input.dis_conv_tol : Float64(dis_conv_tol)
    raw_dis_window = dis_conv_window === nothing ? input.dis_conv_window : Int(dis_conv_window)
    has_symmetry_args =
        band_representation !== nothing || symmetry_plan !== nothing || projection_basis !== nothing
    use_sawf = input.site_symmetry || has_symmetry_args
    input.num_bands >= input.num_wann > 0 ||
        throw(ArgumentError("num_bands must be at least num_wann > 0"))
    win_min = dis_win_min === nothing ? input.dis_win_min : Float64(dis_win_min)
    win_max = dis_win_max === nothing ? input.dis_win_max : Float64(dis_win_max)
    froz_min, froz_max = input.dis_froz_min, input.dis_froz_max
    if dis_froz_min !== nothing || dis_froz_max !== nothing
        froz_min =
            dis_froz_min === nothing ?
            (input.dis_froz_min <= input.dis_froz_max ? input.dis_froz_min : -Inf) :
            Float64(dis_froz_min)
        froz_max =
            dis_froz_max === nothing ?
            (input.dis_froz_min <= input.dis_froz_max ? input.dis_froz_max : Inf) :
            Float64(dis_froz_max)
    end
    mix_ratio = dis_mix_ratio === nothing ? input.dis_mix_ratio : Float64(dis_mix_ratio)
    0.0 < mix_ratio <= 1.0 || throw(ArgumentError("dis_mix_ratio must lie in (0, 1]"))
    pdwf_direct_requested = dis_proj_min !== nothing || dis_proj_max !== nothing || dis_proj_auto
    if precomputed_windows !== nothing
        if pdwf_direct_requested ||
           dis_win_min !== nothing ||
           dis_win_max !== nothing ||
           dis_froz_min !== nothing ||
           dis_froz_max !== nothing ||
           !isempty(frozen_states) ||
           band_block_labels !== nothing
            throw(
                ArgumentError(
                    "PDWF_WINDOW_CONFLICT: precomputed_windows cannot be combined with explicit window, frozen_states, band_block_labels, or dis_proj_* arguments",
                ),
            )
        end
        hasproperty(precomputed_windows, :windows) &&
        hasproperty(precomputed_windows, :resolution) &&
        hasproperty(precomputed_windows, :diagnostics) &&
        hasproperty(precomputed_windows, :diagnostics_json) &&
        hasproperty(precomputed_windows, :outer_masks) &&
        hasproperty(precomputed_windows, :frozen_masks) &&
        hasproperty(precomputed_windows, :input_binding) || throw(
            ArgumentError(
                "PDWF_WINDOW_CONFLICT: precomputed_windows requires a validated bound PDWF resolution object, not a bare window tuple",
            ),
        )
    end
    if use_sawf
        band_representation !== nothing ||
            throw(ArgumentError("magnetic SAWF requires band_representation"))
        symmetry_plan !== nothing ||
            projection_basis !== nothing ||
            throw(ArgumentError("magnetic SAWF requires symmetry_plan or projection_basis"))
        projection_basis === nothing ||
            projection_basis.num_wannier == input.num_wann ||
            throw(ArgumentError("magnetic SAWF projection basis dimension disagrees with input"))
    end
    iterations >= 0 && isfinite(tolerance) && tolerance >= 0 && raw_window >= -1 ||
        throw(ArgumentError("invalid localization iteration/tolerance/window controls"))
    dis_iterations >= 0 && isfinite(dis_tolerance) && dis_tolerance >= 0 && raw_dis_window >= 0 ||
        throw(ArgumentError("invalid disentanglement tolerance/window controls"))
    window = raw_window == 0 ? -1 : raw_window
    dis_window = raw_dis_window == 0 ? typemax(Int) : raw_dis_window
    nk = size(input.kpoints, 1)
    size(eig.data) == (input.num_bands, nk) &&
    mmn.num_bands == amn.num_bands == input.num_bands &&
    mmn.num_kpts == amn.num_kpts == nk &&
    amn.num_wannier == input.num_wann || throw(ArgumentError("WIN/EIG/MMN/AMN dimensions disagree"))

    pdwf_resolved = if precomputed_windows !== nothing
        b = precomputed_windows.input_binding
        b.num_wannier == input.num_wann &&
        isequal(Float64(b.outer_min_ev), input.dis_win_min) &&
        isequal(Float64(b.outer_max_ev), input.dis_win_max) &&
        isequal(Float64(b.frozen_min_ev), input.dis_froz_min) &&
        isequal(Float64(b.frozen_max_ev), input.dis_froz_max) &&
        isequal(b.eig_data, Float64.(eig.data)) || throw(
            ArgumentError(
                "PDWF_PRECOMPUTED_INPUT_MISMATCH: precomputed PDWF resolution does not match active FastWannierInput or EIG",
            ),
        )
        precomputed_windows
    elseif pdwf_direct_requested
        resolve_pdwf_windows(
            eig,
            input.num_wann,
            win_min,
            win_max,
            froz_min,
            froz_max,
            amn;
            frozen_states,
            dis_proj_min,
            dis_proj_max,
            dis_proj_auto,
        )
    else
        nothing
    end
    fixed_windows = pdwf_resolved === nothing ? nothing : pdwf_resolved.windows
    run_disentanglement =
        input.num_bands > input.num_wann ||
        dis_iterations > 0 ||
        !isempty(frozen_states) ||
        (fixed_windows !== nothing && any(!isempty, fixed_windows.frozen))

    started = time_ns()
    symmetry = if use_sawf
        plan = if symmetry_plan !== nothing
            symmetry_plan
        else
            WannierProjection.build_wannier_symmetry_plan(
                projection_basis,
                band_representation.operations;
                tolerance = Float64(symmetry_tolerance),
            )
        end
        _fast_star_gauge(
            input,
            band_representation,
            plan;
            symmetry_tolerance = Float64(symmetry_tolerance),
            covariance_tolerance = Float64(covariance_tolerance),
        )
    else
        FastUnconstrainedGauge()
    end
    stencil = _fast_stencil(input, mmn; strict_stencil)
    effective_block_labels = band_block_labels
    window_sewing_diagnostic = nothing
    hold_before_localization = false
    if run_disentanglement && symmetry isa FastStarGauge
        windows =
            fixed_windows !== nothing ? fixed_windows :
            _fast_window_masks(
                eig,
                input.num_wann,
                win_min,
                win_max,
                froz_min,
                froz_max;
                frozen_states,
                band_block_labels = effective_block_labels,
            )
        symmetry, window_sewing_diagnostic = _fast_prepare_sawf_windows(
            input,
            windows,
            symmetry;
            clean_window_sewing,
            window_sewing_clean_tolerance,
            strict_trim_skew,
            require_raw_closure = pdwf_resolved !== nothing,
        )
        init_sawf =
            _fast_initial_sawf_disentanglement_frames(amn, windows, symmetry; strict_trim_skew)
        sw = _fast_sawf_disentanglement_workspace(
            init_sawf.z_frames,
            windows,
            mmn,
            stencil,
            symmetry,
        )
        initial_centers =
            projection_basis === nothing ? nothing :
            _fast_initial_sawf_centers(projection_basis, symmetry.representation)
        init_ms = _fast_elapsed_ms(started)
        started = time_ns()
        disentangled = _fast_sawf_disentangle!(
            sw,
            mmn,
            stencil,
            symmetry,
            dis_iterations,
            dis_tolerance,
            dis_window,
            mix_ratio,
        )
        if dis_iterations > 0
            _fast_extract_and_align_sawf_subspace!(
                sw.dw.frames,
                amn,
                windows,
                symmetry;
                reference_frames = init_sawf.frames,
            )
        else
            copyto!(sw.dw.frames, init_sawf.frames)
        end
        w = _fast_workspace(sw.dw.frames, mmn.num_neighbors)
        disentangle_ms = _fast_elapsed_ms(started)
        z_steps = disentangled.z_steps
        z_history = disentangled.z_history
        z_converged = disentangled.z_converged
        z_initial_omega_i = disentangled.z_initial_omega_i
        z_final_omega_i = disentangled.z_final_omega_i
        included_bands = windows.included_bands
        outer_indices = windows.outer
        frozen_indices = windows.frozen
        hold_before_localization =
            !z_converged && dis_iterations > 0 && disentanglement_limit_policy == :strict_hold
        started = time_ns()
        solved =
            hold_before_localization ?
            _fast_evaluate_without_localization!(
                w,
                mmn,
                stencil,
                symmetry;
                initial_centers,
                outer_indices = windows.outer,
                frozen_indices = windows.frozen,
            ) :
            _fast_localize!(
                w,
                mmn,
                stencil,
                iterations,
                tolerance,
                window;
                symmetry,
                initial_centers,
                outer_indices = windows.outer,
                frozen_indices = windows.frozen,
                u_optimizer,
                lbfgs_memory = lbfgs_mem,
            )
    elseif run_disentanglement
        windows =
            fixed_windows !== nothing ? fixed_windows :
            _fast_window_masks(
                eig,
                input.num_wann,
                win_min,
                win_max,
                froz_min,
                froz_max;
                frozen_states,
                band_block_labels = effective_block_labels,
            )
        dw = _fast_disentanglement_workspace(
            _fast_initial_disentanglement_frames(amn, windows),
            windows,
            mmn,
            stencil,
        )
        init_ms = _fast_elapsed_ms(started)
        started = time_ns()
        disentangled = _fast_disentangle!(
            dw,
            mmn,
            stencil,
            dis_iterations,
            dis_tolerance,
            dis_window,
            mix_ratio,
        )
        _fast_extract_and_align_subspace!(dw.frames, eig, amn, windows)
        w = _fast_workspace(dw.frames, mmn.num_neighbors)
        disentangle_ms = _fast_elapsed_ms(started)
        z_steps = disentangled.z_steps
        z_history = disentangled.z_history
        z_converged = disentangled.z_converged
        z_initial_omega_i = disentangled.z_initial_omega_i
        z_final_omega_i = disentangled.z_final_omega_i
        included_bands = windows.included_bands
        outer_indices = windows.outer
        frozen_indices = windows.frozen
        hold_before_localization =
            !z_converged && dis_iterations > 0 && disentanglement_limit_policy == :strict_hold
        started = time_ns()
        solved =
            hold_before_localization ?
            _fast_evaluate_without_localization!(
                w,
                mmn,
                stencil,
                symmetry;
                outer_indices = windows.outer,
                frozen_indices = windows.frozen,
            ) :
            _fast_localize!(
                w,
                mmn,
                stencil,
                iterations,
                tolerance,
                window;
                outer_indices = windows.outer,
                frozen_indices = windows.frozen,
                u_optimizer,
                lbfgs_memory = lbfgs_mem,
            )
    else
        frames =
            symmetry isa FastStarGauge ? _fast_initial_sawf_frames(amn, symmetry) :
            _fast_initial_frames(amn)
        w = _fast_workspace(frames, mmn.num_neighbors)
        initial_centers =
            use_sawf && projection_basis !== nothing ?
            _fast_initial_sawf_centers(projection_basis, symmetry.representation) : nothing
        init_ms = _fast_elapsed_ms(started)
        disentangle_ms = 0.0
        z_steps = 0
        z_history = Float64[]
        z_converged = true
        z_initial_omega_i = z_final_omega_i = NaN
        included_bands =
            fixed_windows !== nothing ? fixed_windows.included_bands : trues(input.num_bands, nk)
        outer_indices =
            fixed_windows !== nothing ? fixed_windows.outer :
            [collect(1:input.num_bands) for _ in 1:nk]
        frozen_indices =
            fixed_windows !== nothing ? fixed_windows.frozen :
            _fast_frozen_indices(
                eig,
                froz_min,
                froz_max;
                frozen_states,
                band_block_labels = effective_block_labels,
            )
        started = time_ns()
        solved = _fast_localize!(
            w,
            mmn,
            stencil,
            iterations,
            tolerance,
            window;
            symmetry,
            initial_centers,
            u_optimizer,
            lbfgs_memory = lbfgs_mem,
        )
    end
    solve_ms = _fast_elapsed_ms(started)
    final_status, final_stop = solved.status, solved.stop
    if run_disentanglement &&
       !z_converged &&
       dis_iterations > 0 &&
       !(
           solved.status in
           (WannierContracts.LOCALIZATION_FAILED, WannierContracts.SINGULAR_LOCALIZATION)
       )
        final_status = WannierContracts.MAX_ITERATIONS
        final_stop =
            hold_before_localization ? "DISENTANGLEMENT_MAX_STEPS_STRICT_HOLD" :
            (
                solved.status == WannierContracts.COMPLETED ?
                "DISENTANGLEMENT_MAX_ITERATIONS_LOCALIZATION_CONVERGED" : "MAX_ITERATIONS_REACHED"
            )
    end
    trials = z_steps + solved.trials
    started = time_ns()
    tb =
        (compute_tb || write_model_h5) ?
        _fast_tight_binding(
            input,
            w,
            eig,
            stencil,
            Float64(wigner_seitz_tolerance),
            Int(wigner_seitz_search_size),
        ) :
        (;
            r_vectors = zeros(Int, 3, 0),
            degeneracies = Int[],
            hamiltonian_r = zeros(ComplexF64, input.num_wann, input.num_wann, 0),
            position_r = zeros(ComplexF64, input.num_wann, input.num_wann, 3, 0),
            hamiltonian_hermiticity = NaN,
            position_hermiticity = NaN,
            ws_error = 0.0,
        )
    tb_ms = _fast_elapsed_ms(started)
    pure_compute_ms = init_ms + disentangle_ms + solve_ms + tb_ms
    output_dir === nothing || mkpath(output_dir)
    model_h5_path = write_model_h5 ? joinpath(output_dir, "model.h5") : nothing
    summary_json_path = write_summary_json ? joinpath(output_dir, "summary.json") : nothing
    checkpoint_h5_path =
        purpose == :qualification ? joinpath(output_dir, "native.wannierization.h5") : nothing
    started = time_ns()
    model_h5_path === nothing || _fast_write_model(
        model_h5_path,
        input,
        w,
        tb,
        Float64(wigner_seitz_tolerance),
        Int(wigner_seitz_search_size),
    )
    h5_ms = _fast_elapsed_ms(started)
    # The JSON timing snapshot precedes qualification by contract; returned timings include it.
    snapshot = (;
        read_ms,
        init_ms,
        disentangle_ms,
        solve_ms,
        tb_ms,
        h5_ms,
        summary_ms = 0.0,
        qualification_ms = 0.0,
        pure_compute_ms,
        total_ms = _fast_elapsed_ms(total_started),
    )
    started = time_ns()
    if summary_json_path !== nothing
        summary = Dict{String, Any}(
            "case" => String(case_name),
            "purpose" => String(purpose),
            "status" => string(final_status),
            "stop" => final_stop,
            "Z_steps" => z_steps,
            "z_steps" => z_steps,
            "disentangle_ms" => disentangle_ms,
            "pure_compute_ms" => pure_compute_ms,
            "U_steps" => solved.u_steps,
            "trials" => trials,
            "failed_trials" => solved.failed_trials,
            "initial_objective" => _fast_json_float(solved.initial_objective),
            "spreads" => [_fast_json_float(value) for value in w.spreads],
            "centers" => [_fast_json_float(value) for value in vec(w.centers)],
            "final_omega_total_A2" => _fast_json_float(sum(w.spreads)),
            "Julia_threads" => Threads.nthreads(),
            "BLAS_threads" => LinearAlgebra.BLAS.get_num_threads(),
            "MPI_initialized" => _fast_mpi_initialized(),
            "engine" => "fast_wannier_engine_v1",
            "u_optimizer" => String(u_optimizer),
            "lbfgs_memory" => lbfgs_mem,
            "timings_ms" => snapshot,
        )
        if window_sewing_diagnostic !== nothing
            summary["window_sewing_cleaned"] = window_sewing_diagnostic.cleaned
            summary["window_sewing_max_raw_unitarity_error"] =
                _fast_json_float(window_sewing_diagnostic.max_raw_unitarity_error)
            summary["window_sewing_max_cross_leakage"] =
                _fast_json_float(window_sewing_diagnostic.max_cross_leakage)
            summary["window_sewing_max_cleaned_unitarity_error"] =
                _fast_json_float(window_sewing_diagnostic.max_cleaned_unitarity_error)
        end
        if pdwf_resolved !== nothing
            summary["pdwf"] = pdwf_resolved.diagnostics
        end
        _fast_write_summary(summary_json_path, summary)
    end
    summary_ms = _fast_elapsed_ms(started)
    started = time_ns()
    if checkpoint_h5_path !== nothing
        base_checkpoint_state = (;
            input,
            w,
            stencil,
            solved,
            conv_tol = tolerance,
            z_steps,
            z_history,
            included_bands,
            final_status,
            final_stop,
            z_mix_ratio = mix_ratio,
            symmetry,
            u_optimizer,
            lbfgs_memory = lbfgs_mem,
            window_sewing_diagnostic,
        )
        checkpoint_state =
            pdwf_resolved === nothing ? base_checkpoint_state :
            merge(base_checkpoint_state, (; outer_indices, frozen_indices, pdwf_resolved))
        checkpoint_writer(checkpoint_h5_path, checkpoint_state)
    end
    qualification_ms = checkpoint_h5_path === nothing ? 0.0 : _fast_elapsed_ms(started)
    timings_ms = (;
        read_ms,
        init_ms,
        disentangle_ms,
        solve_ms,
        tb_ms,
        h5_ms,
        summary_ms,
        qualification_ms,
        pure_compute_ms,
        total_ms = _fast_elapsed_ms(total_started),
    )
    base_result = (;
        status = final_status,
        stop = final_stop,
        purpose,
        v_matrix = w.frames,
        centers = w.centers,
        spreads = w.spreads,
        initial_objective = solved.initial_objective,
        final_omega_total = sum(w.spreads),
        z_steps,
        z_converged,
        z_initial_omega_i,
        z_final_omega_i,
        disentanglement_objective_history = z_history,
        localization_objective_history = solved.objective_history,
        included_bands,
        outer_indices,
        frozen_indices,
        disentanglement_strict_hold = hold_before_localization,
        disentangle_ms,
        pure_compute_ms,
        u_steps = solved.u_steps,
        trials,
        failed_trials = solved.failed_trials,
        max_isometry_error = solved.max_isometry_error,
        max_frame_covariance_error = solved.max_frame_covariance_error,
        hamiltonian_hermiticity = tb.hamiltonian_hermiticity,
        position_hermiticity = tb.position_hermiticity,
        model_h5_path,
        summary_json_path,
        checkpoint_h5_path,
        r_vectors = tb.r_vectors,
        hamiltonian_r = tb.hamiltonian_r,
        position_r = tb.position_r,
        lattice = input.real_lattice,
        stencil,
        window_sewing_diagnostic,
        timings_ms,
    )
    pdwf_resolved === nothing && return base_result
    return merge(
        base_result,
        (;
            pdwf_resolution = pdwf_resolved.resolution,
            pdwf_diagnostics = pdwf_resolved.diagnostics,
        ),
    )
end

"""
    construct_wannier_functions_fast(; win_file, eig_file, mmn_file, amn_file, output_dir, ...)

Run the standalone ordinary SMV or magnetic SAWF engine in the native EIG/MMN gauge.
Return accepted frames, Cartesian centers (Angstrom), spreads (Angstrom squared),
unit-degeneracy real-space operators and separately measured phase timings.
Qualification adds a post-export, nonresumable accepted-state checkpoint using the
current checkpoint writer; it does not establish production eligibility.
SAWF requires band_representation and symmetry_plan or projection_basis. Outer-only
and frozen-window disentanglement require star-constant, closed magnetic windows.
symmetry_tolerance controls representation validation,
while covariance_tolerance independently gates the accepted Wannier frames.
When slicing a tighter outer window from a wider prebuilt `band_representation`,
`clean_window_sewing = true` optionally polar-cleans bounded subblock residuals up to
`window_sewing_clean_tolerance` (capped at `1e-3`).
"""
function construct_wannier_functions_fast(;
    win_file::AbstractString,
    eig_file::AbstractString,
    mmn_file::AbstractString,
    amn_file::AbstractString,
    output_dir::AbstractString,
    case_name::AbstractString = "case",
    purpose::Symbol = :performance,
    band_representation::Union{Nothing, SymmetryFoundation.BandRepresentation} = nothing,
    symmetry_plan::Union{Nothing, SymmetryFoundation.WannierSymmetryPlan} = nothing,
    projection_basis::Union{Nothing, WannierProjection.WannierProjectionBasis} = nothing,
    num_iter::Union{Nothing, Integer} = nothing,
    conv_tol::Union{Nothing, Real} = nothing,
    conv_window::Union{Nothing, Integer} = nothing,
    dis_num_iter::Union{Nothing, Integer} = nothing,
    dis_conv_tol::Union{Nothing, Real} = nothing,
    dis_conv_window::Union{Nothing, Integer} = nothing,
    dis_win_min::Union{Nothing, Real} = nothing,
    dis_win_max::Union{Nothing, Real} = nothing,
    dis_froz_min::Union{Nothing, Real} = nothing,
    dis_froz_max::Union{Nothing, Real} = nothing,
    dis_proj_min::Union{Nothing, Real} = nothing,
    dis_proj_max::Union{Nothing, Real} = nothing,
    dis_proj_auto::Bool = false,
    dis_mix_ratio::Union{Nothing, Real} = nothing,
    u_optimizer::Symbol = :fletcher_reeves,
    lbfgs_memory::Integer = 15,
    symmetry_tolerance::Real = 1.0e-8,
    covariance_tolerance::Real = 1.0e-9,
    clean_window_sewing::Bool = false,
    window_sewing_clean_tolerance::Real = 1.0e-4,
    wigner_seitz_tolerance::Real = 1.0e-5,
    wigner_seitz_search_size::Integer = 3,
    write_model_h5::Bool = true,
    write_summary_json::Bool = true,
    checkpoint_writer = nothing,
)
    total_started = time_ns()
    for filename in (win_file, eig_file, mmn_file, amn_file)
        isfile(filename) || throw(ArgumentError("input file does not exist: $filename"))
    end
    started = time_ns()
    input = _fast_read_win(win_file)
    nk = size(input.kpoints, 1)
    eig = _fast_read_eig(eig_file, input.num_bands, nk)
    mmn = _fast_read_mmn(mmn_file)
    amn = _fast_read_amn(amn_file)
    read_ms = _fast_elapsed_ms(started)
    return solve_wannier_functions_fast(
        input,
        eig,
        mmn,
        amn;
        output_dir,
        case_name,
        purpose,
        band_representation,
        symmetry_plan,
        projection_basis,
        num_iter,
        conv_tol,
        conv_window,
        dis_num_iter,
        dis_conv_tol,
        dis_conv_window,
        dis_win_min,
        dis_win_max,
        dis_froz_min,
        dis_froz_max,
        dis_proj_min,
        dis_proj_max,
        dis_proj_auto,
        dis_mix_ratio,
        u_optimizer,
        lbfgs_memory,
        symmetry_tolerance,
        covariance_tolerance,
        clean_window_sewing,
        window_sewing_clean_tolerance,
        wigner_seitz_tolerance,
        wigner_seitz_search_size,
        write_model_h5,
        write_summary_json,
        checkpoint_writer,
        read_ms,
        total_started,
    )
end
