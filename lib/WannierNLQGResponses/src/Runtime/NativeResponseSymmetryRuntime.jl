import ..Core: native_spin_velocity_source_kind

"""Keep direct low-dimensional operations on physical axes without auxiliary translations.

The existing three-axis Cartesian action, orbital representation and spin checks
remain unchanged. Missing reference directions are not a new translation group.
Complete 3x3 inputs keep their original operation contract.
"""
function validate_native_physical_symmetry(input, operations)
    d = native_physical_dimension(input)
    d == 3 && return nothing
    for operation in operations
        rotation = operation.rotation_fractional
        all(iszero, rotation[1:d, (d + 1):3]) && all(iszero, rotation[(d + 1):3, 1:d]) ||
            throw(ArgumentError("symmetry operation mixes physical and auxiliary directions"))
        all(iszero, operation.translation_fractional[(d + 1):3]) || throw(
            ArgumentError(
                "direct low-dimensional symmetry cannot translate along auxiliary directions",
            ),
        )
    end
    return nothing
end

"""Write a native operation declaration after validating its fixed-orbital group representation."""
function write_native_response_symmetry(
    path::AbstractString,
    input::AbstractNativeModelInput,
    operations,
)
    validate_native_physical_symmetry(input, operations)
    input isa AnalyticKInput &&
        !input.periodic &&
        throw(ArgumentError("native symmetry requires a periodic model"))
    validate_point_orbital_group(input, operations)
    return write_native_symmetry_artifact(path, input, operations)
end

"""Construct a hard-validated model-specific symmetry plan, without material qualification."""
function build_native_response_symmetry_plan(cfg, ctx, specs, path; loaded = nothing)
    input=cfg.native_model_input
    input isa NonorthogonalLocalizedInput && throw(
        ArgumentError(
            "response symmetry reduction is unsupported for nonorthogonal localized models",
        ),
    )
    input isa AnalyticKInput &&
        !input.periodic &&
        throw(ArgumentError("nonperiodic symmetry reduction is unsupported"))
    artifact=read_native_response_symmetry(path)
    _validate_native_input_admission(input, ctx.native_admission)
    validate_native_response_symmetry_model(artifact, input)
    validate_native_physical_symmetry(input, artifact.operations)
    geometries=validate_point_orbital_group(input, artifact.operations)
    operations=ResponseSymmetryOperation[
        ResponseSymmetryOperation(
            op.rotation_fractional,
            op.translation_fractional,
            geometry.rotation,
            op.antiunitary,
        ) for (op, geometry) in zip(artifact.operations, geometries)
    ]
    _validate_response_point_group(
        operations;
        cartesian_tolerance = 1e-10,
        fail_on_cartesian_residual = true,
    )
    effective = _response_symmetry_effective_operations(cfg, specs, operations)
    active_operations = effective.operations
    if length(active_operations) != length(operations)
        _validate_response_point_group(
            active_operations;
            cartesian_tolerance = 1e-10,
            fail_on_cartesian_residual = true,
        )
    end
    active_artifact_ops = [
        op for (op, rop) in zip(artifact.operations, operations) if any(
            a -> _response_symmetry_operation_key(a) == _response_symmetry_operation_key(rop),
            active_operations,
        )
    ]
    policy = _response_symmetry_policy(cfg.response_symmetry_policy)
    mode=_response_symmetry_kmesh_mode(cfg.response_symmetry_kmesh_mode)
    calculation=only(unique(spec.calculation for spec in specs))
    finite_region = cfg.integration_bounds !== nothing
    adaptive = cfg.integration_algorithm isa HAdaptiveCubature
    explanation = calculation == :kslice || mode == :full || finite_region
    quantities = unique(spec.quantity for spec in specs)
    if !explanation &&
       any(q -> q in (:intrinsic_ahc, :orbital_magnetization), quantities) &&
       cfg.band_selection != -1
        throw(
            ArgumentError(
                "Response symmetry IBZ reduction for intrinsic_ahc/orbital_magnetization requires band_selection=-1 (all bands) or kmesh_mode=\"full\".",
            ),
        )
    end
    lattice, _=point_orbital_geometry(input)
    reciprocal=reciprocal_lattice(lattice)
    points=Vector{Float64}[]
    if calculation==:kslice
        counts=Int[x for x in cfg.k_mesh]
        axes=validate_kslice_input(
            counts,
            collect(cfg.kslice_origin),
            collect(cfg.kslice_vector_1),
            collect(cfg.kslice_vector_2),
            collect(cfg.tensor_indices),
            tensor_axis_limits(first(specs), cfg.spatial_dimension),
        )
        grid,
        _,
        _=make_kslice_grid(
            counts,
            axes,
            collect(cfg.kslice_origin),
            collect(cfg.kslice_vector_1),
            collect(cfg.kslice_vector_2),
        )
        for index in 1:length(grid)
            fractional=zeros(3);
            kslice_kpoint!(fractional, grid, index)
            push!(points, transpose(reciprocal)*fractional)
        end
    else
        grid=_integral_k_grid(cfg.k_mesh)
        for index in 1:length(grid)
            fractional=zeros(3);
            integral_kpoint!(fractional, grid, index)
            push!(points, transpose(reciprocal)*fractional)
        end
    end
    base_point_count=length(points)
    offsets=sort!(collect(union((fourier_task_offset_signatures(cfg, spec) for spec in specs)...)))
    q_cart_list = if cfg.photon_momentum_path !== nothing
        unique(
            Vector{Float64}[
                collect(Float64, g.photon_momentum) for g in cfg.photon_momentum_path.groups
            ],
        )
    else
        Vector{Float64}[collect(Float64, cfg.photon_momentum)]
    end
    validation_points = Vector{Float64}[]
    for point in points, offset in offsets
        fd_shift = cfg.finite_difference_step .* collect(offset[1])
        if offset[2] == 0
            push!(validation_points, point .+ fd_shift)
        else
            for qv in q_cart_list
                push!(validation_points, point .+ fd_shift .+ (0.5 * offset[2]) .* qv)
            end
        end
    end
    # Derive the true maximum derivative order required by all specs, including 3rd-order analytic BCQC.
    plan=bundle_matrix_element_plan(specs, cfg, collect(cfg.tensor_indices))
    berry_order =
        cfg.berry_multipole !== nothing && any(q -> q in BERRY_MULTIPOLE_QUANTITIES, quantities) ?
        (cfg.berry_multipole.local_derivative_order + 1) : 0
    kslice_geom_order =
        cfg.derivative_backend == :analytic &&
        any(q -> q == :berry_curvature_quadrupole, quantities) ? 3 :
        cfg.derivative_backend == :analytic && any(q -> q == :berry_curvature_dipole, quantities) ?
        2 : 0
    geom_plan_order =
        plan.geometry_derivatives === nothing ? 0 : plan.geometry_derivatives.maximum_order
    order = max(
        has_capability(plan, HAMILTONIAN_SECOND_DERIVATIVES) ? 2 :
        has_capability(plan, HAMILTONIAN_DERIVATIVES) ? 1 : 0,
        berry_order,
        kslice_geom_order,
        geom_plan_order,
    )
    warning_messages = String[]
    cov_status = "PASS"
    cov_residual = 0.0
    cov_scope =
        input isa RealSpaceTBInput ? "whole_domain_real_space_derivative_bounds" :
        "point_orbital_mesh"
    cov_failed = false
    failure_msg = ""
    spin_vel_source_kind = native_spin_velocity_source_kind(input)
    spin_vel_checked = false
    has_spin_vel_task = any(
        q -> q in (SPIN_HALL_QUANTITIES..., :injection_spin_current, :shift_spin_current),
        quantities,
    )
    if !explanation &&
       :orbital_magnetization in quantities &&
       (
           (loaded !== nothing && loaded.orbital !== nothing) ||
           cfg.orbital_input_semantics != :defined_finite_model
       )
        cov_failed = true
        failure_msg = "orbital_magnetization with external material_completion operators lacks independent F/B/C covariance qualification for the active magnetic group"
    end
    if !cov_failed && has_spin_vel_task && spin_vel_source_kind == :explicit_independent_analytic
        cov_failed = true
        failure_msg = "explicit independent analytic spin-velocity callbacks lack whole-domain covariance qualification for the active magnetic group"
    end
    if !cov_failed
        if input isa RealSpaceTBInput
            try
                covariance = validate_point_orbital_covariance(
                    input,
                    active_artifact_ops,
                    validation_points;
                    max_order = order,
                    whole_domain = true,
                )
                cov_residual = covariance.maximum_absolute_residual
                cov_scope = covariance.scope
                spin_vel_checked = get(covariance, :spin_velocity_checked, false)
            catch exc
                if exc isa ArgumentError &&
                   occursin("NATIVE_SYMMETRY_COVARIANCE_FAILED", sprint(showerror, exc))
                    cov_failed = true
                    failure_msg = sprint(showerror, exc)
                else
                    rethrow()
                end
            end
        elseif !explanation && adaptive
            cov_failed = true
            cov_scope = "uncertified_adaptive_analytic_callback"
            failure_msg = "AnalyticKInput under HAdaptiveCubature cannot certify off-grid cubature node covariance"
        else
            try
                covariance = validate_point_orbital_covariance(
                    input,
                    active_artifact_ops,
                    validation_points;
                    max_order = order,
                )
                cov_residual = covariance.maximum_absolute_residual
            catch exc
                if exc isa ArgumentError &&
                   occursin("NATIVE_SYMMETRY_COVARIANCE_FAILED", sprint(showerror, exc))
                    cov_failed = true
                    failure_msg = sprint(showerror, exc)
                else
                    rethrow()
                end
            end
        end
    end
    if cov_failed
        cov_status = "FAIL"
        if !explanation && policy == :strict
            error(
                "RESPONSE_SYMMETRY_COVARIANCE_REJECTED: $(failure_msg); use a covariance-qualified model or policy=\"diagnostic\".",
            )
        elseif !explanation && policy == :diagnostic
            fallback_msg = "native response symmetry covariance validation failed under diagnostic policy ($(failure_msg)); falling back to full unprojected evaluation"
            @warn fallback_msg
            push!(warning_messages, fallback_msg)
            explanation = true
        else
            warn_msg = "native response symmetry covariance validation failed in explanation-only mode ($(failure_msg))"
            @warn warn_msg
            push!(warning_messages, warn_msg)
        end
    end
    _validate_native_input_admission(input, ctx.native_admission)
    validate_native_response_symmetry_source(artifact)
    orbits =
        explanation || adaptive ?
        (
            representatives = collect(1:length(points)),
            multiplicities = ones(Int, length(points)),
            full_kpoint_count = length(points),
        ) : response_symmetry_kmesh_orbits(cfg.k_mesh, active_operations)
    tensors=ResponseTensorSymmetryPlan[
        _response_tensor_symmetry_plan(
            quantity,
            _response_symmetry_tensor_spatial_dimension(quantity, cfg.spatial_dimension),
            active_operations;
            numerical_reduction = !explanation,
        ) for quantity in quantities
    ]
    report=Dict{String, Any}(
        "status"=>cov_failed ? "NATIVE_MODEL_COVARIANCE_FAILED" : "NATIVE_MODEL_VALIDATED",
        "basis"=>"fixed_orthogonal_point_orbitals",
        "covariance_max_absolute_residual"=>cov_failed ? nothing : cov_residual,
        "covariance_validation_scope"=>cov_scope,
        "covariance_max_order"=>order,
        "validated_point_count"=>input isa RealSpaceTBInput ? base_point_count :
                                 length(validation_points),
        "base_point_count"=>base_point_count,
        "material_production_eligible"=>false,
        "qualification_cache"=>"DISABLED_REVALIDATE_EVERY_RUN",
        "effective_constraint_subgroup"=>Dict{String, Any}(
            "kind" => effective.constraint_kind,
            "operation_count" => length(active_operations),
            "full_operation_count" => length(operations),
            "q_vectors_inv_ang" => effective.q_vectors,
        ),
        "native_binding"=>Dict(
            "artifact_source_identity"=>scientific_file_identity(artifact.source_state),
            "model_definition_source_identity"=>scientific_file_identity(artifact.definition_state),
            "model_binding"=>"complete_definition_byte_comparison/1",
        ),
    )
    if has_spin_vel_task || spin_vel_source_kind == :explicit_independent_six_operator
        report["spin_velocity_source_kind"] = string(spin_vel_source_kind)
        report["spin_velocity_covariance_checked"] = spin_vel_checked
    end
    if :third_harmonic_generation in quantities
        report["third_harmonic_full_magnetic_classification"] =
            _third_harmonic_full_magnetic_annotation(3, operations)
    end
    return ResponseSymmetryExecutionPlan(
        artifact.source_path,
        "", # Legacy checksum slot is unused for native schema2; report uses native_binding.
        NATIVE_RESPONSE_SYMMETRY_SCHEMA,
        false,
        false,
        "", # Model equality was established by complete bytes above.
        "NOT_APPLICABLE",
        policy,
        mode,
        explanation,
        :COMPUTATION_READY,
        cov_status,
        cov_failed ? nothing : cov_residual,
        1e-8,
        warning_messages,
        active_operations,
        orbits.representatives,
        orbits.multiplicities,
        orbits.full_kpoint_count,
        tensors,
        report,
    )
end
