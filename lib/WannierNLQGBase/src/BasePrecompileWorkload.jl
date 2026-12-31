# Minimal stdlib-only precompile workload owned by WannierNLQGBase.
# Keeps WannierNLQGBase [deps] strictly limited to Julia standard libraries while
# compiling core models, ESKernel dense LAPACK workspaces, workspace planning,
# real-space symmetry projection, mmap-typed packed views, and text/NAO I/O
# directly into WannierNLQGBase.

# Respect PrecompileTools ablation preferences without adding third-party dependencies.
function _base_precompile_workload_enabled()
    pt_prefs = Base.get_preferences(Base.UUID("aea7be01-6a6a-4083-8856-8a6e6704d82a"))
    get(pt_prefs, "precompile_workloads", true) === false && return false
    base_prefs = Base.get_preferences(Base.UUID("3546cd38-d7fa-48a0-8eab-4b90ac466f33"))
    get(base_prefs, "precompile_workload", true) === false && return false
    return true
end

# Probe Julia 1.12+ native inferred-MethodInstance tagging hooks safely via pure Base.Libc.Libdl.
# Returns valid function pointers on Julia 1.12+ (including 1.13) when exported by the loaded
# libjulia-internal image, and (C_NULL, C_NULL) on Julia 1.10-1.11 where PrecompileTools uses
# Core.Compiler.Timings natively (avoiding missing-symbol dlsym failures on Julia 1.11.x).
function _inferred_tagging_hook_ptrs()::Tuple{Ptr{Cvoid}, Ptr{Cvoid}}
    @static if VERSION >= v"1.12.0-DEV"
        flags = Base.Libc.Libdl.RTLD_LAZY | Base.Libc.Libdl.RTLD_NOLOAD
        for pass in 1:2
            libs = if pass == 1
                ("libjulia-internal",)
            else
                String[
                    path for path in Base.Libc.Libdl.dllist() if
                    occursin("libjulia-internal", lowercase(basename(path)))
                ]
            end
            for lib in libs
                hnd = Base.Libc.Libdl.dlopen(lib, flags; throw_error = false)
                hnd === nothing && continue
                try
                    enable_ptr = Base.Libc.Libdl.dlsym(
                        hnd,
                        :jl_tag_newly_inferred_enable;
                        throw_error = false,
                    )
                    disable_ptr = Base.Libc.Libdl.dlsym(
                        hnd,
                        :jl_tag_newly_inferred_disable;
                        throw_error = false,
                    )
                    if enable_ptr !== nothing &&
                       disable_ptr !== nothing &&
                       enable_ptr != C_NULL &&
                       disable_ptr != C_NULL
                        return (enable_ptr::Ptr{Cvoid}, disable_ptr::Ptr{Cvoid})
                    end
                finally
                    Base.Libc.Libdl.dlclose(hnd)
                end
            end
        end
        return (C_NULL, C_NULL)
    else
        return (C_NULL, C_NULL)
    end
end

# Return whether both Julia 1.12+ native inferred-tagging C hooks are available in this process.
function _has_inferred_tagging_hooks()::Bool
    enable_ptr, disable_ptr = _inferred_tagging_hook_ptrs()
    return enable_ptr != C_NULL && disable_ptr != C_NULL
end

# Enable Julia 1.12+ native inferred-MethodInstance tagging during precompilation.
# PrecompileTools v1.2.1 relies on Core.Compiler.Timings, which is live on Julia 1.10-1.11
# but became a no-op stub on Julia 1.13 and leaves external and runtime-dispatched
# specializations untagged. Callers wrap `@compile_workload` from the outside so
# PrecompileTools >= 1.3.x inner disable never terminates tagging prematurely, and
# Julia 1.10-1.11 compile this to a zero-overhead passthrough.
function _precompile_with_inferred_tagging(f::F) where {F}
    @static if VERSION >= v"1.12.0-DEV"
        generating = ccall(:jl_generating_output, Cint, ()) == 1
        enable_ptr, disable_ptr = generating ? _inferred_tagging_hook_ptrs() : (C_NULL, C_NULL)
        active = enable_ptr != C_NULL && disable_ptr != C_NULL
        active && ccall(enable_ptr, Cvoid, ())
        try
            return f()
        finally
            active && ccall(disable_ptr, Cvoid, ())
        end
    else
        return f()
    end
end

# Return Cartesian rank and canonical component index tuples for one real-space operator kind.
function _precompile_operator_components_spec(kind::Core.RealSpaceOperatorKind)
    if kind == Core.REAL_SPACE_HAMILTONIAN
        return 0, NTuple{2, Int8}[(Int8(0), Int8(0))]
    elseif kind in (
        Core.REAL_SPACE_POSITION,
        Core.REAL_SPACE_HAMILTONIAN_WEIGHTED_CONNECTION,
        Core.REAL_SPACE_HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP,
        Core.REAL_SPACE_AXIAL_DERIVATIVE_OVERLAP,
        Core.REAL_SPACE_SPIN,
        Core.REAL_SPACE_SPIN_TIMES_HAMILTONIAN,
    )
        return 1, NTuple{2, Int8}[(Int8(axis), Int8(0)) for axis in 1:3]
    else
        return 2, NTuple{2, Int8}[(Int8(a), Int8(b)) for a in 1:3 for b in 1:3]
    end
end

# Supply default placeholder values for optional OperatorBundleManifest fields during precompilation.
function _precompile_manifest_default(T)
    Nothing in Base.uniontypes(T) && return nothing
    T === String && return "NOT_RECORDED"
    T === Bool && return false
    T === Vector{String} && return String[]
    T === Dict{String, Any} && return Dict{String, Any}()
    throw(ArgumentError("unexpected manifest field type $T"))
end

# Allocate a pure-stdlib ReinterpretArray matching HDF5.readmmap concrete ComplexF64 view types.
function _precompile_mmap_complex_payload(n_elements::Int)
    return reinterpret(ComplexF64, zeros(UInt8, 16 * n_elements))
end

# Construct a single shared mmap-typed Packed component load matching real HDF5.readmmap types.
# Reused by WannierNLQGBase, WannierNLQGResponses, and the Fast type-equality regression guard.
function _precompile_packed_mmap_components(
    tb::Core.TightBindingModel,
    bundle_path::String;
    operator_kinds = Core.REAL_SPACE_OPERATOR_REGISTRY,
    profile::Symbol = :full,
)
    n = tb.num_orbitals
    nr = tb.num_r_vectors
    block_len = n * n * nr
    kinds = Core.RealSpaceOperatorKind[kind for kind in operator_kinds]
    total_blocks = sum(length(last(_precompile_operator_components_spec(k))) for k in kinds)
    payload = _precompile_mmap_complex_payload(total_blocks * block_len)

    # Onsite spin Pauli-like matrices for consistent spin-velocity operator entries.
    s0 = zeros(ComplexF64, n, n, 3)
    for i in 1:n
        s0[i, i, 3] = isodd(i) ? 1.0 : -1.0
        if i < n && isodd(i)
            s0[i, i + 1, 1] = 1.0
            s0[i + 1, i, 1] = 1.0
            s0[i, i + 1, 2] = -im
            s0[i + 1, i, 2] = im
        end
    end

    components =
        Dict{Core.RealSpaceOperatorKind, Dict{NTuple{2, Int8}, AbstractArray{ComplexF64, 3}}}()
    entries = IO.OperatorBundleIndexEntry[]
    offset = 0
    for kind in kinds
        rk, tuples = _precompile_operator_components_spec(kind)
        kind_map = Dict{NTuple{2, Int8}, AbstractArray{ComplexF64, 3}}()
        for idx_pair in tuples
            view_block = reshape(@view(payload[(offset + 1):(offset + block_len)]), n, n, nr)
            if kind == Core.REAL_SPACE_HAMILTONIAN
                copyto!(view_block, tb.hamiltonian_r)
            elseif kind == Core.REAL_SPACE_POSITION
                copyto!(view_block, @view(tb.position_r[:, :, Int(idx_pair[1]), :]))
            elseif kind == Core.REAL_SPACE_SPIN
                a = Int(idx_pair[1])
                view_block[:, :, 1] .= @view(s0[:, :, a])
            elseif kind == Core.REAL_SPACE_SPIN_TIMES_HAMILTONIAN
                a = Int(idx_pair[1])
                sa = @view(s0[:, :, a])
                for ri in 1:nr
                    view_block[:, :, ri] .= sa * @view(tb.hamiltonian_r[:, :, ri])
                end
            elseif kind == Core.REAL_SPACE_SPIN_TIMES_POSITION
                a, b = Int(idx_pair[1]), Int(idx_pair[2])
                sa = @view(s0[:, :, a])
                for ri in 1:nr
                    view_block[:, :, ri] .= sa * @view(tb.position_r[:, :, b, ri])
                end
            elseif kind == Core.REAL_SPACE_SPIN_TIMES_HAMILTONIAN_POSITION
                a, b = Int(idx_pair[1]), Int(idx_pair[2])
                sh0 = @view(s0[:, :, a]) * @view(tb.hamiltonian_r[:, :, 1])
                for ri in 1:nr
                    view_block[:, :, ri] .= sh0 * @view(tb.position_r[:, :, b, ri])
                end
            end
            kind_map[idx_pair] = view_block
            push!(
                entries,
                IO.OperatorBundleIndexEntry(
                    kind,
                    UInt8(rk),
                    idx_pair,
                    UInt64(offset),
                    UInt64(block_len),
                    (n, n, nr),
                    IO.operator_component_reference(kind, idx_pair),
                ),
            )
            offset += block_len
        end
        components[kind] = kind_map
    end

    centers = zeros(Float64, n, 3)
    for i in 1:n, axis in 1:3
        centers[i, axis] = real(tb.position_r[i, i, axis, 1]) / tb.r_degeneracies[1]
    end
    fractional = zeros(Float64, n, 3)
    inv_lat = inv(tb.lattice)
    for i in 1:n
        fractional[i, :] .= inv_lat * @view(centers[i, :])
    end

    fields = Dict{Symbol, Any}(
        :path => bundle_path,
        :profile => profile,
        :inventory => kinds,
        :num_orbitals => n,
        :lattice => tb.lattice,
        :r_vectors => tb.r_vectors,
        :degeneracies => tb.r_degeneracies,
        :entries => entries,
        :payload_length => length(payload),
        :publication_identity => bundle_path,
        :schema_version => IO.OPERATOR_BUNDLE_SCHEMA_VERSION,
        :wannier_centers_cartesian => centers,
        :wannier_centers_fractional => fractional,
        :wannier_center_policy => :keep_input,
        :real_space_replica_policy => :input,
        :minimum_distance_materialized => false,
        :mp_grid => (3, 3, 3),
        :wigner_seitz_tolerance => 1.0e-6,
        :wigner_seitz_search_size => 1,
        :replica_mapping_reference => "precompile",
        :derivative_overlap_source => "neighbor_pair_overlap",
        :derivative_overlap_completeness => "full_hilbert_space",
        :derivative_overlap_source_sha256 => repeat("2", 64),
        :derivative_overlap_algorithm_version => IO.FULL_DERIVATIVE_OVERLAP_ALGORITHM_VERSION,
        :operator_selection_mode => "inventory",
    )
    manifest = IO.OperatorBundleManifest(
        (
            (
                haskey(fields, name) ? fields[name] :
                _precompile_manifest_default(fieldtype(IO.OperatorBundleManifest, name))
            ) for name in fieldnames(IO.OperatorBundleManifest)
        )...,
    )
    return (
        manifest = manifest,
        components = components,
        read_mode = :mmap,
        fallback_reason = nothing,
        payload_owner = payload,
    )
end

# Build a TightBindingModel backed by the exact ReinterpretArray mmap view layout.
function _precompile_packed_mmap_tb(tb::Core.TightBindingModel)
    loaded = _precompile_packed_mmap_components(
        tb,
        "precompile_mmap.h5";
        operator_kinds = (Core.REAL_SPACE_HAMILTONIAN, Core.REAL_SPACE_POSITION),
        profile = :hamiltonian_position,
    )
    h_view = loaded.components[Core.REAL_SPACE_HAMILTONIAN][(Int8(0), Int8(0))]
    pos_views = Dict{NTuple{2, Int8}, typeof(h_view)}(
        (Int8(axis), Int8(0)) =>
            loaded.components[Core.REAL_SPACE_POSITION][(Int8(axis), Int8(0))] for axis in 1:3
    )
    packed_position = IO.PackedCartesianOperator(1, pos_views, size(h_view))
    return Core.TightBindingModel(
        tb.lattice,
        tb.num_orbitals,
        tb.num_r_vectors,
        tb.r_degeneracies,
        tb.r_vectors,
        h_view,
        packed_position;
        copy_data = false,
    )
end

# Exercise minimal pure-stdlib ABACUS CSR, OpenMX .scfout, wsvec, and EIG/MMN/AMN parsers.
function _precompile_base_io_roundtrips(directory::String, tb::Core.TightBindingModel)
    # Text TB and wsvec roundtrip.
    tb_path = joinpath(directory, "base_precompile_tb.dat")
    IO.write_wannier_tb(tb_path, tb)
    roundtrip = IO.read_wannier_tb(tb_path)
    @assert roundtrip.num_orbitals == 2

    wsvec_path = joinpath(directory, "base_precompile_wsvec.dat")
    open(wsvec_path, "w") do io
        println(io, "WannierNLQGBase precompile use_ws_distance=.true.")
        for col in 1:tb.num_r_vectors, left in 1:2, right in 1:2
            rv = @view(tb.r_vectors[:, col])
            println(
                io,
                lpad(rv[1], 5),
                lpad(rv[2], 5),
                lpad(rv[3], 5),
                lpad(left, 5),
                lpad(right, 5),
            )
            println(io, lpad(1, 5))
            println(io, lpad(0, 5), lpad(0, 5), lpad(0, 5))
        end
    end
    wsvec = IO.read_wannier_wsvec(wsvec_path, tb)
    @assert size(wsvec.translations) == (2, 2, tb.num_r_vectors)

    # External Wannier EIG / MMN / AMN parsers.
    eig_path = joinpath(directory, "base_precompile.eig")
    write(eig_path, "1 1 -1.0\n2 1 1.0\n1 2 -0.9\n2 2 1.1\n")
    @assert size(IO.read_wannier_eig(eig_path).data) == (2, 2)

    mmn_path = joinpath(directory, "base_precompile.mmn")
    mmn_data = zeros(ComplexF64, 2, 2, 1, 2)
    mmn_data[1, 1, 1, 1] = 1.0
    mmn_data[2, 2, 1, 1] = 1.0
    mmn_data[1, 1, 1, 2] = 1.0
    mmn_data[2, 2, 1, 2] = 1.0
    IO.write_wannier_mmn(mmn_path, IO.WannierMMN(2, 2, 1, mmn_data, Int[2 1], zeros(Int, 3, 1, 2)))
    @assert IO.read_wannier_mmn(mmn_path).num_bands == 2

    amn_path = joinpath(directory, "base_precompile.amn")
    write(
        amn_path,
        "base precompile amn\n2 2 1\n1 1 1 1.0 0.0\n2 1 1 0.0 0.0\n1 1 2 1.0 0.0\n2 1 2 0.0 0.0\n",
    )
    @assert IO.read_wannier_amn(amn_path).num_wannier == 1

    # Minimal ABACUS CSR nspin=1 fixture (2 orbitals: 2s or 1s+1s).
    ab_dir = joinpath(directory, "abacus_pc")
    ab_out = joinpath(ab_dir, "OUT.pc")
    mkpath(ab_out)
    write(joinpath(ab_dir, "X.orb"), "Element X\nLmax 0\nNumber of Sorbital--> 2\nSUMMARY END\n")
    write(
        joinpath(ab_dir, "STRU"),
        "ATOMIC_SPECIES\nX 1.0 X.upf\n\nNUMERICAL_ORBITAL\nX.orb\n\n" *
        "LATTICE_CONSTANT\n6.0\n\nLATTICE_VECTORS\n1.0 0.0 0.0\n0.0 1.0 0.0\n0.0 0.0 1.0\n\n" *
        "ATOMIC_POSITIONS\nDirect\nX\n0.0\n1\n0.0 0.0 0.0 0 0 0\n",
    )
    write(
        joinpath(ab_out, "data-HR-sparse_SPIN0.csr"),
        "STEP: 0\nMatrix Dimension of H(R): 2\nMatrix number of H(R): 1\n" *
        "0 0 0 4\n-0.5 0.1 0.1 0.5\n0 1 0 1\n0 2 4\n",
    )
    write(
        joinpath(ab_out, "data-SR-sparse_SPIN0.csr"),
        "STEP: 0\nMatrix Dimension of S(R): 2\nMatrix number of S(R): 1\n" *
        "0 0 0 4\n1.0 0.05 0.05 1.0\n0 1 0 1\n0 2 4\n",
    )
    write(
        joinpath(ab_out, "data-rR-sparse.csr"),
        "STEP: 0\nMatrix Dimension of r(R): 2\nMatrix number of r(R): 1\n" *
        "0 0 0\n2\n0.1 0.1\n1 0\n0 1 2\n0\n0\n",
    )
    ab_in = IO.read_abacus_localized_input(ab_dir)
    @assert ab_in.model.num_orbitals == 2

    # Minimal OpenMX binary version 3 .scfout fixture.
    omx_path = joinpath(directory, "base_precompile_v3.scfout")
    lat_omx = Float64[2.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 4.0]
    inv_lat_omx = 2.0 * pi .* inv(lat_omx)
    open(omx_path, "w") do io
        write(io, Int32[1, 12, 0, 0, 0, 0, 1])
        write(io, zeros(Float64, 4))
        write(io, zeros(Int32, 4))
        write(io, Int32[2, 0, 1, 0])
        write(io, vcat(zeros(1, 3), lat_omx))
        write(io, vcat(zeros(1, 3), inv_lat_omx))
        write(io, vcat(0.0, [0.1, 0.2, 0.3]))
        write(io, Float64[0.02 0.01; 0.01 -0.03])
        write(io, Float64[1.0 0.1; 0.1 1.2])
        write(io, Float64[0.05 0.0; 0.0 0.1])
        write(io, zeros(Float64, 2, 2))
        write(io, zeros(Float64, 2, 2))
        for _ in 1:6
            write(io, zeros(Float64, 2, 2))
        end
        write(io, Int32[2])
        write(io, Float64[-0.25, 300.0])
        write(io, zeros(Float64, 8))
        write(io, Int32[1])
        write(io, zeros(UInt8, 256))
    end
    omx_in =
        IO.read_openmx_localized_input(omx_path; format_version = "scfout_v3", byte_order = :little)
    @assert omx_in.model.num_orbitals == 2
    return nothing
end

# Execute the bounded in-memory and temporary-file base precompile workload.
function _precompile_base_workload()
    lattice = Float64[3.0 0.0 0.0; 0.0 3.0 0.0; 0.0 0.0 3.0]
    reciprocal = Core.reciprocal_lattice(lattice)
    @assert size(reciprocal) == (3, 3)

    r_vectors = Int[0 1 -1; 0 0 0; 0 0 0]
    degeneracies = Int[1, 1, 1]
    hamiltonian = zeros(ComplexF64, 2, 2, 3)
    hamiltonian[:, :, 1] .= ComplexF64[-0.5 0.2+0.05im; 0.2-0.05im 0.5]
    hamiltonian[:, :, 2] .= ComplexF64[0.08 0.04; 0.04 -0.06]
    hamiltonian[:, :, 3] .= hamiltonian[:, :, 2]'
    position = zeros(ComplexF64, 2, 2, 3, 3)
    position[1, 1, 1, 1] = 0.0
    position[2, 2, 1, 1] = 0.3
    position[1, 2, 1, 1] = 0.05
    position[2, 1, 1, 1] = 0.05

    tb = Core.TightBindingModel(
        lattice,
        2,
        3,
        degeneracies,
        r_vectors,
        hamiltonian,
        position;
        copy_data = false,
    )
    @assert tb.num_orbitals == 2

    # Exercise the exact ReinterpretArray + PackedCartesianOperator storage layout used by HDF5.readmmap.
    tb_packed = _precompile_packed_mmap_tb(tb)
    @assert tb_packed.num_r_vectors == 3

    # Exercise nonorthogonal localized model validation without raw retention.
    overlap = zeros(ComplexF64, 2, 2, 3)
    overlap[:, :, 1] .= ComplexF64[1.0 0.05; 0.05 1.0]
    nonorth = Core.NonorthogonalLocalizedModel(
        lattice = lattice,
        r_vectors = r_vectors,
        hamiltonian_r = hamiltonian,
        overlap_r = overlap,
        position_r = position,
        retain_raw = false,
    )
    @assert nonorth.num_orbitals == 2

    # Exercise all ESKernel.DenseSpectra preallocated LAPACK driver tiers and residual helpers.
    ds = Core.ESKernel.DenseSpectra
    h_small = ComplexF64[-0.5 0.15+0.04im; 0.15-0.04im 0.6]
    s_small = ComplexF64[1.0 0.05; 0.05 1.05]
    for driver in (:heev, :heevr, :heevd)
        ws = ds.HermitianEigenWorkspace(2; driver)
        vals, vecs = ds.hermitian_spectrum!(ws, h_small)
        @assert length(vals) == 2 && size(vecs) == (2, 2)
    end
    ev_ws = ds.HermitianEigenvaluesWorkspace(2)
    svals = ds.hermitian_eigenvalues!(ev_ws, s_small)
    @assert length(svals) == 2 && first(svals) > 0.0
    tmp_hc = Matrix{ComplexF64}(undef, 2, 2)
    tmp_sc = Matrix{ComplexF64}(undef, 2, 2)
    for driver in (:hegv, :hegvd)
        gws = ds.GeneralizedHermitianEigenWorkspace(2; driver)
        gvals, gvecs = ds.generalized_hermitian_spectrum!(gws, h_small, s_small)
        res = ds.generalized_eigen_residual!(
            tmp_hc,
            tmp_sc,
            h_small,
            s_small,
            gvals,
            gvecs,
            Val(:operators),
        )
        orth = ds.metric_orthogonality!(tmp_sc, tmp_hc, s_small, gvecs, Val(:frobenius))
        @assert isfinite(res) && isfinite(orth)
    end

    # Exercise ESKernel.WorkspacePlanning integer memory and load-balancing primitives.
    wp = Core.ESKernel.WorkspacePlanning
    arr_bytes = wp.checked_array_bytes(ComplexF64, (2, 2, 3))
    env = wp.workspace_envelope((arr_bytes,), (arr_bytes,); limit_bytes = 1024 * 1024)
    cap = wp.batch_capacity(4, arr_bytes, 0, env.total_bytes * 4)
    owners = wp.weighted_block_owners(Int[4, 2, 2, 1], 2)
    @assert cap >= 1 && length(owners) == 4

    # Exercise SymmetryFoundation real-space projection context and rank-0/rank-1 projection.
    id_int = Int[1 0 0; 0 1 0; 0 0 1]
    id_cart = Float64[1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    operations = [
        SymmetryFoundation.SymmetryOperation(id_int, zeros(3), id_cart),
        SymmetryFoundation.SymmetryOperation(id_int, zeros(3), id_cart, true),
    ]
    representations = zeros(ComplexF64, 2, 2, 2)
    representations[1, 1, 1] = 1.0
    representations[2, 2, 1] = 1.0
    representations[1, 1, 2] = 1.0
    representations[2, 2, 2] = 1.0
    plan = SymmetryFoundation.WannierSymmetryPlan(operations, representations, zeros(Int, 3, 2, 2))
    context = SymmetryFoundation.RealSpaceProjectionContext(plan)
    op_h = Core.RealSpaceOperator(
        Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_HAMILTONIAN, 0, 1, 1),
        zeros(Int, 3, 1),
        reshape(ComplexF64[1.0 0.2+0.1im; 0.2-0.1im 2.0], 2, 2, 1),
    )
    op_r = Core.RealSpaceOperator(
        Core.RealSpaceOperatorSymmetrySpec(Core.REAL_SPACE_POSITION, 1, -1, 1),
        zeros(Int, 3, 1),
        reshape(ComplexF64.(1:12) ./ 20, 2, 2, 3, 1),
    )
    for op in (op_h, op_r)
        @assert isfinite(SymmetryFoundation.maximum_real_space_covariance_error(op, context))
        projected = SymmetryFoundation.symmetrize_real_space_operator(op, context)
        @assert SymmetryFoundation.maximum_real_space_covariance_error(
            projected.operator,
            context,
        ) <= 1.0e-12
    end

    # Exercise text TB, wsvec, EIG/MMN/AMN, ABACUS CSR, and OpenMX .scfout parsers.
    directory = mktempdir()
    try
        _precompile_base_io_roundtrips(directory, tb)
    finally
        rm(directory; recursive = true, force = true)
    end
    return nothing
end

if ccall(:jl_generating_output, Cint, ()) == 1 && _base_precompile_workload_enabled()
    precompile(_precompile_base_workload, ())
    _precompile_with_inferred_tagging(_precompile_base_workload)
end
