# Actual native-source assembly evidence only. This does not add qualification
# metadata back to the three-file mathematical payload or reseal any digest.
# Additive reconstruction evidence validator (retained for operator task selection tests).
function _test_validate_streamed_neighbor_evidence(qualification, entries)
    records = get(qualification, "operators", Dict{String, Any}())
    marked = any(record -> haskey(record, "source_neighbor_order_contract"), values(records))
    shared = get(qualification, "source_neighbor_order_contract", nothing)
    !marked && shared === nothing && return nothing
    fail(detail) = throw(ArgumentError("OPERATOR_NEIGHBOR_ORDER_CONTRACT_MISMATCH: $(detail)"))
    marked && shared isa AbstractDict || fail("shared map and operator evidence required together")
    algorithm = "source-to-internal-per-k-both-indices-v1"
    get(shared, "algorithm", nothing) == algorithm || fail("unsupported algorithm")
    get(shared, "axis_order", nothing) == "source_neighbor,kpoint;column_major" || fail("map axes")
    count = get(shared, "num_neighbors", nothing)
    nk = get(shared, "num_kpoints", nothing)
    count isa Integer && !(count isa Bool) && count > 0 || fail("neighbor count")
    nk isa Integer && !(nk isa Bool) && nk > 0 || fail("kpoint count")
    flat = get(shared, "source_to_internal", nothing)
    flat isa AbstractVector && length(flat) == count * nk || fail("map dimensions")
    all(v -> v isa Integer && !(v isa Bool), flat) || fail("map integer entries")
    inverse = reshape(collect(flat), count, nk)
    for k in 1:nk
        sort(inverse[:, k]) == collect(1:count) || fail("map is not a permutation")
    end
    definition = string(count, ",", nk, ";", join(flat, ","))
    get(shared, "source_to_internal_definition", nothing) == definition ||
        fail("full map definition")
    for (name, record) in pairs(records)
        haskey(record, "source_neighbor_order_contract") || continue
        evidence = record["source_neighbor_order_contract"]
        evidence isa AbstractDict || fail("operator evidence must be a dictionary")
        get(evidence, "algorithm", nothing) == algorithm || fail("operator algorithm")
        get(evidence, "source_to_internal_definition", nothing) == definition ||
            fail("operator map reference")
        get(evidence, "operator_kind", nothing) == String(name) || fail("operator differs")
        get(evidence, "status", nothing) == "REBUILT_SOURCE_TO_INTERNAL" || fail("status")
        binding_fields =
            get(record, "content_authentication", "") == "NOT_PERFORMED" ?
            ("source_input_definitions", "operator_target_contract_definition") :
            (
                "source_artifact_sha256",
                "source_input_sha256",
                "operator_target_contract_sha256",
                "delivery_payload_sha256",
            )
        for field in binding_fields
            haskey(evidence, field) && haskey(record, field) && evidence[field] == record[field] ||
                fail("$(field) binding")
        end
        selected =
            filter(entry -> OTS_C.real_space_operator_name(entry.kind) == String(name), entries)
        isempty(selected) && fail("operator has no components")
        get(evidence, "delivery_component_reference", nothing) ==
        join(getfield.(selected, :component_reference), ",") ||
            fail("operator component references differ")
    end
    return nothing
end

function _test_streamed_neighbor_order_status(qualification, entries, kind)
    _test_validate_streamed_neighbor_evidence(qualification, entries)
    records = get(qualification, "operators", Dict{String, Any}())
    record = get(records, OTS_C.real_space_operator_name(kind), Dict{String, Any}())
    return haskey(record, "source_neighbor_order_contract") ? "REBUILT_SOURCE_TO_INTERNAL" :
           "LEGACY_UNVERIFIED"
end

function neighbor_order_marker_tests(fixture, directory)
    loaded = OTS_IO.read_real_space_operator_bundle(fixture.output)
    qualification = fixture.provenance["operator_qualification"]
    entries = loaded.manifest.entries
    validate(q) = _test_validate_streamed_neighbor_evidence(q, entries)
    @test validate(qualification) === nothing
    shared = qualification["source_neighbor_order_contract"]
    n, nk = Int(shared["num_neighbors"]), Int(shared["num_kpoints"])
    flat = Int.(shared["source_to_internal"])
    @test length(flat) == n * nk
    @test all(sort(flat[((k - 1) * n + 1):(k * n)]) == collect(1:n) for k in 1:nk)
    @test shared["source_to_internal_definition"] == string(n, ",", nk, ";", join(flat, ","))
    affected = (
        OTS_C.REAL_SPACE_DERIVATIVE_OVERLAP_TENSOR,
        OTS_C.REAL_SPACE_HAMILTONIAN_WEIGHTED_AXIAL_DERIVATIVE_OVERLAP,
    )
    for kind in affected
        name = OTS_C.real_space_operator_name(kind)
        record = qualification["operators"][name]
        evidence = record["source_neighbor_order_contract"]
        @test record["content_authentication"] == "NOT_PERFORMED"
        for field in ("source_input_definitions", "operator_target_contract_definition")
            @test evidence[field] == record[field]
        end
        @test _test_streamed_neighbor_order_status(qualification, entries, kind) ==
              "REBUILT_SOURCE_TO_INTERNAL"
    end
    name = OTS_C.real_space_operator_name(first(affected))
    cases = (
        "missing-map" => q -> delete!(q, "source_neighbor_order_contract"),
        "axes" =>
            q -> (q["source_neighbor_order_contract"]["axis_order"] = "kpoint,source_neighbor"),
        "count" => q -> (q["source_neighbor_order_contract"]["num_neighbors"] = 0),
        "length" => q -> pop!(q["source_neighbor_order_contract"]["source_to_internal"]),
        "duplicate" =>
            q -> (
                q["source_neighbor_order_contract"]["source_to_internal"][1] =
                    q["source_neighbor_order_contract"]["source_to_internal"][2]
            ),
        "definition" =>
            q -> (
                q["source_neighbor_order_contract"]["source_to_internal_definition"] = "inconsistent-map"
            ),
        "source" =>
            q -> (
                q["operators"][name]["source_neighbor_order_contract"]["source_input_definitions"] =
                    Dict("wrong" => "input")
            ),
        "target" =>
            q -> (
                q["operators"][name]["source_neighbor_order_contract"]["operator_target_contract_definition"] = "wrong-target"
            ),
        "component" =>
            q -> (
                q["operators"][name]["source_neighbor_order_contract"]["delivery_component_reference"] = "wrong-component"
            ),
    )
    for (label, mutate) in cases
        bad = deepcopy(qualification)
        mutate(bad)
        @test_throws ArgumentError validate(bad)
    end
    absent = deepcopy(qualification)
    delete!(absent, "source_neighbor_order_contract")
    for record in values(absent["operators"])
        pop!(record, "source_neighbor_order_contract", nothing)
    end
    @test validate(absent) === nothing
    for kind in affected
        @test _test_streamed_neighbor_order_status(absent, entries, kind) == "LEGACY_UNVERIFIED"
    end
    # Missing old metadata never upgrades a source or licenses a changed array.
    return nothing
end
