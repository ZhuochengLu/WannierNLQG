const WP=ESKernel.WorkspacePlanning

@testset "Checked workspace and exact ownership" begin
    @test WP.checked_array_bytes(ComplexF64, (2, 3, 4)) == 384
    @test WP.checked_array_bytes(ComplexF64, (2, 0, 4)) == 0
    @test WP.checked_sum_bytes((32, 48, 16)) == 96
    @test WP.checked_sum_bytes(()) == 0
    @test_throws OverflowError WP.checked_array_bytes(ComplexF64, (typemax(Int), 2))
    @test_throws OverflowError WP.checked_sum_bytes((typemax(Int), 1))
    @test_throws ArgumentError WP.checked_array_bytes(ComplexF64, (true, 3))
    @test_throws ArgumentError WP.checked_array_bytes(Any, (2, 3))
    @test_throws ArgumentError WP.checked_sum_bytes((32, -1))
    envelope=WP.workspace_envelope((32, 48), (16,); limit_bytes = 96)
    @test envelope.total_bytes == 96 && !envelope.native_bytes_known
    @test_throws ArgumentError WP.workspace_envelope((32, 48), (17,); limit_bytes = 96)
    @test WP.batch_capacity(10, 16, 32, 96) == 4
    @test WP.batch_capacity(10, 16, 32, 16) == 0
    @test_throws ArgumentError WP.batch_capacity(10, -1, 32, 96)
    @test !isdefined(WP, :contiguous_range)
    @test !isdefined(WP, :cyclic_range)
    @test !isdefined(WP, :partition_count)
end

struct _ZeroBasedWeightVector <: AbstractVector{Int}
    data::Vector{Int}
end
Base.size(v::_ZeroBasedWeightVector) = size(v.data)
Base.axes(v::_ZeroBasedWeightVector) = (0:(length(v.data) - 1),)
Base.getindex(v::_ZeroBasedWeightVector, i::Int) = v.data[i + 1]

@testset "Commit 2.2 deterministic weighted_block_owners" begin
    # Uniform positive weights and all-zero weights reproduce exact round-robin
    for ranks in (1, 2, 3, 5), nblocks in (0, 1, 4, 11)
        @test WP.weighted_block_owners(fill(7, nblocks), ranks) ==
              [mod(b - 1, ranks) for b in 1:nblocks]
        @test WP.weighted_block_owners(zeros(Int, nblocks), ranks) ==
              [mod(b - 1, ranks) for b in 1:nblocks]
    end
    # Skewed IBZ-like sparse weights with zeros strictly reduce max rank load vs round-robin
    skewed = [100, 0, 100, 0, 40, 0, 40, 0]
    owners = WP.weighted_block_owners(skewed, 2)
    @test length(owners) == length(skewed)
    @test all(o -> 0 <= o < 2, owners)
    loads = [sum(skewed[i] for i in eachindex(skewed) if owners[i] == r; init = 0) for r in 0:1]
    rr_loads =
        [sum(skewed[i] for i in eachindex(skewed) if mod(i - 1, 2) == r; init = 0) for r in 0:1]
    @test maximum(loads) == 140
    @test maximum(rr_loads) == 280
    @test maximum(loads) < maximum(rr_loads)
    # Determinism across repeated invocations
    @test WP.weighted_block_owners(skewed, 2) == owners
    # Mixed weights across 3 ranks
    w3 = [9, 8, 7, 6, 5, 4, 0, 0]
    o3 = WP.weighted_block_owners(w3, 3)
    l3 = [sum(w3[i] for i in eachindex(w3) if o3[i] == r; init = 0) for r in 0:2]
    @test maximum(l3) == 13 && minimum(l3) == 13
    # Three-level tie-breaking rule (P2-01): load -> block count -> rank index
    # Weights [5, 5, 0, 0] on 2 ranks: block 1 (5) -> r0 (load 5, count 1); block 2 (5) -> r1 (5, 1);
    # block 3 (0) -> r0 (5, 2); block 4 (0) -> r1 (load 5 == 5, count 1 < 2).
    @test WP.weighted_block_owners([5, 5, 0, 0], 2) == [0, 1, 0, 1]
    # Reject invalid ranks, negative/Bool weights, overflow, and non-1-based vectors
    @test_throws ArgumentError WP.weighted_block_owners([1, 2], 0)
    @test_throws ArgumentError WP.weighted_block_owners([1, 2], -1)
    @test_throws ArgumentError WP.weighted_block_owners([1, 2], true)
    @test_throws ArgumentError WP.weighted_block_owners([1, -1], 2)
    @test_throws ArgumentError WP.weighted_block_owners(Bool[true, false], 2)
    @test_throws OverflowError WP.weighted_block_owners([typemax(Int), 1], 2)
    @test_throws ArgumentError WP.weighted_block_owners(_ZeroBasedWeightVector([3, 1, 2]), 2)
end
