# Pure-Julia projectability-disentangled Wannierization (PDWF) window resolution
# and deterministic 3-class multi-Otsu threshold selection.
#
# Physical references:
# - J. Qiao, G. Pizzi, and N. Marzari, npj Comput. Mater. 9, 208 (2023)
# - I. Souza, N. Marzari, and D. Vanderbilt, Phys. Rev. B 65, 035109 (2001)

const PDWF_OTSU_NUM_BINS = 256
const PDWF_ELEMENT_UPPER_BOUND_TOL = 1.0e-2

"""
    PDWFThresholdResolution

Immutable record of resolved projectability disentanglement thresholds and
projectability distribution summary statistics.
"""
struct PDWFThresholdResolution
    mode::Symbol
    dis_proj_min::Union{Nothing, Float64}
    dis_proj_max::Union{Nothing, Float64}
    otsu_num_bins::Int
    otsu_occupied_bins::Int
    otsu_class_mode::Symbol
    otsu_between_class_variance::Float64
    min_projectability::Float64
    max_projectability::Float64
    mean_projectability::Float64
end

"""
    compute_band_projectabilities(amn) -> Matrix{Float64}

Compute raw band projectabilities ``p_{n\\mathbf{k}} = \\sum_{j=1}^{N_{\\text{proj}}} |A_{nj}^{(\\mathbf{k})}|^2``
directly from the pre-Lowdin projection matrix `amn` in `(num_bands, num_proj, num_kpts)` order.

Validates one-based indexing, non-empty dimensions, finiteness, non-negativity,
and per-entry Cauchy--Schwarz physical upper bound ``|A_{nj}^{(\\mathbf{k})}|^2 \\le 1 + 10^{-2}``.
"""
function compute_band_projectabilities(amn_data::AbstractArray{<:Number, 3})
    Base.require_one_based_indexing(amn_data)
    nb, nw, nk = size(amn_data)
    nb >= nw > 0 && nk > 0 || throw(
        ArgumentError(
            "PDWF_INVALID_AMN_SHAPE: raw AMN dimensions $((nb, nw, nk)) must satisfy num_bands >= num_proj > 0 and num_kpts > 0",
        ),
    )
    upper_limit = 1.0 + PDWF_ELEMENT_UPPER_BOUND_TOL
    projectabilities = Matrix{Float64}(undef, nb, nk)
    @inbounds for k in 1:nk
        for n in 1:nb
            total = 0.0
            for j in 1:nw
                entry = amn_data[n, j, k]
                isfinite(entry) || throw(
                    ArgumentError(
                        "PDWF_NONFINITE_AMN: raw AMN contains non-finite value at band=$(n), projection=$(j), kpoint=$(k)",
                    ),
                )
                weight = Float64(abs2(entry))
                isfinite(weight) && weight >= 0.0 || throw(
                    ArgumentError(
                        "PDWF_NONFINITE_AMN: squared projection amplitude is invalid at band=$(n), projection=$(j), kpoint=$(k)",
                    ),
                )
                weight <= upper_limit || throw(
                    ArgumentError(
                        "PDWF_UNNORMALIZED_PROJECTION: |A[$(n), $(j), $(k)]|^2 = $(weight) exceeds physical upper bound $(upper_limit); raw pre-Lowdin normalized projections are required",
                    ),
                )
                total += weight
            end
            isfinite(total) && total >= 0.0 || throw(
                ArgumentError(
                    "PDWF_NONFINITE_PROJECTABILITY: non-finite projectability at band=$(n), kpoint=$(k)",
                ),
            )
            projectabilities[n, k] = total
        end
    end
    return projectabilities
end

# Compute raw pre-Lowdin band projectabilities from a typed WannierAMN object.
compute_band_projectabilities(amn::IO.WannierAMN) = compute_band_projectabilities(amn.data)

"""
    solve_multi_otsu_projectability_thresholds(values; num_bins = 256)

Deterministic pure-Julia 3-class multi-Otsu threshold selector over `[0, 1]`
(with exact 2-class bimodal fallback when only two histogram bins are occupied).

Values exceeding `1.0` due to inter-site atomic-orbital overlap are mapped into
the top histogram bin (`num_bins`) while keeping exact physical values intact
for downstream comparisons. Ties in between-class variance are broken
deterministically by selecting the lexicographically smallest occupied-bin split,
and each threshold is placed at the exact midpoint of the gap between adjacent
occupied classes.
"""
function solve_multi_otsu_projectability_thresholds(
    values::AbstractVector{<:Real};
    num_bins::Integer = PDWF_OTSU_NUM_BINS,
)
    Base.require_one_based_indexing(values)
    B = Int(num_bins)
    B >= 4 || throw(ArgumentError("PDWF_OTSU_INVALID_BINS: num_bins must be at least 4, got $(B)"))
    isempty(values) && throw(
        ArgumentError("PDWF_OTSU_EMPTY_INPUT: cannot compute multi-Otsu thresholds on empty input"),
    )
    counts = zeros(Int, B)
    for raw in values
        v = Float64(raw)
        isfinite(v) && v >= 0.0 || throw(
            ArgumentError(
                "PDWF_OTSU_INVALID_VALUE: projectability values must be finite and nonnegative, got $(v)",
            ),
        )
        vc = clamp(v, 0.0, 1.0)
        bin = vc >= 1.0 ? B : min(B, floor(Int, vc * B) + 1)
        counts[bin] += 1
    end
    occ = findall(>(0), counts)
    M = length(occ)
    M <= 1 && throw(
        ArgumentError(
            "PDWF_OTSU_DEGENERATE_DISTRIBUTION: dis_proj_auto cannot determine thresholds when all $(length(values)) candidate projectabilities occupy only $(M) histogram bin",
        ),
    )
    total = length(values)
    centers = Float64[(b - 0.5) / B for b in 1:B]
    pref_c = Vector{Int}(undef, M)
    pref_s = Vector{Float64}(undef, M)
    c_acc = 0
    s_acc = 0.0
    @inbounds for u in 1:M
        b = occ[u]
        cnt = counts[b]
        c_acc += cnt
        s_acc += cnt * centers[b]
        pref_c[u] = c_acc
        pref_s[u] = s_acc
    end
    mu_total = pref_s[M] / total
    if M == 2
        c0 = pref_c[1]
        c1 = total - c0
        mu0 = pref_s[1] / c0
        mu1 = (pref_s[M] - pref_s[1]) / c1
        sigma_b2 = (c0 / total) * (mu0 - mu_total)^2 + (c1 / total) * (mu1 - mu_total)^2
        t_mid = (occ[1] + occ[2] - 1) / (2.0 * B)
        return (
            dis_proj_min = t_mid,
            dis_proj_max = t_mid,
            otsu_num_bins = B,
            otsu_occupied_bins = 2,
            otsu_class_mode = :two_class_bimodal,
            otsu_between_class_variance = sigma_b2,
        )
    end
    best_var = -1.0
    best_i = 0
    best_j = 0
    @inbounds for i in 1:(M - 2)
        c0 = pref_c[i]
        s0 = pref_s[i]
        w0 = c0 / total
        mu0 = s0 / c0
        term0 = w0 * (mu0 - mu_total)^2
        for j in (i + 1):(M - 1)
            c1 = pref_c[j] - c0
            c2 = total - pref_c[j]
            s1 = pref_s[j] - s0
            s2 = pref_s[M] - pref_s[j]
            mu1 = s1 / c1
            mu2 = s2 / c2
            var_b = term0 + (c1 / total) * (mu1 - mu_total)^2 + (c2 / total) * (mu2 - mu_total)^2
            if var_b > best_var
                best_var = var_b
                best_i = i
                best_j = j
            end
        end
    end
    p_min = (occ[best_i] + occ[best_i + 1] - 1) / (2.0 * B)
    p_max = (occ[best_j] + occ[best_j + 1] - 1) / (2.0 * B)
    return (
        dis_proj_min = p_min,
        dis_proj_max = p_max,
        otsu_num_bins = B,
        otsu_occupied_bins = M,
        otsu_class_mode = :three_class,
        otsu_between_class_variance = best_var,
    )
end

# Validate mutual exclusivity and [0, 1] finite bounds on PDWF threshold controls.
function _validate_pdwf_threshold_controls(
    dis_proj_min::Union{Nothing, Real},
    dis_proj_max::Union{Nothing, Real},
    dis_proj_auto::Bool,
)
    if dis_proj_auto && (dis_proj_min !== nothing || dis_proj_max !== nothing)
        throw(
            ArgumentError(
                "PDWF_THRESHOLD_CONFLICT: dis_proj_auto = true is mutually exclusive with manual dis_proj_min / dis_proj_max",
            ),
        )
    end
    if !dis_proj_auto && dis_proj_min === nothing && dis_proj_max === nothing
        throw(
            ArgumentError(
                "PDWF_THRESHOLDS_REQUIRED: projectability disentanglement requires dis_proj_auto = true or explicit dis_proj_min / dis_proj_max",
            ),
        )
    end
    pmin = dis_proj_min === nothing ? nothing : Float64(dis_proj_min)
    pmax = dis_proj_max === nothing ? nothing : Float64(dis_proj_max)
    if pmin !== nothing
        isfinite(pmin) && 0.0 <= pmin <= 1.0 || throw(
            ArgumentError(
                "PDWF_THRESHOLD_INVALID: dis_proj_min must be finite and lie in [0.0, 1.0], got $(pmin)",
            ),
        )
    end
    if pmax !== nothing
        isfinite(pmax) && 0.0 <= pmax <= 1.0 || throw(
            ArgumentError(
                "PDWF_THRESHOLD_INVALID: dis_proj_max must be finite and lie in [0.0, 1.0], got $(pmax)",
            ),
        )
    end
    if pmin !== nothing && pmax !== nothing && pmin > pmax
        throw(
            ArgumentError(
                "PDWF_THRESHOLD_INVALID: dis_proj_min ($(pmin)) must not exceed dis_proj_max ($(pmax))",
            ),
        )
    end
    return pmin, pmax
end

"""
    resolve_pdwf_windows(eig, nw, win_min, win_max, froz_min, froz_max, raw_amn; ...)

Resolve the exact PDWF outer and frozen window masks without automatic
`band_block_labels` expansion:

- ``O_{\\mathbf{k}} = E_{\\text{out}}(\\mathbf{k}) \\cap P_{\\text{out}}(\\mathbf{k})``
- ``F_{\\mathbf{k}} = E_{\\text{froz}}(\\mathbf{k}) \\cup X_{\\text{froz}}(\\mathbf{k}) \\cup P_{\\text{froz}}(\\mathbf{k})``

Enforces fail-fast containment ``F_{\\mathbf{k}} \\subseteq O_{\\mathbf{k}}``,
outer rank ``|O_{\\mathbf{k}}| \\ge N_w``, and frozen rank ``|F_{\\mathbf{k}}| \\le N_w``
at every k-point, returning one authoritative window bundle together with
threshold resolution metadata and JSON-serializable source-attribution diagnostics.
"""
function resolve_pdwf_windows(
    eig::IO.WannierEIG,
    nw::Integer,
    win_min::Real,
    win_max::Real,
    froz_min::Real,
    froz_max::Real,
    raw_amn;
    frozen_states::AbstractVector{Tuple{Int, Int}} = Tuple{Int, Int}[],
    dis_proj_min::Union{Nothing, Real} = nothing,
    dis_proj_max::Union{Nothing, Real} = nothing,
    dis_proj_auto::Bool = false,
    otsu_num_bins::Integer = PDWF_OTSU_NUM_BINS,
)
    pmin_req, pmax_req =
        _validate_pdwf_threshold_controls(dis_proj_min, dis_proj_max, dis_proj_auto)
    nw_int = Int(nw)
    nw_int > 0 || throw(ArgumentError("PDWF_INVALID_NUM_WANNIER: num_wannier must be positive"))
    wmin = Float64(win_min)
    wmax = Float64(win_max)
    fmin = Float64(froz_min)
    fmax = Float64(froz_max)
    !isnan(wmin) && !isnan(wmax) && wmin <= wmax || throw(
        ArgumentError("PDWF_INVALID_ENERGY_WINDOW: outer_min_ev must not exceed outer_max_ev"),
    )
    !isnan(fmin) && !isnan(fmax) ||
        throw(ArgumentError("PDWF_INVALID_ENERGY_WINDOW: frozen window bounds must not be NaN"))

    Base.require_one_based_indexing(eig.data)
    all(isfinite, eig.data) || throw(
        ArgumentError(
            "PDWF_NONFINITE_ENERGIES: band energies must all be finite for PDWF window resolution",
        ),
    )
    nb, nk = size(eig.data)
    projectabilities = compute_band_projectabilities(raw_amn)
    raw_amn_data = raw_amn isa IO.WannierAMN ? raw_amn.data : raw_amn
    size(projectabilities) == (nb, nk) && size(raw_amn_data, 2) == nw_int || throw(
        ArgumentError(
            "PDWF_DIMENSION_MISMATCH: raw AMN dimensions $(size(raw_amn_data)) disagree with EIG ($((nb, nk))) and num_wannier=$(nw_int)",
        ),
    )

    explicit_frozen = [falses(nb) for _ in 1:nk]
    for (kpoint, band) in frozen_states
        1 <= kpoint <= nk && 1 <= band <= nb || throw(
            ArgumentError(
                "PDWF_INVALID_FROZEN_STATE: frozen_states entry ($(kpoint), $(band)) is outside 1:$(nk) x 1:$(nb)",
            ),
        )
        explicit_frozen[kpoint][band] = true
    end

    energy_outer = [BitVector(wmin .<= @view(eig.data[:, k]) .<= wmax) for k in 1:nk]
    energy_frozen = if fmin <= fmax
        [BitVector(fmin .<= @view(eig.data[:, k]) .<= fmax) for k in 1:nk]
    else
        [falses(nb) for _ in 1:nk]
    end

    candidate_values = Float64[]
    sizehint!(candidate_values, nb * nk)
    for k in 1:nk
        eo_count = count(energy_outer[k])
        if eo_count < nw_int
            throw(
                ArgumentError(
                    "PDWF_OUTER_WINDOW_UNDERFLOW: energy outer window at k-point $(k) has |E_out|=$(eo_count) < num_wannier=$(nw_int)",
                ),
            )
        end
        for n in 1:nb
            energy_outer[k][n] && push!(candidate_values, projectabilities[n, k])
        end
    end

    if dis_proj_auto
        otsu =
            solve_multi_otsu_projectability_thresholds(candidate_values; num_bins = otsu_num_bins)
        resolved_min = otsu.dis_proj_min
        resolved_max = otsu.dis_proj_max
        threshold_mode = :auto_multi_otsu
        otsu_bins = otsu.otsu_num_bins
        otsu_occ = otsu.otsu_occupied_bins
        otsu_class = otsu.otsu_class_mode
        otsu_var = otsu.otsu_between_class_variance
    else
        resolved_min = pmin_req
        resolved_max = pmax_req
        threshold_mode = :manual
        otsu_bins = 0
        otsu_occ = 0
        otsu_class = :manual
        otsu_var = NaN
    end

    p_min_val = minimum(projectabilities)
    p_max_val = maximum(projectabilities)
    p_mean_val = sum(projectabilities) / length(projectabilities)

    resolution = PDWFThresholdResolution(
        threshold_mode,
        resolved_min,
        resolved_max,
        otsu_bins,
        otsu_occ,
        otsu_class,
        otsu_var,
        p_min_val,
        p_max_val,
        p_mean_val,
    )

    outer = Vector{Vector{Int}}(undef, nk)
    frozen = Vector{Vector{Int}}(undef, nk)
    free = Vector{Vector{Int}}(undef, nk)
    outer_masks = Vector{BitVector}(undef, nk)
    frozen_masks = Vector{BitVector}(undef, nk)
    included_bands = falses(nb, nk)

    excluded_energy_only = 0
    excluded_proj_only = 0
    excluded_both = 0
    frozen_energy_only = 0
    frozen_explicit_only = 0
    frozen_proj_only = 0
    frozen_multi_source = 0
    outer_min_count = nb
    outer_max_count = 0
    frozen_min_count = nb
    frozen_max_count = 0

    for k in 1:nk
        e_out = energy_outer[k]
        e_froz = energy_frozen[k]
        x_froz = explicit_frozen[k]
        p_out =
            resolved_min === nothing ? trues(nb) :
            BitVector(@view(projectabilities[:, k]) .>= resolved_min)
        p_froz =
            resolved_max === nothing ? falses(nb) :
            BitVector(@view(projectabilities[:, k]) .>= resolved_max)

        o_mask = e_out .& p_out
        f_mask = e_froz .| x_froz .| p_froz

        not_contained = Int[n for n in 1:nb if f_mask[n] && !o_mask[n]]
        if !isempty(not_contained)
            throw(
                ArgumentError(
                    "PDWF_WINDOW_CONTAINMENT_VIOLATION: frozen bands $(not_contained) are not contained in outer window at k-point $(k) " *
                    "(|O_k|=$(count(o_mask)), |F_k|=$(count(f_mask)), num_wannier=$(nw_int), dis_proj_min=$(resolved_min), dis_proj_max=$(resolved_max))",
                ),
            )
        end
        o_idx = findall(o_mask)
        f_idx = findall(f_mask)
        if length(o_idx) < nw_int
            throw(
                ArgumentError(
                    "PDWF_OUTER_WINDOW_UNDERFLOW: outer window at k-point $(k) has |O_k|=$(length(o_idx)) < num_wannier=$(nw_int) " *
                    "(|E_out|=$(count(e_out)), |P_out|=$(count(p_out)), dis_proj_min=$(resolved_min))",
                ),
            )
        end
        if length(f_idx) > nw_int
            throw(
                ArgumentError(
                    "PDWF_FROZEN_WINDOW_OVERFLOW: frozen window at k-point $(k) has |F_k|=$(length(f_idx)) > num_wannier=$(nw_int) " *
                    "(|E_froz|=$(count(e_froz)), |X_froz|=$(count(x_froz)), |P_froz|=$(count(p_froz)), dis_proj_max=$(resolved_max))",
                ),
            )
        end

        for n in 1:nb
            if !o_mask[n]
                if !e_out[n] && !p_out[n]
                    excluded_both += 1
                elseif !e_out[n]
                    excluded_energy_only += 1
                else
                    excluded_proj_only += 1
                end
            end
            if f_mask[n]
                src_count = Int(e_froz[n]) + Int(x_froz[n]) + Int(p_froz[n])
                if src_count > 1
                    frozen_multi_source += 1
                elseif e_froz[n]
                    frozen_energy_only += 1
                elseif x_froz[n]
                    frozen_explicit_only += 1
                else
                    frozen_proj_only += 1
                end
            end
        end

        outer[k] = o_idx
        frozen[k] = f_idx
        free[k] = Int[n for n in o_idx if !f_mask[n]]
        outer_masks[k] = o_mask
        frozen_masks[k] = f_mask
        included_bands[:, k] .= o_mask

        outer_min_count = min(outer_min_count, length(o_idx))
        outer_max_count = max(outer_max_count, length(o_idx))
        frozen_min_count = min(frozen_min_count, length(f_idx))
        frozen_max_count = max(frozen_max_count, length(f_idx))
    end

    diagnostics = Dict{String, Any}(
        "schema" => "wanniernlqg.pdwf-window-diagnostics/1",
        "threshold_mode" => String(threshold_mode),
        "dis_proj_min" => resolved_min,
        "dis_proj_max" => resolved_max,
        "otsu_num_bins" => otsu_bins,
        "otsu_occupied_bins" => otsu_occ,
        "otsu_class_mode" => String(otsu_class),
        "otsu_between_class_variance" => isfinite(otsu_var) ? otsu_var : nothing,
        "band_block_label_expansion_disabled" => true,
        "projectability_min" => p_min_val,
        "projectability_max" => p_max_val,
        "projectability_mean" => p_mean_val,
        "num_bands" => nb,
        "num_wannier" => nw_int,
        "num_kpoints" => nk,
        "outer_band_count_min" => outer_min_count,
        "outer_band_count_max" => outer_max_count,
        "frozen_band_count_min" => frozen_min_count,
        "frozen_band_count_max" => frozen_max_count,
        "excluded_sources" => Dict{String, Int}(
            "energy_only" => excluded_energy_only,
            "projectability_only" => excluded_proj_only,
            "energy_and_projectability" => excluded_both,
        ),
        "frozen_sources" => Dict{String, Int}(
            "energy_only" => frozen_energy_only,
            "explicit_states_only" => frozen_explicit_only,
            "projectability_only" => frozen_proj_only,
            "multi_source" => frozen_multi_source,
        ),
    )

    return (;
        windows = (; outer, frozen, free, included_bands),
        outer_masks,
        frozen_masks,
        projectabilities,
        resolution,
        diagnostics,
        diagnostics_json = JSON3.write(diagnostics),
    )
end
