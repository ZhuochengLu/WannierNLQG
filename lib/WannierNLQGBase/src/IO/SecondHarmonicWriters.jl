"""
Write complex SHG spectra or k-resolved densities with explicit units and seven term names.

Values use (row,component,term,quantity); coordinates contain energy alone for
integrals or fractional k plus energy for slices. No physical normalization is
performed here. Each total is summed from the same seven stored contributions.
"""
function write_second_harmonic(
    directory,
    coordinates,
    values,
    components,
    terms;
    output = :total,
    response = :both,
    digits = 12,
    slice = false,
    integration_dimension = 3,
    region = false,
    domain_metadata = nothing,
)
    paths = String[]
    for (quantity, name, unit) in ((1, "chi", "pm/V"), (2, "sigma", "A/V^2"))
        response == :susceptibility && quantity == 2 && continue
        response == :conductivity && quantity == 1 && continue
        for (index, component) in enumerate(components)
            label = join("xyz"[axis] for axis in component)
            path = joinpath(directory, "shg_$(name)_$(label).dat")
            open(path, "w") do stream
                display_unit =
                    region && integration_dimension < 3 ?
                    string("(", unit, ")*m^", 3-integration_dimension) : unit
                println(stream, "# SHG ", name, " units=", display_unit, " component=", label)
                println(
                    stream,
                    region ? "# response integrated over the declared Cartesian region" :
                    slice ? "# k-fractional density; full-BZ arithmetic mean recovers integral" :
                    "# full-BZ normalized susceptibility/conductivity",
                )
                if domain_metadata!==nothing
                    for (key, value) in pairs(domain_metadata)
                        println(stream, "# ", key, "=", value)
                    end
                end
                labels = slice ? ["kx", "ky", "kz", "energy_eV"] : ["energy_eV"]
                output != :terms && append!(labels, ["total_re", "total_im"])
                output != :total &&
                    append!(labels, [term * suffix for term in terms for suffix in ("_re", "_im")])
                println(stream, "# ", join(labels, " "))
                format = Printf.Format("%." * string(digits) * "e")
                for row in axes(values, 1)
                    numbers = Float64[
                        Float64(coordinates[row, col])::Float64 for col in axes(coordinates, 2)
                    ]
                    if output != :terms
                        total = sum(@view values[row, index, :, quantity])
                        push!(numbers, Float64(real(total))::Float64)
                        push!(numbers, Float64(imag(total))::Float64)
                    end
                    if output != :total
                        for term in eachindex(terms)
                            value = values[row, index, term, quantity]
                            push!(numbers, Float64(real(value))::Float64)
                            push!(numbers, Float64(imag(value))::Float64)
                        end
                    end
                    println(stream, join((Printf.format(format, value) for value in numbers), " "))
                end
            end
            push!(paths, path)
        end
    end
    return paths
end
