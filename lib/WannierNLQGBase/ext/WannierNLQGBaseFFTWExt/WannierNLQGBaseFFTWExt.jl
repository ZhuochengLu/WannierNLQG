"""Plan-local FFTW implementation for shared complex FFT buffers."""
module WannierNLQGBaseFFTWExt

using FFTW
import WannierNLQGBase

# Preserve the existing unnormalized direction and plan-local thread controls.
function WannierNLQGBase.Core.ESKernel.FFTBuffers._build_fft_plan(
    buffer::Array{ComplexF64, N},
    axes::Tuple,
    direction::Symbol,
    flags,
    num_threads,
) where {N}
    flags = flags === nothing ? FFTW.ESTIMATE : flags
    if direction === :forward
        return isnothing(num_threads) ? FFTW.plan_fft!(buffer, axes; flags) :
               FFTW.plan_fft!(buffer, axes; flags, num_threads)
    end
    return isnothing(num_threads) ? FFTW.plan_bfft!(buffer, axes; flags) :
           FFTW.plan_bfft!(buffer, axes; flags, num_threads)
end

end
