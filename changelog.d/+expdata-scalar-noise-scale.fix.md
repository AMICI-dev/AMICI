`ExpData.set_noise_scales(sigma)` with a scalar `sigma` also sets the noise
scales after they were cleared with an empty list. Before, the call was
silently ignored in that case.
