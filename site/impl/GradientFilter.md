---
source: src/imagefilter.c
---
**Algorithm.** `builtin_filter_data` is called first. If the argument is a list of numbers, it wraps it as a one-channel `"Real"` image, applies the filter and unwraps the result.

`builtin_gradientfilter` reduces colour to luminance (`img_grey_plane`) and convolves it with two kernels, one for each direction. With no radius these are the normalized Sobel kernels of `DerivativeFilter` (`deriv_kernel`). With a radius they are derivatives of a Gaussian (`gauss_deriv_kernels`), with standard deviation `r/2` unless one is given. The result at each pixel is the square root of the sum of the two squares.

A volume (`Image3D`) without a radius goes to `gradient3_run`, which uses three derivatives.

**Data structures.** One `double` buffer for the brightness and two for the derivatives. The result is a one-channel `"Real"` image on a packed buffer.

**Complexity / limits.** Linear in the number of pixels for a fixed kernel. The border is extended by repeating the edge pixel. The radius must be an integer from 1 to 1024; a volume with a radius stays unevaluated. `Protected`.
