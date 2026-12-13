Backend `cuda`: shared memory 232448 B per cube, 1024 units per cube; the FFT variants up to N = 8192. cubek-fft 0.3.1, cubecl 0.11.4.

| p | N | direction | path | rel ℓ2 vs dd | rel ∞ vs dd | rel ℓ2 vs product | rel ∞ vs product | note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 36 | synthesis | product (host f64 sum) | 2.20e-16 | 3.78e-16 | – | – | 64 rings |
| 8 | 36 | synthesis | gemm:simple_unit | 2.59e-16 | 4.14e-16 | 3.14e-16 | 5.99e-16 |  |
| 8 | 36 | synthesis | gemm:double_unit | 2.59e-16 | 4.14e-16 | 3.14e-16 | 5.99e-16 |  |
| 8 | 36 | synthesis | gemm:tiled | 2.59e-16 | 4.14e-16 | 3.14e-16 | 5.99e-16 |  |
| 8 | 36 | analysis | product (host f64 sum) | 2.93e-16 | 6.15e-16 | – | – | 64 rings |
| 8 | 36 | analysis | gemm:simple_unit | 3.48e-16 | 6.24e-16 | 4.48e-16 | 7.38e-16 |  |
| 8 | 36 | analysis | gemm:double_unit | 3.48e-16 | 6.24e-16 | 4.48e-16 | 7.38e-16 |  |
| 8 | 36 | analysis | gemm:tiled | 3.48e-16 | 6.24e-16 | 4.48e-16 | 7.38e-16 |  |
| 8 | 64 | synthesis | product (host f64 sum) | 1.91e-16 | 3.90e-16 | – | – | 64 rings |
| 8 | 64 | synthesis | gemm:simple_unit | 2.43e-16 | 5.11e-16 | 3.04e-16 | 6.26e-16 |  |
| 8 | 64 | synthesis | gemm:double_unit | 2.43e-16 | 5.11e-16 | 3.04e-16 | 6.26e-16 |  |
| 8 | 64 | synthesis | gemm:tiled | 2.43e-16 | 5.11e-16 | 3.04e-16 | 6.26e-16 |  |
| 8 | 64 | synthesis | fft:cubek | 1.35e-7 | 2.18e-7 | 1.35e-7 | 2.18e-7 |  |
| 8 | 64 | synthesis | fft:f64-pi | 2.74e-16 | 4.96e-16 | 3.26e-16 | 6.25e-16 |  |
| 8 | 64 | synthesis | fft:table | 1.51e-16 | 2.42e-16 | 2.33e-16 | 4.33e-16 |  |
| 8 | 64 | analysis | product (host f64 sum) | 4.13e-16 | 6.53e-16 | – | – | 64 rings |
| 8 | 64 | analysis | gemm:simple_unit | 4.94e-16 | 1.16e-15 | 6.10e-16 | 1.06e-15 |  |
| 8 | 64 | analysis | gemm:double_unit | 4.94e-16 | 1.16e-15 | 6.10e-16 | 1.06e-15 |  |
| 8 | 64 | analysis | gemm:tiled | 4.94e-16 | 1.16e-15 | 6.10e-16 | 1.06e-15 |  |
| 8 | 64 | analysis | fft:cubek | 1.26e-7 | 2.35e-7 | 1.26e-7 | 2.35e-7 |  |
| 8 | 64 | analysis | fft:f64-pi | 2.44e-16 | 4.55e-16 | 4.75e-16 | 6.96e-16 |  |
| 8 | 64 | analysis | fft:table | 1.01e-16 | 2.47e-16 | 4.20e-16 | 6.74e-16 |  |
| 9 | 40 | synthesis | product (host f64 sum) | 2.12e-16 | 3.36e-16 | – | – | 64 rings |
| 9 | 40 | synthesis | gemm:simple_unit | 2.52e-16 | 5.59e-16 | 3.36e-16 | 6.37e-16 |  |
| 9 | 40 | synthesis | gemm:double_unit | 2.52e-16 | 5.59e-16 | 3.36e-16 | 6.37e-16 |  |
| 9 | 40 | synthesis | gemm:tiled | 2.52e-16 | 5.59e-16 | 3.36e-16 | 6.37e-16 |  |
| 9 | 40 | analysis | product (host f64 sum) | 3.35e-16 | 6.64e-16 | – | – | 64 rings |
| 9 | 40 | analysis | gemm:simple_unit | 4.10e-16 | 8.17e-16 | 5.31e-16 | 1.01e-15 |  |
| 9 | 40 | analysis | gemm:double_unit | 4.10e-16 | 8.17e-16 | 5.31e-16 | 1.01e-15 |  |
| 9 | 40 | analysis | gemm:tiled | 4.10e-16 | 8.17e-16 | 5.31e-16 | 1.01e-15 |  |
| 9 | 64 | synthesis | product (host f64 sum) | 2.01e-16 | 3.70e-16 | – | – | 64 rings |
| 9 | 64 | synthesis | gemm:simple_unit | 2.56e-16 | 5.28e-16 | 3.05e-16 | 6.09e-16 |  |
| 9 | 64 | synthesis | gemm:double_unit | 2.56e-16 | 5.28e-16 | 3.05e-16 | 6.09e-16 |  |
| 9 | 64 | synthesis | gemm:tiled | 2.56e-16 | 5.28e-16 | 3.05e-16 | 6.09e-16 |  |
| 9 | 64 | synthesis | fft:cubek | 1.31e-7 | 1.95e-7 | 1.31e-7 | 1.95e-7 |  |
| 9 | 64 | synthesis | fft:f64-pi | 2.80e-16 | 5.13e-16 | 3.58e-16 | 6.41e-16 |  |
| 9 | 64 | synthesis | fft:table | 1.64e-16 | 2.58e-16 | 2.60e-16 | 4.56e-16 |  |
| 9 | 64 | analysis | product (host f64 sum) | 4.30e-16 | 8.37e-16 | – | – | 64 rings |
| 9 | 64 | analysis | gemm:simple_unit | 5.01e-16 | 8.35e-16 | 5.81e-16 | 9.67e-16 |  |
| 9 | 64 | analysis | gemm:double_unit | 5.01e-16 | 8.35e-16 | 5.81e-16 | 9.67e-16 |  |
| 9 | 64 | analysis | gemm:tiled | 5.01e-16 | 8.35e-16 | 5.81e-16 | 9.67e-16 |  |
| 9 | 64 | analysis | fft:cubek | 1.25e-7 | 1.97e-7 | 1.25e-7 | 1.97e-7 |  |
| 9 | 64 | analysis | fft:f64-pi | 2.42e-16 | 4.38e-16 | 4.75e-16 | 7.60e-16 |  |
| 9 | 64 | analysis | fft:table | 1.03e-16 | 2.06e-16 | 4.59e-16 | 8.93e-16 |  |
| 10 | 44 | synthesis | product (host f64 sum) | 2.23e-16 | 3.60e-16 | – | – | 64 rings |
| 10 | 44 | synthesis | gemm:simple_unit | 2.77e-16 | 6.00e-16 | 3.64e-16 | 7.55e-16 |  |
| 10 | 44 | synthesis | gemm:double_unit | 2.77e-16 | 6.00e-16 | 3.64e-16 | 7.55e-16 |  |
| 10 | 44 | synthesis | gemm:tiled | 2.77e-16 | 6.00e-16 | 3.64e-16 | 7.55e-16 |  |
| 10 | 44 | analysis | product (host f64 sum) | 3.04e-16 | 6.38e-16 | – | – | 64 rings |
| 10 | 44 | analysis | gemm:simple_unit | 4.64e-16 | 8.68e-16 | 5.21e-16 | 1.04e-15 |  |
| 10 | 44 | analysis | gemm:double_unit | 4.64e-16 | 8.68e-16 | 5.21e-16 | 1.04e-15 |  |
| 10 | 44 | analysis | gemm:tiled | 4.64e-16 | 8.68e-16 | 5.21e-16 | 1.04e-15 |  |
| 10 | 64 | synthesis | product (host f64 sum) | 2.16e-16 | 3.78e-16 | – | – | 64 rings |
| 10 | 64 | synthesis | gemm:simple_unit | 2.79e-16 | 5.05e-16 | 3.25e-16 | 5.99e-16 |  |
| 10 | 64 | synthesis | gemm:double_unit | 2.79e-16 | 5.05e-16 | 3.25e-16 | 5.99e-16 |  |
| 10 | 64 | synthesis | gemm:tiled | 2.79e-16 | 5.05e-16 | 3.25e-16 | 5.99e-16 |  |
| 10 | 64 | synthesis | fft:cubek | 1.43e-7 | 2.02e-7 | 1.43e-7 | 2.02e-7 |  |
| 10 | 64 | synthesis | fft:f64-pi | 2.94e-16 | 5.30e-16 | 3.54e-16 | 5.27e-16 |  |
| 10 | 64 | synthesis | fft:table | 1.61e-16 | 2.79e-16 | 2.58e-16 | 5.19e-16 |  |
| 10 | 64 | analysis | product (host f64 sum) | 3.72e-16 | 7.77e-16 | – | – | 64 rings |
| 10 | 64 | analysis | gemm:simple_unit | 5.07e-16 | 9.20e-16 | 5.95e-16 | 1.12e-15 |  |
| 10 | 64 | analysis | gemm:double_unit | 5.07e-16 | 9.20e-16 | 5.95e-16 | 1.12e-15 |  |
| 10 | 64 | analysis | gemm:tiled | 5.07e-16 | 9.20e-16 | 5.95e-16 | 1.12e-15 |  |
| 10 | 64 | analysis | fft:cubek | 1.35e-7 | 2.19e-7 | 1.35e-7 | 2.19e-7 |  |
| 10 | 64 | analysis | fft:f64-pi | 2.56e-16 | 4.91e-16 | 4.42e-16 | 8.33e-16 |  |
| 10 | 64 | analysis | fft:table | 1.32e-16 | 2.37e-16 | 3.93e-16 | 7.79e-16 |  |
| 11 | 48 | synthesis | product (host f64 sum) | 2.48e-16 | 4.96e-16 | – | – | 64 rings |
| 11 | 48 | synthesis | gemm:simple_unit | 2.76e-16 | 4.82e-16 | 3.76e-16 | 7.15e-16 |  |
| 11 | 48 | synthesis | gemm:double_unit | 2.76e-16 | 4.82e-16 | 3.76e-16 | 7.15e-16 |  |
| 11 | 48 | synthesis | gemm:tiled | 2.76e-16 | 4.82e-16 | 3.76e-16 | 7.15e-16 |  |
| 11 | 48 | analysis | product (host f64 sum) | 3.07e-16 | 5.72e-16 | – | – | 64 rings |
| 11 | 48 | analysis | gemm:simple_unit | 3.71e-16 | 6.65e-16 | 4.84e-16 | 9.94e-16 |  |
| 11 | 48 | analysis | gemm:double_unit | 3.71e-16 | 6.65e-16 | 4.84e-16 | 9.94e-16 |  |
| 11 | 48 | analysis | gemm:tiled | 3.71e-16 | 6.65e-16 | 4.84e-16 | 9.94e-16 |  |
| 11 | 64 | synthesis | product (host f64 sum) | 2.59e-16 | 5.06e-16 | – | – | 64 rings |
| 11 | 64 | synthesis | gemm:simple_unit | 2.64e-16 | 5.72e-16 | 3.58e-16 | 7.29e-16 |  |
| 11 | 64 | synthesis | gemm:double_unit | 2.64e-16 | 5.72e-16 | 3.58e-16 | 7.29e-16 |  |
| 11 | 64 | synthesis | gemm:tiled | 2.64e-16 | 5.72e-16 | 3.58e-16 | 7.29e-16 |  |
| 11 | 64 | synthesis | fft:cubek | 1.30e-7 | 2.19e-7 | 1.30e-7 | 2.19e-7 |  |
| 11 | 64 | synthesis | fft:f64-pi | 3.03e-16 | 5.32e-16 | 3.61e-16 | 6.01e-16 |  |
| 11 | 64 | synthesis | fft:table | 1.61e-16 | 2.51e-16 | 2.87e-16 | 4.83e-16 |  |
| 11 | 64 | analysis | product (host f64 sum) | 3.63e-16 | 6.96e-16 | – | – | 64 rings |
| 11 | 64 | analysis | gemm:simple_unit | 5.02e-16 | 9.29e-16 | 5.69e-16 | 1.28e-15 |  |
| 11 | 64 | analysis | gemm:double_unit | 5.02e-16 | 9.29e-16 | 5.69e-16 | 1.28e-15 |  |
| 11 | 64 | analysis | gemm:tiled | 5.02e-16 | 9.29e-16 | 5.69e-16 | 1.28e-15 |  |
| 11 | 64 | analysis | fft:cubek | 1.24e-7 | 2.24e-7 | 1.24e-7 | 2.24e-7 |  |
| 11 | 64 | analysis | fft:f64-pi | 2.52e-16 | 4.66e-16 | 4.10e-16 | 7.66e-16 |  |
| 11 | 64 | analysis | fft:table | 1.09e-16 | 2.10e-16 | 3.76e-16 | 6.69e-16 |  |
| 12 | 52 | synthesis | product (host f64 sum) | 2.36e-16 | 3.89e-16 | – | – | 64 rings |
| 12 | 52 | synthesis | gemm:simple_unit | 3.36e-16 | 5.98e-16 | 4.10e-16 | 6.52e-16 |  |
| 12 | 52 | synthesis | gemm:double_unit | 3.36e-16 | 5.98e-16 | 4.10e-16 | 6.52e-16 |  |
| 12 | 52 | synthesis | gemm:tiled | 3.36e-16 | 5.98e-16 | 4.10e-16 | 6.52e-16 |  |
| 12 | 52 | analysis | product (host f64 sum) | 3.03e-16 | 5.22e-16 | – | – | 64 rings |
| 12 | 52 | analysis | gemm:simple_unit | 4.71e-16 | 7.98e-16 | 5.63e-16 | 1.01e-15 |  |
| 12 | 52 | analysis | gemm:double_unit | 4.71e-16 | 7.98e-16 | 5.63e-16 | 1.01e-15 |  |
| 12 | 52 | analysis | gemm:tiled | 4.71e-16 | 7.98e-16 | 5.63e-16 | 1.01e-15 |  |
| 12 | 64 | synthesis | product (host f64 sum) | 2.31e-16 | 4.35e-16 | – | – | 64 rings |
| 12 | 64 | synthesis | gemm:simple_unit | 2.93e-16 | 5.36e-16 | 3.60e-16 | 7.23e-16 |  |
| 12 | 64 | synthesis | gemm:double_unit | 2.93e-16 | 5.36e-16 | 3.60e-16 | 7.23e-16 |  |
| 12 | 64 | synthesis | gemm:tiled | 2.93e-16 | 5.36e-16 | 3.60e-16 | 7.23e-16 |  |
| 12 | 64 | synthesis | fft:cubek | 1.32e-7 | 2.20e-7 | 1.32e-7 | 2.20e-7 |  |
| 12 | 64 | synthesis | fft:f64-pi | 2.84e-16 | 5.03e-16 | 3.57e-16 | 5.50e-16 |  |
| 12 | 64 | synthesis | fft:table | 1.56e-16 | 2.51e-16 | 2.75e-16 | 5.31e-16 |  |
| 12 | 64 | analysis | product (host f64 sum) | 3.33e-16 | 5.62e-16 | – | – | 64 rings |
| 12 | 64 | analysis | gemm:simple_unit | 4.34e-16 | 8.92e-16 | 5.37e-16 | 1.14e-15 |  |
| 12 | 64 | analysis | gemm:double_unit | 4.34e-16 | 8.92e-16 | 5.37e-16 | 1.14e-15 |  |
| 12 | 64 | analysis | gemm:tiled | 4.34e-16 | 8.92e-16 | 5.37e-16 | 1.14e-15 |  |
| 12 | 64 | analysis | fft:cubek | 1.27e-7 | 2.03e-7 | 1.27e-7 | 2.03e-7 |  |
| 12 | 64 | analysis | fft:f64-pi | 2.84e-16 | 4.75e-16 | 4.63e-16 | 8.91e-16 |  |
| 12 | 64 | analysis | fft:table | 1.37e-16 | 2.18e-16 | 3.51e-16 | 5.70e-16 |  |
| 14 | 60 | synthesis | product (host f64 sum) | 2.67e-16 | 5.37e-16 | – | – | 64 rings |
| 14 | 60 | synthesis | gemm:simple_unit | 3.40e-16 | 7.31e-16 | 3.68e-16 | 8.32e-16 |  |
| 14 | 60 | synthesis | gemm:double_unit | 3.40e-16 | 7.31e-16 | 3.68e-16 | 8.32e-16 |  |
| 14 | 60 | synthesis | gemm:tiled | 3.40e-16 | 7.31e-16 | 3.68e-16 | 8.32e-16 |  |
| 14 | 60 | analysis | product (host f64 sum) | 3.51e-16 | 7.65e-16 | – | – | 64 rings |
| 14 | 60 | analysis | gemm:simple_unit | 4.48e-16 | 7.67e-16 | 5.24e-16 | 1.20e-15 |  |
| 14 | 60 | analysis | gemm:double_unit | 4.48e-16 | 7.67e-16 | 5.24e-16 | 1.20e-15 |  |
| 14 | 60 | analysis | gemm:tiled | 4.48e-16 | 7.67e-16 | 5.24e-16 | 1.20e-15 |  |
| 14 | 64 | synthesis | product (host f64 sum) | 2.46e-16 | 4.77e-16 | – | – | 64 rings |
| 14 | 64 | synthesis | gemm:simple_unit | 3.27e-16 | 5.71e-16 | 4.08e-16 | 8.63e-16 |  |
| 14 | 64 | synthesis | gemm:double_unit | 3.27e-16 | 5.71e-16 | 4.08e-16 | 8.63e-16 |  |
| 14 | 64 | synthesis | gemm:tiled | 3.27e-16 | 5.71e-16 | 4.08e-16 | 8.63e-16 |  |
| 14 | 64 | synthesis | fft:cubek | 1.30e-7 | 2.00e-7 | 1.30e-7 | 2.00e-7 |  |
| 14 | 64 | synthesis | fft:f64-pi | 3.03e-16 | 5.37e-16 | 3.52e-16 | 6.48e-16 |  |
| 14 | 64 | synthesis | fft:table | 1.52e-16 | 2.26e-16 | 2.77e-16 | 4.82e-16 |  |
| 14 | 64 | analysis | product (host f64 sum) | 3.54e-16 | 7.44e-16 | – | – | 64 rings |
| 14 | 64 | analysis | gemm:simple_unit | 4.74e-16 | 9.68e-16 | 5.51e-16 | 1.35e-15 |  |
| 14 | 64 | analysis | gemm:double_unit | 4.74e-16 | 9.68e-16 | 5.51e-16 | 1.35e-15 |  |
| 14 | 64 | analysis | gemm:tiled | 4.74e-16 | 9.68e-16 | 5.51e-16 | 1.35e-15 |  |
| 14 | 64 | analysis | fft:cubek | 1.21e-7 | 1.98e-7 | 1.21e-7 | 1.98e-7 |  |
| 14 | 64 | analysis | fft:f64-pi | 2.59e-16 | 4.93e-16 | 4.08e-16 | 7.47e-16 |  |
| 14 | 64 | analysis | fft:table | 1.36e-16 | 2.38e-16 | 3.66e-16 | 7.15e-16 |  |
| 15 | 64 | synthesis | product (host f64 sum) | 2.40e-16 | 4.98e-16 | – | – | 64 rings |
| 15 | 64 | synthesis | gemm:simple_unit | 3.26e-16 | 5.98e-16 | 3.99e-16 | 7.74e-16 |  |
| 15 | 64 | synthesis | gemm:double_unit | 3.26e-16 | 5.98e-16 | 3.99e-16 | 7.74e-16 |  |
| 15 | 64 | synthesis | gemm:tiled | 3.26e-16 | 5.98e-16 | 3.99e-16 | 7.74e-16 |  |
| 15 | 64 | synthesis | fft:cubek | 1.27e-7 | 1.93e-7 | 1.27e-7 | 1.93e-7 |  |
| 15 | 64 | synthesis | fft:f64-pi | 2.77e-16 | 5.65e-16 | 3.54e-16 | 5.99e-16 |  |
| 15 | 64 | synthesis | fft:table | 1.63e-16 | 2.44e-16 | 2.66e-16 | 5.81e-16 |  |
| 15 | 64 | analysis | product (host f64 sum) | 3.73e-16 | 8.47e-16 | – | – | 64 rings |
| 15 | 64 | analysis | gemm:simple_unit | 4.63e-16 | 9.34e-16 | 5.86e-16 | 1.17e-15 |  |
| 15 | 64 | analysis | gemm:double_unit | 4.63e-16 | 9.34e-16 | 5.86e-16 | 1.17e-15 |  |
| 15 | 64 | analysis | gemm:tiled | 4.63e-16 | 9.34e-16 | 5.86e-16 | 1.17e-15 |  |
| 15 | 64 | analysis | fft:cubek | 1.23e-7 | 1.93e-7 | 1.23e-7 | 1.93e-7 |  |
| 15 | 64 | analysis | fft:f64-pi | 2.60e-16 | 5.10e-16 | 4.32e-16 | 8.59e-16 |  |
| 15 | 64 | analysis | fft:table | 1.28e-16 | 2.36e-16 | 3.84e-16 | 8.59e-16 |  |
| 16 | 68 | synthesis | product (host f64 sum) | 2.64e-16 | 4.98e-16 | – | – | 64 rings |
| 16 | 68 | synthesis | gemm:simple_unit | 3.56e-16 | 6.89e-16 | 4.46e-16 | 7.19e-16 |  |
| 16 | 68 | synthesis | gemm:double_unit | 3.56e-16 | 6.89e-16 | 4.46e-16 | 7.19e-16 |  |
| 16 | 68 | synthesis | gemm:tiled | 3.56e-16 | 6.89e-16 | 4.46e-16 | 7.19e-16 |  |
| 16 | 68 | analysis | product (host f64 sum) | 3.57e-16 | 6.82e-16 | – | – | 64 rings |
| 16 | 68 | analysis | gemm:simple_unit | 4.85e-16 | 1.01e-15 | 6.05e-16 | 1.33e-15 |  |
| 16 | 68 | analysis | gemm:double_unit | 4.85e-16 | 1.01e-15 | 6.05e-16 | 1.33e-15 |  |
| 16 | 68 | analysis | gemm:tiled | 4.85e-16 | 1.01e-15 | 6.05e-16 | 1.33e-15 |  |
| 16 | 128 | synthesis | product (host f64 sum) | 2.41e-16 | 4.71e-16 | – | – | 64 rings |
| 16 | 128 | synthesis | gemm:simple_unit | 3.29e-16 | 7.64e-16 | 4.12e-16 | 9.13e-16 |  |
| 16 | 128 | synthesis | gemm:double_unit | 3.29e-16 | 7.64e-16 | 4.12e-16 | 9.13e-16 |  |
| 16 | 128 | synthesis | gemm:tiled | 3.29e-16 | 7.64e-16 | 4.12e-16 | 9.13e-16 |  |
| 16 | 128 | synthesis | fft:cubek | 1.45e-7 | 2.69e-7 | 1.45e-7 | 2.69e-7 |  |
| 16 | 128 | synthesis | fft:f64-pi | 3.45e-16 | 5.92e-16 | 4.18e-16 | 7.28e-16 |  |
| 16 | 128 | synthesis | fft:table | 1.75e-16 | 2.49e-16 | 2.93e-16 | 5.39e-16 |  |
| 16 | 128 | analysis | product (host f64 sum) | 4.81e-16 | 9.45e-16 | – | – | 64 rings |
| 16 | 128 | analysis | gemm:simple_unit | 6.95e-16 | 1.44e-15 | 8.12e-16 | 1.66e-15 |  |
| 16 | 128 | analysis | gemm:double_unit | 6.95e-16 | 1.44e-15 | 8.12e-16 | 1.66e-15 |  |
| 16 | 128 | analysis | gemm:tiled | 6.95e-16 | 1.44e-15 | 8.12e-16 | 1.66e-15 |  |
| 16 | 128 | analysis | fft:cubek | 1.39e-7 | 2.25e-7 | 1.39e-7 | 2.25e-7 |  |
| 16 | 128 | analysis | fft:f64-pi | 2.76e-16 | 5.51e-16 | 5.22e-16 | 1.11e-15 |  |
| 16 | 128 | analysis | fft:table | 1.08e-16 | 2.53e-16 | 4.96e-16 | 9.54e-16 |  |
| 17 | 72 | synthesis | product (host f64 sum) | 2.56e-16 | 5.09e-16 | – | – | 64 rings |
| 17 | 72 | synthesis | gemm:simple_unit | 3.31e-16 | 7.42e-16 | 4.06e-16 | 8.58e-16 |  |
| 17 | 72 | synthesis | gemm:double_unit | 3.31e-16 | 7.42e-16 | 4.06e-16 | 8.58e-16 |  |
| 17 | 72 | synthesis | gemm:tiled | 3.31e-16 | 7.42e-16 | 4.06e-16 | 8.58e-16 |  |
| 17 | 72 | analysis | product (host f64 sum) | 3.59e-16 | 8.60e-16 | – | – | 64 rings |
| 17 | 72 | analysis | gemm:simple_unit | 5.42e-16 | 1.47e-15 | 6.08e-16 | 1.35e-15 |  |
| 17 | 72 | analysis | gemm:double_unit | 5.42e-16 | 1.47e-15 | 6.08e-16 | 1.35e-15 |  |
| 17 | 72 | analysis | gemm:tiled | 5.42e-16 | 1.47e-15 | 6.08e-16 | 1.35e-15 |  |
| 17 | 128 | synthesis | product (host f64 sum) | 2.54e-16 | 5.26e-16 | – | – | 64 rings |
| 17 | 128 | synthesis | gemm:simple_unit | 3.51e-16 | 9.51e-16 | 4.42e-16 | 1.09e-15 |  |
| 17 | 128 | synthesis | gemm:double_unit | 3.51e-16 | 9.51e-16 | 4.42e-16 | 1.09e-15 |  |
| 17 | 128 | synthesis | gemm:tiled | 3.51e-16 | 9.51e-16 | 4.42e-16 | 1.09e-15 |  |
| 17 | 128 | synthesis | fft:cubek | 1.56e-7 | 2.38e-7 | 1.56e-7 | 2.38e-7 |  |
| 17 | 128 | synthesis | fft:f64-pi | 3.17e-16 | 5.90e-16 | 3.98e-16 | 7.42e-16 |  |
| 17 | 128 | synthesis | fft:table | 1.64e-16 | 3.20e-16 | 3.00e-16 | 6.33e-16 |  |
| 17 | 128 | analysis | product (host f64 sum) | 4.68e-16 | 1.03e-15 | – | – | 64 rings |
| 17 | 128 | analysis | gemm:simple_unit | 6.76e-16 | 1.15e-15 | 8.74e-16 | 1.71e-15 |  |
| 17 | 128 | analysis | gemm:double_unit | 6.76e-16 | 1.15e-15 | 8.74e-16 | 1.71e-15 |  |
| 17 | 128 | analysis | gemm:tiled | 6.76e-16 | 1.15e-15 | 8.74e-16 | 1.71e-15 |  |
| 17 | 128 | analysis | fft:cubek | 1.49e-7 | 2.62e-7 | 1.49e-7 | 2.62e-7 |  |
| 17 | 128 | analysis | fft:f64-pi | 2.79e-16 | 5.44e-16 | 5.46e-16 | 9.92e-16 |  |
| 17 | 128 | analysis | fft:table | 1.24e-16 | 2.40e-16 | 4.68e-16 | 9.70e-16 |  |
| 18 | 76 | synthesis | product (host f64 sum) | 2.56e-16 | 4.78e-16 | – | – | 64 rings |
| 18 | 76 | synthesis | gemm:simple_unit | 3.42e-16 | 5.85e-16 | 4.28e-16 | 8.19e-16 |  |
| 18 | 76 | synthesis | gemm:double_unit | 3.42e-16 | 5.85e-16 | 4.28e-16 | 8.19e-16 |  |
| 18 | 76 | synthesis | gemm:tiled | 3.42e-16 | 5.85e-16 | 4.28e-16 | 8.19e-16 |  |
| 18 | 76 | analysis | product (host f64 sum) | 4.01e-16 | 8.31e-16 | – | – | 64 rings |
| 18 | 76 | analysis | gemm:simple_unit | 5.65e-16 | 1.07e-15 | 6.59e-16 | 1.13e-15 |  |
| 18 | 76 | analysis | gemm:double_unit | 5.65e-16 | 1.07e-15 | 6.59e-16 | 1.13e-15 |  |
| 18 | 76 | analysis | gemm:tiled | 5.65e-16 | 1.07e-15 | 6.59e-16 | 1.13e-15 |  |
| 18 | 128 | synthesis | product (host f64 sum) | 2.75e-16 | 5.53e-16 | – | – | 64 rings |
| 18 | 128 | synthesis | gemm:simple_unit | 3.26e-16 | 6.15e-16 | 4.10e-16 | 9.04e-16 |  |
| 18 | 128 | synthesis | gemm:double_unit | 3.26e-16 | 6.15e-16 | 4.10e-16 | 9.04e-16 |  |
| 18 | 128 | synthesis | gemm:tiled | 3.26e-16 | 6.15e-16 | 4.10e-16 | 9.04e-16 |  |
| 18 | 128 | synthesis | fft:cubek | 1.57e-7 | 2.27e-7 | 1.57e-7 | 2.27e-7 |  |
| 18 | 128 | synthesis | fft:f64-pi | 3.29e-16 | 5.56e-16 | 4.17e-16 | 7.99e-16 |  |
| 18 | 128 | synthesis | fft:table | 1.68e-16 | 3.84e-16 | 3.02e-16 | 5.59e-16 |  |
| 18 | 128 | analysis | product (host f64 sum) | 5.45e-16 | 1.04e-15 | – | – | 64 rings |
| 18 | 128 | analysis | gemm:simple_unit | 6.89e-16 | 1.59e-15 | 8.91e-16 | 2.26e-15 |  |
| 18 | 128 | analysis | gemm:double_unit | 6.89e-16 | 1.59e-15 | 8.91e-16 | 2.26e-15 |  |
| 18 | 128 | analysis | gemm:tiled | 6.89e-16 | 1.59e-15 | 8.91e-16 | 2.26e-15 |  |
| 18 | 128 | analysis | fft:cubek | 1.50e-7 | 2.52e-7 | 1.50e-7 | 2.52e-7 |  |
| 18 | 128 | analysis | fft:f64-pi | 2.92e-16 | 5.45e-16 | 5.84e-16 | 1.32e-15 |  |
| 18 | 128 | analysis | fft:table | 1.31e-16 | 2.71e-16 | 5.44e-16 | 1.09e-15 |  |
| 19 | 80 | synthesis | product (host f64 sum) | 2.71e-16 | 6.39e-16 | – | – | 64 rings |
| 19 | 80 | synthesis | gemm:simple_unit | 3.50e-16 | 6.13e-16 | 4.18e-16 | 6.94e-16 |  |
| 19 | 80 | synthesis | gemm:double_unit | 3.50e-16 | 6.13e-16 | 4.18e-16 | 6.94e-16 |  |
| 19 | 80 | synthesis | gemm:tiled | 3.50e-16 | 6.13e-16 | 4.18e-16 | 6.94e-16 |  |
| 19 | 80 | analysis | product (host f64 sum) | 4.13e-16 | 8.60e-16 | – | – | 64 rings |
| 19 | 80 | analysis | gemm:simple_unit | 5.45e-16 | 1.21e-15 | 6.67e-16 | 1.46e-15 |  |
| 19 | 80 | analysis | gemm:double_unit | 5.45e-16 | 1.21e-15 | 6.67e-16 | 1.46e-15 |  |
| 19 | 80 | analysis | gemm:tiled | 5.45e-16 | 1.21e-15 | 6.67e-16 | 1.46e-15 |  |
| 19 | 128 | synthesis | product (host f64 sum) | 2.71e-16 | 6.40e-16 | – | – | 64 rings |
| 19 | 128 | synthesis | gemm:simple_unit | 3.28e-16 | 8.54e-16 | 4.44e-16 | 9.97e-16 |  |
| 19 | 128 | synthesis | gemm:double_unit | 3.28e-16 | 8.54e-16 | 4.44e-16 | 9.97e-16 |  |
| 19 | 128 | synthesis | gemm:tiled | 3.28e-16 | 8.54e-16 | 4.44e-16 | 9.97e-16 |  |
| 19 | 128 | synthesis | fft:cubek | 1.48e-7 | 2.60e-7 | 1.48e-7 | 2.60e-7 |  |
| 19 | 128 | synthesis | fft:f64-pi | 3.41e-16 | 5.79e-16 | 4.22e-16 | 7.87e-16 |  |
| 19 | 128 | synthesis | fft:table | 1.78e-16 | 2.98e-16 | 3.22e-16 | 6.56e-16 |  |
| 19 | 128 | analysis | product (host f64 sum) | 4.78e-16 | 1.15e-15 | – | – | 64 rings |
| 19 | 128 | analysis | gemm:simple_unit | 6.93e-16 | 1.30e-15 | 8.08e-16 | 1.83e-15 |  |
| 19 | 128 | analysis | gemm:double_unit | 6.93e-16 | 1.30e-15 | 8.08e-16 | 1.83e-15 |  |
| 19 | 128 | analysis | gemm:tiled | 6.93e-16 | 1.30e-15 | 8.08e-16 | 1.83e-15 |  |
| 19 | 128 | analysis | fft:cubek | 1.40e-7 | 2.44e-7 | 1.40e-7 | 2.44e-7 |  |
| 19 | 128 | analysis | fft:f64-pi | 2.80e-16 | 6.02e-16 | 5.60e-16 | 1.33e-15 |  |
| 19 | 128 | analysis | fft:table | 1.34e-16 | 2.68e-16 | 4.90e-16 | 1.16e-15 |  |
| 22 | 92 | synthesis | product (host f64 sum) | 2.83e-16 | 5.33e-16 | – | – | 64 rings |
| 22 | 92 | synthesis | gemm:simple_unit | 3.72e-16 | 7.52e-16 | 4.88e-16 | 8.96e-16 |  |
| 22 | 92 | synthesis | gemm:double_unit | 3.72e-16 | 7.52e-16 | 4.88e-16 | 8.96e-16 |  |
| 22 | 92 | synthesis | gemm:tiled | 3.72e-16 | 7.52e-16 | 4.88e-16 | 8.96e-16 |  |
| 22 | 92 | analysis | product (host f64 sum) | 4.00e-16 | 9.20e-16 | – | – | 64 rings |
| 22 | 92 | analysis | gemm:simple_unit | 5.81e-16 | 1.08e-15 | 7.08e-16 | 1.28e-15 |  |
| 22 | 92 | analysis | gemm:double_unit | 5.81e-16 | 1.08e-15 | 7.08e-16 | 1.28e-15 |  |
| 22 | 92 | analysis | gemm:tiled | 5.81e-16 | 1.08e-15 | 7.08e-16 | 1.28e-15 |  |
| 22 | 128 | synthesis | product (host f64 sum) | 2.79e-16 | 4.90e-16 | – | – | 64 rings |
| 22 | 128 | synthesis | gemm:simple_unit | 3.59e-16 | 6.67e-16 | 4.67e-16 | 9.44e-16 |  |
| 22 | 128 | synthesis | gemm:double_unit | 3.59e-16 | 6.67e-16 | 4.67e-16 | 9.44e-16 |  |
| 22 | 128 | synthesis | gemm:tiled | 3.59e-16 | 6.67e-16 | 4.67e-16 | 9.44e-16 |  |
| 22 | 128 | synthesis | fft:cubek | 1.52e-7 | 2.37e-7 | 1.52e-7 | 2.37e-7 |  |
| 22 | 128 | synthesis | fft:f64-pi | 3.10e-16 | 5.63e-16 | 4.36e-16 | 6.54e-16 |  |
| 22 | 128 | synthesis | fft:table | 1.67e-16 | 2.86e-16 | 3.25e-16 | 5.78e-16 |  |
| 22 | 128 | analysis | product (host f64 sum) | 4.67e-16 | 1.45e-15 | – | – | 64 rings |
| 22 | 128 | analysis | gemm:simple_unit | 6.81e-16 | 1.74e-15 | 7.75e-16 | 1.85e-15 |  |
| 22 | 128 | analysis | gemm:double_unit | 6.81e-16 | 1.74e-15 | 7.75e-16 | 1.85e-15 |  |
| 22 | 128 | analysis | gemm:tiled | 6.81e-16 | 1.74e-15 | 7.75e-16 | 1.85e-15 |  |
| 22 | 128 | analysis | fft:cubek | 1.42e-7 | 2.27e-7 | 1.42e-7 | 2.27e-7 |  |
| 22 | 128 | analysis | fft:f64-pi | 3.01e-16 | 6.22e-16 | 5.35e-16 | 1.45e-15 |  |
| 22 | 128 | analysis | fft:table | 1.24e-16 | 2.43e-16 | 4.74e-16 | 1.36e-15 |  |
| 26 | 108 | synthesis | product (host f64 sum) | 3.20e-16 | 7.54e-16 | – | – | 64 rings |
| 26 | 108 | synthesis | gemm:simple_unit | 4.01e-16 | 8.77e-16 | 5.06e-16 | 1.03e-15 |  |
| 26 | 108 | synthesis | gemm:double_unit | 4.01e-16 | 8.77e-16 | 5.06e-16 | 1.03e-15 |  |
| 26 | 108 | synthesis | gemm:tiled | 4.01e-16 | 8.77e-16 | 5.06e-16 | 1.03e-15 |  |
| 26 | 108 | analysis | product (host f64 sum) | 4.19e-16 | 9.71e-16 | – | – | 64 rings |
| 26 | 108 | analysis | gemm:simple_unit | 6.00e-16 | 1.39e-15 | 7.24e-16 | 1.77e-15 |  |
| 26 | 108 | analysis | gemm:double_unit | 6.00e-16 | 1.39e-15 | 7.24e-16 | 1.77e-15 |  |
| 26 | 108 | analysis | gemm:tiled | 6.00e-16 | 1.39e-15 | 7.24e-16 | 1.77e-15 |  |
| 26 | 128 | synthesis | product (host f64 sum) | 3.14e-16 | 6.30e-16 | – | – | 64 rings |
| 26 | 128 | synthesis | gemm:simple_unit | 3.88e-16 | 7.49e-16 | 4.99e-16 | 1.05e-15 |  |
| 26 | 128 | synthesis | gemm:double_unit | 3.88e-16 | 7.49e-16 | 4.99e-16 | 1.05e-15 |  |
| 26 | 128 | synthesis | gemm:tiled | 3.88e-16 | 7.49e-16 | 4.99e-16 | 1.05e-15 |  |
| 26 | 128 | synthesis | fft:cubek | 1.45e-7 | 2.48e-7 | 1.45e-7 | 2.48e-7 |  |
| 26 | 128 | synthesis | fft:f64-pi | 3.14e-16 | 5.49e-16 | 4.34e-16 | 7.41e-16 |  |
| 26 | 128 | synthesis | fft:table | 1.77e-16 | 2.50e-16 | 3.53e-16 | 6.45e-16 |  |
| 26 | 128 | analysis | product (host f64 sum) | 4.53e-16 | 1.08e-15 | – | – | 64 rings |
| 26 | 128 | analysis | gemm:simple_unit | 6.85e-16 | 1.47e-15 | 7.87e-16 | 1.70e-15 |  |
| 26 | 128 | analysis | gemm:double_unit | 6.85e-16 | 1.47e-15 | 7.87e-16 | 1.70e-15 |  |
| 26 | 128 | analysis | gemm:tiled | 6.85e-16 | 1.47e-15 | 7.87e-16 | 1.70e-15 |  |
| 26 | 128 | analysis | fft:cubek | 1.39e-7 | 2.17e-7 | 1.39e-7 | 2.17e-7 |  |
| 26 | 128 | analysis | fft:f64-pi | 2.91e-16 | 6.21e-16 | 5.77e-16 | 1.25e-15 |  |
| 26 | 128 | analysis | fft:table | 1.49e-16 | 2.49e-16 | 4.57e-16 | 1.07e-15 |  |
| 27 | 112 | synthesis | product (host f64 sum) | 3.37e-16 | 8.71e-16 | – | – | 64 rings |
| 27 | 112 | synthesis | gemm:simple_unit | 3.97e-16 | 9.21e-16 | 4.98e-16 | 1.07e-15 |  |
| 27 | 112 | synthesis | gemm:double_unit | 3.97e-16 | 9.21e-16 | 4.98e-16 | 1.07e-15 |  |
| 27 | 112 | synthesis | gemm:tiled | 3.97e-16 | 9.21e-16 | 4.98e-16 | 1.07e-15 |  |
| 27 | 112 | analysis | product (host f64 sum) | 4.23e-16 | 1.01e-15 | – | – | 64 rings |
| 27 | 112 | analysis | gemm:simple_unit | 5.88e-16 | 1.13e-15 | 7.57e-16 | 1.55e-15 |  |
| 27 | 112 | analysis | gemm:double_unit | 5.88e-16 | 1.13e-15 | 7.57e-16 | 1.55e-15 |  |
| 27 | 112 | analysis | gemm:tiled | 5.88e-16 | 1.13e-15 | 7.57e-16 | 1.55e-15 |  |
| 27 | 128 | synthesis | product (host f64 sum) | 3.09e-16 | 8.63e-16 | – | – | 64 rings |
| 27 | 128 | synthesis | gemm:simple_unit | 4.40e-16 | 9.02e-16 | 5.36e-16 | 1.07e-15 |  |
| 27 | 128 | synthesis | gemm:double_unit | 4.40e-16 | 9.02e-16 | 5.36e-16 | 1.07e-15 |  |
| 27 | 128 | synthesis | gemm:tiled | 4.40e-16 | 9.02e-16 | 5.36e-16 | 1.07e-15 |  |
| 27 | 128 | synthesis | fft:cubek | 1.47e-7 | 2.46e-7 | 1.47e-7 | 2.46e-7 |  |
| 27 | 128 | synthesis | fft:f64-pi | 3.28e-16 | 5.83e-16 | 4.47e-16 | 9.21e-16 |  |
| 27 | 128 | synthesis | fft:table | 1.70e-16 | 2.99e-16 | 3.54e-16 | 9.20e-16 |  |
| 27 | 128 | analysis | product (host f64 sum) | 4.86e-16 | 9.41e-16 | – | – | 64 rings |
| 27 | 128 | analysis | gemm:simple_unit | 6.38e-16 | 1.30e-15 | 7.79e-16 | 1.53e-15 |  |
| 27 | 128 | analysis | gemm:double_unit | 6.38e-16 | 1.30e-15 | 7.79e-16 | 1.53e-15 |  |
| 27 | 128 | analysis | gemm:tiled | 6.38e-16 | 1.30e-15 | 7.79e-16 | 1.53e-15 |  |
| 27 | 128 | analysis | fft:cubek | 1.42e-7 | 2.78e-7 | 1.42e-7 | 2.78e-7 |  |
| 27 | 128 | analysis | fft:f64-pi | 2.89e-16 | 5.75e-16 | 5.54e-16 | 9.79e-16 |  |
| 27 | 128 | analysis | fft:table | 1.36e-16 | 2.56e-16 | 4.93e-16 | 9.40e-16 |  |
| 28 | 116 | synthesis | product (host f64 sum) | 3.16e-16 | 7.00e-16 | – | – | 64 rings |
| 28 | 116 | synthesis | gemm:simple_unit | 4.43e-16 | 1.03e-15 | 5.34e-16 | 1.03e-15 |  |
| 28 | 116 | synthesis | gemm:double_unit | 4.43e-16 | 1.03e-15 | 5.34e-16 | 1.03e-15 |  |
| 28 | 116 | synthesis | gemm:tiled | 4.43e-16 | 1.03e-15 | 5.34e-16 | 1.03e-15 |  |
| 28 | 116 | analysis | product (host f64 sum) | 4.13e-16 | 9.20e-16 | – | – | 64 rings |
| 28 | 116 | analysis | gemm:simple_unit | 6.24e-16 | 1.47e-15 | 7.76e-16 | 1.68e-15 |  |
| 28 | 116 | analysis | gemm:double_unit | 6.24e-16 | 1.47e-15 | 7.76e-16 | 1.68e-15 |  |
| 28 | 116 | analysis | gemm:tiled | 6.24e-16 | 1.47e-15 | 7.76e-16 | 1.68e-15 |  |
| 28 | 128 | synthesis | product (host f64 sum) | 3.20e-16 | 6.39e-16 | – | – | 64 rings |
| 28 | 128 | synthesis | gemm:simple_unit | 3.93e-16 | 1.03e-15 | 5.01e-16 | 1.11e-15 |  |
| 28 | 128 | synthesis | gemm:double_unit | 3.93e-16 | 1.03e-15 | 5.01e-16 | 1.11e-15 |  |
| 28 | 128 | synthesis | gemm:tiled | 3.93e-16 | 1.03e-15 | 5.01e-16 | 1.11e-15 |  |
| 28 | 128 | synthesis | fft:cubek | 1.43e-7 | 2.35e-7 | 1.43e-7 | 2.35e-7 |  |
| 28 | 128 | synthesis | fft:f64-pi | 3.34e-16 | 6.22e-16 | 4.31e-16 | 7.95e-16 |  |
| 28 | 128 | synthesis | fft:table | 1.78e-16 | 2.78e-16 | 3.44e-16 | 7.98e-16 |  |
| 28 | 128 | analysis | product (host f64 sum) | 4.64e-16 | 1.17e-15 | – | – | 64 rings |
| 28 | 128 | analysis | gemm:simple_unit | 6.08e-16 | 1.61e-15 | 7.60e-16 | 1.74e-15 |  |
| 28 | 128 | analysis | gemm:double_unit | 6.08e-16 | 1.61e-15 | 7.60e-16 | 1.74e-15 |  |
| 28 | 128 | analysis | gemm:tiled | 6.08e-16 | 1.61e-15 | 7.60e-16 | 1.74e-15 |  |
| 28 | 128 | analysis | fft:cubek | 1.40e-7 | 2.61e-7 | 1.40e-7 | 2.61e-7 |  |
| 28 | 128 | analysis | fft:f64-pi | 3.00e-16 | 5.86e-16 | 5.54e-16 | 1.22e-15 |  |
| 28 | 128 | analysis | fft:table | 1.58e-16 | 3.25e-16 | 4.76e-16 | 1.15e-15 |  |
| 30 | 124 | synthesis | product (host f64 sum) | 3.28e-16 | 5.57e-16 | – | – | 64 rings |
| 30 | 124 | synthesis | gemm:simple_unit | 4.53e-16 | 1.16e-15 | 5.80e-16 | 1.38e-15 |  |
| 30 | 124 | synthesis | gemm:double_unit | 4.53e-16 | 1.16e-15 | 5.80e-16 | 1.38e-15 |  |
| 30 | 124 | synthesis | gemm:tiled | 4.53e-16 | 1.16e-15 | 5.80e-16 | 1.38e-15 |  |
| 30 | 124 | analysis | product (host f64 sum) | 4.51e-16 | 1.02e-15 | – | – | 64 rings |
| 30 | 124 | analysis | gemm:simple_unit | 6.33e-16 | 1.24e-15 | 7.46e-16 | 1.60e-15 |  |
| 30 | 124 | analysis | gemm:double_unit | 6.33e-16 | 1.24e-15 | 7.46e-16 | 1.60e-15 |  |
| 30 | 124 | analysis | gemm:tiled | 6.33e-16 | 1.24e-15 | 7.46e-16 | 1.60e-15 |  |
| 30 | 128 | synthesis | product (host f64 sum) | 3.33e-16 | 6.86e-16 | – | – | 64 rings |
| 30 | 128 | synthesis | gemm:simple_unit | 4.34e-16 | 8.39e-16 | 5.15e-16 | 1.09e-15 |  |
| 30 | 128 | synthesis | gemm:double_unit | 4.34e-16 | 8.39e-16 | 5.15e-16 | 1.09e-15 |  |
| 30 | 128 | synthesis | gemm:tiled | 4.34e-16 | 8.39e-16 | 5.15e-16 | 1.09e-15 |  |
| 30 | 128 | synthesis | fft:cubek | 1.45e-7 | 2.38e-7 | 1.45e-7 | 2.38e-7 |  |
| 30 | 128 | synthesis | fft:f64-pi | 3.16e-16 | 5.95e-16 | 4.53e-16 | 9.17e-16 |  |
| 30 | 128 | synthesis | fft:table | 1.66e-16 | 3.11e-16 | 3.75e-16 | 7.38e-16 |  |
| 30 | 128 | analysis | product (host f64 sum) | 4.65e-16 | 1.05e-15 | – | – | 64 rings |
| 30 | 128 | analysis | gemm:simple_unit | 6.39e-16 | 1.32e-15 | 8.52e-16 | 1.41e-15 |  |
| 30 | 128 | analysis | gemm:double_unit | 6.39e-16 | 1.32e-15 | 8.52e-16 | 1.41e-15 |  |
| 30 | 128 | analysis | gemm:tiled | 6.39e-16 | 1.32e-15 | 8.52e-16 | 1.41e-15 |  |
| 30 | 128 | analysis | fft:cubek | 1.40e-7 | 2.32e-7 | 1.40e-7 | 2.32e-7 |  |
| 30 | 128 | analysis | fft:f64-pi | 2.89e-16 | 6.26e-16 | 5.43e-16 | 1.04e-15 |  |
| 30 | 128 | analysis | fft:table | 1.46e-16 | 2.59e-16 | 4.79e-16 | 1.11e-15 |  |
| 31 | 128 | synthesis | product (host f64 sum) | 3.24e-16 | 6.54e-16 | – | – | 64 rings |
| 31 | 128 | synthesis | gemm:simple_unit | 4.28e-16 | 1.27e-15 | 5.35e-16 | 1.34e-15 |  |
| 31 | 128 | synthesis | gemm:double_unit | 4.28e-16 | 1.27e-15 | 5.35e-16 | 1.34e-15 |  |
| 31 | 128 | synthesis | gemm:tiled | 4.28e-16 | 1.27e-15 | 5.35e-16 | 1.34e-15 |  |
| 31 | 128 | synthesis | fft:cubek | 1.45e-7 | 2.22e-7 | 1.45e-7 | 2.22e-7 |  |
| 31 | 128 | synthesis | fft:f64-pi | 3.12e-16 | 5.76e-16 | 4.37e-16 | 7.07e-16 |  |
| 31 | 128 | synthesis | fft:table | 1.73e-16 | 2.84e-16 | 3.60e-16 | 6.30e-16 |  |
| 31 | 128 | analysis | product (host f64 sum) | 4.35e-16 | 1.01e-15 | – | – | 64 rings |
| 31 | 128 | analysis | gemm:simple_unit | 6.59e-16 | 1.34e-15 | 7.72e-16 | 1.61e-15 |  |
| 31 | 128 | analysis | gemm:double_unit | 6.59e-16 | 1.34e-15 | 7.72e-16 | 1.61e-15 |  |
| 31 | 128 | analysis | gemm:tiled | 6.59e-16 | 1.34e-15 | 7.72e-16 | 1.61e-15 |  |
| 31 | 128 | analysis | fft:cubek | 1.42e-7 | 2.48e-7 | 1.42e-7 | 2.48e-7 |  |
| 31 | 128 | analysis | fft:f64-pi | 3.08e-16 | 6.10e-16 | 5.28e-16 | 1.23e-15 |  |
| 31 | 128 | analysis | fft:table | 1.44e-16 | 2.38e-16 | 4.51e-16 | 1.03e-15 |  |
| 32 | 132 | synthesis | product (host f64 sum) | 3.42e-16 | 7.38e-16 | – | – | 64 rings |
| 32 | 132 | synthesis | gemm:simple_unit | 4.40e-16 | 1.05e-15 | 5.69e-16 | 1.58e-15 |  |
| 32 | 132 | synthesis | gemm:double_unit | 4.40e-16 | 1.05e-15 | 5.69e-16 | 1.58e-15 |  |
| 32 | 132 | synthesis | gemm:tiled | 4.40e-16 | 1.05e-15 | 5.69e-16 | 1.58e-15 |  |
| 32 | 132 | analysis | product (host f64 sum) | 5.16e-16 | 1.33e-15 | – | – | 64 rings |
| 32 | 132 | analysis | gemm:simple_unit | 6.39e-16 | 1.49e-15 | 8.04e-16 | 1.71e-15 |  |
| 32 | 132 | analysis | gemm:double_unit | 6.39e-16 | 1.49e-15 | 8.04e-16 | 1.71e-15 |  |
| 32 | 132 | analysis | gemm:tiled | 6.39e-16 | 1.49e-15 | 8.04e-16 | 1.71e-15 |  |
| 32 | 256 | synthesis | product (host f64 sum) | 3.25e-16 | 7.31e-16 | – | – | 64 rings |
| 32 | 256 | synthesis | gemm:simple_unit | 4.36e-16 | 9.30e-16 | 5.23e-16 | 1.19e-15 |  |
| 32 | 256 | synthesis | gemm:double_unit | 4.36e-16 | 9.30e-16 | 5.23e-16 | 1.19e-15 |  |
| 32 | 256 | synthesis | gemm:tiled | 4.36e-16 | 9.30e-16 | 5.23e-16 | 1.19e-15 |  |
| 32 | 256 | synthesis | fft:cubek | 1.70e-7 | 2.91e-7 | 1.70e-7 | 2.91e-7 |  |
| 32 | 256 | synthesis | fft:f64-pi | 3.55e-16 | 6.15e-16 | 5.02e-16 | 9.37e-16 |  |
| 32 | 256 | synthesis | fft:table | 1.80e-16 | 2.69e-16 | 3.68e-16 | 8.04e-16 |  |
| 32 | 256 | analysis | product (host f64 sum) | 6.30e-16 | 1.57e-15 | – | – | 64 rings |
| 32 | 256 | analysis | gemm:simple_unit | 8.68e-16 | 2.33e-15 | 1.05e-15 | 2.40e-15 |  |
| 32 | 256 | analysis | gemm:double_unit | 8.68e-16 | 2.33e-15 | 1.05e-15 | 2.40e-15 |  |
| 32 | 256 | analysis | gemm:tiled | 8.68e-16 | 2.33e-15 | 1.05e-15 | 2.40e-15 |  |
| 32 | 256 | analysis | fft:cubek | 1.64e-7 | 2.78e-7 | 1.64e-7 | 2.78e-7 |  |
| 32 | 256 | analysis | fft:f64-pi | 3.19e-16 | 5.95e-16 | 6.95e-16 | 1.65e-15 |  |
| 32 | 256 | analysis | fft:table | 1.32e-16 | 2.41e-16 | 6.47e-16 | 1.59e-15 |  |
| 33 | 136 | synthesis | product (host f64 sum) | 3.51e-16 | 6.92e-16 | – | – | 64 rings |
| 33 | 136 | synthesis | gemm:simple_unit | 4.76e-16 | 1.14e-15 | 6.08e-16 | 1.09e-15 |  |
| 33 | 136 | synthesis | gemm:double_unit | 4.76e-16 | 1.14e-15 | 6.08e-16 | 1.09e-15 |  |
| 33 | 136 | synthesis | gemm:tiled | 4.76e-16 | 1.14e-15 | 6.08e-16 | 1.09e-15 |  |
| 33 | 136 | analysis | product (host f64 sum) | 4.72e-16 | 9.55e-16 | – | – | 64 rings |
| 33 | 136 | analysis | gemm:simple_unit | 6.54e-16 | 1.79e-15 | 7.91e-16 | 2.05e-15 |  |
| 33 | 136 | analysis | gemm:double_unit | 6.54e-16 | 1.79e-15 | 7.91e-16 | 2.05e-15 |  |
| 33 | 136 | analysis | gemm:tiled | 6.54e-16 | 1.79e-15 | 7.91e-16 | 2.05e-15 |  |
| 33 | 256 | synthesis | product (host f64 sum) | 3.25e-16 | 6.78e-16 | – | – | 64 rings |
| 33 | 256 | synthesis | gemm:simple_unit | 4.29e-16 | 1.00e-15 | 5.13e-16 | 1.32e-15 |  |
| 33 | 256 | synthesis | gemm:double_unit | 4.29e-16 | 1.00e-15 | 5.13e-16 | 1.32e-15 |  |
| 33 | 256 | synthesis | gemm:tiled | 4.29e-16 | 1.00e-15 | 5.13e-16 | 1.32e-15 |  |
| 33 | 256 | synthesis | fft:cubek | 1.70e-7 | 2.99e-7 | 1.70e-7 | 2.99e-7 |  |
| 33 | 256 | synthesis | fft:f64-pi | 3.60e-16 | 6.64e-16 | 4.66e-16 | 8.08e-16 |  |
| 33 | 256 | synthesis | fft:table | 1.80e-16 | 2.99e-16 | 3.68e-16 | 6.83e-16 |  |
| 33 | 256 | analysis | product (host f64 sum) | 6.03e-16 | 1.71e-15 | – | – | 64 rings |
| 33 | 256 | analysis | gemm:simple_unit | 8.84e-16 | 1.96e-15 | 1.10e-15 | 3.19e-15 |  |
| 33 | 256 | analysis | gemm:double_unit | 8.84e-16 | 1.96e-15 | 1.10e-15 | 3.19e-15 |  |
| 33 | 256 | analysis | gemm:tiled | 8.84e-16 | 1.96e-15 | 1.10e-15 | 3.19e-15 |  |
| 33 | 256 | analysis | fft:cubek | 1.64e-7 | 3.30e-7 | 1.64e-7 | 3.30e-7 |  |
| 33 | 256 | analysis | fft:f64-pi | 3.16e-16 | 6.78e-16 | 7.17e-16 | 1.71e-15 |  |
| 33 | 256 | analysis | fft:table | 1.17e-16 | 2.31e-16 | 6.07e-16 | 1.69e-15 |  |
| 35 | 144 | synthesis | product (host f64 sum) | 3.60e-16 | 6.82e-16 | – | – | 64 rings |
| 35 | 144 | synthesis | gemm:simple_unit | 4.63e-16 | 1.04e-15 | 5.67e-16 | 1.27e-15 |  |
| 35 | 144 | synthesis | gemm:double_unit | 4.63e-16 | 1.04e-15 | 5.67e-16 | 1.27e-15 |  |
| 35 | 144 | synthesis | gemm:tiled | 4.63e-16 | 1.04e-15 | 5.67e-16 | 1.27e-15 |  |
| 35 | 144 | analysis | product (host f64 sum) | 4.75e-16 | 1.13e-15 | – | – | 64 rings |
| 35 | 144 | analysis | gemm:simple_unit | 6.36e-16 | 1.52e-15 | 8.15e-16 | 1.85e-15 |  |
| 35 | 144 | analysis | gemm:double_unit | 6.36e-16 | 1.52e-15 | 8.15e-16 | 1.85e-15 |  |
| 35 | 144 | analysis | gemm:tiled | 6.36e-16 | 1.52e-15 | 8.15e-16 | 1.85e-15 |  |
| 35 | 256 | synthesis | product (host f64 sum) | 3.34e-16 | 6.55e-16 | – | – | 64 rings |
| 35 | 256 | synthesis | gemm:simple_unit | 4.39e-16 | 1.05e-15 | 5.44e-16 | 1.30e-15 |  |
| 35 | 256 | synthesis | gemm:double_unit | 4.39e-16 | 1.05e-15 | 5.44e-16 | 1.30e-15 |  |
| 35 | 256 | synthesis | gemm:tiled | 4.39e-16 | 1.05e-15 | 5.44e-16 | 1.30e-15 |  |
| 35 | 256 | synthesis | fft:cubek | 1.71e-7 | 3.14e-7 | 1.71e-7 | 3.14e-7 |  |
| 35 | 256 | synthesis | fft:f64-pi | 3.45e-16 | 7.47e-16 | 4.91e-16 | 8.08e-16 |  |
| 35 | 256 | synthesis | fft:table | 1.80e-16 | 3.09e-16 | 3.74e-16 | 7.19e-16 |  |
| 35 | 256 | analysis | product (host f64 sum) | 6.15e-16 | 1.41e-15 | – | – | 64 rings |
| 35 | 256 | analysis | gemm:simple_unit | 8.72e-16 | 2.28e-15 | 1.07e-15 | 2.11e-15 |  |
| 35 | 256 | analysis | gemm:double_unit | 8.72e-16 | 2.28e-15 | 1.07e-15 | 2.11e-15 |  |
| 35 | 256 | analysis | gemm:tiled | 8.72e-16 | 2.28e-15 | 1.07e-15 | 2.11e-15 |  |
| 35 | 256 | analysis | fft:cubek | 1.65e-7 | 2.82e-7 | 1.65e-7 | 2.82e-7 |  |
| 35 | 256 | analysis | fft:f64-pi | 3.09e-16 | 6.18e-16 | 6.97e-16 | 1.40e-15 |  |
| 35 | 256 | analysis | fft:table | 1.32e-16 | 2.60e-16 | 6.21e-16 | 1.40e-15 |  |
| 36 | 148 | synthesis | product (host f64 sum) | 3.48e-16 | 6.52e-16 | – | – | 64 rings |
| 36 | 148 | synthesis | gemm:simple_unit | 4.64e-16 | 1.34e-15 | 5.54e-16 | 1.26e-15 |  |
| 36 | 148 | synthesis | gemm:double_unit | 4.64e-16 | 1.34e-15 | 5.54e-16 | 1.26e-15 |  |
| 36 | 148 | synthesis | gemm:tiled | 4.64e-16 | 1.34e-15 | 5.54e-16 | 1.26e-15 |  |
| 36 | 148 | analysis | product (host f64 sum) | 4.95e-16 | 1.11e-15 | – | – | 64 rings |
| 36 | 148 | analysis | gemm:simple_unit | 7.14e-16 | 1.83e-15 | 8.18e-16 | 2.08e-15 |  |
| 36 | 148 | analysis | gemm:double_unit | 7.14e-16 | 1.83e-15 | 8.18e-16 | 2.08e-15 |  |
| 36 | 148 | analysis | gemm:tiled | 7.14e-16 | 1.83e-15 | 8.18e-16 | 2.08e-15 |  |
| 36 | 256 | synthesis | product (host f64 sum) | 3.37e-16 | 6.81e-16 | – | – | 64 rings |
| 36 | 256 | synthesis | gemm:simple_unit | 4.52e-16 | 9.86e-16 | 5.77e-16 | 1.31e-15 |  |
| 36 | 256 | synthesis | gemm:double_unit | 4.52e-16 | 9.86e-16 | 5.77e-16 | 1.31e-15 |  |
| 36 | 256 | synthesis | gemm:tiled | 4.52e-16 | 9.86e-16 | 5.77e-16 | 1.31e-15 |  |
| 36 | 256 | synthesis | fft:cubek | 1.67e-7 | 3.02e-7 | 1.67e-7 | 3.02e-7 |  |
| 36 | 256 | synthesis | fft:f64-pi | 3.58e-16 | 6.89e-16 | 4.90e-16 | 8.89e-16 |  |
| 36 | 256 | synthesis | fft:table | 1.78e-16 | 2.83e-16 | 3.76e-16 | 6.81e-16 |  |
| 36 | 256 | analysis | product (host f64 sum) | 5.94e-16 | 1.45e-15 | – | – | 64 rings |
| 36 | 256 | analysis | gemm:simple_unit | 8.86e-16 | 2.34e-15 | 1.17e-15 | 2.78e-15 |  |
| 36 | 256 | analysis | gemm:double_unit | 8.86e-16 | 2.34e-15 | 1.17e-15 | 2.78e-15 |  |
| 36 | 256 | analysis | gemm:tiled | 8.86e-16 | 2.34e-15 | 1.17e-15 | 2.78e-15 |  |
| 36 | 256 | analysis | fft:cubek | 1.62e-7 | 2.97e-7 | 1.62e-7 | 2.97e-7 |  |
| 36 | 256 | analysis | fft:f64-pi | 3.04e-16 | 6.95e-16 | 6.77e-16 | 1.42e-15 |  |
| 36 | 256 | analysis | fft:table | 1.34e-16 | 2.49e-16 | 6.07e-16 | 1.44e-15 |  |
| 38 | 156 | synthesis | product (host f64 sum) | 3.55e-16 | 7.84e-16 | – | – | 64 rings |
| 38 | 156 | synthesis | gemm:simple_unit | 4.74e-16 | 1.23e-15 | 5.81e-16 | 1.17e-15 |  |
| 38 | 156 | synthesis | gemm:double_unit | 4.74e-16 | 1.23e-15 | 5.81e-16 | 1.17e-15 |  |
| 38 | 156 | synthesis | gemm:tiled | 4.74e-16 | 1.23e-15 | 5.81e-16 | 1.17e-15 |  |
| 38 | 156 | analysis | product (host f64 sum) | 5.08e-16 | 1.09e-15 | – | – | 64 rings |
| 38 | 156 | analysis | gemm:simple_unit | 6.79e-16 | 1.92e-15 | 8.93e-16 | 2.53e-15 |  |
| 38 | 156 | analysis | gemm:double_unit | 6.79e-16 | 1.92e-15 | 8.93e-16 | 2.53e-15 |  |
| 38 | 156 | analysis | gemm:tiled | 6.79e-16 | 1.92e-15 | 8.93e-16 | 2.53e-15 |  |
| 38 | 256 | synthesis | product (host f64 sum) | 3.45e-16 | 7.69e-16 | – | – | 64 rings |
| 38 | 256 | synthesis | gemm:simple_unit | 4.50e-16 | 1.04e-15 | 5.54e-16 | 1.17e-15 |  |
| 38 | 256 | synthesis | gemm:double_unit | 4.50e-16 | 1.04e-15 | 5.54e-16 | 1.17e-15 |  |
| 38 | 256 | synthesis | gemm:tiled | 4.50e-16 | 1.04e-15 | 5.54e-16 | 1.17e-15 |  |
| 38 | 256 | synthesis | fft:cubek | 1.73e-7 | 2.74e-7 | 1.73e-7 | 2.74e-7 |  |
| 38 | 256 | synthesis | fft:f64-pi | 3.47e-16 | 7.08e-16 | 4.90e-16 | 9.10e-16 |  |
| 38 | 256 | synthesis | fft:table | 1.75e-16 | 2.64e-16 | 3.85e-16 | 7.32e-16 |  |
| 38 | 256 | analysis | product (host f64 sum) | 6.34e-16 | 1.76e-15 | – | – | 64 rings |
| 38 | 256 | analysis | gemm:simple_unit | 9.50e-16 | 2.72e-15 | 1.07e-15 | 2.71e-15 |  |
| 38 | 256 | analysis | gemm:double_unit | 9.50e-16 | 2.72e-15 | 1.07e-15 | 2.71e-15 |  |
| 38 | 256 | analysis | gemm:tiled | 9.50e-16 | 2.72e-15 | 1.07e-15 | 2.71e-15 |  |
| 38 | 256 | analysis | fft:cubek | 1.66e-7 | 2.65e-7 | 1.66e-7 | 2.65e-7 |  |
| 38 | 256 | analysis | fft:f64-pi | 3.26e-16 | 7.18e-16 | 7.19e-16 | 2.09e-15 |  |
| 38 | 256 | analysis | fft:table | 1.31e-16 | 2.56e-16 | 6.47e-16 | 1.76e-15 |  |
| 39 | 160 | synthesis | product (host f64 sum) | 3.62e-16 | 8.91e-16 | – | – | 64 rings |
| 39 | 160 | synthesis | gemm:simple_unit | 4.58e-16 | 8.44e-16 | 5.89e-16 | 1.27e-15 |  |
| 39 | 160 | synthesis | gemm:double_unit | 4.58e-16 | 8.44e-16 | 5.89e-16 | 1.27e-15 |  |
| 39 | 160 | synthesis | gemm:tiled | 4.58e-16 | 8.44e-16 | 5.89e-16 | 1.27e-15 |  |
| 39 | 160 | analysis | product (host f64 sum) | 5.58e-16 | 1.23e-15 | – | – | 64 rings |
| 39 | 160 | analysis | gemm:simple_unit | 6.78e-16 | 1.72e-15 | 8.13e-16 | 1.84e-15 |  |
| 39 | 160 | analysis | gemm:double_unit | 6.78e-16 | 1.72e-15 | 8.13e-16 | 1.84e-15 |  |
| 39 | 160 | analysis | gemm:tiled | 6.78e-16 | 1.72e-15 | 8.13e-16 | 1.84e-15 |  |
| 39 | 256 | synthesis | product (host f64 sum) | 3.54e-16 | 7.60e-16 | – | – | 64 rings |
| 39 | 256 | synthesis | gemm:simple_unit | 4.76e-16 | 1.10e-15 | 6.11e-16 | 1.28e-15 |  |
| 39 | 256 | synthesis | gemm:double_unit | 4.76e-16 | 1.10e-15 | 6.11e-16 | 1.28e-15 |  |
| 39 | 256 | synthesis | gemm:tiled | 4.76e-16 | 1.10e-15 | 6.11e-16 | 1.28e-15 |  |
| 39 | 256 | synthesis | fft:cubek | 1.74e-7 | 2.75e-7 | 1.74e-7 | 2.75e-7 |  |
| 39 | 256 | synthesis | fft:f64-pi | 3.68e-16 | 5.81e-16 | 4.91e-16 | 8.61e-16 |  |
| 39 | 256 | synthesis | fft:table | 1.81e-16 | 3.30e-16 | 3.86e-16 | 9.01e-16 |  |
| 39 | 256 | analysis | product (host f64 sum) | 6.27e-16 | 1.47e-15 | – | – | 64 rings |
| 39 | 256 | analysis | gemm:simple_unit | 8.22e-16 | 2.35e-15 | 1.06e-15 | 2.96e-15 |  |
| 39 | 256 | analysis | gemm:double_unit | 8.22e-16 | 2.35e-15 | 1.06e-15 | 2.96e-15 |  |
| 39 | 256 | analysis | gemm:tiled | 8.22e-16 | 2.35e-15 | 1.06e-15 | 2.96e-15 |  |
| 39 | 256 | analysis | fft:cubek | 1.68e-7 | 2.80e-7 | 1.68e-7 | 2.80e-7 |  |
| 39 | 256 | analysis | fft:f64-pi | 3.15e-16 | 6.70e-16 | 6.82e-16 | 1.48e-15 |  |
| 39 | 256 | analysis | fft:table | 1.26e-16 | 2.59e-16 | 6.32e-16 | 1.47e-15 |  |
| 41 | 168 | synthesis | product (host f64 sum) | 3.76e-16 | 7.65e-16 | – | – | 64 rings |
| 41 | 168 | synthesis | gemm:simple_unit | 4.96e-16 | 1.13e-15 | 6.23e-16 | 1.28e-15 |  |
| 41 | 168 | synthesis | gemm:double_unit | 4.96e-16 | 1.13e-15 | 6.23e-16 | 1.28e-15 |  |
| 41 | 168 | synthesis | gemm:tiled | 4.96e-16 | 1.13e-15 | 6.23e-16 | 1.28e-15 |  |
| 41 | 168 | analysis | product (host f64 sum) | 5.01e-16 | 1.24e-15 | – | – | 64 rings |
| 41 | 168 | analysis | gemm:simple_unit | 7.01e-16 | 1.47e-15 | 8.76e-16 | 1.97e-15 |  |
| 41 | 168 | analysis | gemm:double_unit | 7.01e-16 | 1.47e-15 | 8.76e-16 | 1.97e-15 |  |
| 41 | 168 | analysis | gemm:tiled | 7.01e-16 | 1.47e-15 | 8.76e-16 | 1.97e-15 |  |
| 41 | 256 | synthesis | product (host f64 sum) | 3.59e-16 | 7.13e-16 | – | – | 64 rings |
| 41 | 256 | synthesis | gemm:simple_unit | 4.75e-16 | 1.04e-15 | 5.86e-16 | 1.17e-15 |  |
| 41 | 256 | synthesis | gemm:double_unit | 4.75e-16 | 1.04e-15 | 5.86e-16 | 1.17e-15 |  |
| 41 | 256 | synthesis | gemm:tiled | 4.75e-16 | 1.04e-15 | 5.86e-16 | 1.17e-15 |  |
| 41 | 256 | synthesis | fft:cubek | 1.69e-7 | 2.71e-7 | 1.69e-7 | 2.71e-7 |  |
| 41 | 256 | synthesis | fft:f64-pi | 3.60e-16 | 6.91e-16 | 5.00e-16 | 8.67e-16 |  |
| 41 | 256 | synthesis | fft:table | 1.85e-16 | 2.96e-16 | 4.02e-16 | 8.21e-16 |  |
| 41 | 256 | analysis | product (host f64 sum) | 6.53e-16 | 2.03e-15 | – | – | 64 rings |
| 41 | 256 | analysis | gemm:simple_unit | 9.03e-16 | 2.13e-15 | 1.07e-15 | 2.63e-15 |  |
| 41 | 256 | analysis | gemm:double_unit | 9.03e-16 | 2.13e-15 | 1.07e-15 | 2.63e-15 |  |
| 41 | 256 | analysis | gemm:tiled | 9.03e-16 | 2.13e-15 | 1.07e-15 | 2.63e-15 |  |
| 41 | 256 | analysis | fft:cubek | 1.65e-7 | 3.34e-7 | 1.65e-7 | 3.34e-7 |  |
| 41 | 256 | analysis | fft:f64-pi | 3.32e-16 | 7.18e-16 | 7.22e-16 | 2.03e-15 |  |
| 41 | 256 | analysis | fft:table | 1.28e-16 | 2.56e-16 | 6.63e-16 | 2.03e-15 |  |
| 45 | 184 | synthesis | product (host f64 sum) | 3.76e-16 | 9.44e-16 | – | – | 64 rings |
| 45 | 184 | synthesis | gemm:simple_unit | 4.93e-16 | 1.20e-15 | 6.20e-16 | 1.31e-15 |  |
| 45 | 184 | synthesis | gemm:double_unit | 4.93e-16 | 1.20e-15 | 6.20e-16 | 1.31e-15 |  |
| 45 | 184 | synthesis | gemm:tiled | 4.93e-16 | 1.20e-15 | 6.20e-16 | 1.31e-15 |  |
| 45 | 184 | analysis | product (host f64 sum) | 5.50e-16 | 1.33e-15 | – | – | 64 rings |
| 45 | 184 | analysis | gemm:simple_unit | 7.60e-16 | 1.74e-15 | 9.32e-16 | 2.20e-15 |  |
| 45 | 184 | analysis | gemm:double_unit | 7.60e-16 | 1.74e-15 | 9.32e-16 | 2.20e-15 |  |
| 45 | 184 | analysis | gemm:tiled | 7.60e-16 | 1.74e-15 | 9.32e-16 | 2.20e-15 |  |
| 45 | 256 | synthesis | product (host f64 sum) | 3.70e-16 | 9.39e-16 | – | – | 64 rings |
| 45 | 256 | synthesis | gemm:simple_unit | 4.96e-16 | 1.16e-15 | 6.15e-16 | 1.29e-15 |  |
| 45 | 256 | synthesis | gemm:double_unit | 4.96e-16 | 1.16e-15 | 6.15e-16 | 1.29e-15 |  |
| 45 | 256 | synthesis | gemm:tiled | 4.96e-16 | 1.16e-15 | 6.15e-16 | 1.29e-15 |  |
| 45 | 256 | synthesis | fft:cubek | 1.67e-7 | 2.70e-7 | 1.67e-7 | 2.70e-7 |  |
| 45 | 256 | synthesis | fft:f64-pi | 3.53e-16 | 6.23e-16 | 5.10e-16 | 1.01e-15 |  |
| 45 | 256 | synthesis | fft:table | 1.83e-16 | 2.98e-16 | 4.21e-16 | 9.63e-16 |  |
| 45 | 256 | analysis | product (host f64 sum) | 6.72e-16 | 1.61e-15 | – | – | 64 rings |
| 45 | 256 | analysis | gemm:simple_unit | 9.08e-16 | 1.74e-15 | 1.01e-15 | 2.56e-15 |  |
| 45 | 256 | analysis | gemm:double_unit | 9.08e-16 | 1.74e-15 | 1.01e-15 | 2.56e-15 |  |
| 45 | 256 | analysis | gemm:tiled | 9.08e-16 | 1.74e-15 | 1.01e-15 | 2.56e-15 |  |
| 45 | 256 | analysis | fft:cubek | 1.60e-7 | 3.29e-7 | 1.60e-7 | 3.29e-7 |  |
| 45 | 256 | analysis | fft:f64-pi | 3.30e-16 | 6.67e-16 | 7.26e-16 | 1.63e-15 |  |
| 45 | 256 | analysis | fft:table | 1.46e-16 | 2.62e-16 | 6.81e-16 | 1.60e-15 |  |
| 50 | 204 | synthesis | product (host f64 sum) | 3.86e-16 | 9.02e-16 | – | – | 64 rings |
| 50 | 204 | synthesis | gemm:simple_unit | 5.29e-16 | 1.42e-15 | 6.49e-16 | 1.61e-15 |  |
| 50 | 204 | synthesis | gemm:double_unit | 5.29e-16 | 1.42e-15 | 6.49e-16 | 1.61e-15 |  |
| 50 | 204 | synthesis | gemm:tiled | 5.29e-16 | 1.42e-15 | 6.49e-16 | 1.61e-15 |  |
| 50 | 204 | analysis | product (host f64 sum) | 6.37e-16 | 1.27e-15 | – | – | 64 rings |
| 50 | 204 | analysis | gemm:simple_unit | 7.82e-16 | 2.17e-15 | 9.47e-16 | 2.68e-15 |  |
| 50 | 204 | analysis | gemm:double_unit | 7.82e-16 | 2.17e-15 | 9.47e-16 | 2.68e-15 |  |
| 50 | 204 | analysis | gemm:tiled | 7.82e-16 | 2.17e-15 | 9.47e-16 | 2.68e-15 |  |
| 50 | 256 | synthesis | product (host f64 sum) | 3.92e-16 | 8.39e-16 | – | – | 64 rings |
| 50 | 256 | synthesis | gemm:simple_unit | 5.10e-16 | 1.39e-15 | 6.52e-16 | 1.48e-15 |  |
| 50 | 256 | synthesis | gemm:double_unit | 5.10e-16 | 1.39e-15 | 6.52e-16 | 1.48e-15 |  |
| 50 | 256 | synthesis | gemm:tiled | 5.10e-16 | 1.39e-15 | 6.52e-16 | 1.48e-15 |  |
| 50 | 256 | synthesis | fft:cubek | 1.63e-7 | 2.79e-7 | 1.63e-7 | 2.79e-7 |  |
| 50 | 256 | synthesis | fft:f64-pi | 3.53e-16 | 7.93e-16 | 5.14e-16 | 1.05e-15 |  |
| 50 | 256 | synthesis | fft:table | 1.79e-16 | 3.05e-16 | 4.41e-16 | 8.95e-16 |  |
| 50 | 256 | analysis | product (host f64 sum) | 6.32e-16 | 1.54e-15 | – | – | 64 rings |
| 50 | 256 | analysis | gemm:simple_unit | 8.86e-16 | 2.06e-15 | 1.06e-15 | 2.48e-15 |  |
| 50 | 256 | analysis | gemm:double_unit | 8.86e-16 | 2.06e-15 | 1.06e-15 | 2.48e-15 |  |
| 50 | 256 | analysis | gemm:tiled | 8.86e-16 | 2.06e-15 | 1.06e-15 | 2.48e-15 |  |
| 50 | 256 | analysis | fft:cubek | 1.58e-7 | 3.10e-7 | 1.58e-7 | 3.10e-7 |  |
| 50 | 256 | analysis | fft:f64-pi | 3.22e-16 | 6.66e-16 | 6.87e-16 | 1.70e-15 |  |
| 50 | 256 | analysis | fft:table | 1.44e-16 | 2.46e-16 | 6.39e-16 | 1.53e-15 |  |
| 54 | 220 | synthesis | product (host f64 sum) | 3.96e-16 | 7.32e-16 | – | – | 64 rings |
| 54 | 220 | synthesis | gemm:simple_unit | 5.41e-16 | 1.34e-15 | 6.78e-16 | 1.49e-15 |  |
| 54 | 220 | synthesis | gemm:double_unit | 5.41e-16 | 1.34e-15 | 6.78e-16 | 1.49e-15 |  |
| 54 | 220 | synthesis | gemm:tiled | 5.41e-16 | 1.34e-15 | 6.78e-16 | 1.49e-15 |  |
| 54 | 220 | analysis | product (host f64 sum) | 5.79e-16 | 1.38e-15 | – | – | 64 rings |
| 54 | 220 | analysis | gemm:simple_unit | 8.00e-16 | 1.78e-15 | 9.62e-16 | 2.26e-15 |  |
| 54 | 220 | analysis | gemm:double_unit | 8.00e-16 | 1.78e-15 | 9.62e-16 | 2.26e-15 |  |
| 54 | 220 | analysis | gemm:tiled | 8.00e-16 | 1.78e-15 | 9.62e-16 | 2.26e-15 |  |
| 54 | 256 | synthesis | product (host f64 sum) | 4.15e-16 | 9.47e-16 | – | – | 64 rings |
| 54 | 256 | synthesis | gemm:simple_unit | 5.56e-16 | 1.37e-15 | 6.73e-16 | 1.49e-15 |  |
| 54 | 256 | synthesis | gemm:double_unit | 5.56e-16 | 1.37e-15 | 6.73e-16 | 1.49e-15 |  |
| 54 | 256 | synthesis | gemm:tiled | 5.56e-16 | 1.37e-15 | 6.73e-16 | 1.49e-15 |  |
| 54 | 256 | synthesis | fft:cubek | 1.64e-7 | 2.64e-7 | 1.64e-7 | 2.64e-7 |  |
| 54 | 256 | synthesis | fft:f64-pi | 3.59e-16 | 7.00e-16 | 5.38e-16 | 9.49e-16 |  |
| 54 | 256 | synthesis | fft:table | 1.79e-16 | 3.03e-16 | 4.42e-16 | 8.57e-16 |  |
| 54 | 256 | analysis | product (host f64 sum) | 6.15e-16 | 1.59e-15 | – | – | 64 rings |
| 54 | 256 | analysis | gemm:simple_unit | 8.93e-16 | 2.33e-15 | 1.08e-15 | 2.52e-15 |  |
| 54 | 256 | analysis | gemm:double_unit | 8.93e-16 | 2.33e-15 | 1.08e-15 | 2.52e-15 |  |
| 54 | 256 | analysis | gemm:tiled | 8.93e-16 | 2.33e-15 | 1.08e-15 | 2.52e-15 |  |
| 54 | 256 | analysis | fft:cubek | 1.59e-7 | 3.08e-7 | 1.59e-7 | 3.08e-7 |  |
| 54 | 256 | analysis | fft:f64-pi | 3.26e-16 | 7.08e-16 | 6.86e-16 | 1.69e-15 |  |
| 54 | 256 | analysis | fft:table | 1.42e-16 | 2.44e-16 | 6.32e-16 | 1.60e-15 |  |
| 59 | 240 | synthesis | product (host f64 sum) | 4.44e-16 | 9.28e-16 | – | – | 64 rings |
| 59 | 240 | synthesis | gemm:simple_unit | 5.86e-16 | 1.62e-15 | 6.97e-16 | 1.73e-15 |  |
| 59 | 240 | synthesis | gemm:double_unit | 5.86e-16 | 1.62e-15 | 6.97e-16 | 1.73e-15 |  |
| 59 | 240 | synthesis | gemm:tiled | 5.86e-16 | 1.62e-15 | 6.97e-16 | 1.73e-15 |  |
| 59 | 240 | analysis | product (host f64 sum) | 6.17e-16 | 1.49e-15 | – | – | 64 rings |
| 59 | 240 | analysis | gemm:simple_unit | 8.18e-16 | 2.29e-15 | 9.84e-16 | 2.64e-15 |  |
| 59 | 240 | analysis | gemm:double_unit | 8.18e-16 | 2.29e-15 | 9.84e-16 | 2.64e-15 |  |
| 59 | 240 | analysis | gemm:tiled | 8.18e-16 | 2.29e-15 | 9.84e-16 | 2.64e-15 |  |
| 59 | 256 | synthesis | product (host f64 sum) | 4.27e-16 | 1.07e-15 | – | – | 64 rings |
| 59 | 256 | synthesis | gemm:simple_unit | 5.68e-16 | 1.09e-15 | 6.87e-16 | 1.38e-15 |  |
| 59 | 256 | synthesis | gemm:double_unit | 5.68e-16 | 1.09e-15 | 6.87e-16 | 1.38e-15 |  |
| 59 | 256 | synthesis | gemm:tiled | 5.68e-16 | 1.09e-15 | 6.87e-16 | 1.38e-15 |  |
| 59 | 256 | synthesis | fft:cubek | 1.69e-7 | 2.73e-7 | 1.69e-7 | 2.73e-7 |  |
| 59 | 256 | synthesis | fft:f64-pi | 3.44e-16 | 6.55e-16 | 5.47e-16 | 1.10e-15 |  |
| 59 | 256 | synthesis | fft:table | 1.91e-16 | 2.51e-16 | 4.64e-16 | 1.09e-15 |  |
| 59 | 256 | analysis | product (host f64 sum) | 6.09e-16 | 1.49e-15 | – | – | 64 rings |
| 59 | 256 | analysis | gemm:simple_unit | 8.91e-16 | 2.01e-15 | 1.06e-15 | 2.55e-15 |  |
| 59 | 256 | analysis | gemm:double_unit | 8.91e-16 | 2.01e-15 | 1.06e-15 | 2.55e-15 |  |
| 59 | 256 | analysis | gemm:tiled | 8.91e-16 | 2.01e-15 | 1.06e-15 | 2.55e-15 |  |
| 59 | 256 | analysis | fft:cubek | 1.63e-7 | 2.74e-7 | 1.63e-7 | 2.74e-7 |  |
| 59 | 256 | analysis | fft:f64-pi | 3.36e-16 | 6.70e-16 | 6.87e-16 | 1.49e-15 |  |
| 59 | 256 | analysis | fft:table | 1.55e-16 | 2.63e-16 | 6.25e-16 | 1.49e-15 |  |
| 61 | 248 | synthesis | product (host f64 sum) | 4.35e-16 | 9.55e-16 | – | – | 64 rings |
| 61 | 248 | synthesis | gemm:simple_unit | 6.13e-16 | 1.43e-15 | 7.34e-16 | 1.64e-15 |  |
| 61 | 248 | synthesis | gemm:double_unit | 6.13e-16 | 1.43e-15 | 7.34e-16 | 1.64e-15 |  |
| 61 | 248 | synthesis | gemm:tiled | 6.13e-16 | 1.43e-15 | 7.34e-16 | 1.64e-15 |  |
| 61 | 248 | analysis | product (host f64 sum) | 5.76e-16 | 1.58e-15 | – | – | 64 rings |
| 61 | 248 | analysis | gemm:simple_unit | 8.52e-16 | 2.13e-15 | 1.08e-15 | 2.53e-15 |  |
| 61 | 248 | analysis | gemm:double_unit | 8.52e-16 | 2.13e-15 | 1.08e-15 | 2.53e-15 |  |
| 61 | 248 | analysis | gemm:tiled | 8.52e-16 | 2.13e-15 | 1.08e-15 | 2.53e-15 |  |
| 61 | 256 | synthesis | product (host f64 sum) | 4.41e-16 | 9.04e-16 | – | – | 64 rings |
| 61 | 256 | synthesis | gemm:simple_unit | 6.09e-16 | 1.31e-15 | 7.10e-16 | 1.88e-15 |  |
| 61 | 256 | synthesis | gemm:double_unit | 6.09e-16 | 1.31e-15 | 7.10e-16 | 1.88e-15 |  |
| 61 | 256 | synthesis | gemm:tiled | 6.09e-16 | 1.31e-15 | 7.10e-16 | 1.88e-15 |  |
| 61 | 256 | synthesis | fft:cubek | 1.66e-7 | 2.73e-7 | 1.66e-7 | 2.73e-7 |  |
| 61 | 256 | synthesis | fft:f64-pi | 3.53e-16 | 6.28e-16 | 5.49e-16 | 1.04e-15 |  |
| 61 | 256 | synthesis | fft:table | 1.80e-16 | 2.87e-16 | 4.70e-16 | 9.69e-16 |  |
| 61 | 256 | analysis | product (host f64 sum) | 5.88e-16 | 1.45e-15 | – | – | 64 rings |
| 61 | 256 | analysis | gemm:simple_unit | 8.59e-16 | 2.42e-15 | 1.02e-15 | 3.37e-15 |  |
| 61 | 256 | analysis | gemm:double_unit | 8.59e-16 | 2.42e-15 | 1.02e-15 | 3.37e-15 |  |
| 61 | 256 | analysis | gemm:tiled | 8.59e-16 | 2.42e-15 | 1.02e-15 | 3.37e-15 |  |
| 61 | 256 | analysis | fft:cubek | 1.61e-7 | 2.89e-7 | 1.61e-7 | 2.89e-7 |  |
| 61 | 256 | analysis | fft:f64-pi | 3.36e-16 | 7.23e-16 | 6.82e-16 | 1.62e-15 |  |
| 61 | 256 | analysis | fft:table | 1.48e-16 | 2.51e-16 | 6.05e-16 | 1.60e-15 |  |
| 64 | 260 | synthesis | product (host f64 sum) | 4.26e-16 | 9.31e-16 | – | – | 64 rings |
| 64 | 260 | synthesis | gemm:simple_unit | 5.99e-16 | 1.46e-15 | 7.50e-16 | 1.79e-15 |  |
| 64 | 260 | synthesis | gemm:double_unit | 5.99e-16 | 1.46e-15 | 7.50e-16 | 1.79e-15 |  |
| 64 | 260 | synthesis | gemm:tiled | 5.99e-16 | 1.46e-15 | 7.50e-16 | 1.79e-15 |  |
| 64 | 260 | analysis | product (host f64 sum) | 6.37e-16 | 1.86e-15 | – | – | 64 rings |
| 64 | 260 | analysis | gemm:simple_unit | 8.52e-16 | 2.64e-15 | 1.03e-15 | 2.50e-15 |  |
| 64 | 260 | analysis | gemm:double_unit | 8.52e-16 | 2.64e-15 | 1.03e-15 | 2.50e-15 |  |
| 64 | 260 | analysis | gemm:tiled | 8.52e-16 | 2.64e-15 | 1.03e-15 | 2.50e-15 |  |
| 64 | 512 | synthesis | product (host f64 sum) | 4.20e-16 | 9.88e-16 | – | – | 64 rings |
| 64 | 512 | synthesis | gemm:simple_unit | 5.85e-16 | 1.55e-15 | 7.09e-16 | 1.63e-15 |  |
| 64 | 512 | synthesis | gemm:double_unit | 5.85e-16 | 1.55e-15 | 7.09e-16 | 1.63e-15 |  |
| 64 | 512 | synthesis | gemm:tiled | 5.85e-16 | 1.55e-15 | 7.09e-16 | 1.63e-15 |  |
| 64 | 512 | synthesis | fft:cubek | 1.88e-7 | 3.12e-7 | 1.88e-7 | 3.12e-7 |  |
| 64 | 512 | synthesis | fft:f64-pi | 3.77e-16 | 7.11e-16 | 5.66e-16 | 1.07e-15 |  |
| 64 | 512 | synthesis | fft:table | 1.94e-16 | 3.42e-16 | 4.56e-16 | 9.92e-16 |  |
| 64 | 512 | analysis | product (host f64 sum) | 8.70e-16 | 2.26e-15 | – | – | 64 rings |
| 64 | 512 | analysis | gemm:simple_unit | 1.21e-15 | 3.12e-15 | 1.51e-15 | 3.21e-15 |  |
| 64 | 512 | analysis | gemm:double_unit | 1.21e-15 | 3.12e-15 | 1.51e-15 | 3.21e-15 |  |
| 64 | 512 | analysis | gemm:tiled | 1.21e-15 | 3.12e-15 | 1.51e-15 | 3.21e-15 |  |
| 64 | 512 | analysis | fft:cubek | 1.82e-7 | 3.02e-7 | 1.82e-7 | 3.02e-7 |  |
| 64 | 512 | analysis | fft:f64-pi | 3.47e-16 | 6.62e-16 | 9.12e-16 | 2.57e-15 |  |
| 64 | 512 | analysis | fft:table | 1.31e-16 | 2.61e-16 | 8.74e-16 | 2.25e-15 |  |
| 65 | 264 | synthesis | product (host f64 sum) | 4.44e-16 | 1.11e-15 | – | – | 64 rings |
| 65 | 264 | synthesis | gemm:simple_unit | 6.14e-16 | 1.29e-15 | 7.27e-16 | 1.76e-15 |  |
| 65 | 264 | synthesis | gemm:double_unit | 6.14e-16 | 1.29e-15 | 7.27e-16 | 1.76e-15 |  |
| 65 | 264 | synthesis | gemm:tiled | 6.14e-16 | 1.29e-15 | 7.27e-16 | 1.76e-15 |  |
| 65 | 264 | analysis | product (host f64 sum) | 6.18e-16 | 1.67e-15 | – | – | 64 rings |
| 65 | 264 | analysis | gemm:simple_unit | 9.14e-16 | 2.13e-15 | 1.07e-15 | 2.34e-15 |  |
| 65 | 264 | analysis | gemm:double_unit | 9.14e-16 | 2.13e-15 | 1.07e-15 | 2.34e-15 |  |
| 65 | 264 | analysis | gemm:tiled | 9.14e-16 | 2.13e-15 | 1.07e-15 | 2.34e-15 |  |
| 65 | 512 | synthesis | product (host f64 sum) | 4.23e-16 | 9.39e-16 | – | – | 64 rings |
| 65 | 512 | synthesis | gemm:simple_unit | 5.87e-16 | 1.47e-15 | 7.03e-16 | 1.51e-15 |  |
| 65 | 512 | synthesis | gemm:double_unit | 5.87e-16 | 1.47e-15 | 7.03e-16 | 1.51e-15 |  |
| 65 | 512 | synthesis | gemm:tiled | 5.87e-16 | 1.47e-15 | 7.03e-16 | 1.51e-15 |  |
| 65 | 512 | synthesis | fft:cubek | 1.88e-7 | 3.13e-7 | 1.88e-7 | 3.13e-7 |  |
| 65 | 512 | synthesis | fft:f64-pi | 3.90e-16 | 6.87e-16 | 5.55e-16 | 1.12e-15 |  |
| 65 | 512 | synthesis | fft:table | 1.93e-16 | 2.87e-16 | 4.62e-16 | 1.03e-15 |  |
| 65 | 512 | analysis | product (host f64 sum) | 8.47e-16 | 2.09e-15 | – | – | 64 rings |
| 65 | 512 | analysis | gemm:simple_unit | 1.22e-15 | 2.83e-15 | 1.39e-15 | 3.34e-15 |  |
| 65 | 512 | analysis | gemm:double_unit | 1.22e-15 | 2.83e-15 | 1.39e-15 | 3.34e-15 |  |
| 65 | 512 | analysis | gemm:tiled | 1.22e-15 | 2.83e-15 | 1.39e-15 | 3.34e-15 |  |
| 65 | 512 | analysis | fft:cubek | 1.82e-7 | 3.32e-7 | 1.82e-7 | 3.32e-7 |  |
| 65 | 512 | analysis | fft:f64-pi | 3.36e-16 | 7.40e-16 | 8.94e-16 | 2.58e-15 |  |
| 65 | 512 | analysis | fft:table | 1.25e-16 | 2.78e-16 | 8.50e-16 | 2.11e-15 |  |
| 71 | 288 | synthesis | product (host f64 sum) | 4.59e-16 | 1.02e-15 | – | – | 64 rings |
| 71 | 288 | synthesis | gemm:simple_unit | 6.28e-16 | 1.53e-15 | 7.61e-16 | 1.95e-15 |  |
| 71 | 288 | synthesis | gemm:double_unit | 6.28e-16 | 1.53e-15 | 7.61e-16 | 1.95e-15 |  |
| 71 | 288 | synthesis | gemm:tiled | 6.28e-16 | 1.53e-15 | 7.61e-16 | 1.95e-15 |  |
| 71 | 288 | analysis | product (host f64 sum) | 7.20e-16 | 1.49e-15 | – | – | 64 rings |
| 71 | 288 | analysis | gemm:simple_unit | 9.15e-16 | 2.28e-15 | 1.06e-15 | 2.77e-15 |  |
| 71 | 288 | analysis | gemm:double_unit | 9.15e-16 | 2.28e-15 | 1.06e-15 | 2.77e-15 |  |
| 71 | 288 | analysis | gemm:tiled | 9.15e-16 | 2.28e-15 | 1.06e-15 | 2.77e-15 |  |
| 71 | 512 | synthesis | product (host f64 sum) | 4.52e-16 | 1.07e-15 | – | – | 64 rings |
| 71 | 512 | synthesis | gemm:simple_unit | 5.97e-16 | 1.57e-15 | 7.41e-16 | 1.70e-15 |  |
| 71 | 512 | synthesis | gemm:double_unit | 5.97e-16 | 1.57e-15 | 7.41e-16 | 1.70e-15 |  |
| 71 | 512 | synthesis | gemm:tiled | 5.97e-16 | 1.57e-15 | 7.41e-16 | 1.70e-15 |  |
| 71 | 512 | synthesis | fft:cubek | 1.92e-7 | 3.54e-7 | 1.92e-7 | 3.54e-7 |  |
| 71 | 512 | synthesis | fft:f64-pi | 3.99e-16 | 6.63e-16 | 5.90e-16 | 1.22e-15 |  |
| 71 | 512 | synthesis | fft:table | 1.93e-16 | 2.96e-16 | 4.89e-16 | 1.07e-15 |  |
| 71 | 512 | analysis | product (host f64 sum) | 8.50e-16 | 2.31e-15 | – | – | 64 rings |
| 71 | 512 | analysis | gemm:simple_unit | 1.16e-15 | 3.54e-15 | 1.43e-15 | 3.83e-15 |  |
| 71 | 512 | analysis | gemm:double_unit | 1.16e-15 | 3.54e-15 | 1.43e-15 | 3.83e-15 |  |
| 71 | 512 | analysis | gemm:tiled | 1.16e-15 | 3.54e-15 | 1.43e-15 | 3.83e-15 |  |
| 71 | 512 | analysis | fft:cubek | 1.87e-7 | 3.19e-7 | 1.87e-7 | 3.19e-7 |  |
| 71 | 512 | analysis | fft:f64-pi | 3.58e-16 | 7.16e-16 | 9.15e-16 | 2.23e-15 |  |
| 71 | 512 | analysis | fft:table | 1.36e-16 | 2.48e-16 | 8.57e-16 | 2.30e-15 |  |
| 76 | 308 | synthesis | product (host f64 sum) | 4.73e-16 | 1.17e-15 | – | – | 64 rings |
| 76 | 308 | synthesis | gemm:simple_unit | 6.58e-16 | 1.81e-15 | 7.90e-16 | 1.76e-15 |  |
| 76 | 308 | synthesis | gemm:double_unit | 6.58e-16 | 1.81e-15 | 7.90e-16 | 1.76e-15 |  |
| 76 | 308 | synthesis | gemm:tiled | 6.58e-16 | 1.81e-15 | 7.90e-16 | 1.76e-15 |  |
| 76 | 308 | analysis | product (host f64 sum) | 6.55e-16 | 1.65e-15 | – | – | 64 rings |
| 76 | 308 | analysis | gemm:simple_unit | 9.23e-16 | 2.35e-15 | 1.13e-15 | 3.05e-15 |  |
| 76 | 308 | analysis | gemm:double_unit | 9.23e-16 | 2.35e-15 | 1.13e-15 | 3.05e-15 |  |
| 76 | 308 | analysis | gemm:tiled | 9.23e-16 | 2.35e-15 | 1.13e-15 | 3.05e-15 |  |
| 76 | 512 | synthesis | product (host f64 sum) | 4.69e-16 | 9.63e-16 | – | – | 64 rings |
| 76 | 512 | synthesis | gemm:simple_unit | 6.52e-16 | 1.80e-15 | 7.71e-16 | 1.94e-15 |  |
| 76 | 512 | synthesis | gemm:double_unit | 6.52e-16 | 1.80e-15 | 7.71e-16 | 1.94e-15 |  |
| 76 | 512 | synthesis | gemm:tiled | 6.52e-16 | 1.80e-15 | 7.71e-16 | 1.94e-15 |  |
| 76 | 512 | synthesis | fft:cubek | 1.90e-7 | 3.10e-7 | 1.90e-7 | 3.10e-7 |  |
| 76 | 512 | synthesis | fft:f64-pi | 3.87e-16 | 6.75e-16 | 5.86e-16 | 1.08e-15 |  |
| 76 | 512 | synthesis | fft:table | 1.92e-16 | 3.73e-16 | 5.00e-16 | 1.06e-15 |  |
| 76 | 512 | analysis | product (host f64 sum) | 8.44e-16 | 2.70e-15 | – | – | 64 rings |
| 76 | 512 | analysis | gemm:simple_unit | 1.22e-15 | 2.92e-15 | 1.38e-15 | 3.34e-15 |  |
| 76 | 512 | analysis | gemm:double_unit | 1.22e-15 | 2.92e-15 | 1.38e-15 | 3.34e-15 |  |
| 76 | 512 | analysis | gemm:tiled | 1.22e-15 | 2.92e-15 | 1.38e-15 | 3.34e-15 |  |
| 76 | 512 | analysis | fft:cubek | 1.86e-7 | 3.40e-7 | 1.86e-7 | 3.40e-7 |  |
| 76 | 512 | analysis | fft:f64-pi | 3.43e-16 | 7.53e-16 | 8.89e-16 | 2.81e-15 |  |
| 76 | 512 | analysis | fft:table | 1.42e-16 | 2.66e-16 | 8.43e-16 | 2.86e-15 |  |
| 116 | 468 | synthesis | product (host f64 sum) | 5.70e-16 | 1.16e-15 | – | – | 64 rings |
| 116 | 468 | synthesis | gemm:simple_unit | 8.01e-16 | 2.04e-15 | 1.01e-15 | 2.25e-15 |  |
| 116 | 468 | synthesis | gemm:double_unit | 8.01e-16 | 2.04e-15 | 1.01e-15 | 2.25e-15 |  |
| 116 | 468 | synthesis | gemm:tiled | 8.01e-16 | 2.04e-15 | 1.01e-15 | 2.25e-15 |  |
| 116 | 468 | analysis | product (host f64 sum) | 8.06e-16 | 1.92e-15 | – | – | 64 rings |
| 116 | 468 | analysis | gemm:simple_unit | 1.10e-15 | 3.22e-15 | 1.33e-15 | 3.83e-15 |  |
| 116 | 468 | analysis | gemm:double_unit | 1.10e-15 | 3.22e-15 | 1.33e-15 | 3.83e-15 |  |
| 116 | 468 | analysis | gemm:tiled | 1.10e-15 | 3.22e-15 | 1.33e-15 | 3.83e-15 |  |
| 116 | 512 | synthesis | product (host f64 sum) | 5.80e-16 | 1.67e-15 | – | – | 64 rings |
| 116 | 512 | synthesis | gemm:simple_unit | 7.70e-16 | 1.93e-15 | 9.43e-16 | 2.24e-15 |  |
| 116 | 512 | synthesis | gemm:double_unit | 7.70e-16 | 1.93e-15 | 9.43e-16 | 2.24e-15 |  |
| 116 | 512 | synthesis | gemm:tiled | 7.70e-16 | 1.93e-15 | 9.43e-16 | 2.24e-15 |  |
| 116 | 512 | synthesis | fft:cubek | 1.86e-7 | 2.83e-7 | 1.86e-7 | 2.83e-7 |  |
| 116 | 512 | synthesis | fft:f64-pi | 3.74e-16 | 7.16e-16 | 6.87e-16 | 1.76e-15 |  |
| 116 | 512 | synthesis | fft:table | 1.94e-16 | 2.92e-16 | 6.15e-16 | 1.85e-15 |  |
| 116 | 512 | analysis | product (host f64 sum) | 8.59e-16 | 2.84e-15 | – | – | 64 rings |
| 116 | 512 | analysis | gemm:simple_unit | 1.17e-15 | 3.19e-15 | 1.41e-15 | 3.56e-15 |  |
| 116 | 512 | analysis | gemm:double_unit | 1.17e-15 | 3.19e-15 | 1.41e-15 | 3.56e-15 |  |
| 116 | 512 | analysis | gemm:tiled | 1.17e-15 | 3.19e-15 | 1.41e-15 | 3.56e-15 |  |
| 116 | 512 | analysis | fft:cubek | 1.81e-7 | 3.07e-7 | 1.81e-7 | 3.07e-7 |  |
| 116 | 512 | analysis | fft:f64-pi | 3.60e-16 | 7.26e-16 | 9.37e-16 | 2.95e-15 |  |
| 116 | 512 | analysis | fft:table | 1.53e-16 | 3.37e-16 | 8.80e-16 | 2.85e-15 |  |
| 121 | 488 | synthesis | product (host f64 sum) | 5.84e-16 | 1.41e-15 | – | – | 64 rings |
| 121 | 488 | synthesis | gemm:simple_unit | 7.97e-16 | 2.11e-15 | 9.73e-16 | 2.03e-15 |  |
| 121 | 488 | synthesis | gemm:double_unit | 7.97e-16 | 2.11e-15 | 9.73e-16 | 2.03e-15 |  |
| 121 | 488 | synthesis | gemm:tiled | 7.97e-16 | 2.11e-15 | 9.73e-16 | 2.03e-15 |  |
| 121 | 488 | analysis | product (host f64 sum) | 8.17e-16 | 2.28e-15 | – | – | 64 rings |
| 121 | 488 | analysis | gemm:simple_unit | 1.11e-15 | 2.97e-15 | 1.38e-15 | 3.84e-15 |  |
| 121 | 488 | analysis | gemm:double_unit | 1.11e-15 | 2.97e-15 | 1.38e-15 | 3.84e-15 |  |
| 121 | 488 | analysis | gemm:tiled | 1.11e-15 | 2.97e-15 | 1.38e-15 | 3.84e-15 |  |
| 121 | 512 | synthesis | product (host f64 sum) | 5.77e-16 | 1.25e-15 | – | – | 64 rings |
| 121 | 512 | synthesis | gemm:simple_unit | 8.01e-16 | 2.06e-15 | 9.96e-16 | 2.07e-15 |  |
| 121 | 512 | synthesis | gemm:double_unit | 8.01e-16 | 2.06e-15 | 9.96e-16 | 2.07e-15 |  |
| 121 | 512 | synthesis | gemm:tiled | 8.01e-16 | 2.06e-15 | 9.96e-16 | 2.07e-15 |  |
| 121 | 512 | synthesis | fft:cubek | 1.84e-7 | 3.28e-7 | 1.84e-7 | 3.28e-7 |  |
| 121 | 512 | synthesis | fft:f64-pi | 3.77e-16 | 7.27e-16 | 6.93e-16 | 1.40e-15 |  |
| 121 | 512 | synthesis | fft:table | 1.92e-16 | 3.07e-16 | 6.14e-16 | 1.37e-15 |  |
| 121 | 512 | analysis | product (host f64 sum) | 8.11e-16 | 2.31e-15 | – | – | 64 rings |
| 121 | 512 | analysis | gemm:simple_unit | 1.15e-15 | 3.65e-15 | 1.38e-15 | 3.88e-15 |  |
| 121 | 512 | analysis | gemm:double_unit | 1.15e-15 | 3.65e-15 | 1.38e-15 | 3.88e-15 |  |
| 121 | 512 | analysis | gemm:tiled | 1.15e-15 | 3.65e-15 | 1.38e-15 | 3.88e-15 |  |
| 121 | 512 | analysis | fft:cubek | 1.81e-7 | 3.27e-7 | 1.81e-7 | 3.27e-7 |  |
| 121 | 512 | analysis | fft:f64-pi | 3.51e-16 | 8.08e-16 | 8.81e-16 | 2.42e-15 |  |
| 121 | 512 | analysis | fft:table | 1.63e-16 | 2.70e-16 | 8.21e-16 | 2.30e-15 |  |
| 129 | 520 | synthesis | product (host f64 sum) | 5.91e-16 | 1.71e-15 | – | – | 64 rings |
| 129 | 520 | synthesis | gemm:simple_unit | 8.04e-16 | 1.73e-15 | 9.95e-16 | 2.05e-15 |  |
| 129 | 520 | synthesis | gemm:double_unit | 8.04e-16 | 1.73e-15 | 9.95e-16 | 2.05e-15 |  |
| 129 | 520 | synthesis | gemm:tiled | 8.04e-16 | 1.73e-15 | 9.95e-16 | 2.05e-15 |  |
| 129 | 520 | analysis | product (host f64 sum) | 8.36e-16 | 2.22e-15 | – | – | 64 rings |
| 129 | 520 | analysis | gemm:simple_unit | 1.19e-15 | 3.19e-15 | 1.44e-15 | 3.37e-15 |  |
| 129 | 520 | analysis | gemm:double_unit | 1.19e-15 | 3.19e-15 | 1.44e-15 | 3.37e-15 |  |
| 129 | 520 | analysis | gemm:tiled | 1.19e-15 | 3.19e-15 | 1.44e-15 | 3.37e-15 |  |
| 129 | 1024 | synthesis | product (host f64 sum) | 5.82e-16 | 1.27e-15 | – | – | 64 rings |
| 129 | 1024 | synthesis | gemm:simple_unit | 8.08e-16 | 2.12e-15 | 9.88e-16 | 2.19e-15 |  |
| 129 | 1024 | synthesis | gemm:double_unit | 8.08e-16 | 2.12e-15 | 9.88e-16 | 2.19e-15 |  |
| 129 | 1024 | synthesis | gemm:tiled | 8.08e-16 | 2.12e-15 | 9.88e-16 | 2.19e-15 |  |
| 129 | 1024 | synthesis | fft:cubek | 2.08e-7 | 3.36e-7 | 2.08e-7 | 3.36e-7 |  |
| 129 | 1024 | synthesis | fft:f64-pi | 4.10e-16 | 6.95e-16 | 7.03e-16 | 1.44e-15 |  |
| 129 | 1024 | synthesis | fft:table | 1.99e-16 | 3.22e-16 | 6.18e-16 | 1.31e-15 |  |
| 129 | 1024 | analysis | product (host f64 sum) | 1.14e-15 | 3.64e-15 | – | – | 64 rings |
| 129 | 1024 | analysis | gemm:simple_unit | 1.64e-15 | 4.14e-15 | 1.95e-15 | 4.68e-15 |  |
| 129 | 1024 | analysis | gemm:double_unit | 1.64e-15 | 4.14e-15 | 1.95e-15 | 4.68e-15 |  |
| 129 | 1024 | analysis | gemm:tiled | 1.64e-15 | 4.14e-15 | 1.95e-15 | 4.68e-15 |  |
| 129 | 1024 | analysis | fft:cubek | 2.03e-7 | 3.65e-7 | 2.03e-7 | 3.65e-7 |  |
| 129 | 1024 | analysis | fft:f64-pi | 3.79e-16 | 8.47e-16 | 1.19e-15 | 3.62e-15 |  |
| 129 | 1024 | analysis | fft:table | 1.34e-16 | 2.85e-16 | 1.14e-15 | 3.62e-15 |  |
| 135 | 544 | synthesis | product (host f64 sum) | 5.92e-16 | 1.44e-15 | – | – | 64 rings |
| 135 | 544 | synthesis | gemm:simple_unit | 8.36e-16 | 1.91e-15 | 1.02e-15 | 2.22e-15 |  |
| 135 | 544 | synthesis | gemm:double_unit | 8.36e-16 | 1.91e-15 | 1.02e-15 | 2.22e-15 |  |
| 135 | 544 | synthesis | gemm:tiled | 8.36e-16 | 1.91e-15 | 1.02e-15 | 2.22e-15 |  |
| 135 | 544 | analysis | product (host f64 sum) | 8.49e-16 | 2.13e-15 | – | – | 64 rings |
| 135 | 544 | analysis | gemm:simple_unit | 1.18e-15 | 3.86e-15 | 1.44e-15 | 3.78e-15 |  |
| 135 | 544 | analysis | gemm:double_unit | 1.18e-15 | 3.86e-15 | 1.44e-15 | 3.78e-15 |  |
| 135 | 544 | analysis | gemm:tiled | 1.18e-15 | 3.86e-15 | 1.44e-15 | 3.78e-15 |  |
| 135 | 1024 | synthesis | product (host f64 sum) | 5.89e-16 | 1.34e-15 | – | – | 64 rings |
| 135 | 1024 | synthesis | gemm:simple_unit | 8.08e-16 | 1.89e-15 | 1.01e-15 | 2.35e-15 |  |
| 135 | 1024 | synthesis | gemm:double_unit | 8.08e-16 | 1.89e-15 | 1.01e-15 | 2.35e-15 |  |
| 135 | 1024 | synthesis | gemm:tiled | 8.08e-16 | 1.89e-15 | 1.01e-15 | 2.35e-15 |  |
| 135 | 1024 | synthesis | fft:cubek | 2.09e-7 | 3.83e-7 | 2.09e-7 | 3.83e-7 |  |
| 135 | 1024 | synthesis | fft:f64-pi | 4.13e-16 | 7.36e-16 | 7.13e-16 | 1.43e-15 |  |
| 135 | 1024 | synthesis | fft:table | 2.01e-16 | 3.36e-16 | 6.16e-16 | 1.51e-15 |  |
| 135 | 1024 | analysis | product (host f64 sum) | 1.15e-15 | 3.71e-15 | – | – | 64 rings |
| 135 | 1024 | analysis | gemm:simple_unit | 1.69e-15 | 4.08e-15 | 2.00e-15 | 4.71e-15 |  |
| 135 | 1024 | analysis | gemm:double_unit | 1.69e-15 | 4.08e-15 | 2.00e-15 | 4.71e-15 |  |
| 135 | 1024 | analysis | gemm:tiled | 1.69e-15 | 4.08e-15 | 2.00e-15 | 4.71e-15 |  |
| 135 | 1024 | analysis | fft:cubek | 2.03e-7 | 4.23e-7 | 2.03e-7 | 4.23e-7 |  |
| 135 | 1024 | analysis | fft:f64-pi | 3.75e-16 | 7.63e-16 | 1.22e-15 | 3.73e-15 |  |
| 135 | 1024 | analysis | fft:table | 1.33e-16 | 2.62e-16 | 1.15e-15 | 3.71e-15 |  |
| 226 | 908 | synthesis | product (host f64 sum) | 7.57e-16 | 2.16e-15 | – | – | 64 rings |
| 226 | 908 | synthesis | gemm:simple_unit | 1.10e-15 | 2.94e-15 | 1.29e-15 | 2.73e-15 |  |
| 226 | 908 | synthesis | gemm:double_unit | 1.10e-15 | 2.94e-15 | 1.29e-15 | 2.73e-15 |  |
| 226 | 908 | synthesis | gemm:tiled | 1.10e-15 | 2.94e-15 | 1.29e-15 | 2.73e-15 |  |
| 226 | 908 | analysis | product (host f64 sum) | 1.09e-15 | 2.93e-15 | – | – | 64 rings |
| 226 | 908 | analysis | gemm:simple_unit | 1.55e-15 | 4.55e-15 | 1.84e-15 | 4.92e-15 |  |
| 226 | 908 | analysis | gemm:double_unit | 1.55e-15 | 4.55e-15 | 1.84e-15 | 4.92e-15 |  |
| 226 | 908 | analysis | gemm:tiled | 1.55e-15 | 4.55e-15 | 1.84e-15 | 4.92e-15 |  |
| 226 | 1024 | synthesis | product (host f64 sum) | 7.68e-16 | 1.87e-15 | – | – | 64 rings |
| 226 | 1024 | synthesis | gemm:simple_unit | 1.09e-15 | 2.27e-15 | 1.31e-15 | 3.30e-15 |  |
| 226 | 1024 | synthesis | gemm:double_unit | 1.09e-15 | 2.27e-15 | 1.31e-15 | 3.30e-15 |  |
| 226 | 1024 | synthesis | gemm:tiled | 1.09e-15 | 2.27e-15 | 1.31e-15 | 3.30e-15 |  |
| 226 | 1024 | synthesis | fft:cubek | 2.07e-7 | 3.02e-7 | 2.07e-7 | 3.02e-7 |  |
| 226 | 1024 | synthesis | fft:f64-pi | 4.05e-16 | 7.73e-16 | 8.77e-16 | 1.89e-15 |  |
| 226 | 1024 | synthesis | fft:table | 2.04e-16 | 3.56e-16 | 7.96e-16 | 1.94e-15 |  |
| 226 | 1024 | analysis | product (host f64 sum) | 1.13e-15 | 3.20e-15 | – | – | 64 rings |
| 226 | 1024 | analysis | gemm:simple_unit | 1.60e-15 | 5.16e-15 | 1.95e-15 | 5.94e-15 |  |
| 226 | 1024 | analysis | gemm:double_unit | 1.60e-15 | 5.16e-15 | 1.95e-15 | 5.94e-15 |  |
| 226 | 1024 | analysis | gemm:tiled | 1.60e-15 | 5.16e-15 | 1.95e-15 | 5.94e-15 |  |
| 226 | 1024 | analysis | fft:cubek | 2.04e-7 | 3.84e-7 | 2.04e-7 | 3.84e-7 |  |
| 226 | 1024 | analysis | fft:f64-pi | 3.83e-16 | 8.35e-16 | 1.19e-15 | 3.23e-15 |  |
| 226 | 1024 | analysis | fft:table | 1.59e-16 | 3.47e-16 | 1.13e-15 | 3.24e-15 |  |
| 232 | 932 | synthesis | product (host f64 sum) | 7.68e-16 | 1.85e-15 | – | – | 64 rings |
| 232 | 932 | synthesis | gemm:simple_unit | 1.09e-15 | 3.93e-15 | 1.35e-15 | 3.29e-15 |  |
| 232 | 932 | synthesis | gemm:double_unit | 1.09e-15 | 3.93e-15 | 1.35e-15 | 3.29e-15 |  |
| 232 | 932 | synthesis | gemm:tiled | 1.09e-15 | 3.93e-15 | 1.35e-15 | 3.29e-15 |  |
| 232 | 932 | analysis | product (host f64 sum) | 1.08e-15 | 3.18e-15 | – | – | 64 rings |
| 232 | 932 | analysis | gemm:simple_unit | 1.54e-15 | 4.56e-15 | 1.92e-15 | 4.94e-15 |  |
| 232 | 932 | analysis | gemm:double_unit | 1.54e-15 | 4.56e-15 | 1.92e-15 | 4.94e-15 |  |
| 232 | 932 | analysis | gemm:tiled | 1.54e-15 | 4.56e-15 | 1.92e-15 | 4.94e-15 |  |
| 232 | 1024 | synthesis | product (host f64 sum) | 7.63e-16 | 2.03e-15 | – | – | 64 rings |
| 232 | 1024 | synthesis | gemm:simple_unit | 1.06e-15 | 3.31e-15 | 1.29e-15 | 3.08e-15 |  |
| 232 | 1024 | synthesis | gemm:double_unit | 1.06e-15 | 3.31e-15 | 1.29e-15 | 3.08e-15 |  |
| 232 | 1024 | synthesis | gemm:tiled | 1.06e-15 | 3.31e-15 | 1.29e-15 | 3.08e-15 |  |
| 232 | 1024 | synthesis | fft:cubek | 2.05e-7 | 3.58e-7 | 2.05e-7 | 3.58e-7 |  |
| 232 | 1024 | synthesis | fft:f64-pi | 4.03e-16 | 6.72e-16 | 8.68e-16 | 2.05e-15 |  |
| 232 | 1024 | synthesis | fft:table | 2.04e-16 | 3.41e-16 | 7.92e-16 | 2.22e-15 |  |
| 232 | 1024 | analysis | product (host f64 sum) | 1.14e-15 | 3.15e-15 | – | – | 64 rings |
| 232 | 1024 | analysis | gemm:simple_unit | 1.60e-15 | 4.56e-15 | 1.97e-15 | 5.12e-15 |  |
| 232 | 1024 | analysis | gemm:double_unit | 1.60e-15 | 4.56e-15 | 1.97e-15 | 5.12e-15 |  |
| 232 | 1024 | analysis | gemm:tiled | 1.60e-15 | 4.56e-15 | 1.97e-15 | 5.12e-15 |  |
| 232 | 1024 | analysis | fft:cubek | 2.01e-7 | 4.03e-7 | 2.01e-7 | 4.03e-7 |  |
| 232 | 1024 | analysis | fft:f64-pi | 3.93e-16 | 8.16e-16 | 1.18e-15 | 3.56e-15 |  |
| 232 | 1024 | analysis | fft:table | 1.57e-16 | 3.66e-16 | 1.15e-15 | 3.28e-15 |  |
| 241 | 968 | synthesis | product (host f64 sum) | 7.87e-16 | 1.98e-15 | – | – | 64 rings |
| 241 | 968 | synthesis | gemm:simple_unit | 1.10e-15 | 2.99e-15 | 1.35e-15 | 3.32e-15 |  |
| 241 | 968 | synthesis | gemm:double_unit | 1.10e-15 | 2.99e-15 | 1.35e-15 | 3.32e-15 |  |
| 241 | 968 | synthesis | gemm:tiled | 1.10e-15 | 2.99e-15 | 1.35e-15 | 3.32e-15 |  |
| 241 | 968 | analysis | product (host f64 sum) | 1.14e-15 | 3.48e-15 | – | – | 64 rings |
| 241 | 968 | analysis | gemm:simple_unit | 1.54e-15 | 4.75e-15 | 1.86e-15 | 5.36e-15 |  |
| 241 | 968 | analysis | gemm:double_unit | 1.54e-15 | 4.75e-15 | 1.86e-15 | 5.36e-15 |  |
| 241 | 968 | analysis | gemm:tiled | 1.54e-15 | 4.75e-15 | 1.86e-15 | 5.36e-15 |  |
| 241 | 1024 | synthesis | product (host f64 sum) | 7.89e-16 | 1.93e-15 | – | – | 64 rings |
| 241 | 1024 | synthesis | gemm:simple_unit | 1.07e-15 | 2.62e-15 | 1.32e-15 | 2.95e-15 |  |
| 241 | 1024 | synthesis | gemm:double_unit | 1.07e-15 | 2.62e-15 | 1.32e-15 | 2.95e-15 |  |
| 241 | 1024 | synthesis | gemm:tiled | 1.07e-15 | 2.62e-15 | 1.32e-15 | 2.95e-15 |  |
| 241 | 1024 | synthesis | fft:cubek | 2.05e-7 | 3.38e-7 | 2.05e-7 | 3.38e-7 |  |
| 241 | 1024 | synthesis | fft:f64-pi | 4.10e-16 | 7.39e-16 | 8.88e-16 | 1.95e-15 |  |
| 241 | 1024 | synthesis | fft:table | 2.08e-16 | 2.84e-16 | 8.15e-16 | 1.94e-15 |  |
| 241 | 1024 | analysis | product (host f64 sum) | 1.13e-15 | 4.47e-15 | – | – | 64 rings |
| 241 | 1024 | analysis | gemm:simple_unit | 1.62e-15 | 4.24e-15 | 1.97e-15 | 5.18e-15 |  |
| 241 | 1024 | analysis | gemm:double_unit | 1.62e-15 | 4.24e-15 | 1.97e-15 | 5.18e-15 |  |
| 241 | 1024 | analysis | gemm:tiled | 1.62e-15 | 4.24e-15 | 1.97e-15 | 5.18e-15 |  |
| 241 | 1024 | analysis | fft:cubek | 2.00e-7 | 3.58e-7 | 2.00e-7 | 3.58e-7 |  |
| 241 | 1024 | analysis | fft:f64-pi | 3.85e-16 | 9.15e-16 | 1.19e-15 | 4.81e-15 |  |
| 241 | 1024 | analysis | fft:table | 1.62e-16 | 3.26e-16 | 1.15e-15 | 4.49e-15 |  |
| 249 | 1000 | synthesis | product (host f64 sum) | 7.95e-16 | 2.30e-15 | – | – | 64 rings |
| 249 | 1000 | synthesis | gemm:simple_unit | 1.13e-15 | 2.96e-15 | 1.38e-15 | 3.31e-15 |  |
| 249 | 1000 | synthesis | gemm:double_unit | 1.13e-15 | 2.96e-15 | 1.38e-15 | 3.31e-15 |  |
| 249 | 1000 | synthesis | gemm:tiled | 1.13e-15 | 2.96e-15 | 1.38e-15 | 3.31e-15 |  |
| 249 | 1000 | analysis | product (host f64 sum) | 1.12e-15 | 3.02e-15 | – | – | 64 rings |
| 249 | 1000 | analysis | gemm:simple_unit | 1.56e-15 | 4.16e-15 | 1.95e-15 | 5.86e-15 |  |
| 249 | 1000 | analysis | gemm:double_unit | 1.56e-15 | 4.16e-15 | 1.95e-15 | 5.86e-15 |  |
| 249 | 1000 | analysis | gemm:tiled | 1.56e-15 | 4.16e-15 | 1.95e-15 | 5.86e-15 |  |
| 249 | 1024 | synthesis | product (host f64 sum) | 7.83e-16 | 2.23e-15 | – | – | 64 rings |
| 249 | 1024 | synthesis | gemm:simple_unit | 1.11e-15 | 2.83e-15 | 1.37e-15 | 3.58e-15 |  |
| 249 | 1024 | synthesis | gemm:double_unit | 1.11e-15 | 2.83e-15 | 1.37e-15 | 3.58e-15 |  |
| 249 | 1024 | synthesis | gemm:tiled | 1.11e-15 | 2.83e-15 | 1.37e-15 | 3.58e-15 |  |
| 249 | 1024 | synthesis | fft:cubek | 2.08e-7 | 3.40e-7 | 2.08e-7 | 3.40e-7 |  |
| 249 | 1024 | synthesis | fft:f64-pi | 4.17e-16 | 6.86e-16 | 8.79e-16 | 2.20e-15 |  |
| 249 | 1024 | synthesis | fft:table | 2.03e-16 | 3.02e-16 | 8.00e-16 | 2.20e-15 |  |
| 249 | 1024 | analysis | product (host f64 sum) | 1.13e-15 | 3.25e-15 | – | – | 64 rings |
| 249 | 1024 | analysis | gemm:simple_unit | 1.58e-15 | 4.65e-15 | 1.92e-15 | 5.49e-15 |  |
| 249 | 1024 | analysis | gemm:double_unit | 1.58e-15 | 4.65e-15 | 1.92e-15 | 5.49e-15 |  |
| 249 | 1024 | analysis | gemm:tiled | 1.58e-15 | 4.65e-15 | 1.92e-15 | 5.49e-15 |  |
| 249 | 1024 | analysis | fft:cubek | 2.04e-7 | 3.77e-7 | 2.04e-7 | 3.77e-7 |  |
| 249 | 1024 | analysis | fft:f64-pi | 3.92e-16 | 8.65e-16 | 1.19e-15 | 3.43e-15 |  |
| 249 | 1024 | analysis | fft:table | 1.66e-16 | 3.64e-16 | 1.14e-15 | 3.39e-15 |  |
