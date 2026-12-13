Backend `cpu`: shared memory 65536 B per cube, 72 units per cube; the FFT variants up to N = 4096. cubek-fft 0.3.1, cubecl 0.11.4.

| p | N host | N pow2 | batch | share | direction | rings | path | grid | median µs | ns per ring | launches × samples | first launch s | device MB | note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 8 | 36 | 64 | largest | 0.0019 | synthesis | 65536 | gemm:simple_unit | host 36 | 32923.4 | 502.37 | 2 × 7 | 1.703 | 55.6 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | synthesis | 65536 | gemm:double_unit | host 36 | 62526.7 | 954.08 | 1 × 7 | 3.743 | 55.6 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | synthesis | 65536 | fft:cubek | pow2 64 | 6151956.2 | 93871.40 | 1 × 1 | 6.384 | 152.0 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | synthesis | 65536 | fft:f64-pi | pow2 64 | 5897717.1 | 89992.02 | 1 × 1 | 5.836 | 152.0 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | synthesis | 65536 | fft:table | pow2 64 | 5895488.2 | 89958.01 | 1 × 1 | 6.002 | 152.0 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | analysis | 65536 | gemm:simple_unit | host 36 | 34349.4 | 524.13 | 2 × 7 | 1.008 | 55.6 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | analysis | 65536 | gemm:double_unit | host 36 | 73480.7 | 1121.23 | 1 × 7 | 2.915 | 55.6 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | analysis | 65536 | fft:cubek | pow2 64 | 6245767.4 | 95302.85 | 1 × 1 | 6.848 | 152.0 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | analysis | 65536 | fft:f64-pi | pow2 64 | 5339584.3 | 81475.59 | 1 × 1 | 5.546 | 152.0 | capped from 89250 rings |
| 8 | 36 | 64 | largest | 0.0019 | analysis | 65536 | fft:table | pow2 64 | 5881338.0 | 89742.10 | 1 × 1 | 6.026 | 152.0 | capped from 89250 rings |
| 9 | 40 | 64 | largest | 0.0001 | synthesis | 1216 | gemm:simple_unit | host 40 | 667.9 | 549.29 | 128 × 7 | 1.687 | 1.2 |  |
| 9 | 40 | 64 | largest | 0.0001 | synthesis | 1216 | gemm:double_unit | host 40 | 1230.4 | 1011.81 | 64 × 7 | 3.615 | 1.2 |  |
| 9 | 40 | 64 | largest | 0.0001 | synthesis | 1216 | fft:cubek | pow2 64 | 108975.9 | 89618.33 | 1 × 7 | 0.109 | 2.9 |  |
| 9 | 40 | 64 | largest | 0.0001 | synthesis | 1216 | fft:f64-pi | pow2 64 | 103307.4 | 84956.78 | 1 × 7 | 0.116 | 2.9 |  |
| 9 | 40 | 64 | largest | 0.0001 | synthesis | 1216 | fft:table | pow2 64 | 108993.3 | 89632.65 | 1 × 7 | 0.111 | 2.9 |  |
| 9 | 40 | 64 | largest | 0.0001 | analysis | 1216 | gemm:simple_unit | host 40 | 731.5 | 601.57 | 128 × 7 | 0.969 | 1.2 |  |
| 9 | 40 | 64 | largest | 0.0001 | analysis | 1216 | gemm:double_unit | host 40 | 1312.3 | 1079.19 | 64 × 7 | 2.732 | 1.2 |  |
| 9 | 40 | 64 | largest | 0.0001 | analysis | 1216 | fft:cubek | pow2 64 | 123509.5 | 101570.35 | 1 × 7 | 0.107 | 2.9 |  |
| 9 | 40 | 64 | largest | 0.0001 | analysis | 1216 | fft:f64-pi | pow2 64 | 108949.5 | 89596.65 | 1 × 7 | 0.102 | 2.9 |  |
| 9 | 40 | 64 | largest | 0.0001 | analysis | 1216 | fft:table | pow2 64 | 121949.0 | 100287.04 | 1 × 7 | 0.122 | 2.9 |  |
| 10 | 44 | 64 | largest | 0.0050 | synthesis | 65536 | gemm:simple_unit | host 44 | 32996.6 | 503.49 | 2 × 7 | 0.029 | 68.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | synthesis | 65536 | gemm:double_unit | host 44 | 64897.7 | 990.26 | 1 × 7 | 0.065 | 68.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | synthesis | 65536 | fft:cubek | pow2 64 | 5974439.3 | 91162.71 | 1 × 1 | 5.810 | 156.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | synthesis | 65536 | fft:f64-pi | pow2 64 | 6075043.5 | 92697.81 | 1 × 1 | 6.200 | 156.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | synthesis | 65536 | fft:table | pow2 64 | 5594304.4 | 85362.31 | 1 × 1 | 6.121 | 156.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | analysis | 65536 | gemm:simple_unit | host 44 | 41833.4 | 638.33 | 2 × 7 | 0.042 | 68.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | analysis | 65536 | gemm:double_unit | host 44 | 74210.7 | 1132.37 | 1 × 7 | 0.074 | 68.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | analysis | 65536 | fft:cubek | pow2 64 | 5955792.1 | 90878.18 | 1 × 1 | 6.657 | 156.2 | capped from 110250 rings |
| 10 | 44 | 64 | largest | 0.0050 | analysis | 65536 | fft:f64-pi | pow2 64 | 9596715.7 | 146434.26 | 1 × 1 | 8.978 | 156.2 | capped from 110250 rings |
