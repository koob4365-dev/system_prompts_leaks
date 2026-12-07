# Ooura vs alternatives — numerical comparison

Defensive error analysis only (no security claims). Sources: vendored Kyoto RIMS `fft.tgz`, `intde.tar.gz`, `fft2d.tgz`.

## Basel problem ζ(2) = π²/6

Ooura’s site includes student notes on the Basel problem; computation here is **partial sum** accuracy, not his DE/FFT code.

| N terms | |error| naive | |error| mpmath partial |
|--------:|------------------:|-------------------------:|
| 10 | 9.516634e-02 | 9.516634e-02 |
| 100 | 9.950167e-03 | 9.950167e-03 |
| 1,000 | 9.995002e-04 | 9.995002e-04 |
| 10,000 | 9.999500e-05 | 9.999500e-05 |
| 100,000 | 9.999950e-06 | 9.999950e-06 |
| 1,000,000 | 9.999995e-07 | 9.999995e-07 |

Naive summation needs very large N for tight ζ(2); neither method uses Ooura integrators.

## π via AGM (Ooura modified vs classical Brent–Salamin, double precision)

- Ooura modified AGM: π ≈ 3.1415926535897944 (|err| = 1.332e-15)
- Classical AGM: π ≈ 3.141592653589794 (|err| = 8.882e-16)
- mpmath π reference: 3.141592653589793

### Multi-precision `pi_fft.c` (AGM + FFT multiply)

- nfft=256: digits claimed=1536, rc=0
- nfft=1024: digits claimed=6144, rc=0
- nfft=4096: digits claimed=20480, rc=0

## Integrals (Ooura `intde2` vs scipy / naive rules)

### I1: int_0^1 1/sqrt(x)
- Exact: 2.0
- Ooura DE: value=1.9999999999999991, |err|=8.882e-16, reported_err=4.000e-15
- **Edge case (endpoint singularity at x=0)**: uniform trapezoid/Simpson omit x=0 but still mis-estimate; Ooura DE and scipy `quad` treat the integrable singularity.
  - simpson_2001_abs_err: 4.461e-02
  - simpson_201_abs_err: 1.407e-01
  - simpson_51_abs_err: 2.794e-01
  - trapezoid_2001_abs_err: 4.382e-02
  - trapezoid_201_abs_err: 1.383e-01
  - trapezoid_51_abs_err: 2.745e-01
  - scipy_quad_abs_err: 1.554e-15

### I2: int_0^2 sqrt(4-x^2)
- Exact: 3.141592653589793
- Ooura DE: value=3.141592653589791, |err|=2.220e-15, reported_err=6.283e-15

### I3: int_0^inf 1/(1+x^2)
- Exact: 1.5707963267948966
- Ooura DE: value=1.5707963267948961, |err|=4.441e-16, reported_err=3.142e-15

### I4: int_0^inf exp(-x)/sqrt(x)
- Exact: 1.7724538509055159
- Ooura DE: value=1.772453850905516, |err|=2.220e-16, reported_err=7.090e-15

### I5: int_0^inf sin(x)/x
- Exact: 1.5707963267948966
- Ooura DE: value=1.5707963267948972, |err|=6.661e-16, reported_err=6.639e-15
- **Oscillatory infinite integral**: finite cutoffs for `quad` converge slowly; Ooura `intdeo` uses ω=1 as in official test.

### I6: int_0^inf cos(x)/sqrt(x)
- Exact: 1.2533141373155001
- Ooura DE: value=1.253314137315503, |err|=2.887e-15, reported_err=2.875e-14

## FFT round-trip error (max |x - recover(x)|)

### 1D
| n | Ooura cdft | Ooura rdft | numpy fft | numpy rfft |
|--:|-----------:|-----------:|----------:|-----------:|
| 64 | 2.22e-16 | 2.22e-16 | 1.41e-16 | 2.22e-16 |
| 256 | 2.64e-16 | 3.89e-16 | 2.98e-16 | 3.33e-16 |
| 1024 | 3.82e-16 | 4.44e-16 | 3.90e-16 | 4.44e-16 |
| 4096 | 6.66e-16 | 6.11e-16 | 6.71e-16 | 5.55e-16 |
| 16384 | 6.66e-16 | 6.94e-16 | 6.66e-16 | 6.66e-16 |
| 65536 | 8.33e-16 | 8.88e-16 | 8.98e-16 | 9.99e-16 |
| 131072 | 9.99e-16 | 8.88e-16 | 8.95e-16 | 9.99e-16 |

### 2D
| n1×n2 | Ooura cdft2d | Ooura rdft2d | numpy fft2 |
|------:|-------------:|-------------:|------------:|
| 64×64 | 5.55e-16 | 7.77e-16 | 6.66e-16 |
| 256×128 | 6.66e-16 | 8.88e-16 | 7.66e-16 |
| 512×512 | 9.99e-16 | 9.99e-16 | 8.54e-16 |
| 1024×1024 | 9.99e-16 | 9.99e-16 | 9.99e-16 |

At large n, all methods stay near machine epsilon for this deterministic PRNG input; non-power-of-two n is unsupported by Ooura FFT API.
