# Ooura numerical comparison

Compares **Takuya Ooura’s** vendored C routines (DE quadrature `intde2`, FFT `fftsg` / `fftsg2d`, AGM–FFT π from `pi_fft.c`) against **numpy/scipy**, **mpmath**, and naive rules on the **same problems** where applicable.

This is **defensive numerical analysis** (error magnitudes and failure modes), not security research.

## Setup

```bash
cd benchmarks/ooura-numerical-compare
pip install -r requirements.txt
make -C native
python3 run_benchmarks.py
```

Outputs:

- `results/benchmark_results.json`
- `results/REPORT.md`

## Problem suite

| Area | Ooura | Alternatives |
|------|--------|--------------|
| Basel ζ(2) | (pedagogical only on his site) | partial sums, mpmath |
| Integrals I1–I6 | `intde2` official tests | `scipy.integrate.quad`, trapezoid, Simpson |
| π | modified AGM (`bench_pi_agm`), `pi_fftsg` | classical AGM, mpmath π |
| 1D/2D FFT | round-trip `cdft`/`rdft` | `numpy.fft` on identical PRNG data |

Upstream: [Ooura FFT / intde](https://www.kurims.kyoto-u.ac.jp/~ooura/fft.html)

**Site layout (cat photo vs π/AGM/FFT pages):** [docs/OOURA_SITE_CONTENT.md](docs/OOURA_SITE_CONTENT.md)