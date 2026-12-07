# Ooura RIMS site — content map (follow-up to page crawl)

This note records where **AGM / FFT / π** documentation actually lives on [Takuya Ooura’s site](https://www.kurims.kyoto-u.ac.jp/~ooura/), so it is not confused with the **cat hobby photo**.

## Images vs mathematics

| Asset | URL | Content |
|--------|-----|---------|
| `profile_cat_2.jpg` | [profile-j.html](https://www.kurims.kyoto-u.ac.jp/~ooura/profile-j.html) | **Photograph** of a cat (no formulas or source code in the pixels). |
| `pi_fft_m1.jpg` | [pi_fft-j.html](https://www.kurims.kyoto-u.ac.jp/~ooura/pi_fft-j.html) | Photo caption: **自作 DOS/V 機での計算の様子** (historic π benchmark machine). |

AGM pseudocode, FFT–convolution steps, performance tables, and licenses are **HTML text** on **`pi_fft.html` / `pi_fft-j.html`**, linked from the profile as **高速π計算** (not 高速派 — that string does not appear on these pages).

## Profile pedagogy (your mobile screenshot)

Right-hand notes on the Japanese profile link to student PDFs, for example:

- **πの超越性の証明** (pdf 75KB, revised)
- **2004年数理解析研究所公開講座** — **円周率の話** (`pi04.pdf`, 253KB)
- **ウォリスの公式の初等的証明**
- **バーゼル問題の簡単な解法**

Those are separate from `fft.tgz` and from the cat image.

## AGM loop (canonical text on `pi_fft-j.html`)

The modified Gauss–Legendre style iteration implemented in `vendor/fft1d/sample2/pi_fft.c` and `native/bench_pi_agm.c` matches the page’s C-like block:

```
c = sqrt(0.125);
a = 1 + 3 * c;
b = sqrt(a);
e = b - 0.625;
b = 2 * b;
c = e - c;
a = a + e;
npow = 4;
do {
    npow = 2 * npow;
    e = (a + b) / 2;
    b = sqrt(a * b);
    e = e - b;
    b = 2 * b;
    c = c - e;
    a = e + b;
} while (e > SQRT_SQRT_EPSILON);
e = e * e / 4;
a = a + b;
pi = (a * a - e - e / 2) / (a * c - e) / npow;
```

Japanese summary on the same page: quadratic convergence (~26 iterations for >1.4×10⁹ digits in the stated model).

## FFT multiply pipeline (1–2–3 on `pi_fft-j.html`)

1. Digit sequences `a_j`, `b_j` → forward FFT → `A_k`, `B_k`
2. `C_k = A_k * B_k` → inverse FFT → convolution `c_j`
3. Normalize carries in radix `R` to obtain the product

Complexity contrast quoted: **O(N²)** schoolbook vs **O(N log N)** FFT (e.g. ~10⁹ digits in minutes vs decades at 1 GHz in the page’s illustration).

## URLs and “split” displays

- **Normal `<a href>` links** on `pi_fft-j.html`, `fft-j.html`, Wayback mirrors (Kanada lab, Jason’s pi page, etc.).
- **Table-split email** on `profile-j.html` only (`e-mail:` columns spell `ooura@kurims.kyoto-u.ac.jp`), not an eBay-style URL pattern.

## Relation to this benchmark

| Site topic | In-repo check |
|------------|----------------|
| DE integrals I1–I6 | `vendor/intde2.c`, `native/bench_intde.c`, `run_benchmarks.py` |
| 1D/2D FFT round-trip | `vendor/fft1d`, `vendor/fft2d`, `native/bench_fft*.c` |
| AGM π (double) | `native/bench_pi_agm.c` |
| AGM π + FFT MP | `vendor/fft1d/sample2/pi_fft.c` → `bin/pi_fftsg` (see `run_benchmarks.py`) |
| Basel ζ(2) | Pedagogical PDF on profile; partial-sum check only in `REPORT.md` |

Official π package (newer than vendored `pi_fft.c` in `fft.tgz`): [pi_fftc6_src.tgz](https://www.kurims.kyoto-u.ac.jp/~ooura/pi_fftc6_src.tgz) — not bundled here; crawl referenced it for compile/performance notes (`FFT_ERROR_MARGIN`, Pentium III vs UltraSPARC tables).

## Local mirror (ephemeral VM)

A full UTF-8 mirror used during investigation: `/tmp/oo/pi_fft-j.utf8.html` (not committed; re-fetch from Kyoto if needed).