#!/usr/bin/env python3
"""
Defensive numerical comparison: Ooura (C) vs scipy/numpy/mpmath/naive methods.
Run from benchmarks/ooura-numerical-compare/: python3 run_benchmarks.py
"""
from __future__ import annotations

import json
import math
import subprocess
import sys
import warnings
from dataclasses import dataclass, asdict
from pathlib import Path
from typing import Any, Callable, Optional

import mpmath
import numpy as np
from scipy import integrate
from scipy.integrate import quad, trapezoid, simpson

ROOT = Path(__file__).resolve().parent
BIN = ROOT / "bin"
RESULTS = ROOT / "results"


def run_json_lines(cmd: list[str]) -> list[dict[str, Any]]:
    out = subprocess.check_output(cmd, text=True, cwd=ROOT)
    rows = []
    for line in out.strip().splitlines():
        line = line.strip()
        if line:
            rows.append(json.loads(line))
    return rows


def ooura_fft1d_ns() -> list[int]:
    return [64, 256, 1024, 4096, 16384, 65536, 131072]


def ooura_fft2d_pairs() -> list[tuple[int, int]]:
    return [(64, 64), (256, 128), (512, 512), (1024, 1024)]


RND_MUL, RND_ADD, RND_MOD = 7141, 54773, 259200


def ooura_rnd(seed: list[int]) -> float:
    seed[0] = (seed[0] * RND_MUL + RND_ADD) % RND_MOD
    return seed[0] * (1.0 / RND_MOD)


def make_ooura_signal_1d(n: int) -> np.ndarray:
    seed = [0]
    return np.array([ooura_rnd(seed) for _ in range(n)], dtype=np.float64)


def numpy_fft_roundtrip_err(n: int) -> dict[str, float]:
    x = make_ooura_signal_1d(n)
    xc = x.astype(np.complex128)
    y = np.fft.ifft(np.fft.fft(xc))
    err = np.max(np.abs(y - x))
    # real FFT path
    xr = x.copy()
    yr = np.fft.irfft(np.fft.rfft(xr), n=n)
    err_r = np.max(np.abs(yr - xr))
    return {"numpy_fft_complex_roundtrip_max_err": float(err), "numpy_rfft_roundtrip_max_err": float(err_r)}


def numpy_fft2d_roundtrip_err(n1: int, n2: int) -> dict[str, float]:
    seed = [0]
    a = np.array([[ooura_rnd(seed) for _ in range(n2)] for _ in range(n1)], dtype=np.float64)
    orig = a.copy()
    b = np.fft.ifft2(np.fft.fft2(a))
    err = float(np.max(np.abs(b - orig)))
    return {"numpy_fft2d_roundtrip_max_err": err}


@dataclass
class IntegralCase:
    id: str
    desc: str
    exact: float
    finite: bool
    oscillatory: bool
    a: float
    b: float
    f: Callable[[float], float]
    omega: float = 1.0


def integral_cases() -> list[IntegralCase]:
    # ∫₀^∞ cos(x)/√x dx = √(π/2) (standard closed form; mpmath quad is unreliable here)
    i6_exact = math.sqrt(math.pi / 2.0)
    return [
        IntegralCase(
            "I1",
            "int_0^1 1/sqrt(x)",
            2.0,
            True,
            False,
            0.0,
            1.0,
            lambda x: 1 / math.sqrt(x) if x > 0 else math.inf,
        ),
        IntegralCase("I2", "int_0^2 sqrt(4-x^2)", math.pi, True, False, 0.0, 2.0, lambda x: math.sqrt(4 - x * x)),
        IntegralCase("I3", "int_0^inf 1/(1+x^2)", math.pi / 2, False, False, 0.0, math.inf, lambda x: 1 / (1 + x * x)),
        IntegralCase(
            "I4",
            "int_0^inf exp(-x)/sqrt(x)",
            float(mpmath.sqrt(mpmath.pi)),
            False,
            False,
            0.0,
            math.inf,
            lambda x: math.exp(-x) / math.sqrt(x),
        ),
        IntegralCase(
            "I5",
            "int_0^inf sin(x)/x",
            math.pi / 2,
            False,
            True,
            0.0,
            math.inf,
            lambda x: math.sin(x) / x if x != 0 else 1.0,
            omega=1.0,
        ),
        IntegralCase(
            "I6",
            "int_0^inf cos(x)/sqrt(x)",
            i6_exact,
            False,
            False,
            0.0,
            math.inf,
            lambda x: math.cos(x) / math.sqrt(x) if x > 0 else 0.0,
        ),
    ]


def safe_quad(f: Callable[[float], float], a: float, b: float) -> tuple[Optional[float], Optional[str]]:
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            val, _est = quad(f, a, b, limit=400)
            if w:
                return float(val), ";".join(str(x.message) for x in w[:3])
            return float(val), None
    except Exception as e:
        return None, type(e).__name__ + ": " + str(e)


def safe_comp_trap_simpson(
    f: Callable[[float], float], a: float, b: float, n_pts: int
) -> tuple[Optional[float], Optional[float], Optional[str]]:
    if not math.isfinite(b):
        b_eff = 1e3  # truncated domain for naive rules
        note = f"infinite_b_truncated_to_{b_eff}"
    else:
        b_eff = b
        note = None
    if a == 0.0 and n_pts > 2:
        xs = np.linspace(a, b_eff, n_pts + 1)[1:]
    else:
        xs = np.linspace(a, b_eff, n_pts)
    ys = np.array([f(float(x)) for x in xs])
    if np.any(~np.isfinite(ys)):
        return None, None, "nonfinite_integrand_samples"
    try:
        t = float(trapezoid(ys, xs))
        s = float(simpson(ys, xs))
        return t, s, note
    except Exception as e:
        return None, None, type(e).__name__ + ": " + str(e)


def basel_partial_sums(ns: list[int]) -> list[dict[str, Any]]:
    exact = float(mpmath.pi ** 2 / 6)
    rows = []
    for n in ns:
        naive = sum(1.0 / (k * k) for k in range(1, n + 1))
        mpm = float(mpmath.nsum(lambda k: 1 / k**2, [1, n]))
        rows.append(
            {
                "N_terms": n,
                "exact_zeta2": exact,
                "naive_sum": naive,
                "mpmath_partial_sum": mpm,
                "abs_err_naive": abs(naive - exact),
                "abs_err_mpmath_partial": abs(mpm - exact),
            }
        )
    return rows


def run_pi_fft_mp(nfft_in: int) -> dict[str, Any]:
    """Run Ooura pi_fft (AGM + FFT multi-precision); parse digit count from stdout."""
    proc = subprocess.run(
        [str(BIN / "pi_fftsg")],
        input=f"{nfft_in}\n",
        text=True,
        capture_output=True,
        cwd=ROOT / "results",
        timeout=120,
    )
    digits = None
    for line in proc.stdout.splitlines():
        if "calculating" in line and "digits" in line:
            parts = line.split()
            for i, p in enumerate(parts):
                if p == "digits":
                    digits = int(parts[i - 1])
                    break
    return {
        "nfft_requested": nfft_in,
        "returncode": proc.returncode,
        "digits_claimed": digits,
        "stdout_tail": proc.stdout.strip().splitlines()[-5:],
        "stderr": proc.stderr.strip() or None,
    }


def main() -> int:
    RESULTS.mkdir(exist_ok=True)
    report: dict[str, Any] = {"meta": {"tool": "ooura-numerical-compare", "mpmath_dps": mpmath.mp.dps}}

    # --- Basel (pedagogical; Ooura hosts Basel notes, not a dedicated solver) ---
    report["basel_zeta2"] = basel_partial_sums([10, 100, 1_000, 10_000, 100_000, 1_000_000])

    # --- Pi: double AGM + optional multi-precision pi_fft ---
    report["pi_double_agm"] = json.loads(
        subprocess.check_output([str(BIN / "bench_pi_agm")], text=True, cwd=ROOT)
    )
    report["pi_mpmath"] = {"mpmath_pi": float(mpmath.pi), "math_pi": math.pi}
    report["pi_fft_mp_runs"] = [run_pi_fft_mp(n) for n in (256, 1024, 4096)]

    # --- Integrals ---
    ooura_int = {r["id"]: r for r in run_json_lines([str(BIN / "bench_intde")])}
    integral_rows = []
    for case in integral_cases():
        entry: dict[str, Any] = {
            "id": case.id,
            "desc": case.desc,
            "exact": case.exact,
            "ooura": ooura_int.get(case.id),
        }
        if entry.get("ooura"):
            entry["ooura_abs_err"] = abs(entry["ooura"]["ooura_value"] - case.exact)

        if case.finite:
            q, qw = safe_quad(case.f, case.a, case.b)
            entry["scipy_quad"] = q
            entry["scipy_quad_note"] = qw
            if q is not None:
                entry["scipy_quad_abs_err"] = abs(q - case.exact)
            for npt in (51, 201, 2001):
                t, s, note = safe_comp_trap_simpson(case.f, case.a, case.b, npt)
                entry[f"trapezoid_{npt}"] = t
                entry[f"simpson_{npt}"] = s
                entry[f"trap_simpson_note_{npt}"] = note
                if t is not None:
                    entry[f"trapezoid_{npt}_abs_err"] = abs(t - case.exact)
                if s is not None:
                    entry[f"simpson_{npt}_abs_err"] = abs(s - case.exact)
        else:
            # Infinite: quad with finite cutoffs + DE-style mpmath reference already in exact
            for upper in (1e2, 1e4, 1e6):
                q, qw = safe_quad(case.f, case.a, upper)
                entry[f"scipy_quad_0_to_{upper:g}"] = q
                entry[f"scipy_quad_0_to_{upper:g}_note"] = qw
                if q is not None:
                    entry[f"scipy_quad_0_to_{upper:g}_abs_err"] = abs(q - case.exact)
            try:
                mpv = float(mpmath.quad(lambda x: case.f(float(x)), [case.a, mpmath.inf]))
                entry["mpmath_quad_inf"] = mpv
                entry["mpmath_quad_inf_abs_err"] = abs(mpv - case.exact)
            except Exception as e:
                entry["mpmath_quad_inf_error"] = str(e)

        integral_rows.append(entry)
    report["integrals"] = integral_rows

    # --- 1D FFT ---
    fft1d_rows = []
    for n in ooura_fft1d_ns():
        o = json.loads(subprocess.check_output([str(BIN / "bench_fft1d"), str(n)], text=True, cwd=ROOT))
        nu = numpy_fft_roundtrip_err(n)
        row = {"n": n, **o, **nu}
        if n > 65536:
            row["numpy_note"] = "large_n_stress"
        fft1d_rows.append(row)
    report["fft1d_roundtrip"] = fft1d_rows

    # --- 2D FFT ---
    fft2d_rows = []
    for n1, n2 in ooura_fft2d_pairs():
        o = json.loads(
            subprocess.check_output([str(BIN / "bench_fft2d"), str(n1), str(n2)], text=True, cwd=ROOT)
        )
        nu = numpy_fft2d_roundtrip_err(n1, n2)
        fft2d_rows.append({**o, **nu})
    report["fft2d_roundtrip"] = fft2d_rows

    out_json = RESULTS / "benchmark_results.json"
    out_json.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    write_report_md(report, RESULTS / "REPORT.md")
    print(f"Wrote {out_json} and {RESULTS / 'REPORT.md'}")
    return 0


def write_report_md(report: dict[str, Any], path: Path) -> None:
    lines = [
        "# Ooura vs alternatives — numerical comparison",
        "",
        "Defensive error analysis only (no security claims). Sources: vendored Kyoto RIMS `fft.tgz`, `intde.tar.gz`, `fft2d.tgz`.",
        "",
        "## Basel problem ζ(2) = π²/6",
        "",
        "Ooura’s site includes student notes on the Basel problem; computation here is **partial sum** accuracy, not his DE/FFT code.",
        "",
        "| N terms | |error| naive | |error| mpmath partial |",
        "|--------:|------------------:|-------------------------:|",
    ]
    for r in report["basel_zeta2"]:
        lines.append(f"| {r['N_terms']:,} | {r['abs_err_naive']:.6e} | {r['abs_err_mpmath_partial']:.6e} |")
    lines.append("")
    lines.append("Naive summation needs very large N for tight ζ(2); neither method uses Ooura integrators.")
    lines.append("")

    pa = report["pi_double_agm"]
    lines.extend(
        [
            "## π via AGM (Ooura modified vs classical Brent–Salamin, double precision)",
            "",
            f"- Ooura modified AGM: π ≈ {pa['ooura_modified_agm_pi']} (|err| = {pa['abs_err_ooura']:.3e})",
            f"- Classical AGM: π ≈ {pa['classical_agm_pi']} (|err| = {pa['abs_err_classical']:.3e})",
            f"- mpmath π reference: {report['pi_mpmath']['mpmath_pi']}",
            "",
            "### Multi-precision `pi_fft.c` (AGM + FFT multiply)",
            "",
        ]
    )
    for run in report["pi_fft_mp_runs"]:
        lines.append(f"- nfft={run['nfft_requested']}: digits claimed={run['digits_claimed']}, rc={run['returncode']}")
    lines.append("")

    lines.extend(["## Integrals (Ooura `intde2` vs scipy / naive rules)", ""])
    for row in report["integrals"]:
        lines.append(f"### {row['id']}: {row['desc']}")
        lines.append(f"- Exact: {row['exact']}")
        if "ooura_abs_err" in row:
            lines.append(f"- Ooura DE: value={row['ooura']['ooura_value']}, |err|={row['ooura_abs_err']:.3e}, reported_err={row['ooura']['ooura_reported_err']:.3e}")
        if row["id"] == "I1":
            lines.append("- **Edge case (endpoint singularity at x=0)**: uniform trapezoid/Simpson omit x=0 but still mis-estimate; Ooura DE and scipy `quad` treat the integrable singularity.")
            for k, v in sorted(row.items()):
                if k.endswith("_abs_err") and ("trapezoid" in k or "simpson" in k or "scipy_quad" == k):
                    lines.append(f"  - {k}: {v:.3e}")
            if row.get("scipy_quad_abs_err") is not None:
                lines.append(f"  - scipy_quad_abs_err: {row['scipy_quad_abs_err']:.3e}")
        if row["id"] == "I5":
            lines.append("- **Oscillatory infinite integral**: finite cutoffs for `quad` converge slowly; Ooura `intdeo` uses ω=1 as in official test.")
        if row.get("scipy_quad_note"):
            lines.append(f"- scipy note: {row['scipy_quad_note']}")
        lines.append("")

    lines.extend(["## FFT round-trip error (max |x - recover(x)|)", ""])
    lines.append("### 1D")
    lines.append("| n | Ooura cdft | Ooura rdft | numpy fft | numpy rfft |")
    lines.append("|--:|-----------:|-----------:|----------:|-----------:|")
    for r in report["fft1d_roundtrip"]:
        lines.append(
            f"| {r['n']} | {r['ooura_cdft_roundtrip_max_err']:.2e} | {r['ooura_rdft_roundtrip_max_err']:.2e} | "
            f"{r['numpy_fft_complex_roundtrip_max_err']:.2e} | {r['numpy_rfft_roundtrip_max_err']:.2e} |"
        )
    lines.append("")
    lines.append("### 2D")
    lines.append("| n1×n2 | Ooura cdft2d | Ooura rdft2d | numpy fft2 |")
    lines.append("|------:|-------------:|-------------:|------------:|")
    for r in report["fft2d_roundtrip"]:
        lines.append(
            f"| {r['n1']}×{r['n2']} | {r['ooura_cdft2d_roundtrip_max_err']:.2e} | "
            f"{r['ooura_rdft2d_roundtrip_max_err']:.2e} | {r['numpy_fft2d_roundtrip_max_err']:.2e} |"
        )
    lines.append("")
    lines.append("At large n, all methods stay near machine epsilon for this deterministic PRNG input; non-power-of-two n is unsupported by Ooura FFT API.")

    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())