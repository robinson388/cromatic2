#!/usr/bin/env python3
"""
Phase D posterior analysis with getdist.

Reads Cobaya chains:
  reproducibility/bayesian/chains/phase_d_planck_lcdm*
  reproducibility/bayesian/chains/phase_d_planck_chromatic*

Writes:
  data/evidence/phase_d_getdist_summary.json
  figures/phase_d_triangle_chromatic.png
  figures/phase_d_H0_compare.png

  python3 -u scripts/phase_d_analyze_posteriors.py
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
CHAIN_DIR = ROOT / "reproducibility" / "bayesian" / "chains"
FIG_DIR = ROOT / "figures"
OUT_DIR = ROOT / "data" / "evidence"
FIG_DIR.mkdir(parents=True, exist_ok=True)
OUT_DIR.mkdir(parents=True, exist_ok=True)


def load_samples(prefix: str):
    from getdist import loadMCSamples

    path = str(CHAIN_DIR / prefix)
    samples = loadMCSamples(path, settings={"ignore_rows": 0.3})
    return samples


def param_summary(samples, names: list[str]) -> dict:
    out = {}
    for name in names:
        if name not in samples.getParamNames().list():
            # try latex-stripped / alternate
            continue
        try:
            m = samples.getMargeStats()
            p = m.parWithName(name)
            if p is None:
                continue
            # getdist: mean, err, limits 68/95
            lim68 = p.limits[0] if p.limits else None
            lim95 = p.limits[1] if len(p.limits) > 1 else None
            out[name] = dict(
                mean=float(p.mean),
                err=float(p.err),
                cl68=[float(lim68.lower), float(lim68.upper)] if lim68 and lim68.lower is not None else None,
                cl95=[float(lim95.lower), float(lim95.upper)] if lim95 and lim95.lower is not None else None,
            )
        except Exception as exc:  # noqa: BLE001
            out[name] = dict(error=str(exc))
    return out


def tension_gaussian(m1, s1, m2, s2) -> float:
    return abs(m1 - m2) / np.sqrt(s1**2 + s2**2)


def main() -> int:
    try:
        from getdist import plots
    except ImportError:
        print("Install getdist: pip install getdist", file=sys.stderr)
        return 1

    print("Loading LCDM...")
    s_lcdm = load_samples("phase_d_planck_lcdm")
    print("Loading chromatic...")
    s_chrom = load_samples("phase_d_planck_chromatic")

    lcdm_names = [n for n in ("H0", "ombh2", "omch2", "ns", "tau") if n in s_lcdm.getParamNames().list()]
    chrom_names = [
        n
        for n in ("H0", "beta_struct", "B_max", "H0_local_eff", "ombh2", "omch2", "ns", "tau")
        if n in s_chrom.getParamNames().list()
    ]

    sum_lcdm = param_summary(s_lcdm, lcdm_names)
    sum_chrom = param_summary(s_chrom, chrom_names)

    # H0 tension metrics
    h_planck = sum_lcdm.get("H0") or sum_chrom.get("H0")
    h_star = sum_chrom.get("H0")
    h_loc = sum_chrom.get("H0_local_eff")
    shoes = dict(mean=73.04, err=1.04)

    tensions = {}
    if h_planck:
        tensions["lcdm_H0_vs_SH0ES"] = float(
            tension_gaussian(h_planck["mean"], h_planck["err"], shoes["mean"], shoes["err"])
        )
    if h_star and h_loc:
        tensions["chrom_H0star_vs_H0local"] = float(
            tension_gaussian(h_star["mean"], h_star["err"], h_loc["mean"], h_loc["err"])
        )
    if h_loc:
        tensions["chrom_H0local_vs_SH0ES"] = float(
            tension_gaussian(h_loc["mean"], h_loc["err"], shoes["mean"], shoes["err"])
        )
    if h_star:
        tensions["chrom_H0star_vs_SH0ES"] = float(
            tension_gaussian(h_star["mean"], h_star["err"], shoes["mean"], shoes["err"])
        )

    # Triangle: channel params + H0
    g = plots.get_subplot_plotter(width_inch=8)
    tri_params = [p for p in ("H0", "H0_local_eff", "beta_struct", "B_max") if p in chrom_names]
    if len(tri_params) >= 2:
        g.triangle_plot(
            [s_chrom],
            tri_params,
            filled=True,
            legend_labels=["Planck + channel (D2)"],
            contour_colors=["#2b6cb0"],
        )
        tri_path = FIG_DIR / "phase_d_triangle_chromatic.png"
        g.export(str(tri_path))
        print("->", tri_path)
    else:
        tri_path = None

    # H0 1D comparison
    g2 = plots.get_single_plotter(width_inch=6)
    # plot LCDM H0 and chrom H0_star / H0_local
    samples_list = []
    labels = []
    params_1d = []
    if "H0" in s_lcdm.getParamNames().list():
        samples_list.append(s_lcdm)
        labels.append(r"$\Lambda$CDM $H_0$ (D1)")
        params_1d.append("H0")
    # For overlay of different params, plot separately with matplotlib denser
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6.2, 4.2), layout="constrained")

    def add_1d(samples, name, label, color):
        if name not in samples.getParamNames().list():
            return
        density = samples.get1DDensity(name)
        ax.plot(density.x, density.P, color=color, lw=2, label=label)
        ax.fill_between(density.x, 0, density.P, color=color, alpha=0.18)

    add_1d(s_lcdm, "H0", r"D1 Planck $\Lambda$CDM $H_0$", "#1a365d")
    add_1d(s_chrom, "H0", r"D2 $H_0^\star$", "#2b6cb0")
    add_1d(s_chrom, "H0_local_eff", r"D2 $H_0^{\mathrm{local\,eff}}$", "#c05621")
    ax.axvline(73.04, color="#9b2c2c", ls="--", lw=1.3, label=r"SH0ES $73.04\pm1.04$")
    ax.axvspan(73.04 - 1.04, 73.04 + 1.04, color="#9b2c2c", alpha=0.12)
    ax.set_xlabel(r"$H_0\ [{\rm km\,s^{-1}\,Mpc^{-1}}]$")
    ax.set_ylabel("posterior density (norm.)")
    ax.legend(frameon=False, fontsize=9)
    ax.set_title("Phase D: Planck vs local channel reading")
    h0_path = FIG_DIR / "phase_d_H0_compare.png"
    fig.savefig(h0_path, dpi=160)
    plt.close(fig)
    print("->", h0_path)

    # beta–B_max 2D
    if "beta_struct" in chrom_names and "B_max" in chrom_names:
        g3 = plots.get_single_plotter(width_inch=5)
        g3.plot_2d(s_chrom, ["beta_struct", "B_max"], filled=True)
        g3.add_x_marker(1.74)
        g3.add_y_marker(0.0767)
        bb_path = FIG_DIR / "phase_d_beta_Bmax.png"
        g3.export(str(bb_path))
        print("->", bb_path)
    else:
        bb_path = None

    payload = dict(
        created_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        burn_in_frac=0.3,
        lcdm=sum_lcdm,
        chromatic=sum_chrom,
        shoes_anchor=shoes,
        tensions_sigma=tensions,
        figures=dict(
            triangle=str(tri_path) if tri_path else None,
            H0_compare=str(h0_path),
            beta_Bmax=str(bb_path) if bb_path else None,
        ),
        note=(
            "Diagnostic Phase D2: Planck native + SH0ES Gaussian on "
            "H0_local_eff. Not a cosmology Bayes factor. Contours are 68/95% "
            "from getdist marginalized posteriors."
        ),
    )
    out = OUT_DIR / "phase_d_getdist_summary.json"
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print("->", out)

    print("\n=== Summary ===")
    print("LCDM:", json.dumps(sum_lcdm.get("H0"), indent=2))
    print("Chrom H0*:", json.dumps(sum_chrom.get("H0"), indent=2))
    print("Chrom H0_local:", json.dumps(sum_chrom.get("H0_local_eff"), indent=2))
    print("beta:", json.dumps(sum_chrom.get("beta_struct"), indent=2))
    print("Bmax:", json.dumps(sum_chrom.get("B_max"), indent=2))
    print("tensions σ:", json.dumps(tensions, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
