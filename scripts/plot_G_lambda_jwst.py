#!/usr/bin/env python3
"""
Plot spectral factor G(lambda) and channel H0_obs for cromatic2 / gravedad3.

G(lambda) = 1 - exp(-(lambda / lambda0)^alpha)
  with A=1, alpha=1, lambda0=814 nm.

H0_obs(lambda, beta) = H0_star * [1 + beta * Bmax * G(lambda)]
  with Bmax=0.0767, H0_star=67.4 km/s/Mpc (cromatic2c main.tex).
  Curves: beta_global=0.08, beta_struct=1.

Filter effective / pivot wavelengths
------------------------------------
JWST NIRCam wide filters: STScI JWST documentation pivot wavelengths
  https://jwst-docs.stsci.edu/jwst-near-infrared-camera/nircam-instrumentation/nircam-filters
  (F070W..F444W; consistent with SVO FPS NIRCam entries to ~1%).
HST WFC3 F390W / F814W / F160W: SVO Filter Profile Service / STScI pivots.
SOUSA_UV ~340 nm and Cepheid_I ~800 nm: contextual optical/UV references.

Inputs
------
  ../data/jwst_filter_lambda_eff.tsv

Outputs
-------
  ../figures/G_lambda_jwst.png
  ../figures/H0_lambda_jwst.png
  ../figures/G_lambda_jwst.json
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# --- Model parameters (cromatic2c) ---
LAMBDA0_NM = 814.0
ALPHA = 1.0
A = 1.0
BMAX = 0.0767
H0_STAR = 67.4  # km s^-1 Mpc^-1
BETA_GLOBAL = 0.08
BETA_STRUCT = 1.0

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "jwst_filter_lambda_eff.tsv"
FIGDIR = ROOT / "figures"


def G(lam_nm):
    """Spectral factor G(lambda) = 1 - exp(-A (lambda/lambda0)^alpha)."""
    x = np.asarray(lam_nm, dtype=float) / LAMBDA0_NM
    return 1.0 - np.exp(-A * np.power(x, ALPHA))


def H0_obs(lam_nm, beta):
    return H0_STAR * (1.0 + beta * BMAX * G(lam_nm))


def load_filters(path):
    rows = []
    with path.open(encoding="utf-8") as f:
        header = f.readline().strip().split("\t")
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            rec = dict(zip(header, parts))
            rec["lambda_eff_nm"] = float(rec["lambda_eff_nm"])
            rows.append(rec)
    return rows


def main():
    FIGDIR.mkdir(parents=True, exist_ok=True)
    filters = load_filters(DATA)

    lam = np.logspace(np.log10(300.0), np.log10(5000.0), 800)
    g_curve = G(lam)
    plateau = g_curve >= 0.95
    lam_plateau = float(lam[plateau][0]) if np.any(plateau) else None

    jwst = [r for r in filters if r["instrument"].startswith("JWST")]
    href = [r for r in filters if not r["instrument"].startswith("JWST")]

    # --- Figure 1: G(lambda) alone ---
    fig1, ax1 = plt.subplots(figsize=(8.5, 5.2), layout="constrained")
    ax1.plot(lam, g_curve, color="#1a5276", lw=2.2,
             label=r"$\mathcal{G}(\lambda)=1-e^{-(\lambda/\lambda_0)^\alpha}$")
    ax1.axvline(LAMBDA0_NM, color="#922b21", ls="--", lw=1.4,
                label=rf"$\lambda_0={LAMBDA0_NM:.0f}\,\mathrm{{nm}}$")
    if lam_plateau is not None:
        ax1.axvspan(
            lam_plateau, lam[-1], color="#27ae60", alpha=0.12,
            label=rf"IR plateau $\mathcal{{G}}>0.95$ ($\lambda\gtrsim{lam_plateau:.0f}\,\mathrm{{nm}}$)",
        )
    ax1.scatter(
        [r["lambda_eff_nm"] for r in jwst],
        [float(G(r["lambda_eff_nm"])) for r in jwst],
        s=55, zorder=5, color="#e67e22", edgecolors="k", linewidths=0.5,
        label="JWST NIRCam",
    )
    ax1.scatter(
        [r["lambda_eff_nm"] for r in href],
        [float(G(r["lambda_eff_nm"])) for r in href],
        s=45, zorder=5, marker="s", color="#5d6d7e", edgecolors="k",
        linewidths=0.5, label="HST / optical refs",
    )
    for r in filters:
        ax1.annotate(
            r["filter"], (r["lambda_eff_nm"], float(G(r["lambda_eff_nm"]))),
            textcoords="offset points", xytext=(4, 5), fontsize=7, alpha=0.9,
        )
    ax1.set_xscale("log")
    ax1.set_xlim(300, 5000)
    ax1.set_ylim(-0.02, 1.05)
    ax1.set_xlabel(r"Effective wavelength $\lambda$ [nm]")
    ax1.set_ylabel(r"Spectral factor $\mathcal{G}(\lambda)$")
    ax1.set_title(
        r"Chromatic spectral factor $\mathcal{G}(\lambda)$ vs JWST / HST filters"
        + "\n"
        + rf"$\lambda_0={LAMBDA0_NM:.0f}\,\mathrm{{nm}}$, $\alpha={ALPHA:g}$, $A={A:g}$"
    )
    ax1.legend(loc="lower right", fontsize=8, framealpha=0.92)
    ax1.grid(True, which="both", ls=":", alpha=0.45)
    fig1_path = FIGDIR / "G_lambda_jwst.png"
    fig1.savefig(fig1_path, dpi=200)
    plt.close(fig1)

    # --- Figure 2: H0_obs ---
    fig2, ax2 = plt.subplots(figsize=(8.5, 5.2), layout="constrained")
    h0_g = H0_obs(lam, BETA_GLOBAL)
    h0_s = H0_obs(lam, BETA_STRUCT)
    ax2.plot(lam, h0_g, color="#1a5276", lw=2.2,
             label=rf"$\beta_{{\mathrm{{global}}}}={BETA_GLOBAL:g}$")
    ax2.plot(lam, h0_s, color="#c0392b", lw=2.2,
             label=rf"$\beta_{{\mathrm{{struct}}}}={BETA_STRUCT:g}$")
    ax2.axhline(H0_STAR, color="#7f8c8d", ls=":", lw=1.2,
                label=rf"$H_0^\star={H0_STAR:g}$")
    ax2.axvline(LAMBDA0_NM, color="#922b21", ls="--", lw=1.4,
                label=rf"$\lambda_0={LAMBDA0_NM:.0f}\,\mathrm{{nm}}$")
    if lam_plateau is not None:
        ax2.axvspan(lam_plateau, lam[-1], color="#27ae60", alpha=0.12,
                    label=r"IR plateau $\mathcal{G}>0.95$")
    ax2.scatter(
        [x["lambda_eff_nm"] for x in jwst],
        [float(H0_obs(x["lambda_eff_nm"], BETA_STRUCT)) for x in jwst],
        s=50, zorder=5, marker="o", color="#e67e22", edgecolors="k",
        linewidths=0.5, label=r"JWST @ $\beta_{\mathrm{struct}}$",
    )
    ax2.scatter(
        [x["lambda_eff_nm"] for x in href],
        [float(H0_obs(x["lambda_eff_nm"], BETA_STRUCT)) for x in href],
        s=45, zorder=5, marker="s", color="#5d6d7e", edgecolors="k",
        linewidths=0.5, label=r"HST/opt @ $\beta_{\mathrm{struct}}$",
    )
    ax2.set_xscale("log")
    ax2.set_xlim(300, 5000)
    ax2.set_xlabel(r"Effective wavelength $\lambda$ [nm]")
    ax2.set_ylabel(r"$H_0^{\mathrm{obs}}(\lambda,\beta)$ [km s$^{-1}$ Mpc$^{-1}$]")
    ax2.set_title(
        r"$H_0^{\mathrm{obs}}(\lambda,\beta)=H_0^\star[1+\beta\,B_{\max}\,\mathcal{G}(\lambda)]$"
        + "\n"
        + rf"$B_{{\max}}={BMAX}$, $H_0^\star={H0_STAR}$"
    )
    ax2.legend(loc="best", fontsize=8, framealpha=0.92)
    ax2.grid(True, which="both", ls=":", alpha=0.45)
    fig2_path = FIGDIR / "H0_lambda_jwst.png"
    fig2.savefig(fig2_path, dpi=200)
    plt.close(fig2)

    # --- Combined two-panel (overwrite G_lambda_jwst.png as primary figure) ---
    fig, (axa, axb) = plt.subplots(2, 1, figsize=(8.5, 8.5), sharex=True, layout="constrained")
    axa.plot(lam, g_curve, color="#1a5276", lw=2.2, label=r"$\mathcal{G}(\lambda)$")
    axa.axvline(LAMBDA0_NM, color="#922b21", ls="--", lw=1.4,
                label=rf"$\lambda_0={LAMBDA0_NM:.0f}\,\mathrm{{nm}}$")
    if lam_plateau is not None:
        axa.axvspan(lam_plateau, lam[-1], color="#27ae60", alpha=0.12,
                    label=r"$\mathcal{G}>0.95$")
    axa.scatter(
        [r["lambda_eff_nm"] for r in jwst],
        [float(G(r["lambda_eff_nm"])) for r in jwst],
        s=55, zorder=5, color="#e67e22", edgecolors="k", linewidths=0.5,
        label="JWST NIRCam",
    )
    axa.scatter(
        [r["lambda_eff_nm"] for r in href],
        [float(G(r["lambda_eff_nm"])) for r in href],
        s=45, zorder=5, marker="s", color="#5d6d7e", edgecolors="k",
        linewidths=0.5, label="HST / optical",
    )
    for r in filters:
        axa.annotate(
            r["filter"], (r["lambda_eff_nm"], float(G(r["lambda_eff_nm"]))),
            textcoords="offset points", xytext=(4, 5), fontsize=7,
        )
    axa.set_ylabel(r"$\mathcal{G}(\lambda)$")
    axa.set_ylim(-0.02, 1.05)
    axa.set_title(r"$\mathcal{G}(\lambda)$ and $H_0^{\mathrm{obs}}(\lambda,\beta)$ vs JWST / HST filters")
    axa.legend(loc="lower right", fontsize=8)
    axa.grid(True, which="both", ls=":", alpha=0.45)

    axb.plot(lam, h0_g, color="#1a5276", lw=2.2,
             label=rf"$\beta_{{\mathrm{{global}}}}={BETA_GLOBAL:g}$")
    axb.plot(lam, h0_s, color="#c0392b", lw=2.2,
             label=rf"$\beta_{{\mathrm{{struct}}}}={BETA_STRUCT:g}$")
    axb.axhline(H0_STAR, color="#7f8c8d", ls=":", lw=1.2,
                label=rf"$H_0^\star={H0_STAR:g}$")
    axb.axvline(LAMBDA0_NM, color="#922b21", ls="--", lw=1.4)
    if lam_plateau is not None:
        axb.axvspan(lam_plateau, lam[-1], color="#27ae60", alpha=0.12)
    axb.scatter(
        [r["lambda_eff_nm"] for r in jwst],
        [float(H0_obs(r["lambda_eff_nm"], BETA_STRUCT)) for r in jwst],
        s=50, zorder=5, color="#e67e22", edgecolors="k", linewidths=0.5,
    )
    axb.scatter(
        [r["lambda_eff_nm"] for r in href],
        [float(H0_obs(r["lambda_eff_nm"], BETA_STRUCT)) for r in href],
        s=45, zorder=5, marker="s", color="#5d6d7e", edgecolors="k", linewidths=0.5,
    )
    axb.set_xscale("log")
    axb.set_xlim(300, 5000)
    axb.set_xlabel(r"Effective wavelength $\lambda$ [nm]")
    axb.set_ylabel(r"$H_0^{\mathrm{obs}}$ [km s$^{-1}$ Mpc$^{-1}$]")
    axb.legend(loc="best", fontsize=8)
    axb.grid(True, which="both", ls=":", alpha=0.45)
    fig.savefig(fig1_path, dpi=200)
    plt.close(fig)

    per_filter = []
    for r in filters:
        lam_f = r["lambda_eff_nm"]
        g_f = float(G(lam_f))
        per_filter.append({
            "filter": r["filter"],
            "instrument": r["instrument"],
            "lambda_eff_nm": lam_f,
            "G": g_f,
            "H0_beta_global": float(H0_obs(lam_f, BETA_GLOBAL)),
            "H0_beta_struct": float(H0_obs(lam_f, BETA_STRUCT)),
            "notes": r.get("notes", ""),
        })

    summary = {
        "parameters": {
            "lambda0_nm": LAMBDA0_NM,
            "alpha": ALPHA,
            "A": A,
            "Bmax": BMAX,
            "H0_star": H0_STAR,
            "beta_global": BETA_GLOBAL,
            "beta_struct": BETA_STRUCT,
            "formula_G": "G(lambda)=1-exp(-A*(lambda/lambda0)^alpha)",
            "formula_H0": "H0_obs=H0_star*[1+beta*Bmax*G]",
        },
        "plateau_G_gt_0.95_lambda_nm": lam_plateau,
        "filters": per_filter,
        "figures": {
            "G_lambda_jwst_png": str(fig1_path),
            "H0_lambda_jwst_png": str(fig2_path),
        },
    }
    json_path = FIGDIR / "G_lambda_jwst.json"
    with json_path.open("w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    g356 = next(x for x in per_filter if x["filter"] == "F356W")["G"]
    g444 = next(x for x in per_filter if x["filter"] == "F444W")["G"]
    print(f"Wrote {fig1_path}")
    print(f"Wrote {fig2_path}")
    print(f"Wrote {json_path}")
    print(f"G(F356W)={g356:.6f}")
    print(f"G(F444W)={g444:.6f}")
    if lam_plateau:
        print(f"plateau onset G>0.95 at lambda~{lam_plateau:.1f} nm")


if __name__ == "__main__":
    main()