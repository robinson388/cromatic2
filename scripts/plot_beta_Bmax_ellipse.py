#!/usr/bin/env python3
"""
Gaussian correlation ellipse for (β_struct, B_max) from Phase D summaries.

Reads (in order of preference for correlation):
  data/evidence/phase_d_posteriors.json      -> corr_beta_Bmax
  data/evidence/phase_d_getdist_summary.json -> means / errs / CL boxes

Writes:
  figures/phase_d_beta_Bmax_ellipse.png
  data/evidence/phase_d_ellipse_meta.json

  python3 -u scripts/plot_beta_Bmax_ellipse.py
"""
from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse

ROOT = Path(__file__).resolve().parents[1]
EV = ROOT / "data" / "evidence"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)


def load_json(name: str) -> dict:
    p = EV / name
    if not p.is_file():
        raise FileNotFoundError(p)
    return json.loads(p.read_text(encoding="utf-8"))


def cov_from_corr(s1: float, s2: float, rho: float) -> np.ndarray:
    return np.array([[s1**2, rho * s1 * s2], [rho * s1 * s2, s2**2]], float)


def main() -> int:
    gd = load_json("phase_d_getdist_summary.json")
    post = load_json("phase_d_posteriors.json")

    b = gd["chromatic"]["beta_struct"]
    B = gd["chromatic"]["B_max"]
    mu = np.array([b["mean"], B["mean"]], float)
    s1, s2 = float(b["err"]), float(B["err"])
    rho = float(post.get("corr_beta_Bmax", -0.75))
    cov = cov_from_corr(s1, s2, rho)

    fig, ax = plt.subplots(figsize=(5.6, 5.0), layout="constrained")

    # CL boxes from getdist marginal intervals (axis-aligned reference)
    if b.get("cl68") and B.get("cl68"):
        ax.fill_between(
            [b["cl68"][0], b["cl68"][1]],
            B["cl68"][0],
            B["cl68"][1],
            color="#a0aec0",
            alpha=0.25,
            label=r"marginal $68\%$ box",
            zorder=1,
        )

    colors = {1: "#2b6cb0", 2: "#2c5282"}
    labels = {1: r"Gaussian $68\%$ ellipse", 2: r"Gaussian $95\%$ ellipse"}
    for nsig, clev in ((2, 5.991), (1, 2.2795)):
        vals, vecs = np.linalg.eigh(cov)
        order = vals.argsort()[::-1]
        vals, vecs = vals[order], vecs[:, order]
        width = 2 * math.sqrt(clev * max(vals[0], 1e-30))
        height = 2 * math.sqrt(clev * max(vals[1], 1e-30))
        angle = math.degrees(math.atan2(vecs[1, 0], vecs[0, 0]))
        ell = Ellipse(
            xy=mu,
            width=width,
            height=height,
            angle=angle,
            facecolor=colors[nsig],
            edgecolor=colors[nsig],
            alpha=0.22 if nsig == 1 else 0.12,
            lw=1.6,
            label=labels[nsig],
            zorder=2 + nsig,
        )
        ax.add_patch(ell)

    ax.plot(mu[0], mu[1], "o", color="#1a365d", ms=7, zorder=5, label="posterior mean")
    ax.axvline(1.74, color="#c05621", ls="--", lw=1.2, label=r"paper $\beta=1.74$")
    ax.axhline(0.0767, color="#c05621", ls=":", lw=1.2, label=r"paper $B_{\max}=0.0767$")

    # iso-product curves: beta * B_max = const (channel amplitude)
    xx = np.linspace(0.45, 4.05, 400)
    for prod, ls in ((1.74 * 0.0767, "-"), (mu[0] * mu[1], "--")):
        yy = prod / np.maximum(xx, 1e-6)
        ax.plot(
            xx,
            yy,
            color="#276749",
            ls=ls,
            lw=1.2,
            alpha=0.85,
            label=rf"$\beta B_{{\max}}={prod:.3f}$" if ls == "-" else rf"mean product ${prod:.3f}$",
        )

    ax.set_xlim(0.4, 4.1)
    ax.set_ylim(0.015, 0.16)
    ax.set_xlabel(r"$\beta_{\mathrm{struct}}$")
    ax.set_ylabel(r"$B_{\max}$")
    ax.set_title(r"Phase D2 correlation ellipse $(\beta_{\mathrm{struct}}, B_{\max})$")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.grid(True, alpha=0.25)

    out_png = FIG / "phase_d_beta_Bmax_ellipse.png"
    fig.savefig(out_png, dpi=170)
    plt.close(fig)

    meta = dict(
        created_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        mean=dict(beta_struct=float(mu[0]), B_max=float(mu[1])),
        sigma=dict(beta_struct=s1, B_max=s2),
        corr=rho,
        cov=cov.tolist(),
        product_paper=float(1.74 * 0.0767),
        product_mean=float(mu[0] * mu[1]),
        sources=dict(
            means_errs_cl="phase_d_getdist_summary.json",
            correlation="phase_d_posteriors.json",
        ),
        figure=str(out_png),
    )
    meta_path = EV / "phase_d_ellipse_meta.json"
    meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(f"corr={rho:.3f}  mean=({mu[0]:.3f},{mu[1]:.4f})")
    print(f"-> {out_png}")
    print(f"-> {meta_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
