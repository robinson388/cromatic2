#!/usr/bin/env python3
"""
Bayesian evidence on the Pantheon+ paired Δμ–Δλ layer (Phase A).

Models
------
M0 (null / achromatic within pairs):  Δμ_i ~ N(0, σ_i²)           [no slope]
M1 (channel imprint):                 Δμ_i ~ N(s Δλ_i, σ_i²)     [free slope s]

Priors
------
s ~ Uniform(s_min, s_max)   [default ±5e-4 mag/nm]
σ inflated by optional factor only through data errors (already in σ_i)

Evidence
--------
Prefer dynesty nested sampling if installed; else Laplace / analytic
Gaussian-linear evidence for M1 and exact product-of-Gaussians for M0.

Outputs
-------
data/evidence/bayes_paired_layer.json

  python3 -u scripts/bayes_paired_layer.py
  NLIVE=800 python3 -u scripts/bayes_paired_layer.py
"""
from __future__ import annotations

import json
import math
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "data" / "evidence"
OUT_DIR.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT / "scripts"))

from selection_bootstrap_pairs import (  # noqa: E402
    find_pantheon_dat,
    load_pantheon_rows,
)
from selection_mc_suite import build_pairs_with_err  # noqa: E402

SEED = int(os.environ.get("SEED", "42"))
NLIVE = int(os.environ.get("NLIVE", "600"))
S_MIN = float(os.environ.get("S_MIN", "-5e-4"))
S_MAX = float(os.environ.get("S_MAX", "5e-4"))


def loglike_m0(d_mu: np.ndarray, d_sig: np.ndarray) -> float:
    """M0: mean 0."""
    var = np.maximum(d_sig, 1e-6) ** 2
    return float(-0.5 * np.sum(d_mu**2 / var + np.log(2 * np.pi * var)))


def loglike_m1(s: float, d_lam: np.ndarray, d_mu: np.ndarray, d_sig: np.ndarray) -> float:
    resid = d_mu - s * d_lam
    var = np.maximum(d_sig, 1e-6) ** 2
    return float(-0.5 * np.sum(resid**2 / var + np.log(2 * np.pi * var)))


def evidence_m0_analytic(d_mu: np.ndarray, d_sig: np.ndarray) -> dict:
    z = loglike_m0(d_mu, d_sig)
    return dict(method="analytic_gaussian", logZ=z, logZerr=0.0)


def evidence_m1_analytic_uniform(
    d_lam: np.ndarray, d_mu: np.ndarray, d_sig: np.ndarray, s_min: float, s_max: float
) -> dict:
    """
    Exact 1D Gaussian-linear evidence with flat prior on s∈[s_min,s_max].
    log Z = log ∫ L(s) π(s) ds, π=1/(s_max-s_min).
    """
    var = np.maximum(d_sig, 1e-6) ** 2
    w = 1.0 / var
    # L(s) ∝ exp(-0.5 Σ (μ - s λ)²/σ²) = exp(-0.5 (A s² - 2 B s + C))
    A = float(np.sum(w * d_lam**2))
    B = float(np.sum(w * d_lam * d_mu))
    C = float(np.sum(w * d_mu**2))
    log_norm = -0.5 * np.sum(np.log(2 * np.pi * var))
    # complete square: -0.5 A (s - B/A)² + 0.5 B²/A - 0.5 C
    s_hat = B / A if A > 0 else 0.0
    quad = 0.5 * (B * B) / A - 0.5 * C if A > 0 else -0.5 * C
    # ∫_{smin}^{smax} exp(-0.5 A (s-shat)²) ds
    if A <= 0:
        logZ = log_norm + quad - math.log(s_max - s_min)
        return dict(method="analytic_flat_prior", logZ=logZ, logZerr=0.0, s_hat=s_hat)

    sig_s = math.sqrt(1.0 / A)
    # use erf integral
    from math import erf

    z1 = (s_max - s_hat) / (sig_s * math.sqrt(2))
    z0 = (s_min - s_hat) / (sig_s * math.sqrt(2))
    mass = 0.5 * (erf(z1) - erf(z0))
    # ∫ exp(-0.5 A (s-sh)²) ds = sig_s * sqrt(2π) * Φ_truncated
    integ = sig_s * math.sqrt(2 * math.pi) * max(mass, 1e-300)
    logZ = log_norm + quad + math.log(integ) - math.log(s_max - s_min)
    return dict(
        method="analytic_flat_prior",
        logZ=float(logZ),
        logZerr=0.0,
        s_hat=float(s_hat),
        s_sigma=float(sig_s),
        prior_mass_in_window=float(mass),
    )


def evidence_m1_dynesty(
    d_lam: np.ndarray, d_mu: np.ndarray, d_sig: np.ndarray, s_min: float, s_max: float, nlive: int, seed: int
) -> dict | None:
    try:
        import dynesty
        from dynesty import NestedSampler
    except ImportError:
        return None

    def prior_transform(u):
        return np.array([s_min + (s_max - s_min) * u[0]])

    def loglike(theta):
        return loglike_m1(float(theta[0]), d_lam, d_mu, d_sig)

    rng = np.random.default_rng(seed)
    sampler = NestedSampler(loglike, prior_transform, ndim=1, nlive=nlive, rstate=rng)
    sampler.run_nested(print_progress=False)
    res = sampler.results
    return dict(
        method="dynesty",
        logZ=float(res.logz[-1]),
        logZerr=float(res.logzerr[-1]),
        nlive=nlive,
        ncall=int(res.ncall),
        s_mean=float(np.average(res.samples[:, 0], weights=np.exp(res.logwt - res.logz[-1]))),
    )


def jeffreys_label(lnB10: float) -> str:
    # evidence for M1 vs M0
    x = abs(lnB10)
    if x < 1.0:
        strength = "inconclusive"
    elif x < 2.3:
        strength = "weak"
    elif x < 5.0:
        strength = "moderate"
    else:
        strength = "strong"
    fav = "M1_channel" if lnB10 > 0 else "M0_null"
    return f"{strength}_for_{fav}"


def main() -> int:
    dat = find_pantheon_dat()
    rows = load_pantheon_rows(dat)
    d_lam, d_mu, d_sig, cids = build_pairs_with_err(rows)
    print(f"Pantheon: {dat}")
    print(f"Paired layer: N={d_lam.size} SN={np.unique(cids).size}")
    print(f"Prior s ~ U[{S_MIN:.2e},{S_MAX:.2e}]  NLIVE={NLIVE}")

    m0 = evidence_m0_analytic(d_mu, d_sig)
    m1_an = evidence_m1_analytic_uniform(d_lam, d_mu, d_sig, S_MIN, S_MAX)
    m1_ns = evidence_m1_dynesty(d_lam, d_mu, d_sig, S_MIN, S_MAX, NLIVE, SEED)

    # Prefer dynesty for M1 if present; always keep analytic
    m1 = m1_ns if m1_ns is not None else m1_an
    lnB10 = float(m1["logZ"] - m0["logZ"])
    lnB10_an = float(m1_an["logZ"] - m0["logZ"])

    # MLE slope for reporting
    var = np.maximum(d_sig, 1e-6) ** 2
    w = 1.0 / var
    s_mle = float(np.sum(w * d_lam * d_mu) / np.sum(w * d_lam**2))

    # Prior-width sensitivity (Occam): same M1, narrower/wider flat priors
    prior_scan = []
    for half in (1e-4, 2e-4, 5e-4, 1e-3, 2e-3):
        lo, hi = -half, half
        m1w = evidence_m1_analytic_uniform(d_lam, d_mu, d_sig, lo, hi)
        lnB = float(m1w["logZ"] - m0["logZ"])
        prior_scan.append(
            dict(s_min=lo, s_max=hi, lnB10=lnB, jeffreys=jeffreys_label(lnB), s_hat=m1w.get("s_hat"))
        )

    payload = dict(
        created_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        phase="A_paired_layer",
        pantheon_dat=str(dat),
        n_pairs=int(d_lam.size),
        n_sn=int(np.unique(cids).size),
        models=dict(
            M0="Δμ ~ N(0, σ²)  [achromatic null within pairs]",
            M1="Δμ ~ N(s Δλ, σ²), s ~ Uniform[s_min,s_max]",
        ),
        prior=dict(s_min=S_MIN, s_max=S_MAX),
        s_mle=s_mle,
        M0=m0,
        M1_analytic=m1_an,
        M1_nested=m1_ns,
        M1_used_for_B=m1.get("method"),
        lnB10=lnB10,
        lnB10_analytic=lnB10_an,
        B10=float(math.exp(min(max(lnB10, -700), 700))),
        jeffreys=jeffreys_label(lnB10),
        prior_width_scan=prior_scan,
        note=(
            "Phase A only: evidence on the paired Pantheon layer, not a full "
            "Planck+SH0ES cosmology Bayes factor. Negative lnB10 means Occam "
            "penalty for M1 under the stated prior; see prior_width_scan. "
            "See reproducibility/bayesian/README.md."
        ),
    )

    out = OUT_DIR / "bayes_paired_layer.json"
    stamp = OUT_DIR / f"bayes_paired_layer_{payload['created_utc'].replace(':', '')}.json"
    text = json.dumps(payload, indent=2)
    out.write_text(text, encoding="utf-8")
    stamp.write_text(text, encoding="utf-8")

    print("--- Phase A Bayes (paired layer) ---")
    print(f"s_MLE = {s_mle:.6e} mag/nm")
    print(f"logZ(M0) = {m0['logZ']:.4f}")
    print(f"logZ(M1 analytic) = {m1_an['logZ']:.4f}  lnB10_an = {lnB10_an:.3f}")
    if m1_ns:
        print(f"logZ(M1 dynesty) = {m1_ns['logZ']:.4f} ± {m1_ns['logZerr']:.4f}")
    print(f"ln B10 (M1 vs M0) = {lnB10:.3f}   B10 ≈ {payload['B10']:.3g}")
    print(f"Jeffreys: {payload['jeffreys']}")
    print("prior_width_scan:")
    for row in prior_scan:
        print(f"  half={row['s_max']:.1e}: lnB10={row['lnB10']:+.3f}  {row['jeffreys']}")
    print(f"-> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
