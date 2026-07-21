#!/usr/bin/env python3
"""
Extended Monte Carlo suite for Pantheon+ paired Δμ–Δλ resilience.

Blocks
------
1) High-N permutation null + CID cluster bootstrap (N_PERM / N_BOOT).
2) Synthetic photometric noise: inflate μ errors by +10% / +20% and
   remeasure Spearman (extra Gaussian noise with variance (f²−1)σ²).
3) Selection / Type-I calibration under H0 (ρ=0):
   - permutation calibration of analytic p < 0.05 rate;
   - parametric null populations with the same CID–pair multiplicity.

  N_BOOT=10000 N_PERM=10000 N_NULL=5000 bash reproducibility/run_selection_mc_suite.sh
  N_BOOT=100000 N_PERM=100000  # ultraprecise (slower)
"""
from __future__ import annotations

import json
import os
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "data" / "evidence"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Reuse loader helpers from the lighter bootstrap script
sys.path.insert(0, str(ROOT / "scripts"))
from selection_bootstrap_pairs import (  # noqa: E402
    SEED as DEFAULT_SEED,
    build_pairs,
    find_pantheon_dat,
    load_pantheon_rows,
    percentile_dict,
    spearman_rho_p,
)

N_BOOT = int(os.environ.get("N_BOOT", "10000"))
N_PERM = int(os.environ.get("N_PERM", "10000"))
N_NULL = int(os.environ.get("N_NULL", "5000"))
SEED = int(os.environ.get("SEED", str(DEFAULT_SEED)))
NOISE_FACTORS = tuple(
    float(x) for x in os.environ.get("NOISE_FACTORS", "1.0,1.1,1.2").split(",") if x.strip()
)


def build_pairs_with_err(rows: list[dict]):
    by_cid: dict[str, list] = defaultdict(list)
    for r in rows:
        if r["survey"] < 0:
            continue
        by_cid[r["cid"]].append(r)
    d_lam, d_mu, d_sig, cids = [], [], [], []
    for cid, grp in by_cid.items():
        if len(grp) < 2:
            continue
        for i in range(len(grp)):
            for j in range(i + 1, len(grp)):
                li, lj = grp[i]["lambda_nm"], grp[j]["lambda_nm"]
                if abs(li - lj) < 1.0:
                    continue
                d_lam.append(lj - li)
                d_mu.append(grp[j]["mu"] - grp[i]["mu"])
                d_sig.append(float(np.hypot(grp[i]["mu_err"], grp[j]["mu_err"])))
                cids.append(cid)
    return (
        np.asarray(d_lam, float),
        np.asarray(d_mu, float),
        np.asarray(d_sig, float),
        np.asarray(cids),
    )


def inflate_mu_rows(rows: list[dict], factor: float, rng: np.random.Generator) -> list[dict]:
    """Photometric error f× larger ⇒ inject extra noise σ_extra = σ√(f²−1)."""
    if abs(factor - 1.0) < 1e-12:
        return rows
    out = []
    for r in rows:
        sig = float(r["mu_err"])
        extra = sig * np.sqrt(max(factor * factor - 1.0, 0.0))
        rr = dict(r)
        rr["mu"] = float(r["mu"]) + float(rng.normal(0.0, extra))
        rr["mu_err"] = sig * factor
        out.append(rr)
    return out


def cluster_bootstrap(d_lam, d_mu, cids, n_boot: int, rng: np.random.Generator):
    unique = np.unique(cids)
    by = defaultdict(list)
    for x, y, c in zip(d_lam, d_mu, cids):
        by[c].append((float(x), float(y)))
    rhos, ps, ns = [], [], []
    for _ in range(n_boot):
        draw = rng.choice(unique, size=unique.size, replace=True)
        counts: dict = {}
        for cid in draw:
            counts[cid] = counts.get(cid, 0) + 1
        xs, ys = [], []
        for cid, k in counts.items():
            pts = by.get(cid, [])
            for _k in range(k):
                for x, y in pts:
                    xs.append(x)
                    ys.append(y)
        if len(xs) < 10:
            continue
        r, p = spearman_rho_p(np.asarray(xs), np.asarray(ys))
        rhos.append(r)
        ps.append(p)
        ns.append(len(xs))
    rhos_a = np.asarray(rhos, float)
    ps_a = np.asarray(ps, float)
    return dict(
        rho=percentile_dict(rhos_a),
        spearman_p=percentile_dict(ps_a),
        n_pairs=percentile_dict(np.asarray(ns, float)),
        fraction_p_lt_0_05=float(np.mean(ps_a < 0.05)) if ps_a.size else float("nan"),
        fraction_rho_positive=float(np.mean(rhos_a > 0)) if rhos_a.size else float("nan"),
    )


def permutation_p(d_lam, d_mu, n_perm: int, rng: np.random.Generator) -> dict:
    rho0, p_analytic = spearman_rho_p(d_lam, d_mu)
    obs = abs(rho0)
    ge = 0
    for _ in range(n_perm):
        r, _ = spearman_rho_p(rng.permutation(d_lam), d_mu)
        if abs(r) >= obs:
            ge += 1
    return dict(
        spearman_rho=rho0,
        spearman_p_analytic=p_analytic,
        permutation_p=(ge + 1) / (n_perm + 1),
        n_perm=n_perm,
        n_ge=ge,
    )


def type1_permutation_calibration(d_lam, d_mu, n_null: int, rng: np.random.Generator) -> dict:
    """Under exact exchangeability, fraction of analytic p<0.05 (expect ~0.05)."""
    hits = 0
    ps = []
    for _ in range(n_null):
        r, p = spearman_rho_p(rng.permutation(d_lam), d_mu)
        ps.append(p)
        if p < 0.05:
            hits += 1
    ps_a = np.asarray(ps, float)
    return dict(
        n_trials=n_null,
        false_positive_rate_p_lt_0_05=hits / n_null,
        spearman_p=percentile_dict(ps_a),
        expected_under_uniform=0.05,
    )


def type1_parametric_null(
    d_lam, d_mu, d_sig, cids, n_null: int, rng: np.random.Generator
) -> dict:
    """
    Synthetic null populations: keep Δλ and CID multiplicity; draw
    Δμ ~ N(0, σ_pair) independent of Δλ (ρ=0 by construction), then run
    the same Spearman pipeline.
    """
    unique = np.unique(cids)
    by_idx = defaultdict(list)
    for i, c in enumerate(cids):
        by_idx[c].append(i)

    hits_p, hits_rho = 0, 0
    rhos, ps = [], []
    for _ in range(n_null):
        # resample CIDs with replacement (selection multiplicity), then null μ
        draw = rng.choice(unique, size=unique.size, replace=True)
        xs, ys = [], []
        for cid in draw:
            for i in by_idx[cid]:
                xs.append(d_lam[i])
                ys.append(float(rng.normal(0.0, max(d_sig[i], 1e-3))))
        if len(xs) < 10:
            continue
        r, p = spearman_rho_p(np.asarray(xs), np.asarray(ys))
        rhos.append(r)
        ps.append(p)
        if p < 0.05:
            hits_p += 1
        if abs(r) >= 0.18:  # as extreme as observed |ρ|
            hits_rho += 1
    n = max(len(ps), 1)
    return dict(
        n_trials=len(ps),
        false_positive_rate_p_lt_0_05=hits_p / n,
        rate_abs_rho_ge_0_18=hits_rho / n,
        rho=percentile_dict(np.asarray(rhos, float)),
        spearman_p=percentile_dict(np.asarray(ps, float)),
        note="Δμ drawn N(0,σ_pair) independent of Δλ; CID cluster resampled",
    )


def noise_scan(rows, factors, n_perm: int, seed: int, n_real: int = 200) -> dict:
    """
    For each inflate factor f, draw n_real independent noise realizations,
    remeasure Spearman, and summarize. Permutation p reported on the
    median-ρ realization index (and as distribution of analytic p).
    """
    out = {}
    for f in factors:
        rhos, p_an, p_perm = [], [], []
        for i in range(n_real):
            rng = np.random.default_rng(seed + int(round(1000 * f)) + 17 * i)
            noisy = inflate_mu_rows(rows, f, rng)
            d_lam, d_mu, _d_sig, cids = build_pairs_with_err(noisy)
            r, p = spearman_rho_p(d_lam, d_mu)
            rhos.append(r)
            p_an.append(p)
            # cheap perm p only every realization with smaller n for speed
            n_loc = min(n_perm, 500) if abs(f - 1.0) > 1e-12 else min(n_perm, 10000)
            pp = permutation_p(d_lam, d_mu, n_loc, rng)
            p_perm.append(pp["permutation_p"])
        rhos_a = np.asarray(rhos, float)
        p_an_a = np.asarray(p_an, float)
        p_perm_a = np.asarray(p_perm, float)
        out[f"{f:.2f}"] = dict(
            error_inflate_factor=f,
            n_realizations=n_real if abs(f - 1.0) > 1e-12 else 1,
            n_pairs=int(build_pairs_with_err(rows)[0].size),
            rho=percentile_dict(rhos_a),
            spearman_p_analytic=percentile_dict(p_an_a),
            permutation_p=percentile_dict(p_perm_a),
            fraction_p_lt_0_05=float(np.mean(p_an_a < 0.05)),
            fraction_rho_positive=float(np.mean(rhos_a > 0)),
            # keep single-shot baseline-compatible fields for f=1
            spearman_rho=float(np.median(rhos_a)),
            spearman_p_analytic_median=float(np.median(p_an_a)),
            permutation_p_median=float(np.median(p_perm_a)),
        )
        # exact baseline for f=1.0 without noise
        if abs(f - 1.0) < 1e-12:
            rng0 = np.random.default_rng(seed)
            d_lam, d_mu, _, cids = build_pairs_with_err(rows)
            base = permutation_p(d_lam, d_mu, n_perm, rng0)
            out[f"{f:.2f}"] = dict(
                error_inflate_factor=f,
                n_realizations=1,
                n_pairs=int(d_lam.size),
                n_sn=int(np.unique(cids).size),
                spearman_rho=base["spearman_rho"],
                spearman_p_analytic=base["spearman_p_analytic"],
                permutation_p=base["permutation_p"],
                rho=percentile_dict(np.array([base["spearman_rho"]])),
                fraction_p_lt_0_05=float(base["spearman_p_analytic"] < 0.05),
                fraction_rho_positive=float(base["spearman_rho"] > 0),
            )
    return out


def main() -> int:
    dat = find_pantheon_dat()
    rows = load_pantheon_rows(dat)
    d_lam, d_mu, d_sig, cids = build_pairs_with_err(rows)
    rng = np.random.default_rng(SEED)

    print(f"Pantheon: {dat}")
    print(f"N_BOOT={N_BOOT}  N_PERM={N_PERM}  N_NULL={N_NULL}  SEED={SEED}")
    print(f"Baseline pairs: N={d_lam.size} SN={np.unique(cids).size}")

    print("=== high-N permutation + bootstrap ===")
    perm = permutation_p(d_lam, d_mu, N_PERM, rng)
    print(
        f"rho={perm['spearman_rho']:.4f}  p_analytic={perm['spearman_p_analytic']:.4g}  "
        f"p_perm={perm['permutation_p']:.6g}  (N_PERM={N_PERM})"
    )
    boot = cluster_bootstrap(d_lam, d_mu, cids, N_BOOT, rng)
    print(
        f"boot rho median={boot['rho'].get('median'):.4f}  "
        f"[{boot['rho'].get('p16'):.4f},{boot['rho'].get('p84'):.4f}]  "
        f"frac(rho>0)={boot['fraction_rho_positive']:.3f}"
    )

    print("=== synthetic noise inflate ===")
    n_real = int(os.environ.get("N_NOISE_REAL", "200"))
    noise = noise_scan(rows, NOISE_FACTORS, min(N_PERM, 10000), SEED, n_real=n_real)
    for k, v in noise.items():
        if "rho" in v and isinstance(v["rho"], dict) and v["rho"].get("median") is not None:
            print(
                f"  f={k}: rho_med={v['rho'].get('median'):.4f}  "
                f"frac(p<0.05)={v.get('fraction_p_lt_0_05', float('nan')):.3f}  "
                f"frac(rho>0)={v.get('fraction_rho_positive', float('nan')):.3f}"
            )
        else:
            print(
                f"  f={k}: rho={v.get('spearman_rho', float('nan')):.4f}  "
                f"p_an={v.get('spearman_p_analytic', float('nan'))}  "
                f"p_perm={v.get('permutation_p', float('nan'))}"
            )

    print("=== Type-I / null populations ===")
    t1_perm = type1_permutation_calibration(d_lam, d_mu, N_NULL, rng)
    print(f"permutation FP rate (p<0.05): {t1_perm['false_positive_rate_p_lt_0_05']:.4f}")
    t1_par = type1_parametric_null(d_lam, d_mu, d_sig, cids, N_NULL, rng)
    print(
        f"parametric null FP rate (p<0.05): {t1_par['false_positive_rate_p_lt_0_05']:.4f}  "
        f"|ρ|≥0.18 rate: {t1_par['rate_abs_rho_ge_0_18']:.4f}"
    )

    payload = dict(
        created_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        pantheon_dat=str(dat),
        seed=SEED,
        n_boot=N_BOOT,
        n_perm=N_PERM,
        n_null=N_NULL,
        baseline_pairs=dict(n_pairs=int(d_lam.size), n_sn=int(np.unique(cids).size)),
        high_n=dict(permutation=perm, cluster_bootstrap=boot),
        synthetic_noise_inflate=noise,
        type1_calibration=dict(
            permutation_exchangeability=t1_perm,
            parametric_null_populations=t1_par,
        ),
        note=(
            "Noise inflate: μ ← μ + N(0, σ√(f²−1)) so photometric error is f× larger. "
            "Type-I blocks calibrate false positives under ρ=0; they are not a claim of "
            "end-to-end SH0ES selection-function Monte Carlo."
        ),
    )

    out = OUT_DIR / "selection_mc_suite.json"
    stamp = OUT_DIR / f"selection_mc_suite_{payload['created_utc'].replace(':', '')}.json"
    text = json.dumps(payload, indent=2)
    out.write_text(text, encoding="utf-8")
    stamp.write_text(text, encoding="utf-8")
    print(f"-> {out}")
    print(f"-> {stamp}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
