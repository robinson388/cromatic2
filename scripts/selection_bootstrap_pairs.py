#!/usr/bin/env python3
"""
Bootstrap + leave-one-CID-out jackknife on Pantheon+ paired Δμ–Δλ.

Outputs JSON under data/evidence/ for cromatic2 reproducibility.
Does not modify SH0ES/Planck likelihoods — only resamples the paired layer.

  python3 -u scripts/selection_bootstrap_pairs.py
  PANTHEON_DATA_DIR=... N_BOOT=2000 python3 -u scripts/selection_bootstrap_pairs.py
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

DEFAULT_SURVEY_LAMBDA: dict[int, float] = {
    1: 550,
    4: 550,
    5: 440,
    10: 800,
    15: 550,
    18: 550,
    50: 440,
    51: 550,
    56: 800,
    57: 550,
    61: 550,
    64: 800,
    150: 1600,
}
DEFAULT_LAMBDA_NM = 750.0

N_BOOT = int(os.environ.get("N_BOOT", "2000"))
N_PERM = int(os.environ.get("N_PERM", "2000"))
SEED = int(os.environ.get("SEED", "42"))


def candidate_data_dirs() -> list[Path]:
    env = os.environ.get("PANTHEON_DATA_DIR", "").strip()
    out: list[Path] = []
    if env:
        out.append(Path(env))
    out.extend(
        [
            ROOT / "data",
            Path("/mnt/c/Users/robin/Downloads/gravedad3c/reproducibility/data"),
            Path.home() / "Downloads/gravedad3c/reproducibility/data",
            Path("/mnt/c/Users/robin/Downloads/gravedad3c/reproducibility"),
        ]
    )
    return out


def find_pantheon_dat() -> Path:
    for d in candidate_data_dirs():
        p = d / "Pantheon_plus_SH0ES.dat"
        if p.is_file():
            return p
    raise FileNotFoundError(
        "Pantheon_plus_SH0ES.dat not found. Set PANTHEON_DATA_DIR to the folder "
        "that contains it (and optionally survey_lambda_nm.json)."
    )


def load_survey_lambda(data_dir: Path) -> tuple[dict[int, float], float]:
    p = data_dir / "survey_lambda_nm.json"
    if not p.exists():
        return dict(DEFAULT_SURVEY_LAMBDA), DEFAULT_LAMBDA_NM
    raw = json.loads(p.read_text(encoding="utf-8"))
    default = float(raw.get("default", DEFAULT_LAMBDA_NM))
    lam_map: dict[int, float] = {}
    for k, v in raw.items():
        if k.startswith("_") or k == "default":
            continue
        try:
            lam_map[int(k)] = float(v)
        except (TypeError, ValueError):
            continue
    return lam_map, default


def load_pantheon_rows(dat: Path) -> list[dict]:
    lines = dat.read_text(encoding="utf-8", errors="ignore").splitlines()
    hdr = lines[0].split()
    ix = {k: hdr.index(k) for k in ("zHD", "MU_SH0ES", "IDSURVEY", "CID")}
    ierr = hdr.index("MU_SH0ES_ERR_DIAG") if "MU_SH0ES_ERR_DIAG" in hdr else None
    lam_map, lam_def = load_survey_lambda(dat.parent)
    rows = []
    for line in lines[1:]:
        if not line.strip():
            continue
        p = line.split()
        sid = int(p[ix["IDSURVEY"]])
        sig = float(p[ierr]) if ierr is not None else 0.15
        rows.append(
            dict(
                cid=p[ix["CID"]],
                z=float(p[ix["zHD"]]),
                mu=float(p[ix["MU_SH0ES"]]),
                mu_err=max(sig, 0.05),
                survey=sid,
                lambda_nm=lam_map.get(sid, lam_def),
            )
        )
    return rows


def build_pairs(rows: list[dict]) -> tuple[np.ndarray, np.ndarray, list[str]]:
    by_cid: dict[str, list] = defaultdict(list)
    for r in rows:
        if r["survey"] < 0:
            continue
        by_cid[r["cid"]].append(r)
    d_lam, d_mu, cids = [], [], []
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
                cids.append(cid)
    return np.asarray(d_lam, float), np.asarray(d_mu, float), cids


def spearman_rho_p(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    try:
        from scipy.stats import spearmanr

        r, p = spearmanr(x, y)
        return float(r), float(p)
    except Exception:
        # rank-correlation fallback without scipy p-value
        rx = np.argsort(np.argsort(x)).astype(float)
        ry = np.argsort(np.argsort(y)).astype(float)
        rx -= rx.mean()
        ry -= ry.mean()
        denom = float(np.sqrt((rx * rx).sum() * (ry * ry).sum()))
        rho = float((rx * ry).sum() / denom) if denom > 0 else float("nan")
        return rho, float("nan")


def percentile_dict(arr: np.ndarray) -> dict:
    a = np.asarray(arr, float)
    a = a[np.isfinite(a)]
    if a.size == 0:
        return {}
    return dict(
        median=float(np.median(a)),
        p16=float(np.percentile(a, 16)),
        p84=float(np.percentile(a, 84)),
        mean=float(np.mean(a)),
        std=float(np.std(a)),
        n=int(a.size),
    )


def main() -> int:
    dat = find_pantheon_dat()
    rows = load_pantheon_rows(dat)
    d_lam, d_mu, cids = build_pairs(rows)
    cids_arr = np.asarray(cids)
    unique_cids = np.unique(cids_arr)

    rho0, p0 = spearman_rho_p(d_lam, d_mu)
    print(f"Pantheon: {dat}")
    print(f"Baseline paired: N={d_lam.size} SN={unique_cids.size}  rho={rho0:.4f}  p={p0:.4g}")

    rng = np.random.default_rng(SEED)

    # --- bootstrap over unique CIDs (cluster bootstrap) ---
    boot_rho, boot_p, boot_n = [], [], []
    for _ in range(N_BOOT):
        draw = rng.choice(unique_cids, size=unique_cids.size, replace=True)
        mask = np.isin(cids_arr, draw)
        # reweight: keep pairs whose CID was drawn (with multiplicity ≈ presence)
        # Proper cluster bootstrap: for each drawn CID, include all its pairs once per draw count
        xs, ys = [], []
        counts = {cid: 0 for cid in draw}
        for cid in draw:
            counts[cid] = counts.get(cid, 0) + 1
        # simpler: for each unique drawn cid, include its pairs once; if drawn k times, repeat
        by = defaultdict(list)
        for x, y, c in zip(d_lam, d_mu, cids_arr):
            by[c].append((x, y))
        for cid, k in counts.items():
            pts = by.get(cid, [])
            for _k in range(k):
                for x, y in pts:
                    xs.append(x)
                    ys.append(y)
        if len(xs) < 10:
            continue
        r, p = spearman_rho_p(np.asarray(xs), np.asarray(ys))
        boot_rho.append(r)
        boot_p.append(p)
        boot_n.append(len(xs))

    # --- leave-one-CID-out jackknife ---
    jk_rho, jk_p = [], []
    for cid in unique_cids:
        mask = cids_arr != cid
        if mask.sum() < 10:
            continue
        r, p = spearman_rho_p(d_lam[mask], d_mu[mask])
        jk_rho.append(r)
        jk_p.append(p)

    # --- permutation null on baseline ---
    perm_ge = 0
    obs = abs(rho0)
    for _ in range(N_PERM):
        r, _ = spearman_rho_p(rng.permutation(d_lam), d_mu)
        if abs(r) >= obs:
            perm_ge += 1
    perm_p = (perm_ge + 1) / (N_PERM + 1)

    boot_rho_a = np.asarray(boot_rho, float)
    boot_p_a = np.asarray(boot_p, float)
    jk_rho_a = np.asarray(jk_rho, float)

    frac_p_lt_05 = float(np.mean(boot_p_a < 0.05)) if boot_p_a.size else float("nan")
    frac_rho_pos = float(np.mean(boot_rho_a > 0)) if boot_rho_a.size else float("nan")
    frac_jk_pos = float(np.mean(jk_rho_a > 0)) if jk_rho_a.size else float("nan")

    payload = dict(
        created_utc=datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        pantheon_dat=str(dat),
        seed=SEED,
        n_boot=N_BOOT,
        n_perm=N_PERM,
        baseline=dict(
            n_pairs=int(d_lam.size),
            n_sn=int(unique_cids.size),
            spearman_rho=rho0,
            spearman_p=p0,
            permutation_p=perm_p,
        ),
        cluster_bootstrap=dict(
            rho=percentile_dict(boot_rho_a),
            spearman_p=percentile_dict(boot_p_a),
            n_pairs=percentile_dict(np.asarray(boot_n, float)),
            fraction_p_lt_0_05=frac_p_lt_05,
            fraction_rho_positive=frac_rho_pos,
        ),
        leave_one_cid_out=dict(
            n_jack=int(jk_rho_a.size),
            rho=percentile_dict(jk_rho_a),
            spearman_p=percentile_dict(np.asarray(jk_p, float)),
            fraction_rho_positive=frac_jk_pos,
        ),
        note=(
            "Cluster bootstrap resamples SN CIDs with replacement; "
            "jackknife drops one CID at a time. Selection-function MC of "
            "official SH0ES/Planck pipelines is out of scope here."
        ),
    )

    out = OUT_DIR / "selection_bootstrap.json"
    stamp = OUT_DIR / f"selection_bootstrap_{payload['created_utc'].replace(':', '')}.json"
    text = json.dumps(payload, indent=2)
    out.write_text(text, encoding="utf-8")
    stamp.write_text(text, encoding="utf-8")

    print("--- cluster bootstrap ---")
    print(
        f"rho median [{payload['cluster_bootstrap']['rho'].get('p16')}, "
        f"{payload['cluster_bootstrap']['rho'].get('p84')}] = "
        f"{payload['cluster_bootstrap']['rho'].get('median')}"
    )
    print(f"fraction p<0.05: {frac_p_lt_05:.3f}")
    print(f"fraction rho>0:  {frac_rho_pos:.3f}")
    print("--- leave-one-CID-out ---")
    print(
        f"rho median [{payload['leave_one_cid_out']['rho'].get('p16')}, "
        f"{payload['leave_one_cid_out']['rho'].get('p84')}] = "
        f"{payload['leave_one_cid_out']['rho'].get('median')}"
    )
    print(f"-> {out}")
    print(f"-> {stamp}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
