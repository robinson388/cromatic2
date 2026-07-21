# Bayesian programme — cromatic2

Four pillars. **Do not quote cosmology-level Bayes factors until Phase D exists.**

| Phase | Deliverable | Status |
|-------|-------------|--------|
| **A** | Paired Pantheon Δμ–Δλ evidence \(B_{10}\) (M0 null vs M1 slope) | **Runnable now** |
| **B** | emcee / Dynesty on constitutive params \((\beta, B_{\max}, \ldots)\) with frozen \(H_0^\star\) | Scaffold |
| **C** | Cobaya MCMC + Gelman–Rubin on background + channel params | YAML stubs |
| **D** | Official Planck likelihood (native lite) + chromatic H0 diagnostic | **Install + run scripts ready** |

Jeffreys scale for \(\ln B_{10}\) (M1 vs M0): \(>1\) weak, \(>2.3\) moderate, \(>5\) strong.

---

## Phase A — run now

```bash
cd /mnt/c/Users/robin/Downloads/cromatic2c
export PANTHEON_DATA_DIR=/mnt/c/Users/robin/Downloads/gravedad3c/reproducibility/data

# analytic evidence (always)
bash reproducibility/run_bayes_paired.sh

# optional nested sampling
pip install dynesty
NLIVE=800 bash reproducibility/run_bayes_paired.sh
```

Output: `data/evidence/bayes_paired_layer.json`

Models:

- **M0:** \(\Delta\mu_i \sim \mathcal{N}(0,\sigma_i^2)\)
- **M1:** \(\Delta\mu_i \sim \mathcal{N}(s\,\Delta\lambda_i,\sigma_i^2)\), \(s\sim\mathrm{Uniform}[s_{\min},s_{\max}]\)

This is **not** a Planck vs SH0ES cosmology Bayes factor; it is the Bayesian counterpart of the paired Spearman layer.

---

## Phase B — constitutive MCMC (next)

Target parameters with informative priors frozen from the paper:

| Param | Role | Prior (starting) |
|-------|------|------------------|
| \(\beta_{\rm struct}\) | host channel | \(\mathcal{U}(0.5, 4)\) |
| \(\beta_{\rm global}\) | LSS/CMB channel | \(\mathcal{U}(0.01, 0.3)\) |
| \(B_{\max}\) | amplitude | \(\mathcal{N}(0.0767, 0.02^2)\) truncated \(>0\) |
| \(\lambda_0\) | pivot | fixed \(814\,\mathrm{nm}\) or \(\mathcal{N}(814,50^2)\) |

Likelihood layers (sum of independent pieces first):

1. Paired Pantheon Gaussian (Phase A)
2. Host \(\beta_{\rm eff}\)–mass Spearman / Gaussian proxy
3. Optional lens ordering soft constraint (indicator / ordered-probit)

Script placeholder: `scripts/bayes_constitutive_mcmc.py` (to be filled after Phase A numbers are frozen in the paper).

---

## Phase C — Cobaya MCMC

From the **repo root** (`cromatic2c/`):

```bash
pip install cobaya
# from repo root — PYTHONPATH must include the bayesian folder:
export PYTHONPATH="$PWD/reproducibility/bayesian:$PYTHONPATH"
cobaya-run reproducibility/bayesian/cobaya_lcdm_baseline.yaml --force
cobaya-run reproducibility/bayesian/cobaya_chromatic_stub.yaml --force
# or:
bash reproducibility/bayesian/run_cobaya_smoke.sh
```

External likes live in `ext_likes.py` (Cobaya cannot `eval` a raw `def` in YAML; use `import_module('ext_likes').fn`).

Convergence targets (full runs):

- Gelman–Rubin \(R-1 < 0.01\)
- Autocorrelation length reported in products
- \(68\%/95\%\) contours for \((H_0,\Omega_b h^2,\Omega_c h^2,\ldots)\) and channel params

The chromatic stub adds derived \(\Delta H_0(\lambda_2,\lambda_1;\beta)\) from Eq. (predictions) as a **derived parameter**, not a second Friedmann equation, until the transfer operator is wired into the likelihood.

---

## Phase D — Official Planck likelihood (native Cobaya)

Uses **Cobaya-native** Planck 2018 pieces (no separate `clik` binary required for the lite/native path):

- `planck_2018_lowl.TT`
- `planck_2018_highl_plik.TT_lite_native`
- `planck_2018_lensing.native`

```bash
cd /mnt/c/Users/robin/Downloads/cromatic2c
chmod +x reproducibility/bayesian/install_phase_d.sh reproducibility/bayesian/run_phase_d.sh

# 1) download CAMB + Planck data into reproducibility/bayesian/packages/  (large)
bash reproducibility/bayesian/install_phase_d.sh

# 2) ΛCDM Planck baseline MCMC
bash reproducibility/bayesian/run_phase_d.sh lcdm

# 3) Planck + chromatic local H0 reading (SH0ES Gaussian on H0_local_eff)
bash reproducibility/bayesian/run_phase_d.sh chromatic
```

| YAML | Role |
|------|------|
| `cobaya_phase_d_planck_lcdm.yaml` | D1 — Planck-only ΛCDM |
| `cobaya_phase_d_planck_chromatic.yaml` | D2 — Planck + \(H_0^{\rm local}=H_0^\star[1+\beta B_{\max}\mathcal{G}_I]\) vs SH0ES |

**Honesty:** D2 is a *diagnostic* that lets \((\beta_{\rm struct},B_{\max})\) absorb the local ladder offset while Planck sees \(H_0^\star\). It is **not** yet a full Pantheon+ colour/channel likelihood nor a PolyChord evidence ratio. Quote cosmology \(\ln B\) only after PolyChord/Dynesty on matched data vectors.

Full `plik.TTTEEE` / `clipy` baseline can replace `TT_lite_native` later for publication-grade chains.

---

## What enters the paper when

| Ready | Paper action |
|-------|----------------|
| Phase A JSON | Quote \(\ln B_{10}\) + Jeffreys label for paired layer only |
| Phase B | Add posterior table for \((\beta,B_{\max})\) |
| Phase C/D | Replace CAMB-bridge illustration note with full likelihood posterior |

Until Phase D Cosmology Bayes factor (PolyChord): keep the manuscript
non-claim on cosmology-level \(B_{01}\). Phase D2 diagnostic posteriors
(Planck + SH0ES Gaussian on \(H_0^{\rm local\,eff}\)) are frozen in
`data/evidence/phase_d_posteriors.json` after
`bash reproducibility/bayesian/run_phase_d.sh chromatic`.
