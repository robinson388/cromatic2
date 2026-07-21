# Bayesian analysis roadmap — cromatic2

**Status:** engineering programme (not claimed in the manuscript).  
**Goal:** quantitative model comparison of achromatic \(\Lambda\)CDM vs channel-mismatch template, with official Planck likelihood + Pantheon+/ladder layers.

Jeffreys scale (for reporting \(\ln B_{01}\), model 0 = chromatic, 1 = \(\Lambda\)CDM or vice versa — **fix the convention in every table**):

| \(\ln B\) | Interpretation |
|-----------|----------------|
| \(> 1.0\) | weak |
| \(> 2.3\) | moderate |
| \(> 5.0\) | strong / decisive (\(\sim 150:1\)) |

---

## Pillar 1 — Bayes factor \(B_{01}\) / \(K\)

**Definition**
\[
B_{01} = \frac{Z_0}{Z_1},\qquad
Z_i = \int \mathcal{L}_i(\theta)\,\pi_i(\theta)\,d\theta.
\]

**Tools:** nested sampling — `dynesty` (start) or `PolyChord` / `Nautilus` (production).  
**Deliverable:** `data/evidence/bayes/B01_summary.json` with \(Z_0\), \(Z_1\), \(\ln B_{01}\), prior volume, live points, seed.

**Minimum viable comparison (Phase A — weeks, not months)**  
Compare on the **paired Pantheon+ layer only** (133 pairs), two models:

| Model | Likelihood | Free params |
|-------|------------|-------------|
| \(M_1\) achromatic | \(\Delta\mu \sim \mathcal{N}(0,\sigma)\) independent of \(\Delta\lambda\) | noise scale |
| \(M_0\) chromatic | \(\Delta\mu = s\Delta\lambda + \varepsilon\) with \(s\) tied to frozen \(\mathcal{G}\) or free \(s\) | \(s\) or \(\beta_{\rm eff}\), noise |

Do **not** start with full Planck+SH0ES nested sampling.

---

## Pillar 2 — Marginal evidence \(Z\)

**What \(Z\) buys:** Occam penalty for extra constitutive parameters \((\beta,B_{\max},\lambda_0,\ldots)\).

**Prior protocol (freeze before sampling)**
- \(H_0^\star\): Planck-informed or flat in \([60,75]\) — pick one and never change mid-run.
- \(B_{\max}\): informative from chromatic contrast \(\eta\langle\Delta C\rangle\) ± width, **or** flat in \([0,0.15]\) for a robustness run.
- \(\lambda_0\): fix \(814\,\mathrm{nm}\) in baseline; free only in a labelled variant.
- \(\beta_{\rm struct}\): flat \([0,4]\) or log-flat; \(\beta_{\rm global}\): flat \([0,0.3]\).
- Activation thresholds: **fixed** in Phase A/B (effective); free only in Phase D.

**Deliverable:** evidence table with and without informative \(B_{\max}\) prior (shows whether \(0.0767\) is data-driven or prior-driven).

---

## Pillar 3 — Full MCMC chains

**Tools:** `Cobaya` (cosmology + Planck) and/or `emcee` (paired-layer / toy).  
**Diagnostics (mandatory before quoting posteriors)**
- Gelman–Rubin: \(R-1 < 0.01\) (all sampled params).
- Autocorrelation time \(\tau\); effective sample size \(N_{\rm eff} = N/\tau > 1000\) per param.
- Trace plots + \(\hat R\) in `data/evidence/bayes/mcmc_diagnostics.json`.

**Plots:** 1σ/2σ contours for \((H_0^\star,\beta_{\rm struct},B_{\max})\) and derived \(\Delta H_0(\lambda_i,\lambda_j)\).

**Starter layout**
```
reproducibility/bayes/
  README.md                 (this file’s companion)
  BAYESIAN_ROADMAP.md       (you are here)
  phaseA_paired_dynesty.py  (Pillar 1–2 on Pantheon pairs)
  cobaya_phaseC.yaml        (stub for Planck+template)
  priors_phaseA.json        (frozen prior dictionary)
```

---

## Pillar 4 — Official Planck likelihood reanalysis

**Stack**
1. CAMB / CLASS theory with **split bridge**: \(\theta_\ast\) fixed, early physics Planck-like.
2. Official likelihood: `clik` or `candl` (`plik` / `CamSpec` — name the exact release).
3. Optional: Pantheon+ (full or paired) + SH0ES Cepheid likelihood as separate runs.

**Science question**  
Does adding the chromatic transfer \(\mathcal{T}(\lambda,\beta)\) on the **ladder** (not moving \(\theta_\ast\)) reduce the Planck–SH0ES tension metric while keeping Planck \(\chi^2\) acceptable?

**Not acceptable as “done”**
- Figure-only \(10^{-5}\) residuals without `.yaml` / chains / likelihood name.
- Claiming \(\ln B\) without nested-sampling `Z` files.

---

## Phased schedule

| Phase | Scope | Success criterion |
|-------|--------|-------------------|
| **A** | Dynesty on paired \(\Delta\mu\)–\(\Delta\lambda\) | \(\ln B_{01}\) + Jeffreys label; Type-I calibration matches ~5% |
| **B** | emcee/Cobaya on template params + host \(\beta\) | \(R-1<0.01\); contours for \(\beta_{\rm struct}\) vs 1.74 |
| **C** | Cobaya + Planck lite → full plik | Public `.yaml`, chains, \(\Delta\chi^2_{\rm plik}\) vs rigid high-\(H_0\) |
| **D** | Nested sampling cosmology-level \(Z\) | \(\ln B\) chromatic vs \(\Lambda\)CDM with declared priors |

---

## Commands (Phase A — implement next)

```bash
cd /mnt/c/Users/robin/Downloads/cromatic2c
python3 -m pip install dynesty scipy numpy --user
# when phaseA_paired_dynesty.py exists:
python3 -u reproducibility/bayes/phaseA_paired_dynesty.py
# writes data/evidence/bayes/phaseA_B01.json
```

## Paper policy

Until Phase A JSON exists: manuscript **non-claims** only (no \(\ln B\) in abstract).  
When Phase A lands: one table + Zenodo file; still no “tension resolved by Bayes.”
