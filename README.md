# cromatic2 — Hubble tension as a channel mismatch

Wavelength-dependent vacuum-response closure: the Hubble tension as a **channel mismatch** between CMB-inferred and local distance ladders (paper + scripts + figures).

**DOI:** [10.5281/zenodo.21420473](https://doi.org/10.5281/zenodo.21420473)  
**GitHub:** https://github.com/robinson388/cromatic2  
**Release:** https://github.com/robinson388/cromatic2/releases/tag/v1.0

## Abstract (one line)

Chromatic lensing and wavelength-dependent vacuum response close the \(H_0\) gap as a measurement-channel mismatch rather than a single achromatic constant.

## Repository layout

| Path | Role |
|------|------|
| `main.tex` | Paper source |
| `cromatic2` / `cromatic2c` / `cromatic2d` | Build aliases (bash) |
| `scripts/` | Figure regeneration (`plot_*.py`) |
| `figures/` | PNG figures used by the paper |
| `data/` | Auxiliary tables (e.g. JWST filter \(\lambda_{\mathrm{eff}}\)) |

## Compile

Requires `pdflatex` (TeX Live / MiKTeX) and bash (WSL or Git Bash on Windows).

```bash
cd cromatic2c   # or clone directory
bash cromatic2    # compile only → main.pdf (+ local cromatic2.pdf / cromatic2d.pdf)
bash cromatic2c   # compile + copy cromatic2d.pdf (and cromatic2.pdf) to Downloads/
bash cromatic2d   # same as cromatic2c
```

## Regenerate figures

```bash
python scripts/plot_G_lambda_jwst.py
python scripts/plot_shield_figures.py
```

Outputs land in `figures/`.

## PDF

Build locally with the aliases above, or attach `cromatic2d.pdf` / `main.pdf` under **Releases** / **Downloads** on this GitHub repo after tagging a release. Built PDFs are gitignored so the source tree stays clean.

## Related

- **This paper (canonical):** https://github.com/robinson388/cromatic2
- **Companion chromatic lensing pipeline:** https://github.com/robinson388/chromatic-lensing-pipeline
- **Companion vacuum-response atlas:** https://github.com/robinson388/vacuum-response-atlas
- Frozen GRAVEDAD3 closure scripts also live under local `gravedad3c/reproducibility/` (see reproducibility section in `main.tex`).
