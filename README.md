# The Cosmic Boundary Singularity Hypothesis

![The Cosmic Boundary Singularity Hypothesis in one picture: the boundary is the light cone of the final singularity; it grows, turns around about 5 billion years ago as dark energy crosses w = −1, and closes to a point when spacetime ends](paper/CBS_explainer.png)

Code, results and paper for **"The Cosmic Boundary Singularity Hypothesis: Dark Energy from the Light Cone of a Future Singularity"** (E. Afram, 2026).

The hypothesis: the universe ends in a singularity; the light cone of that ending, the future event horizon, is the boundary every observer sees; and the energy of this boundary, ρ_b ∝ L^(Δ−2), is the dark energy. For Δ > 2 dark energy crosses w = −1 when the horizon begins to close, and for 2 < Δ < 3 the ending is a sudden singularity of infinite curvature.

The paper is in [`paper/`](paper/). Every number, table and figure in it can be regenerated from the scripts in [`analysis/`](analysis/).

## Repository layout

```
analysis/   fitting code (Python) and the result files it wrote (JSON / JSON lines)
paper/      the paper (PDF and Markdown) and the scripts that build the PDF and its figures
```

## Requirements

Python 3.10 or later with NumPy. The geometry check also needs SymPy, and the PDF build needs PyMuPDF and Google Chrome (headless).

```
pip install -r requirements.txt
```

The analysis was run with Python 3.12, NumPy 2.5 and SymPy 1.13.

## Data

DESI DR2 BAO measurements and the Planck 2018 and Planck + ACT DR6 lensing CMB distance priors are written into [`analysis/cbs_extensions.py`](analysis/cbs_extensions.py) and [`analysis/cbs_tools.py`](analysis/cbs_tools.py). The supernova samples are not redistributed here. Download them from their original releases into `analysis/sn_data/`:

| Sample | Source | Files, saved as |
| --- | --- | --- |
| DES-Dovekie | [des-science/DES-SN5YR](https://github.com/des-science/DES-SN5YR), folder `4_DISTANCES_COVMAT` | `sn_data/desy5/DES-Dovekie_HD.csv`, `sn_data/desy5/STAT+SYS.npz` |
| Pantheon+ | [PantheonPlusSH0ES/DataRelease](https://github.com/PantheonPlusSH0ES/DataRelease), folder `Pantheon+_Data/4_DISTANCES_AND_COVAR` | `Pantheon+SH0ES.dat` → `sn_data/pantheonplus/PantheonPlusSH0ES.dat`; `Pantheon+SH0ES_STAT+SYS.cov` → `sn_data/pantheonplus/PantheonPlusSH0ES_STAT_SYS.cov` |
| Union3 | [rubind/union3_release](https://github.com/rubind/union3_release) | `sn_data/union3/mu_mat_union3_cosmo=2_mu.fits` |

## Reproducing the results

Run every script from inside `analysis/`. Each writes the result file named in the table, which is already included so that the paper can be checked without rerunning anything.

| Paper section | Script | Output |
| --- | --- | --- |
| 2.1 Apparent edge (curvature invariant) | `cbs_geometry.py` | printed |
| 5–6 Model, BAO + CMB likelihood | `cbs_extensions.py` (shared core) | — |
| 5.4, 6.1, 9 Recombination check, prediction ranges, forecast, figure data | `python cbs_extras.py extras.json` | `extras.json` |
| 5.5 Horizon self-consistency, second law | `python cbs_theory.py` | `theory_checks.json` |
| 6.2–6.3 Fits with supernovae, exponent profile | `python cbs_sn.py des main sn_data/desy5 sn_des_main.json` and `... des profile ... sn_des_prof.json` (same for `pp`) | `sn_*_main.json`, `sn_*_prof.json` |
| 6.2 BAO + CMB only | `cbs_profiles.py`, `cbs_profiles2.py` | `cbs_profiles.json` |
| 6.2, 6.7 Union3; Planck + ACT lensing priors | `python cbs_runset.py <des\|pp\|u3> <p18\|pact> out.json` | `run_*.json` |
| 6.4 False-alarm simulations | `python cbs_mocks.py lcdm 3000 10001 mocks_lcdm_ext.jsonl sn_data/desy5 14`, then `python cbs_mocks_summary.py summary.json mocks_lcdm.jsonl mocks_lcdm_ext.jsonl` | `mocks_*.jsonl`, `mocks_summary_3600.json` |
| 6.5 Binned w(z) | `python cbs_wbins.py <des\|pp> out.json` | `wbins_*.json` |
| 6.6 The w₀–wₐ plane | `cbs_track.py`, `cbs_w0wa_grid.py` | `track_des.json`, `w0wa_grid_des.json` |
| 6.7 Robustness | `cbs_split.py`, `cbs_robust.py` | `split_*.json`, `robust_des.json` |
| 6.8 Growth of structure | `python cbs_growth.py` | `growth_des.json` |
| 7 Δ = 2√2 and fixed-exponent fits | `cbs_c1.py`, `cbs_points.py`, `cbs_edge3.py` | `c1_*.json`, `pts_*.json`, `edge_*.json` |

`cbs_tools.py` holds shared helpers; `cbs_model.py` is a standalone version of the area-law model used in early checks. Set `OPENBLAS_NUM_THREADS=1` when running the simulations in parallel. The 3,600 ΛCDM simulations take about five hours on 14 cores.

## Building the paper

From inside `paper/build/`: `python make_figs.py ../../analysis/extras.json` draws the spacetime and w(z) figures as HTML pages, which headless Chrome renders to PNG (`python make_explainer.py ../../analysis/extras.json` does the same for the one-page explainer above, rendered at 1600 × 900 with a device scale factor of 2); `python build_paper.py` turns `../paper.md` into `paper.html` with MathML equations; Chrome prints that to `raw.pdf`; and `python finish_pdf.py` adds page numbers and metadata. Figures 2 and 3 were drawn from `sn_des_prof.json` and `wbins_*.json` as charts in the paper's working document.

## Notes

The CMB data enter through compressed distance priors, not full likelihoods, and the boundary is treated as smooth (no perturbations). A full analysis with a Boltzmann code is the main next step.

The code, simulations, figures and the drafting of the paper were produced with the assistance of Claude (Anthropic), an AI model, under the author's direction.

## Licence

MIT; see [`LICENSE`](LICENSE). If you use this work, please cite the paper (see [`CITATION.cff`](CITATION.cff)).
