# Mg-capped GaN hole gases at the two-dimensional metal-insulator crossover

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://www.apache.org/licenses/LICENSE-2.0)

This repository holds the code, the inputs and the derived data for a study of
the two-dimensional hole gases that form at p-GaN/AlGaN/GaN interfaces (the
p-channel of GaN complementary electronics). The paper is in preparation and
is not in this repository.

- Repository: https://github.com/Tanvir-Mahmud-Mahim/mg-capped-hole-gas
- Archived on Zenodo: https://doi.org/10.5281/zenodo.24816268 (all versions; this release is version 1.1.0)
- Companion work (the GaN/AlN hole gas): T. M. Mahim, A. S. M. Mohsin and
  M. M. Rahman, Phys. Rev. B 114, L291304 (2026), https://doi.org/10.1103/zn44-nmx8;
  code at https://doi.org/10.5281/zenodo.21791358

No experiment was done for this work. Every experimental number is a published
value, listed with its source and how it was read in `data/samples.json`.

## 1. The idea in one minute

When a Mg-doped GaN cap is grown on an AlGaN barrier, holes gather in the cap
right at the interface. On cooling, some of these hole gases become more
resistive and others less. Collecting the published sheet resistances shows
that all of them sit close to the quantum of resistance h/e^2 (25.8 kOhm), and
that the sign of the low-temperature change follows the sheet conductance
g = (h/e^2)/R_sh: gases with g up to 1.65 rise or stay flat, gases from 1.89 up
fall. The crossover therefore sits near 14 to 16 kOhm.

The code here

1. solves the Schroedinger and Poisson equations across each stack, with Mg as
   an acceptor of finite depth, compensating donors, the Mg measured in the
   barrier by mass spectrometry (SIMS), the lower Mg that SIMS shows in the last
   10 nm of the cap, and the barrier Mg ionized by the barrier field, either
   fully (an upper bound) or with the Mg level lowered by the local field
   (Poole-Frenkel, a one-step estimate). With the measured profiles the
   computed hole densities are 82 to 104 per cent of the measured ones with the
   field-lowered level and 94 to 106 per cent with full ionization;
2. computes the low-temperature conductance limited by each kind of scatterer:
   ionized Mg in the barrier and charged centres in the gas (exact partial
   waves with two-band screening), neutral Mg in the gas (Erginsoy) and
   interface roughness;
3. computes what a single-field Hall measurement reports for a gas with heavy
   and light holes;
4. tests, within one annealed wafer, whether the leftover scattering behaves
   like neutral centres (mobility independent of density) or like interface
   roughness (mobility falling as p^-2.2), and fits how the two insulating
   samples become more resistive on cooling.

## 2. Layout

| Path | Content |
|---|---|
| `src/holegas/stack.py` | 1D Schroedinger-Poisson solver with Mg acceptors of finite depth |
| `src/holegas/build.py` | p-GaN/(undoped GaN)/AlGaN/GaN stacks; GaN on AlN |
| `src/holegas/materials.py` | coherent AlGaN on GaN, two sets of polarization constants |
| `src/holegas/transport.py` | exact partial-wave cross sections, conductance, Erginsoy rate |
| `src/holegas/prb/` | screening and constants from the companion PRB code |
| `data/samples.json` | every measured value with its source and reading notes |
| `data/zhang2026_fig3b_RT_digitized.json` | low-temperature sheet resistance read from a published figure |
| `scripts/` | one script per result (see below) |
| `results/` | the derived data written by the scripts |
| `tests/` | quick checks |

## 3. Reproducing the results

```
pip install -r requirements.txt
python3 -m pytest -q tests
python3 scripts/run_density_all.py        # densities, uniform cap
python3 scripts/run_density_sims.py       # densities with the SIMS cap profile, zero-field and field-ionized barrier Mg
python3 scripts/run_density_fieldion.py   # field-ionized barrier Mg, uniform cap
python3 scripts/run_density_pf.py         # barrier Mg level lowered by the local field (one-step estimate)
python3 scripts/check_sampleD_aln.py      # both placements of the AlN layer of sample D
python3 scripts/run_band_profile.py       # band edge and densities of sample E
python3 scripts/run_g_breakdown.py        # exact partial waves for charged centres (slow)
python3 scripts/run_budget.py             # conductance budget with the measured interface Mg
python3 scripts/check_lfc.py              # weaker (Hubbard) screening check
python3 scripts/check_ir_density.py       # roughness and neutral-Mg conductance versus density
python3 scripts/run_hall_ratio.py         # Hall density against the light/heavy mobility ratio
python3 scripts/run_spacer_design.py      # stacks with an undoped spacer and no barrier Mg
python3 scripts/run_iedm_lowT.py          # prediction for the 20 nm spacer stack, 300 to 77 K
python3 scripts/run_thin_spacer.py        # thin undoped layer between cap and barrier
python3 scripts/fit_anneal_scaling.py     # Hall mobility against density in the annealed wafer
python3 scripts/fit_hopping.py            # how samples B and C rise on cooling, 20 to 70 K
python3 scripts/make_figures.py           # figures (1000 dpi) into figures/
```

`scripts/run_sixband_shares.py` needs the six-band solver of the companion PRB
code (Zenodo record above) and is run from that code's directory.

## 4. Main numbers

| Quantity | Value | Script / file |
|---|---|---|
| Crossover sheet conductance | between 1.65 and 1.89 e^2/h (14 to 16 kOhm) | `data/samples.json` |
| Model density / measured, samples B to E, SIMS cap, field-lowered barrier Mg level | 0.82 to 1.04 | `run_density_pf.py` |
| Same, barrier Mg fully ionized (upper bound) | 0.94 to 1.06 | `run_density_sims.py` |
| Holes within 1.3 nm of the interface (sample E) | 90 per cent; centroid 0.67 nm | `run_band_profile.py` |
| g limited by ionized barrier Mg alone | 16 to 39 | `run_budget.py` |
| g limited by all identified scatterers | 1.1 to 6.7 (measured 0.36 to 2.26) | `run_budget.py` |
| Single-field Hall density / true density | 0.93 to 1.00 | `run_hall_ratio.py`, `run_budget.py` |
| Annealed wafer, Hall mobility against density, mu ~ p^k | k = -0.23 +/- 0.37 (24 K), -0.30 +/- 0.15 (80 K); roughness alone gives -2.2 | `fit_anneal_scaling.py` |
| Sample C, 20 to 70 K | close to activated, T0 = 66 K (5.7 meV) | `fit_hopping.py` |

## 5. Limits

The Erginsoy rate for neutral Mg is a three-dimensional result applied to a
gas 1.2 to 1.9 nm thick; its size is taken uncertain by a factor of 1 to 4.
Sheet resistances read from figures carry about 5 per cent reading error and
SIMS readings about 30 per cent. The insulating samples lie outside the range
where a sum of independent scattering rates applies. The field-lowered Mg level
is a one-step estimate, because a fully self-consistent loop with
field-dependent levels oscillates in this solver. The anneal-series test uses
four points over a factor of 1.4 in density, and the anneals may change more
than the density.

## 6. Citation and licence

See `CITATION.cff`. Code and derived data are released under the Apache
License 2.0.
