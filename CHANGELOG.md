# Changelog

## 1.1.0 (2026-12)

- Barrier Mg level lowered by the local field (Poole-Frenkel), one-step
  estimate: `scripts/run_density_pf.py`, `results/density_pf.json`.
- Anneal-series test of Hall mobility against density:
  `scripts/fit_anneal_scaling.py`, `results/anneal_scaling.json` and its figure.
- Fits of the low-temperature rise of samples B and C:
  `scripts/fit_hopping.py`, `results/hopping_fits.json`.
- Patelli et al. supplementary Hall and R(T) tables added to `data/samples.json`.
- Device diagram drawn to scale from the calculated profile of sample E;
  layer labels and figure layout polished.
- `build.py`: position of the AlN layer inside the barrier.

## 1.0.0 (2026-12)

- First release: density solver with measured Mg profiles and field-ionized
  barrier Mg, exact partial-wave transport for charged centres, neutral-Mg and
  roughness rates, conductance budget, Hall analysis, design calculations,
  data with sources, figures.
