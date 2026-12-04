# Changelog

## 1.3.0 (2026-12)

- Further checks (`run_extra_checks.py`): threading dislocations (screened line charge,
  exact partial waves), compensating donors needed in the gas, a phonon bound from the
  printed mobilities of the anneal series, the gap to the second subband, and the
  uneven hole density from the charged centres with the percolation estimate of
  Fogler (2004).
- Closure test (`run_closure.py`): the quantum-limit conductance with twice the SIMS cap
  Mg at the interface, against the data with quantum corrections of 0.5 to 1.
- `gas_profiles.py` also returns the hole subband energies.

## 1.2.0 (2026-12)

- Field-lowered Mg levels solved self-consistently (`build.field_lowered_levels`,
  a hook in `Structure.solve`): `run_density_pf_sc.py`; the band profile of
  Fig. 1 uses it.
- Neutral Mg computed in the thin gas: model fitted to electron-hydrogen phase
  shifts (`fit_neutral_model.py`), exact 2D partial waves (`run_neutral_2d.py`,
  `run_neutral_sigma_E.py`), with the 2D quantum (unitary) limit.
- Alloy disorder in the AlGaN; charged centres with the self-consistent profiles
  (`run_charged_sc.py`); new budget (`run_budget.py`).
- Density dependence of each scatterer for the annealed-wafer stack
  (`run_scaling_p.py`).
- Light/heavy band mixing from the six-band solver (`run_overlap_sixband.py`).
- Shared profiles (`gas_profiles.py`); new figures; two tests.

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
