# Mg-capped GaN hole gases at the two-dimensional metal-insulator crossover

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://www.apache.org/licenses/LICENSE-2.0)

This repository holds the code, the inputs and the derived data for a study of
the two-dimensional hole gases that form at p-GaN/AlGaN/GaN interfaces (the
p-channel of GaN complementary electronics). The paper is in preparation and
is not in this repository.

- Repository: https://github.com/Tanvir-Mahmud-Mahim/mg-capped-hole-gas
- Archived on Zenodo: https://doi.org/10.5281/zenodo.24816268 (all versions; this release is version 1.33.0)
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
   barrier by mass spectrometry (SIMS) and the lower Mg that SIMS shows in the
   last 10 nm of the cap. The Mg level in the barrier is lowered by the local
   field (Poole-Frenkel), self-consistently (a damped update of the levels inside
   the Schroedinger-Poisson loop). The computed hole densities are 86 to 104 per
   cent of the measured ones (94 to 106 per cent with the barrier Mg fully
   ionized). The barrier Mg within about 1.5 nm of the interface, where the
   field is weakest, stays neutral;
2. computes the low-temperature conductance limited by each kind of scatterer,
   with the hole and Mg profiles of step 1:
   - ionized Mg and other charged centres: exact partial waves with two-band
     screening;
   - neutral Mg: a hydrogen-like target (singlet well and triplet step fitted to
     accurate electron-hydrogen phase shifts), projected onto the thin gas and
     solved exactly in two dimensions. The strongest Mg atoms reach three
     quarters of the 2D quantum (unitary) limit, and the result is within a factor
     0.6 to 1.3 of Erginsoy's formula;
   - alloy disorder for the holes that reach into the AlGaN;
   - interface roughness;
3. tests, within one annealed wafer, how each scatterer makes the mobility depend
   on density (neutral Mg p^+0.1, alloy p^-1.6, roughness p^-2.2, measured about
   p^-0.3), and fits how the two insulating samples become more resistive on
   cooling;
4. computes what a single-field Hall measurement reports for heavy and light
   holes, with the light/heavy band mixing taken from the six-band solver of the
   companion code.

## 2. Layout

| Path | Content |
|---|---|
| `src/holegas/stack.py` | 1D Schroedinger-Poisson solver with Mg acceptors of finite depth (optional hook for potential-dependent levels) |
| `src/holegas/build.py` | p-GaN/(undoped GaN)/AlGaN/GaN stacks; GaN on AlN; field-lowered Mg levels |
| `src/holegas/materials.py` | coherent AlGaN on GaN, two sets of polarization constants |
| `src/holegas/transport.py` | exact partial-wave cross sections, conductance, Erginsoy rate |
| `src/holegas/prb/` | screening and constants from the companion PRB code |
| `data/samples.json` | every measured value with its source and reading notes |
| `data/zhang2026_fig3b_RT_digitized.json` | low-temperature sheet resistance of B to E read from a published figure (Patelli's curves are in `samples.json`); every fit is rerun from these files |
| `scripts/` | one script per result (see below) |
| `results/` | the derived data written by the scripts |
| `tests/` | checks of the building blocks and stored results; one test redoes the main six-gas fit from `data/` (about 40 s) |

## 3. Reproducing the results

```
pip install -r requirements.txt
python3 -m pytest -q tests
python3 scripts/run_density_all.py        # densities, uniform cap
python3 scripts/run_density_sims.py       # densities with the SIMS cap profile, zero-field and field-ionized barrier Mg
python3 scripts/run_density_fieldion.py   # field-ionized barrier Mg, uniform cap
python3 scripts/run_density_pf.py         # barrier Mg level lowered by the local field (one-step estimate, superseded)
python3 scripts/run_density_pf_sc.py      # the same, self-consistent
python3 scripts/run_density_deeper_mg.py  # the same with the barrier Mg 0.04 eV deeper or shallower (about 2 min)
python3 scripts/check_sampleD_aln.py      # both placements of the AlN layer of sample D
python3 scripts/run_band_profile.py       # band edge and densities of sample E
python3 scripts/run_g_breakdown.py        # exact partial waves for charged centres (slow)
python3 scripts/fit_neutral_model.py      # neutral-Mg model fitted to electron-hydrogen phase shifts
python3 scripts/run_neutral_2d.py         # neutral Mg in the thin gas, exact 2D partial waves (about 10 min)
python3 scripts/run_neutral_sigma_E.py    # one neutral Mg against its height, sample E (Fig. 3b)
python3 scripts/run_charged_sc.py         # charged centres with the self-consistent profiles
python3 scripts/run_budget.py             # conductance budget: charged, neutral, alloy, roughness
python3 scripts/run_scaling_p.py          # how each scatterer depends on density (annealed-wafer stack)
python3 scripts/check_light_pocket.py     # light-hole Fermi energy against the level broadening; Hall ratio
python3 scripts/check_lfc.py              # weaker (Hubbard) screening check
python3 scripts/check_ir_density.py       # roughness and neutral-Mg conductance versus density
python3 scripts/run_hall_ratio.py         # Hall density against the light/heavy mobility ratio
python3 scripts/run_spacer_design.py      # stacks with an undoped spacer and no barrier Mg
python3 scripts/run_iedm_lowT.py          # prediction for the 20 nm spacer stack, 300 to 77 K
python3 scripts/run_thin_spacer.py        # thin undoped layer between cap and barrier
python3 scripts/fit_anneal_scaling.py     # Hall mobility against density in the annealed wafer
python3 scripts/fit_hopping.py            # how samples B and C rise on cooling, 20 to 70 K
python3 scripts/run_extra_checks.py       # dislocations, compensation, phonon bound, second subband, uneven density (about 15 min)
python3 scripts/run_closure.py            # can the Mg reach the data with every allowance granted
python3 scripts/run_strength_scan.py      # strongest neutral Mg against acceptor radius and hole mass (about 10 min)
python3 scripts/run_screened_mg.py        # Mg in the gas as a charge screened by the holes, Friedel sum (about 15 min per sample)
python3 scripts/run_aplus.py              # second hole bound to a neutral Mg (H- analogue), check of the neutral-Mg model
python3 scripts/run_hot_gas.py            # warm gases: thermal average with finite-temperature screening, phonon bound from E (about 40 min per sample)
python3 scripts/run_hot_gas.py --cap-only "Zheng E / Ng" "Patelli 860C" "Zheng D" "Zheng D AlN below"   # colder gases, charges in the gas only
python3 scripts/run_mobility_edge.py      # mobility-edge picture of the insulating rise, (kl)_c fitted to B and C
python3 scripts/run_pid_check.py          # how many Mg-rich pyramidal defects D and E would need
python3 scripts/run_mg_in_aln.py          # sample D with and without its share of the barrier Mg in the 2 nm AlN (about 15 min)
python3 scripts/run_small_bounds.py       # roughness bound at a GaN/AlN interface; spin-relaxation range
python3 scripts/run_closure_vs_edge.py    # closure test against the Drude g of the mobility-edge picture (after run_mobility_edge.py, run_mg_in_aln.py)
python3 scripts/run_scaling_theory.py     # one scaling law R = R_c exp(A T^(-1/(z nu))) fitted to all eight low-temperature curves
python3 scripts/run_microscopic.py        # microscopic model of the six gases above g = 1: interference + dephasing + interaction correction (about 8 min)
python3 scripts/run_friedel_shape.py      # shape of the interaction correction at any T/T_F (thermal smearing of the density ripple, about 6 min)
python3 scripts/run_microscopic_ext.py    # the model with four-loop interference, that shape and phonons; out-of-sample tests; B and C; scaling of model curves (about 15 min)
python3 scripts/run_followups.py          # B and C under every model variant; spin-orbit profile; six-band spin splitting of E; phonon profile; plan for a gated sample (about 40 min; needs kpenvelope and labplan)
python3 scripts/run_flow_check.py         # localization flow of the 2D Anderson model against the interpolation used for B and C (about 4 min; needs hamop)
python3 scripts/run_hole_spin_orbit.py    # hole spin splitting of E with the k-linear term A7 and an AlGaN barrier; own six-band code (about 5 min)
python3 scripts/run_so_dephasing.py       # spin-orbit strength against dephasing rate; gated plan with both free; B and C (about 30 min)
python3 scripts/run_tool_checks.py        # independent checks of hamop and labplan (about 10 min)
python3 scripts/run_spin_flip.py          # spin flips on neutral Mg: computed rate, fits with it, B and C, gated plan (about 40 min; plan needs scipy only)
python3 scripts/run_wal_check.py          # antilocalization of Yamada et al. with the measured mass; dip condition; magnetoconductance up to 14 T (about 1 min)
python3 scripts/run_inplane_check.py      # in-plane and perpendicular field: alignment of the Mg spins stops the spin flips (about 6 min)
python3 scripts/run_full_interaction.py   # interaction correction in its full form (ballistic + diffusive, zna_full.py); one edge for all eight; Hall density (about 1 hour)
python3 scripts/run_bc_robust.py          # B and C with the localization edge alone, no interaction theory (a few minutes)
python3 scripts/run_hall_paths.py         # parallel path that the rise of the Hall density on cooling requires (seconds)
python3 scripts/run_hall_temperature.py   # Hall density at every printed temperature; interaction, light holes, energy-dependent tau (about 10 min)
python3 scripts/run_bracket_checks.py     # crossover function t: the other reading of one printed coefficient; thermal light holes; 2.6 and 1.61 m0 heavy masses (about 1 hour)
python3 scripts/run_mg_clusters.py        # Mg clusters from atom probe: scattering upper bound, the density if their Mg is inactive, and fully charged clusters in the barrier (about 2 min)
python3 scripts/run_hall_cause.py         # Hall rise: density patches, an F that changes with temperature, the two runs of P3, any parallel path, screened charged centres (about 30 min; --paths or --charged alone, seconds)
python3 scripts/run_wang_check.py         # the newest gas (Wang et al. 2026), not used to build the model; hopping bound (a few minutes; --density adds the solver runs)
python3 scripts/run_full_followups.py     # tests of the model repeated with the full form; balance; scaling; gated plan (about 15 min)
python3 scripts/run_full_orbital.py       # orbital magnetoconductance at 9 T with the full-form fits (a few minutes)
python3 scripts/run_graded_interface.py   # Al tailing into the cap (atom probe width): alloy scattering, density, mobility slope, closure (about 10 min)
python3 scripts/run_graded_interface.py --plateau   # Al spread evenly over the first 1-3 nm of the cap (electron-microscopy share): same checks (about 5 min)
python3 scripts/run_graded_interface.py --interlayer   # sample D with its 2 nm 'AlN' as Al0.47Ga0.53N, as atom probe finds for MOCVD interlayers (about 1 min)
python3 scripts/run_hall_spin.py          # Hall rise from aligned Mg spins (1/T fits, bias needed, 9 T bend); dipole scattering of the alloy barrier (seconds)
python3 scripts/run_fine_grid.py          # six-band numbers of E on grids two and four times finer, sparse top-state solver (about 8 min; needs kpenvelope 0.42 or later and scipy)
python3 scripts/make_figures.py           # figures (1000 dpi) into figures/
```

`run_followups.py` and `run_flow_check.py` use three optional packages from
TaN-MM-Org, installed with `pip install` from their repositories:
[kpenvelope](https://github.com/TaN-MM-Org/kpenvelope) 0.38.1 (six-band k.p envelope solver,
https://doi.org/10.5281/zenodo.22015269),
[hamop](https://github.com/TaN-MM-Org/hamop) 0.17.1 (tight-binding transport,
https://doi.org/10.5281/zenodo.22311381) and
[labplan](https://github.com/TaN-MM-Org/labplan) 0.8.0 (measurement planning,
https://doi.org/10.5281/zenodo.22826765). `run_tool_checks.py` and `run_so_dephasing.py` also need
them. `run_fine_grid.py` needs kpenvelope 0.42 or later (its sparse solver for the top states; run
with 0.43.0, with which all tests also pass); no other script needs these packages. `run_hole_spin_orbit.py` needs only numpy; for its bulk check against
the companion PRB code set `GAN2DHG_SRC` to that code's `src` directory.

`scripts/run_sixband_shares.py` and `scripts/run_overlap_sixband.py` (light/heavy
band overlaps) need the six-band solver of the companion PRB code (Zenodo record
above) and are run from that code's directory. `scripts/gas_profiles.py` holds the
profiles used by the transport scripts.

## 4. Main numbers

| Quantity | Value | Script / file |
|---|---|---|
| Crossover sheet conductance | between 1.65 and 1.89 e^2/h (14 to 16 kOhm) | `data/samples.json` |
| Scaling law fitted to all eight R(T) curves: separatrix g_c; exponent product z nu; rms in ln R | 1.50 (1.45 to 1.57); 1.52 (1.35 to 1.70, the lower value with a parallel path for B and C over 10 to 70 K); 0.060 | `run_scaling_theory.py` |
| Microscopic model, six gases above g = 1 (weak localization with spin-orbit coupling, dephasing by hole-hole collisions, Zala-Narozhny-Aleiner interaction term): Fermi-liquid constant F; Rashba alpha; rms in ln R | F = -0.369 (-0.364 to -0.374 over windows, dephasing x0.5 to x2, leave-one-out, T <= 0.35 T_F); alpha = 0.37 to 0.75 meV nm; 0.046 (scaling law 0.048 on the same points); without the interaction term 0.070 | `run_microscopic.py` |
| Model refinements: four-loop interference / Friedel shape at any T/T_F / phonons at their upper bound / all, 10 to 70 K | F = -0.369 / -0.372 to -0.374 / -0.366 / -0.369 (rms 0.051); phonons at most 2.3 per cent of R_sh at 70 K | `run_microscopic_ext.py` |
| Out-of-sample tests: fit above 20 K, predict below; fit on P1-P4, describe D and E | D, E within 6 per cent, P2 within 8 to 18 per cent; F = -0.370, D and E rms 0.065 (own fit 0.065) | `run_microscopic_ext.py` |
| B and C with holes below k l = (k l)_c localized; scaling law fitted to the eight model curves | F = -0.33, (k l)_c = 1.06, rms 0.067; g_c = 1.52, z nu = 1.56 (data 1.50, 1.52); other windows z nu 1.35 to 1.55 | `run_microscopic_ext.py` |
| B and C under every model variant (ripple shape, no phonons, dephasing x0.5 and x2, linear form, T <= 50 K) | F = -0.29 to -0.34 (six gases -0.37) | `run_followups.py` |
| Spin-orbit strength, 10 to 70 K, all refinements: best / one / two standard deviations; temperature where spin relaxation overtakes dephasing | alpha = 1.0 / 0.9 to 1.2 / 0.8 to 1.35 meV nm (F -0.37 to -0.35); 5 to 16 K | `run_followups.py` |
| Spin splitting of the top subband of E from its interface field (six-band k.p, kpenvelope) | 0.177 meV at k_F = 0.868 nm^-1; alpha_SIA = 0.10 meV nm | `run_followups.py` |
| Phonon strength the six curves allow at two standard deviations (8.0 and 4.47 km/s sound) | up to 6 times the bound from E; F stays -0.36 to -0.375 | `run_followups.py` |
| Gated-sample plan (T = 4 to 60 K, densities 0.6 to 1.2 of E, 3 per cent readings) | F to +-0.004, alpha to +-5 per cent; the two pictures reject each other with near certainty; sign change of dR/dT near g = 1.44 to 1.52 at 10 to 40 K | `run_followups.py` |
| Localization flow of the 2D Anderson model (hamop, L = 16 to 64) against the interpolation used for B and C | 21 slopes, g = 0.001 to 2.8, chi^2 per point 1.16 | `run_flow_check.py` |
| Six-band spin splitting of E at k_F with the k-linear term A7 (Rinke 2008: 0.046 eV A) of either sign and an Al0.25Ga0.75N barrier (linear or bowed parameters) | 0.08 to 0.45 meV, alpha = 0.05 to 0.26 meV nm (0.56 meV with A7 = 0.19); light bands alpha = 4.5, 4.7 meV nm; heavy hole no linear term | `run_hole_spin_orbit.py` |
| Own Cartesian six-band code against the PRB code (bulk) and kpenvelope (E) | 2.5e-9 eV; 0.1773 meV in all three | `run_hole_spin_orbit.py` |
| Hall rise from aligned Mg spins (candidate): 1/T term fitted to the Hall densities of P1-P4 up to 80 K; alignment of the neutral-Mg spins (g = 2.07) | rms 0.008 (P3), 0.017 (P4), within scatter (as for other smooth shapes); 0.046 (P1, noisy), 0.023 (P2, levels off below 16 K); 2.3 % aligned at 24 K and 0.8 T; sideways bias needed per aligned spin 0.8 to 7 %; at 4 K and 9 T the spin part falls to 0.59 of its low-field slope | `run_hall_spin.py` |
| Al tailing into the cap at the hole interface (exponential tail, 10-90 % width w; atom probe finds 1 nm at such interfaces, Mazumder et al. 2012), solved self-consistently | w = 1 nm (2 nm): alloy scattering x2.4-4.9 (x2.7-6.6), density -2.3 to +4.2 % (-5.4 to +9.1 %); in P3 mu ~ p^-0.76 (p^-0.56) instead of p^-1.58; with every Mg at the quantum limit and the largest cap Mg SIMS allows, E at 0.68-0.88 of its Drude value, D 0.75-0.97 (AlN below), 0.79-1.06 (on top), no SIMS calibration needed; with the computed Mg strength E, D still 1.9-3.2 times too conductive | `run_graded_interface.py` |
| Al spread evenly over the first 1-3 nm of the cap at a quarter to a third of the barrier Al (electron microscopy of MOCVD caps, Papamichail et al. 2024) | alloy scattering x2.5-6.4, about as much as the 1-2 nm tails, as the Al pushes the holes away; quantum-limit g between the values of the two tails; densities -1 to -9 % | `run_graded_interface.py --plateau` |
| Sample D with its 2 nm AlN layer as Al0.47Ga0.53N (atom probe of MOCVD AlN interlayers, Mazumder et al. 2013), either placement, abrupt or with a 1 nm tail | density within 4 %, quantum-limit g within 5 % of the pure-AlN values | `run_graded_interface.py --interlayer` |
| Dipole scattering from the random alloy of the barrier (Jena et al. 2000), screened, also with weakened screening and the hole sheet 0.3 nm from the interface | at most 3.3 % of the Drude scattering of D, E and P3 | `run_hall_spin.py` |
| Grid and window check of the six-band numbers of E (potential held fixed; 0.1, 0.05, 0.025 nm grids; 20 and 32 nm windows; sparse solver, same as dense to the digits stored) | splitting at k_F 0.1773 to 0.1782 meV (alpha 0.102 to 0.103 meV nm); light-hole share 10.3 to 10.4 % | `run_fine_grid.py` |
| Spin-orbit strength and dephasing rate together, 10 to 70 K (best fits within two deviations) | rate 4 to 8 times the standard estimate, alpha = 1 to 3 meV nm, F = -0.336 to -0.359; alpha <= 0.6 worse at any rate | `run_so_dephasing.py` |
| B and C, and all eight with one F, at the faster dephasing | B, C: F = -0.33 to -0.35; all eight: F = -0.336 to -0.343 (rms 0.054 to 0.062) | `run_so_dephasing.py` |
| Gated-sample plan with F, alpha and the dephasing rate free | F +-0.004, alpha +-4 to 10 per cent, rate +-7 to 15 per cent | `run_so_dephasing.py` |
| hamop against a direct inversion; labplan against hand-made error bars and 300 simulations | 0.06 per cent; 4 per cent, same chi^2 excess (333.1), 300 of 300 rejections | `run_tool_checks.py` |
| Spin flips of holes on neutral Mg (singlet and triplet phase shifts of the neutral-Mg model): sigma_flip/sigma_tr; rate from the computed Mg | 0.15 to 0.25; hbar/tau_s = 0.45 to 0.92 meV (D, E, P3), 0.27 to 0.30 meV (B) | `run_spin_flip.py` |
| Six gases with spin flips (tau/tau_s = r) and the standard collision rate, 10 to 70 K | r = 0.07 to 0.15 (computed bracket 0.04 to 0.25), chi^2 0.108 to 0.116 (0.132 without); F = -0.362 to -0.365; any alpha up to 1.2 meV nm fits | `run_spin_flip.py` |
| B and C, all eight, at r = 0.15 | F = -0.32 (rms 0.073); all eight -0.336 (rms 0.084) | `run_spin_flip.py` |
| Gated plan: spin flips against faster collisions (3 per cent readings) | rejects spin flips if collisions are fast with 0.998, the reverse with 0.13; 1 per cent readings make both near certain | `run_spin_flip.py` |
| Antilocalization of Yamada et al. (B_min = 40 mT) in the same interference form, measured heavy-hole mass 1.9 m0 | B_min = 3.4 to 4.8 B_so; alpha = 0.10 to 0.12 meV nm (0.16 to 0.19 for 1.2 m0), inside the six-band 0.05 to 0.26; their formula reproduces their 0.53 (1.6) | `run_wal_check.py` |
| Antilocalization dip and magnetoconductance of D, E, P3 | dip needs tau/tau_so > 0.55 tau/tau_phi + 2.1 tau/tau_s: none with the fitted spin flips, below 0.005 without; B_tr = 19 to 95 T; at 9 T, 10 K the rise is 0.02 to 0.14 (spin flips), 0.04 to 0.05 (standard rate), below 0.005 (4 to 8 times faster collisions) | `run_wal_check.py` |
| In-plane field: Mg spins aligned (g_perp = 1.99 to 2.01 in films, 0.28 in unstrained crystals; Sunay et al. 2019), rates of Kashuba, Glazman and Fal'ko (2016) | with spin flips g falls at 9 T by 0.02 to 0.06 (10 K), 0.25 to 0.36 (4 K), 0.51 to 0.72 (2 K, extrapolated); without flips under 0.002 (orbital rate 0.002 to 0.004 meV); zero-field form reproduced exactly | `run_inplane_check.py` |
| Perpendicular field at 10 K with Mg alignment (g_par 2.07) | orbital rise and Mg alignment nearly cancel: -0.03 to +0.13 at 9 T for hole g 0 to 4; hole Zeeman on the interaction term up to +0.07 to +0.21 | `run_inplane_check.py` |
| Interaction correction in its full form (Zala, Narozhny and Aleiner 2001, ballistic + logarithm + crossover functions; k T tau/hbar = 0.06 to 0.9 here) | six gases, 10 to 70 K: F = -0.453 +- 0.006 (rms 0.053), -0.397 with t = f, -0.482 with the other reading of one printed coefficient of t (h5 term (1/2 - F/2)(1+F)^2 for (1/2 - 2F)(1+F)^2, which gives the printed small-x limit; rms 0.051; spin flips -0.46 to -0.47); -0.469 with the 2.6 m0 cyclotron mass and -0.447 with the 1.61 m0 photoemission mass; leave-one-out -0.448 to -0.459; T <= 0.30 T_F only -0.30 to -0.41; high-T form -0.36 to -0.38; spin flips -0.39 to -0.44 | `run_full_interaction.py` |
| Tests with the full form | F from P1-P4 alone (-0.46) gives D, E rms 0.073 (own 0.066); predictions below 20 K within 1 to 18 % for five of six variants; g at balance (40 K) 1.45 to 2.3; scaling of model curves g_c 1.46, z nu 1.48 (data 1.50, 1.52); gated plan F +- 0.003 | `run_full_followups.py` |
| B and C without interaction theory (they reach T_F = 51, 74 K) | localization edge alone rms 0.059, 0.049 (20 to 70 K) | `run_bc_robust.py` |
| Newest gas, Wang et al. 2026 (p-GaN-gate stack, not used to build the model) | g = 0.65 at its minimum, rises 1.85 times to 20 K; Hall density 1.5e13 (1.2 to 1.8e13) needs barrier Mg (model 0.3 to 1.5e12 without, 1.1 to 1.5e13 with 1 to 2e19 field-ionized); edge picture (30-90 K) (k l)_c = 0.85 to 0.98, rms 0.03 to 0.04, while the B and C values give a rise of 3.5 to 14.5; edge alone 20-70 K rms 0.027 to 0.037; metallic-gas model rms 0.10 to 0.19; Pardon prediction with this edge 2.4 to 3.4 times by 20 K | `run_wang_check.py` |
| Hopping in a 2e19 cap (Wang et al. etched control, 5.6e7 Ohm at 167 K) | 30 to 130 times too weak for the Hall-rise path of P1-P4 | `run_wang_check.py` |
| Hall density against temperature (P1-P4) | over the 64-80 K mean, scatter 0.7 to 2.4 % at 48-80 K, 1.14, 1.04, 1.09, 1.08 at 24 K (P2 1.13 at 8-16 K); Hall angle 0.003 to 0.006 at 0.8 T; interaction alone needs F = -0.62 to -0.85; thermal light holes 1 to 2 % (r = 2), 3 to 7 % (r = 3.6, 4.5) in the wrong order between pieces; energy-dependent tau of neutral Mg under 1.1 %; P3 table self-inconsistent by up to 7.7 % (F -0.454 with its Hall-run resistance); light holes in the conductance F -0.458 (r = 2), -0.471 (4.5) | `run_hall_temperature.py`, `run_bracket_checks.py` |
| Hall rise, further candidates (P1-P4, B, C) | density patches p_H/<p> = 1 + (k - 1) s^2 (checked against an exact layered gas): for s = 0.2, -0.3 to -1.6 % in P1-P4 (k = g_D/g falls on cooling), +6 and +9 % in B and C (edge picture); F(T) = F70 + b ln(70 K/T) fitted: -0.43 at 70 K, -0.37 at 24 K (rms 0.050 against 0.053), held at -0.62/-0.73/-0.85 at 24 K rms 0.29/0.59/0.74; P3 Hall-run resistance 1.08 times the printed one at 24 K; any parallel path: one that does not grow on cooling cannot raise p_H of P1, P3 and needs 39 and 80 % of the current for P2, P4; one absent at 48 K needs g = 0.03 to 0.15 at 24 K (electrons with their own Hall voltage g < 0.04), far below g = 1 where conduction falls on cooling; screened charged centres (Das Sarma and Hwang 2005) make 0.8 to 5 % of the Drude resistance and change the Hall density between 24 and 48 K (P3) or 20 and 70 K (D, E) by under 0.3 %, against 4 to 18 % measured | `run_hall_cause.py` |
| Mg clusters (atom probe, Lanjani et al. 2026: 1e17 cm^-3, 1-9 nm, 58 % of the Mg) | as scatterers 8 to 40 times short in D and E at the largest cross section their size allows (14 to 130 as hard discs); with 42 % (70 %) of the barrier and interface Mg as single acceptors, 28 to 47 % (59 to 69 %) of the measured densities; fully charged clusters (92 Mg each) raise the barrier scattering at most 53-fold, against 240 to 260 needed for E, 480 to 490 for D (AlN on top) and 2400 to 3100 for P3 (Ishikawa et al. 2026) | `run_mg_clusters.py` |
| Hall density 24 K / 80 K (P1-P4) | measured 1.13, 1.03, 1.10, 1.09; model 0.99 to 1.00; a parallel path with no Hall voltage needs 6.5, 1.8, 4.5, 4.4 % of the current at 24 K, electrons of 1000 cm^2/Vs 0.2 to 0.7 %; F unchanged without it | `run_hall_paths.py` |
| Quantum corrections (Drude g minus measured g), six gases; balance point T*, g* at 40 K | 0.84 to 1.04; T* = 14 to 29 K, g* = 0.98 to 1.64; the model curves give the same separatrix as the data (g_c = 1.53) | `run_microscopic.py` |
| Model density / measured, samples B to E, SIMS cap, field-lowered barrier Mg level (self-consistent) | 0.86 to 1.04 | `run_density_pf_sc.py` |
| The same with the barrier Mg 0.04 eV deeper (Hall on MOCVD p-Al0.25Ga0.75N gives about 0.295 eV, Lanjani thesis 2025) or shallower | densities change by at most 6 % (E 0.82 to 0.90 of the measured value) | `run_density_deeper_mg.py` |
| Same, barrier Mg fully ionized (upper bound) | 0.94 to 1.06 | `run_density_sims.py` |
| Holes within 1.4 nm of the interface (sample E) | 90 per cent; 12 per cent in the barrier | `run_band_profile.py` |
| Strongest neutral Mg / 2D quantum limit (heavy holes) | 0.55 to 0.76 | `run_neutral_2d.py` |
| Thin-gas neutral-Mg rate / Erginsoy (s = 1) | 0.6 to 1.3 | `run_neutral_2d.py` |
| g limited by all identified scatterers | 3.1 to 11 (measured 0.36 to 2.26) | `run_budget.py` |
| Same with every neutral Mg in the gas at the quantum limit | 2.0 to 3.6 | `run_budget.py` |
| Mobility exponent mu ~ p^k: neutral / alloy / roughness / measured | +0.1 / -1.6 / -2.2 / -0.2 to -0.3 | `run_scaling_p.py`, `fit_anneal_scaling.py` |
| Light/heavy mobility, short-range centres with band mixing (Born) | 4.5 to 5.2 | `run_overlap_sixband.py` |
| Dislocations, 1e10 cm^-2, one charge per c | g above 100 (B) to 800 (E) | `run_extra_checks.py` |
| Compensating donors needed in the gas (D, E) | 50 to 70 times the Mg there | `run_extra_checks.py` |
| Phonon share of the resistance at 80 K (upper bound, anneal series) | 9 per cent | `run_extra_checks.py` |
| Gap to the second subband / Fermi energy | 39 to 59 meV / 4 to 13 meV | `run_extra_checks.py` |
| rms density variation from charged centres; density over percolation density | 16 to 50 per cent; 3.4 to 10 | `run_extra_checks.py` |
| Extra quantum-limit centres needed in D, E | 0.9 to 1.3e13 cm^-2 | `run_extra_checks.py` |
| Largest cap Mg at the interface that the SIMS step allows (B, C, D, E, P3) | 1.54, 1.40, 1.13, 1.10, 2 times the reading | `run_closure.py` |
| Quantum-limit g with that cap Mg: D, E (data with corrections of 0.5 to 1) | 2.5 to 3.2, 3.1 (1.55 to 2.0, 2.2 to 2.6): 1.2 to 2.0 times too conductive | `run_closure.py` |
| Adding the 30 per cent SIMS calibration and phonons for D (9 per cent at most) | E and D (AlN below) reach their data; D (AlN on top) 1.2 to 1.5 times too conductive | `run_closure.py` |
| Mg in the gas as a screened charge: strength at the hole centroid; g against the atom picture | 0.84 to 0.97 (0.90 to 1.0 with the Friedel sum rule); within 40 per cent for D, E, P3, about half for B, C | `run_screened_mg.py` |
| Second hole bound to a neutral Mg (model) / H- | 0.0253 / 0.0277 Ha*; 6.1 to 12.1 meV in bulk, 14 to 27 meV at the hole centroid (acceptor radii 0.407 and 0.2896 nm) | `run_aplus.py` |
| Fermi temperature / temperature of the lowest R_sh | B 51 K / 75 to 90 K, C 74 K / 110 K, D 128 K / 60 to 80 K, E 156 K / 20 K | `run_hot_gas.py` |
| Warm gases B, C: ionized barrier Mg g cold to warm; quantum-limit g with every allowance | 17 to 33, 32 to 58; 1.16 and 2.14 (cold 1.14 and 2.10) | `run_hot_gas.py` |
| Phonon share of the lowest R_sh, bounded by the resistance of E | B 1, C 3 per cent; D below the reading error | `run_hot_gas.py` |
| Mobility edge: (kl)_c fitted to B, C; rise to 20 K measured / picture | 1.63, 1.24; B 3.8 / 3.2 to 6.0, C 14 / 19 to 47, D 1.09 / 1.2 to 1.9, E flat / flat | `run_mobility_edge.py` |
| Spacer gas of Pardon et al. (2026), read down to 77 K: g at 77 K; rise predicted by the mobility-edge picture by 40 K / 20 K | 0.50; 1.7 to 2.0 / 5.7 to 12 times | `run_mobility_edge.py` |
| Thermopower of the Pardon et al. gas, 65 to 300 K: with the mobility edge / without / measured | 0.23 to 0.31 (nearly flat) / 0.15 to 0.30 (rises 1.8 times) / 0.3 to 0.4 mV/K (nearly constant) | `run_mobility_edge.py` |
| Lowest g from the Mg over the Drude g of the mobility-edge picture (instead of quantum corrections of 0.51 to 0.95): E; D, AlN below / on top; P3 | 1.27 to 1.41; 1.26 to 1.41 / 1.5 to 1.7; reached | `run_closure_vs_edge.py` |
| D, AlN on top: lowest g with every allowance, AlN without / with its share of the barrier Mg | 2.48 / 2.31 (1.2 to 1.5 / 1.1 to 1.4 times too conductive); AlN below 1.99 / 2.03 | `run_mg_in_aln.py` |
| Roughness-limited g at a GaN/AlN interface at the density of D (if all GaN/AlN scattering were roughness); spin-relaxation time / scattering time | above 280; 3 to 1600 | `run_small_bounds.py` |
| Pyramidal defects D would need / found at 6.7e19 cm^-3 Mg | 0.9 to 2.4e18 / 1.9 to 8.9e16 cm^-3 | `run_pid_check.py` |
| Strongest neutral Mg / quantum limit: radius 0.29 to 0.41 nm, hole mass up to 2.3 times | at most 0.89; the limit needs a radius of about 0.7 nm | `run_strength_scan.py` |
| Sample C, 20 to 70 K | close to activated, T0 = 66 K (5.7 meV) | `fit_hopping.py` |

## 5. Limits

The neutral-Mg target is built on the hydrogen analogy (cross-checked by picturing the Mg in the gas as a charge screened by the holes, `run_screened_mg.py`, which uses linear screening; its Friedel sum is 1.3 to 1.5, 2.6 for C) (two short-range wells
fitted to electron-hydrogen phase shifts) and scaled by an acceptor radius of
0.29 or 0.41 nm; it is projected onto one subband of the gas. The alloy strength
is taken as the AlN/GaN valence-band offset, 0.6 to 0.8 eV. The band mixing of
light and heavy holes is used in the Born approximation. For the annealed wafer
there is no calibrated barrier SIMS, so its barrier Mg is set to give the
measured density and only cap Mg is counted as neutral scatterers. Sheet
resistances read from figures carry about 5 per cent reading error and SIMS
readings about 30 per cent. The identified scatterers leave the conductance of
samples D and E two to three times too high even at the quantum limit. The Mg
does not reach the data of D and E even with quantum corrections of 0.5 to 1 in
units of e^2/h, every neutral Mg at the quantum limit (beyond what a
hydrogen-like Mg can do) and the largest cap Mg the SIMS step allows; they stay
1.2 to 2.0 times too conductive (`run_closure.py`). With the SIMS calibration and phonons also at their edges, E and D with the AlN below are reached and D with the AlN on top stays 1.2 to 1.5 times too conductive (1.1 to 1.4 if its 2 nm AlN, which SIMS cannot resolve, holds its share of the barrier Mg; `run_mg_in_aln.py`). Zhang et al. list every other stack from the top (p-GaN/AlGaN/GaN), so their "Al0.25Ga0.75N (7 nm)/AlN (2 nm)" most likely places the AlN below the AlGaN; both placements are kept. The microscopic model (`run_microscopic.py`) fixes the quantum corrections at 0.84 to 1.04; with them E is reached (0.87 to 0.99 of its Drude g), D with the AlN below comes to 0.99 to 1.17 and D with the AlN on top stays 1.22 to 1.44 times too conductive. That model uses the ballistic interaction term at k_B T tau/hbar = 0.06 to 0.85 and T/T_F up to 0.6, and weak localization at g = 1 to 2.3; `run_microscopic_ext.py` tests both (higher-order weak localization below 5 per cent at g >= 1.6, interaction shape within 7 per cent of linear up to 0.6 T_F) and adds phonons at their upper bound. B and C give F = -0.29 to -0.34 depending on how these warm, partly localized gases are treated, a spread as large as their gap to the six-gas value (-0.37), so the data cannot say whether their interaction is weaker (`run_followups.py`); the flow they rely on matches a direct lattice calculation (`run_flow_check.py`). The phonon strength allowed by the six curves themselves is up to 6 times the bound from E, for either sound speed, and F hardly moves. The resistance curves alone tie the spin-orbit strength to the dephasing rate: with the standard rate alpha = 0.9 to 1.2 meV nm, and the best fits have a rate 4 to 8 times faster with alpha = 1 to 3 meV nm and F = -0.34 to -0.36 (`run_so_dephasing.py`); with that rate B and C give the same F as the six gases. Heavy holes in bulk wurtzite have no k-linear spin splitting; the six-band model with the interface field, A7 and an AlGaN barrier gives 0.08 to 0.45 meV at k_F, below the 1.6 meV or more the fits need without spin flips (`run_hole_spin_orbit.py`). With spin flips on the paramagnetic neutral Mg, at the rate our neutral-Mg model brackets, the six curves fit as well as with faster collisions and need no more spin-orbit coupling than the six-band value (`run_spin_flip.py`); the spin-1/2 picture of the hole and of the bound hole makes that rate good to about a factor of two. Read with the measured heavy-hole mass and the conductance minimum placed by the same interference theory, the antilocalization of Yamada et al. gives 0.10 to 0.12 meV nm, inside the six-band range (`run_wal_check.py`); their printed Hall values put their samples at g = 0.65 and 0.09, so this is an order-of-magnitude reading. The full interference correction is removed only near B_tr = 19 to 95 T, so the earlier statement that a few tesla would remove it was wrong; a perpendicular field also aligns the Mg spins (which lowers g) and splits the hole spins (which can raise it through the interaction term), so it mixes effects; a field in the plane, which barely bends the orbits in a 1.8 nm gas and hardly splits heavy-hole spins, isolates the spin flips: with them g falls by 0.02 to 0.06 at 9 T and 10 K and by 0.25 to 0.36 at 4 K, without them by under 0.002 (`run_inplane_check.py`). The interaction term was first used in its ballistic form only, although k T tau/hbar is 0.06 to 0.9 here; with the full form of Zala, Narozhny and Aleiner (`run_full_interaction.py`) F becomes -0.45 (-0.48 with the other reading of t and -0.40 with t = f: the printed integral for t and its printed small-x limit disagree in the linear term, and reading one coefficient of h5, Eq. (3.41f), as (1/2 - F/2)(1+F)^2 instead of (1/2 - 2F)(1+F)^2 removes all of it; the printed integral is kept because its t falls steadily with x like f, while the other reading rises above 1 and turns negative for positive F, `run_bracket_checks.py`), the curves change by under 5 per cent, the Drude g rises (E 2.7 to 2.9, D 2.0 to 2.2) and the closure improves (E 0.85 to 0.89, D with the AlN below 0.92 to 0.99). No controlled theory of the interaction correction exists for g < 1 near T_F; B and C do not need one, as the localization edge alone describes them (`run_bc_robust.py`). The Hall densities rise on cooling (3 to 13 per cent in P1 to P4 from 80 to 24 K), which the model does not give; a minor parallel path (hopping, or a trace of fast electrons) is needed and is not in the model (`run_hall_paths.py`). Over the full printed temperature range (`run_hall_temperature.py`) the rise starts below about 40 K and differs between pieces of the same density (P1 14 %, P2 4 % at 24 K); the interaction alone would need F = -0.62 to -0.85, thermal light holes give the wrong order between pieces, and an energy-dependent collision time gives under 1.1 %, density patches lower the Hall density of a metallic gas on cooling (p_H/<p> = 1 + (k - 1) s^2 with k = d ln g / d ln p, which falls on cooling there) but raise it in the insulating B and C, and an F that changes with temperature is rejected by the resistance curves (rms 0.29 to 0.74 if it reaches the values the Hall rise needs, `run_hall_cause.py`), so the cause stays open for P1-P4; the two runs of P3 differ by 7.7 % at 24 K, about as much as its Hall density rises; a Hall rise beyond theory is also seen in dilute GaAs hole gases (Gao et al., Phys. Rev. Lett. 93, 256402 (2004)). Hall against field up to several tesla would separate a parallel path from the rest. For the missing scattering, a candidate that atom probe of these caps could check is Al reaching about 1 nm into the cap, as found at interfaces with negative polarization charge; with every Mg at the quantum limit it brings E and D to their data (`run_graded_interface.py`). A candidate not in the model is the spins of the neutral Mg: the Hall field aligns them (2.3 % at 24 K and 0.8 T), and skew scattering by aligned spins would add a Hall part growing as 1/T; that shape fits P3 and P4 within their scatter but not P1 (rms 0.046 against a scatter of 0.023) or P2 below 16 K, needs a sideways bias of 0.8 to 7 % per aligned spin, which is not computed, and would make the Hall voltage bend near 4 K and 9 T (`run_hall_spin.py`). Hopping in the cap is now ruled out for P1-P4: the etched control of Wang et al. (Appl. Phys. Lett. 129, 063306 (2026)), 50 nm p-GaN with the same 2e19 Mg, still freezes out at 167 K with 5.6e7 Ohm, 30 to 130 times above what the path needs (`run_wang_check.py`); the bound does not reach the 3 to 5e19 caps of B-D. The newest gas of that paper, not used to build the model, needs barrier Mg, sits on the insulating side and rises as the edge picture predicts with (k l)_c = 0.85 to 0.98, so the B and C values (1.24, 1.63) are upper values. The percolation density uses the classical estimate of
Fogler (2004). Sample C lies outside the range where a sum of independent
scattering rates applies. The anneal-series
test uses four points over a factor of 1.4 in density. The scaling law is fitted to curves from five wafers (not one gated sample), each over a factor of 3 to 4 in temperature (20 to 70 K for B to E, up to 56 K for P1 to P4); below 20 K the rise of B and C levels off, as a parallel defect-band path would cause. The mobility-edge picture leaves out
hopping below the edge and has one order-one constant; it is a sketch of the
insulating side, for which no controlled theory exists. The warm runs for D, E and P3 treat only the charged
centres inside the gas (their ionized barrier Mg gives g of 54 or more), and the
thermal average returns the quantum-limit g within 10 per cent.

## 6. Citation and licence

See `CITATION.cff`. Code and derived data are released under the Apache
License 2.0.
