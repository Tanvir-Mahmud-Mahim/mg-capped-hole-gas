# Mg-capped GaN hole gases at the two-dimensional metal-insulator crossover

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://www.apache.org/licenses/LICENSE-2.0)

This repository holds the code, the inputs and the derived data for a study of
the two-dimensional hole gases that form at p-GaN/AlGaN/GaN interfaces (the
p-channel of GaN complementary electronics). The paper is in preparation and
is not in this repository.

- Repository: https://github.com/Tanvir-Mahmud-Mahim/mg-capped-hole-gas
- Archived on Zenodo: https://doi.org/10.5281/zenodo.24816268 (all versions; this release is version 2.1.0)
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
g = (h/e^2)/R_sh: gases with g up to 1.69 rise or stay flat, gases from 1.89 up
fall. The crossover therefore sits near 14 to 16 kOhm.

The code here

1. solves the Schroedinger and Poisson equations across each stack, with Mg as
   an acceptor of finite depth, compensating donors, the Mg measured in the
   barrier by mass spectrometry (SIMS) and the lower Mg that SIMS shows in the
   last 10 nm of the cap. The Mg level in the barrier is lowered by the local
   field (Poole-Frenkel), self-consistently (a damped update of the levels inside
   the Schroedinger-Poisson loop). If all Mg is active, the computed hole densities are 86 to 104 per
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

**Correction in version 1.38.0.** Earlier versions read samples B to E every 5 K from 10 K up. The figure has
markers only at 20, 40, 60 K and so on for B and D, and the measurement starts at 20 K; the readings between
markers followed connecting lines and marker edges and were not data. All fits now use the plotted markers
only, and each fit is compared with a flat line. The model of the six gases above g = 1 fits better than
before (rms 0.026 against 0.053) but is not a full description, as the table in section 4 shows.

## 2. Layout

| Path | Content |
|---|---|
| `src/holegas/stack.py` | 1D Schroedinger-Poisson solver with Mg acceptors of finite depth (optional hook for potential-dependent levels) |
| `src/holegas/build.py` | p-GaN/(undoped GaN)/AlGaN/GaN stacks; GaN on AlN; field-lowered Mg levels |
| `src/holegas/materials.py` | coherent AlGaN on GaN, two sets of polarization constants |
| `src/holegas/transport.py` | exact partial-wave cross sections, conductance, Erginsoy rate |
| `src/holegas/prb/` | screening and constants from the companion PRB code |
| `data/samples.json` | every measured value with its source and reading notes |
| `data/zhang2026_fig3b_RT_digitized.json` | low-temperature sheet resistance of B to E, the plotted markers of a published figure (`scripts/read_zhang_fig3b.py`) (Patelli's curves are in `samples.json`); every fit is rerun from these files |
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
python3 scripts/run_hall_near_mg.py       # Hall density on cooling with and without Mg close to the holes; GaN/AlN gas on bulk AlN (seconds)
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
python3 scripts/run_full_interaction.py   # interaction correction in its full form (ballistic + diffusive, zna_full.py); Hall density (about 15 min)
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
python3 scripts/run_flat_line_test.py     # the theory against a flat line per gas, interference alone and interaction alone; Hall density against mobility (about 5 min)
python3 scripts/run_closure_drude.py      # lowest g of the known centres over the Drude g (seconds; after run_flat_line_test.py)
python3 scripts/run_hall_patches.py       # Hall density against temperature: uneven density with one energy edge (B, C, D), the parallel path against sample A, spread needed above g = 1 (about 40 min; --metals, one minute)
python3 scripts/run_hall_followups.py     # hopping below the edge, stuck holes not counted, what sets the local density, gases above g = 1 (about 30 min)
python3 scripts/run_uneven_all.py          # one uneven density for the resistance and the Hall density of the six gases above g = 1 (about 40 min; then with 'tests', 3 min)
python3 scripts/run_quantum_uneven.py density 6     # self-consistent quantum density above random ions, against the linear response (about 40 min)
python3 scripts/run_quantum_uneven.py scatter 12    # g of the charged centres alone from exact states (about 1 h); then 'scatter 12 100 B,C' for 100 K (15 min); both again with 'thick' and with 'thick pair' at the end (repulsion from quantum Monte Carlo data with the thickness of the gas; used in the papers)
python3 scripts/run_quantum_uneven.py hall B 60 100 # Hall density of independent holes above random ions (about 30 min); also C 70 100
python3 scripts/run_budget_xc.py          # what slows the holes, counted with holes that keep apart and one rate for all holes; steps at the interface (about 10 min)
python3 scripts/run_steps.py corrugated   # steps at the interface with the fixed polarization charge that moves with them; checks on a rippled grid and against a published electron gas (about 15 min)
python3 scripts/run_spin_limit.py          # spins of the neutral Mg that flip those of the holes, fitted to all data from 4 K up; where the best gases should stop improving (about 40 min; then with 'alone', 10 min)
python3 scripts/run_aplus_gas.py          # second hole on a neutral Mg inside the gas: energy, share of caught holes (about 1 h); then with 'hall', Hall density with caught holes (45 min)
python3 scripts/run_spin_sheets.py C 70 8  # (also B 60 8 and P3 73 6; used in the papers: 6 sheets with '100,40,20,12 0 thick' and '.. thick pair') holes that repel each other above random Mg, spin-up and spin-down settled separately: conductance and Hall density (about 1 h)
python3 scripts/run_extra_donors.py            # the 'holes keep apart' term from STLS theory; test on published GaN/AlN gases (about 3 min)
python3 scripts/run_neutral_test.py            # is the scatterer that growth adds charged or neutral? (about 30 min)
python3 scripts/run_al_mixing.py               # Al mixed into the GaN next to the holes (about 20 min)
python3 scripts/run_warm_share.py              # gases far from the Mg: thermal share of the resistance, what is left for defects (seconds)
python3 scripts/run_measured_al.py             # the Al profile measured in X2, and the scattering it causes in X2 to X5 (about 15 min)
python3 scripts/run_exchange.py                # older version of the next script, exchange too weak on small sheets (about 3 h)
python3 scripts/run_exact_sheets.py C:93:6:12 B:25:6:12 "D, AlN below:155:6:12" E:180:6:12 C:93:7:6 C:-1:6:1 B:-1:6:1   # which state is real: four holes solved exactly (about 1.5 h)
python3 scripts/run_exchange_hall.py C:130:stopped:18:12   # Hall density of the stuck state (about 10 min)
python3 scripts/run_clean_heat.py             # scattering that heat adds to clean gases, and what is left of the Mg-capped ones without it (about 25 min; run_flat_line_test.py and run_budget_xc.py use it)
python3 scripts/run_heat_law.py               # superseded by run_clean_heat.py for gases of low density (about 20 min)
python3 scripts/run_heat_origin.py            # superseded in part: where the older heat law may come from, gas by gas, metal films, theory, frozen strained lattice (about 15 min)
python3 scripts/run_uneven_disorder.py        # uneven scattering on top of uneven density in B and C (about 15 min)
python3 scripts/run_six_holes.py C:93:12:4 B:25:12:3   # exact sheets with four and six holes (about 40 min)
python3 scripts/run_heat_part.py              # superseded by run_heat_law.py; kept for the check of the table of P3 (about 10 min)
python3 scripts/run_al_room.py                # how much Al B and P1 allow (about 5 min)
python3 scripts/run_screened_exchange.py "C:130:stopped:0.5:24:6"   # what may stop the holes: both states with calculated exchange; jobs as in results/screened_exchange.json, "energies" for the energies (about 3 h in all)
python3 scripts/run_uneven_barrier.py          # uneven Al in the barrier (about 2 min)
python3 scripts/run_dislocations.py            # charged dislocations; all known causes taken at their strongest (seconds)
python3 scripts/run_donor_limit.py             # donors that do not fall with the Mg near the holes, and the most donors that the measured hole number allows (about 1 h)
python3 scripts/run_thickness.py          # how much the thickness of the gas reduces exchange and correlation (about 5 min)
python3 scripts/run_together.py 8 thick     # (and '8 pair', and '8 thick B,C 100') all known centres at once against adding their rates (about 40 min)
python3 scripts/run_phase_breaking.py main 4 # (and 'main 4 pair', 'size 4') conductance of C against the rate of phase loss (about 40 min each)
python3 scripts/run_missing_count.py        # fewest small centres that could fill the gap in C, D and E
python3 scripts/run_spacer_series.py        # five gases with 0 to 15 nm of undoped GaN (T. Zhang et al. 2025), and those of Shao and Pardon (about 1 h)
python3 scripts/run_turning_predict.py      # turning point calculated from the other curves of the same material; B and C with the cooling slope of MoSe2 holes, ReS2 and WSe2 (about 1 min)
python3 scripts/run_warm_gas.py              # is the loss in the cold only the warming of the holes, and is it a logarithm (rates about 15 min, the rest under 1 min)
python3 scripts/run_new_platforms.py         # two more published gases as an outside test; how strongly heat acts in 28 gases (density 15 min, the rest under 1 min)
python3 scripts/run_spin_link.py             # older fit with a free link between spin and motion (2.1.0), replaced by the next three
python3 scripts/run_spin_mixing.py           # how much of its spin a hole loses per collision, six-band states, check against Golub and Pedersen 2002 (about 5 min)
python3 scripts/run_spin_theory.py           # theory of the loss with these spin rates, nothing fitted for the spin (about 1 min)
python3 scripts/run_spin_tests.py            # variations, clean gases, density, turning points, test in a field (about 15 min)
python3 scripts/run_repulsion_law.py         # repulsion weakened at low conductance as measured in InGaAs hole gases; does F grow on cooling (about 3 min)
python3 scripts/run_data_checks.py           # is all Mg active, and how far may the Hall counts be wrong (about 8 min)
python3 scripts/run_threshold.py             # gate voltage at which the hole channel switches off, against Mg under the gate and etch depth (about 1 h)
python3 scripts/run_field_repulsion.py       # what a magnetic field does to holes that repulsion locks in place (about 1 h)
python3 scripts/run_field_test.py            # does interference stop the holes where g is below 1: a magnetic field should then help them (about 25 min)
python3 scripts/run_clean_loss.py            # do clean gases lose conductance in the cold too, and does the same theory fit them (about 15 min)
python3 scripts/run_common_loss.py           # is the loss in the cold the same in all gases, and what theory expects (about 20 min)
python3 scripts/run_turning.py              # does theory give the temperature at which a gas conducts best? the same in gated samples of MoS2, MoSe2, WSe2, ReS2 and WS2 (under 1 min)
python3 scripts/run_turn_law.py              # why a gas turns near 65 K / g: powers of g and of the number of holes, from the balance and measured (seconds)
python3 scripts/run_etched_gate.py            # an etched GaN p-channel against the limit that heat sets (seconds)
python3 scripts/run_cold_logic.py             # L, a Mg-capped gas measured down to 2 K that takes no part in the fits (seconds)
python3 scripts/run_warm_holes.py             # how warm the holes of L get, from the heat part (seconds)
python3 scripts/run_spin_two_levels.py        # spin turning with the light level (2 min)
python3 scripts/run_spin_two_fit.py           # what it does to the fits (5 min)
python3 scripts/run_two_level_repulsion.py    # test: the repulsion with two levels, as in silicon (5 min)
python3 scripts/run_spin_splitting.py         # test: a stronger spin splitting, as reported for other GaN hole gases (5 min)
python3 scripts/run_phase_loss.py             # test: a faster loss of phase, and spins of Mg that flip (8 min)
python3 scripts/run_spin_all_ways.py          # test: the same loss of spin in all directions (10 min)
python3 scripts/run_al_common.py              # would one and the same spread of Al fit all wafers (about 15 min)
python3 scripts/run_new_gases.py              # Y1 and Y2, two Mg-capped gases that take no part in the fits, as a test of the heat part, the loss and the theory (seconds)
python3 scripts/run_phonons.py              # what the published strength of the lattice vibrations changes (about 20 min)
python3 scripts/run_mg_level.py           # density with a Mg level that depends on the doping (about 3 min)
python3 scripts/run_ion_spread.py         # how uneven single random Mg ions make the gas, with the hole profile and the repulsion between the holes (about 5 min)
python3 scripts/run_ion_maps.py           # maps of B and C above random Mg ions, nothing fitted to the unevenness; groups for comparison (about 25 min)
python3 scripts/run_uneven_predicted.py   # the six gases above g = 1 with the calculated unevenness (about 25 min)
python3 scripts/run_grouped_mg.py          # Mg ions in groups: spread of the density, dislocations (10 min; with 'scatter', the scattering by groups, 5 min)
python3 scripts/run_grouped_maps.py        # density maps from randomly placed groups, fitted to B and C, one depth and holes that mirror the ions; superseded by run_ion_maps.py (about 15 min)
python3 scripts/run_hall_quantum.py 4.5 100   # exact Hall density of a strongly disordered sheet (one case about 12 min; also 3.5, 5.5 and --clean)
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
| Scaling law fitted to all eight R(T) curves (41 plotted or printed points): separatrix g_c; exponent product z nu; rms in ln R | 1.56 (1.50 to 1.58); 1.54 (1.48 to 1.61); 0.025. Carried by B and C; the flat curves near the crossover do not test it | `run_scaling_theory.py` |
| Six gases above g = 1 (interference, dephasing by hole-hole collisions, full Zala-Narozhny-Aleiner interaction term) with the clean heat part: one F, alpha = 0.26 meV nm (top of the six-band range) | F = -0.414 +- 0.003 (-0.35 to -0.43 with other readings, masses, 0.75 to 1.25 times the heat, one gas left out), rms 0.022; alpha free 0.56, F -0.40, rms 0.019 (with the published phonons, up to 1.75.0: -0.441, 0.024) | `run_clean_heat.py theory`, `run_full_interaction.py` |
| The same against simpler descriptions, with the clean heat part | flat line per gas rms 0.039; interference alone 0.11 (alpha = 0.26) or 0.033 (alpha free, 2.4 meV nm) | `run_flat_line_test.py` |
| Change of g on cooling from 56 K (60 K for D, E; P3 to 16 K), measured / calculated | D -18 / -21, P2 -2 / -8, E -1 / +5, P4 0 / +5, P1 +14 / +10, P3 +6 / +12 per cent. P3 rises by 21 % down to 4.4 K, which no version follows (with these two readings F = -0.419, rms 0.031) | `run_clean_heat.py theory` |
| Tests (with the published phonons) | F from P1-P4 alone -0.45, D and E then rms 0.025 (flat 0.045); P2 below 20 K predicted within 6 per cent, no better than a flat line; in a gate sweep of E the sign change of dR/dT moves from g = 2.4 (20 K) to 1.6 (40 K) | `run_flat_line_test.py`, `run_full_followups.py` |
| Hall density and mobility of P1-P4, 56 to 24 K | the mobility is flat or drops slightly in all four; the falling resistance of P1 goes with a rising Hall density | `run_flat_line_test.py` |
| Hall density of B, C, D on cooling from 100 to 20 K (plotted points of Fig. 3(c)) | grows 1.40, 1.77 and 1.58 times while the Hall mobility falls; E level; at 20 K 1.5 times the barrier Mg in C and D | `run_hall_patches.py` |
| Uneven density with one energy edge, resistance and Hall density fitted together, 30 to 100 K | B: spread 0.68 +- 0.12 of the mean, (kl)_c 2.19, rms 1.2 %; C: 1.00 +- 0.13, 1.41, 0.6 %; Hall density at 20 K, not fitted, 1.44 (measured 1.40) and 1.80 (1.77). D is not described (8 %). Assumes that localized holes count in the Hall voltage | `run_hall_patches.py` |
| Second current path in the cap, against sample A (same cap as B, almost no gas) | needs g = 0.07 to 0.21 in D; sample A has 0.029 (100 K) and 0.013 (80 K) | `run_hall_patches.py` |
| Do stuck holes count in the Hall voltage? Exact states of 32 x 32 sheets without interaction | Hall density 0.88 to 0.98 of the true one for g = 0.14 to 0.7, 0.25 to 2 T_F; no rise on cooling; 1.00 without disorder. If they did not count, the fits to B and C miss by 17 and 37 % with the wrong direction | `run_hall_quantum.py`, `run_hall_followups.py` |
| What sets the local hole density (B, C) | barrier Mg x 0.5 / x 1.5 gives 0.33 / 1.67 and 0.39 / 1.56 of the density; Al fraction +-0.02 under 1 %, barrier thickness +-1.5 nm 12 to 16 % | `run_hall_followups.py` |
| Uneven density in the six gases above g = 1, resistance and Hall density fitted together (50 values), one F and one phase-breaking rate for all | Hall density missed by 3.8 % against 8.9 % for even gases, resistance by 2.7 against 2.3 %; F -0.47 (-0.44 to -0.47 with one gas left out); spread 0.73 (D), 0.34-0.50 (others). Rise on cooling, calculated / measured: D 37 / 33, P1 12 / 14, P2 6 / 4, P3 6 / 9, P4 8 / 8, E 10 / 0 %. A candidate: one more number per gas, wrong for E, too small below 24 K | `run_uneven_all.py` |
| Even gases, each with its own F | F between -0.42 and -0.46 describes every resistance curve within 0.2 to 2.0 % | `run_uneven_all.py` |
| Charged centres (barrier Mg, cap Mg, donors) with holes that keep apart, exact states of sheets, repulsion from quantum Monte Carlo data with the thickness of the gas put in in two ways | g = 2.7-4.3 (B), 6.9-12 (C), 7.8-17 (D, AlN below), 36-67 (D, on top), 44-86 (E), 14-26 (P1), 15-27 (P2), 53-84 (P3), 19-32 (P4); with the average repulsion alone 1.4 to 3.0 times larger. Replaces the values of 1.44 to 1.48 | `run_quantum_uneven.py scatter .. thick [pair]`, `run_budget_xc.py` |
| All known centres, all holes at the heavy-hole rate, against the Drude g | B 0.78 to 2.1 times, P1 0.97 to 2.1, P2 1.10 to 2.4, P3 1.00 to 2.2, P4 1.08 to 2.3, so B and P1 are within range and P2 to P4 nearly; 1.4 to 5.7 times short in C, D, E | `run_budget_xc.py` |
| Reduction of the exchange and correlation energy by the thickness of the gas | exchange only 17 % (B) to 23 % (E); whole energy to first order, with the pair structure, 1.35 times as much. STLS theory with the thickness gives charged-centre rates of 0.82 to 0.93 of the first way, 0.36 to 0.52 for the second | `run_thickness.py`, `run_extra_donors.py` |
| Mg level in the cap that depends on the doping (Fregolent et al. 2026) in place of 0.17 eV | densities of B to E 1.5 to 5.7 % higher | `run_mg_level.py` |
| Steps at the interface, 2 to 3 nm wide, with the fixed charge that moves with them | scatter 4 to 9 times less than the usual formula e p / 2 eps in the gases on AlGaN, about 80 times less in C, more if AlN touches the holes. Rms height that closes the gap: 0.38 to 1.6 nm (E, D with AlN below), about 1 nm and more (C), 0.19 to 0.41 nm (D with AlN on top), 0 to 0.9 nm (B, P1-P4). The strain around a step (Quang et al. 2005) makes steps 1.1 to 2.3 times weaker in E and D (AlN below). Supersedes the 0 to 0.6 nm of 1.44.0 (`run_budget_xc.py`, usual formula) and all roughness values of older scripts | `run_steps.py` |
| Largest g on cooling, theory with both quantum effects fitted from 4 K up (48 variants) | at 10 to 16 K in P1, 12 to 16 K in P3 (each gas alone: 8 to 16 K), then 3 to 22 % lower by 2 K; not seen yet: P1 still gains 1.7 % from 16 to 8 K, P2 loses 2 % from 24 to 4.4 K (fits 4 to 14 %) | `run_spin_limit.py` |
| Spins of neutral Mg flipping those of the holes | 5 to 15 % of the collisions in the spin-1/2 picture; the data neither show nor exclude them (P1, P2, P3 alone fit best without, E with) | `run_spin_limit.py` |
| Second hole on a neutral Mg inside the gas (thin and 1.8 nm thick gas, both acceptor radii) | net binding at 20 K 18 to 24 meV (B), 15 to 26 (C), 3 to 31 (D), -5 to 26 (E), 2 to 27 (P3); 5 to 18 meV less at 100 K. Share of holes caught at 20 K: B 70-84 %, C 30-51 %, D 8-36 %, E 0-21 %, P3 9-47 %; with 10 meV less B 28-39 %, C 11-21 %. Hall density with 44 % caught: 0.59-0.64 of the true one (g = 1.6-2.8), 0.64-0.87 (g = 0.1-0.2). Against the measured rise of the Hall density | `run_aplus_gas.py` |
| Holes that repel each other above random Mg, both spins settled separately (mean field; energies and local fields from quantum Monte Carlo data, thickness in two ways) | unpaired share at 20 K: C 47-78 %, B 41-76 %, control P3 16 %. g of C at 20 K 0.15-0.8 (paired spins 0.7-1.4, measured 0.03); g of P3 grows from 100 to 20 K. Hall density 20 K over 100 K: C +2 to +29 %, B 0 to +14 % (measured 77 and 40 %). Without 'thick': older version (thin gas, response constant beyond k_F; C 61 %, B 26 %, P3 2 %) | `run_spin_sheets.py` |
| The same with the known centres only (W = 23.4 meV in C, 22.5 in B, against 70 and 60 above, which were chosen to give about the measured g at 100 K) | unpaired share at 20 K 3 to 27 %; g at 20 K 0.96 to 3.8 times that at 100 K; Hall density changes by -3 to +7 % | `run_spin_sheets.py` |
| g of C at 20 K when holes lose their phase at 0.05 k_B T instead of 0.3 to 1 | known centres 1.5 and 5.3; extra disorder 0.05 and 0.39 (paired spins 0.53 and 1.39); measured 0.03 | `run_phase_breaking.py` |
| All known centres in one calculation, over adding their rates | 0.90 to 1.00 (B, C at 100 K; D, E, P3 at 20 K); 0.74 to 0.93 (B, C at 20 K) | `run_together.py` |
| Fewest small centres (quantum limit) that fill the gap | 2.6 to 6.7 (C), 2.5 to 5.7 (E), 1.8 to 6.7 (D, AlN below), 4.3 to 7.7 (D, AlN on top) e12 cm^-2 | `run_missing_count.py` |
| The same for gases 10 to 20 nm from the doped cap, and all the scattering of gases without Mg at the interface | X4 7.9 to 9.8, X5 3.4 to 4.7, S 3.8 to 5.2, Pa 4.6 to 7.2 (with the clean heat part, `run_warm_share.py`); G1 3.7, G2 5.6 (GaN/AlN, about 5e13 holes per cm^2), N-polar 1.4, Chaudhuri et al. 2021 4.5 to 20, heavy holes of Chang et al. 2026 0.95 e12 cm^-2 | `run_missing_count.py` |
| Si and O atoms that would fill the gap if they scatter as strongly as at the GaN/AlN interface of Chaudhuri et al. 2021 (about 4.8e12 cm^-2 there, 77 K mobility 19 against 54 and 48 cm^2/Vs; 2.5 to 2.7 centres at the limit per atom) | C 1.0 to 2.2, D 0.6 to 3.0, E 1.0 to 2.3, X4 3.4 to 4.1, X5 1.7 to 2.1, S 1.8 to 2.3, Pa 1.8 to 3.0 e12 cm^-2 | `run_missing_count.py` |
| Hall density, cold end over warm end | Mg within 5 nm of the holes: B 1.40, C 1.77, D 1.58, E 1.00, P1 1.14, P2 1.04, P3 1.09, P4 1.08, X2 1.36, X3 1.18; 10 nm or more away or no Mg: X4 0.91, X5 0.85, GaN/AlN on bulk AlN (Z. Zhang et al. 2021) 0.47, S, Pa and Chaudhuri et al. 2021 level. So it rises in 9 of 10 and in none | `run_hall_near_mg.py` |
| GaN/AlN gas on bulk AlN (Z. Zhang et al. 2021), g = 26 | 1.5 times its lowest resistance at 71 K (the Mg-capped gases turn at 72 K at half of the g where the turning point vanishes); all scattering at 10 K 1.3 to 1.6e12 cm^-2 with fewer than 1e4 dislocations per cm^2, against 2.0e12 with 1e9 to 1e10 | `run_hall_near_mg.py` |
| Could all charges scatter more than calculated, as those atoms do (5 to 7 times) | no: the Drude g of B allows at most 1.9 to 2.6 times, E would need 10 to 13 | `run_missing_count.py` |
| Temperature of the lowest resistance against the largest g | C >= 140 K (0.37), X1 126 (0.63), B 100-120 (0.59), Wa 85-100 (0.65), D 60-80 (1.06), P2 24-40 (1.56), P4 24-48 (1.65), E 20-60 (1.69); the resistance of P1 (1.89) and P3 (2.26) still falls at 16 and 4.4 K | `run_spacer_series.py data` |
| Gases 10 to 20 nm from the doped cap: Drude g / g of charged centres alone / neutral Mg that Eq. (1) would need | X4 3.2-3.7 / > 1000 / 6-7e19; X5 2.4-2.8 / > 350 / 3-4e19; S 3.4-3.8 / 34-53 / 4e19; Pa 1.0-1.5 / 16-34 / 4-5e19 cm^-3 | `run_spacer_series.py charged` |
| The same temperature within one gated MoS2 sample (Baugher et al. 2013, contacts excluded) | one layer: 300 K or more (g = 0.10, 0.28), 200-300 (0.65), 100-200 (1.16), 10 or less (2.3); two layers: 280 or more (0.32), 160-190 (1.14), 24-100 (3.0), coldest point from 6.8 on | `run_turning.py` |
| The same in two more one-layer MoS2 samples (Castillo Arvelo et al. 2023) and in WSe2 (Stanley et al. 2020), contacts excluded | MoS2: 300 K below g = 0.46, 220 to 0.7, 180 to 0.83, 150 to 1.0, 120 to 1.3, coldest point from 1.4 on, both samples within 0.09 in g; WSe2: 90 K (0.09), 70 (0.14), 50 (0.2), 30 (0.25), 20 (0.33), 10 (0.40), 5 (0.48), coldest point from 0.6 on | `run_turning.py` |
| The same in few-layer ReS2 (Pradhan et al. 2015, 14 gate voltages) and one-layer WS2 (Ovchinnikov et al. 2014, 50 to 250 K, read from an image), contacts excluded | ReS2: 350 K or more up to g = 0.37, 300 (0.50), 250 (0.65), 200 (0.84), 175 (1.09), 150 (1.4 to 1.7), 100 (2.4 to 4.1), coldest point (20 K) at 4.5; WS2: about 150 K (0.3), 130 (0.4 to 0.5), 80 (0.56 to 0.74), below 80 from 0.87 on | `run_turning.py` |
| The same for the holes and the electrons of one two-layer MoSe2 sample (Kim et al. 2026, no contacts, 2 to 20 K, read from an image) | holes: 12.5 K (0.48), 9.3 (0.82), 7.3 (1.3), 5.8 (1.9), coldest point from 2.3 on; electrons: 15 K or more up to 3.2, coldest point from 4.1 on; g at the authors' critical densities 1.9 (holes) and 2.1 (electrons) | `run_turning.py` |
| Does repulsion set the order in GaN; r_s and rank correlation of the turning temperature with the density | r_s 11.4 (B), 9.0 (C), 5.0 to 7.5 (others); correlation -0.15, no better than chance (0.69) | `run_turning.py` |
| How steeply the resistance rises, from the turning temperature to a quarter of it | B 2.8, Wa 1.7 (nearly the same g, r_s 11.4 and 5.0); ReS2 7.2 (g = 0.84, about 3e12 cm^-2), WSe2 1.1 to 1.4 (g = 0.33 to 0.40, about 2e12): no clear link with repulsion | `run_turning.py` |
| What sets the scale of the turning temperature: T_w, where the resistance of the best sample (no turning point) is 1.5 times its lowest value, against the turning temperature at half of the g where it vanishes | MoSe2 holes 8.8 and 8.3 K, WSe2 25 and 27, GaN 86 and 72 (T_w from GaN/AlN gases without Mg at the interface, Chaudhuri et al. 2019), two-layer MoS2 111 and 72, ReS2 165 and 112, one-layer MoS2 249 and 195; ratio 0.65 to 1.06; the best of all 720 pairings; other definitions, rank correlation 0.7 to 1; exception: the electrons of MoSe2, 11 K for the best curve but above 19 K for the curves at half g; the far cleaner GaN gas of Chang et al. 2026: T_w 37 K | `run_turning.py` |
| The g at which the turning point vanishes over the usual rule for the crossover, k_F l = 1 or g = (spins x valleys)/2 (Das Sarma and Hwang 2014) | GaN 1.65 to 1.89 (2 bands), MoSe2 holes 1.9 to 2.3 (2), WSe2 0.48 to 0.61 (2), one-layer MoS2 0.66 to 0.72 (4), MoSe2 electrons 0.54 to 0.69 (12); mean 0.96, typical factor off 1.8; number of bands not known to us for the ReS2 and two-layer MoS2 samples | `run_turning.py` |
| Turning temperature calculated from the warm rise of the best curve and the cold rise of a poorer one (fitted below 0.55 of its turning temperature), four usual laws of the cold rise, 29 curves | off by a typical factor of 2.0 to 2.6, 9 to 13 curves within 1.5; so it cannot be calculated this way | `run_turning.py` |
| Turning temperature from the other curves of the same material (slope on cooling as a function of g, warm rise of the first curve that does not turn) and one cold reading of the curve itself | typical factor off 1.28 (MoSe2 holes, 10 curves), 1.27 (ReS2, 10), 1.22 (WSe2, 8, up to more than 3 with other settings), 1.10 (GaN: B, D, P2), 2.1 and 4.1 (MoS2); within 25 % for 20 of 23 curves of GaN, MoSe2 holes and ReS2. A straight line through the other turning points does better there (1.11 against 1.25) | `run_turning_predict.py` |
| Slope of g on cooling below the crossover, b ln(g_c/g) as the scaling theory of Dobrosavljevic et al. 1997 expects, b = 1/(z nu) | B and C 0.66, all GaN gases 0.63, MoSe2 holes 0.75, ReS2 0.84, WSe2 0.32, MoS2 0.30 (one layer) and 0.40 (two); Si MOSFETs 0.83 (Kravchenko et al. 2026), 1.25 to 1.6 in older work | `run_turning_predict.py` |
| B and C with the slope of other materials, from 100 K, over the measured g between 140 and 30 K | MoSe2 holes 0.94 to 1.09 (B) and 0.67 to 1.03 (C) with the scaling law; with three forms 0.80 to 1.28 and 0.67 to 1.07; ReS2 0.79 to 1.21, 0.40 to 1.07; WSe2 0.89 to 1.8, 0.86 to 3.0 | `run_turning_predict.py` |
| Dislocations with 3 positive charges per lattice step (Kamiyama et al. 2026 find 1.1 to 2.8 in thick p-GaN), 1e10 per cm^2 | empty at most 10 % (B, C) or 5 % (D, E) of the gas, resistance up by about 20 or 10 %; X4 6, S 9, X5 24, Pa 60 %. The older numbers (g above 7 in B, above 27 elsewhere) assumed one charge and weak scattering | `run_dislocations.py` |
| All known causes at their strongest together, over the largest Drude g | B 0.48, D 0.77 (AlN below) and 0.51 (on top), E 0.83, C 1.3; with Al spread over 1 nm C 0.97 | `run_dislocations.py` |
| Two pairs of samples that differ in growth: scattering, and number of holes, poorer over better | 1.6 and 1.2 (Wu et al., 100 K). Charged defects would have taken more holes than there are, so the added ones are probably mostly neutral there. 2.5 to 2.8 (Chaudhuri et al., 77 K) and 1.05 to 1.13 at 300 K, 0.85 and 1.16 at 100 K. Si and O donors are known to be there, and the numbers of holes do not decide | `run_neutral_test.py` |
| Al spread over 1 nm into the GaN (atom probe), share of the missing scattering | C 4 to 44 %, D 11 to 149 %, E 15 to 115 %, X4 26 to 97 %, X5 13 to 73 %, S 21 to 96 %; holes -2 to +4 % | `run_al_mixing.py`, `run_warm_share.py` |
| Al signal of SIMS in B, C, D: longest possible Al tail towards the holes (10 to 90 %) | 2.1, 2.4 and 2.2 nm | `run_measured_al.py sims` |
| Disorder and repulsion with exchange, its strength calculated from the response of the states (static screened exchange), one disorder width per gas, sheets of 26 holes, 20 K | two states: many holes stuck, g = 0.029-0.057 (C, measured 0.032), 0.15-0.19 (B, 0.14), 0.51-0.53 +- 0.45 (D, 0.87), 1.3-1.4 +- 0.8 (E, 1.68), unpaired 75, 51, 52, 38 %; all holes moving, 0.7 (C, B), 1.6-1.9 (D), 2.0-2.8 (E). At 100 K 1.7 (C) and 2.8 (B) times too small. An energy estimate favors the moving state by 4 to 7 (C) and 1 to 6 (B) meV per hole, its error in an even gas is 25 to 30. E with 145 instead of 185 meV is not stuck | `run_screened_exchange.py` |
| The same with one fitted strength (0.3 of the full exchange at every distance, repulsion of an endless plane) | B and C within a factor of two from 100 to 20 K on sheets of 15, 26 and 41 holes, no size dependence beyond 30 %; but D and E stop too, 5 to 14 times too small at 20 K. Without exchange g grows on cooling. The earlier version with the repulsion of the repeating sheet (`run_exchange.py`) needed 0.5, 0.45, 0.4 because of its size error | `run_screened_exchange.py` |
| The two states against the exact solution of sheets with four holes (6 x 6 sites, twelve sheets, damping k_B T), 20 K | exact g 0.157 (C), 0.547 (B), 0.379 (D), 0.373 (E); moving state 0.59, 0.77, 1.46, 1.86; stuck state 0.29, 0.66, 0.24, 0.33 (errors 10 to 25 %). C on 7 x 7 sites: 0.30, 1.02, 0.64. Unpaired share of the exact states 0.58 to 0.96, but 0.73 to 0.95 without disorder too, so it is no sign of stuck holes | `run_exact_sheets.py` |
| Hall density of the stuck state of C, over the true one | 0.59 (100 K), 0.61 (60 K), 0.43 (40 K), 0.51 +- 0.18 (20 K), damping 0.3 k_B T: no rise. A clean sheet gives 1.00 | `run_exchange_hall.py` |
| Scattering that heat adds to three clean N-polar gases (Yu et al. 2024), e p (R(T) - R(10 K)), at 50, 90, 150, 210, 290 K | 2.9, 6.5, 14, 25, 38e-3 V s/cm^2, spread 1 to 9 % although the cold resistances are 2.6 to 6.6 kOhm; 2.7 to 4.5 times the published vibrations | `run_clean_heat.py yu` |
| Amount of this heat part that 11 Mg-capped gases on AlGaN need, k = 0.73 for all | 1.09 on average, scatter 0.46, 0.66 to 2.1; power 0.19 +- 0.08 of the scattering without heat | `run_clean_heat.py amount` |
| Shape of the loss in the cold, six gases with g > 1, one number for all, heat part of clean gases | misfit 16 to 130 K: ln T 2.63, sqrt T 2.51, T 2.84 %; 16 to 60 K: 1.89, 1.62, 1.49 %. The curves do not fix the shape. Turning points of eight gases off by a typical factor of 1.36, 1.50, 1.76, within 25 % in six, four, two gases | `run_warm_gas.py shapes` |
| Is the loss only the warming of the holes (fast holes scattered less, Das Sarma and Hwang 2000 for GaAs) | g rises by 0.03 (E) to 0.13 (P1) from 16 to 130 K, the loss is 0.55; with it k = 0.73 +- 0.02 instead of 0.82; only readings below half the Fermi temperature: 0.76 +- 0.04 | `run_warm_gas.py warm` |
| Does the loss differ between the gases, reading errors 1 to 3 % | scatter of k 39 % of its mean, from errors 24 % (chance 6 %); each gas weighted with its error: chance below 1 % (1 % without B); common value 0.86 +- 0.05 | `run_common_loss.py errors weighted` |
| One k = 0.82 for all, heat part of each gas 1 +- 0.21 | misfit 0.6 to 1.3 % in eight gases, 2.7 % (Wa), 5.2 % (B); k with ln g, ln p, ln T or T/T_F: sum of squares 120, 119, 122, 113 instead of 125; another k for E, P1, P3: 114 | `run_common_loss.py laws` |
| Loss of the three gases with the largest g (E, P1, P3) against the other seven | 0.59 against 0.91, error of the difference 0.11, chance 0.2 %; with a loss that goes as sqrt(T) or T no difference; limit chosen after the turning points, so a hint only | `run_common_loss.py groups` |
| What theory expects | cold limit k = 2 + 3 (1 - ln(1 + F)/F), 1 at F = -0.454, 1.03 to 1.20 for F from r_s; full theory from 16 to 60 K with F = -0.414 and one reading per gas: 0.31 (E) to 1.00 (D), rank correlation with the fits 0.89, 0.14 to 0.77 for 15 other settings | `run_common_loss.py theory order` |
| Loss of three clean gases (g = 4 to 10), heat part free and the same in all three | k = -0.24 +- 0.26, -0.10 +- 0.28, 0.14 +- 0.33 (heat of the same shape, vibrations with 5000 and 7963 m/s); -0.8 to 0.7 in 27 settings, middle 0.0; k = 0.82: chance about 2 % at most | `run_clean_loss.py own chance` |
| The full theory in the same three gases | F = -0.42 (-0.33 to -0.44), six Mg-capped gases -0.414; other reading of the formula -0.38 and -0.376. Without the most resistive clean gas F is not fixed; no quantum effects at all fit as well | `run_clean_loss.py full sets joint` |
| A GaN hole gas with g = 0.65 at room temperature in a field of 15 T (sample P of Yamada et al. 2024, 1.6 to 5 K, g = 0.18 or 0.04) | g falls by 1.3 %. With interference alone it would grow in all 48 settings, by 7 % or more where g is 0.03 to 0.25, and 2.0 to 2.7 times where interference does the whole job. So interference is probably not what stops the holes | `run_field_test.py` |
| The same with the energy that the field gives to the spins (g factor 2 and 4) | interference alone: g grows 2.1 to 4.0 times at 15 T in the three settings where it does the whole job | `run_field_test.py spins` |
| Holes of C and B locked in place by repulsion, in a field of 13 to 17 T, 10 and 20 K | g changes by -1.9 to -9 % (errors 1 to 3 %), by -0.1 to +4.4 % without the spins; moving holes at 20 K +2.4 +- 3.1 and -0.6 +- 1.5 %, so the test does not tell the two states apart | `run_field_repulsion.py` |
| Gate voltage at which a p-channel switches off, 9, 15 and 21 nm of GaN under the gate (Chowdhury et al. 2019, measured -1, 2, 5 V) | nominal Mg 3e19: first step 9 V or more, fails. 5e18 in the GaN and 4e12 per cm^2 in the barrier: -0.6, 1.8, 4.7 V. Steps near 3 V need 5 to 8e18 | `run_threshold.py map fit` |
| The same model for a second transistor (Chowdhury et al. 2020, measured -0.5 V) | nominal Mg 1e19: 14 V, fails. About 2e18 or less comes close | `run_threshold.py second` |
| Two devices near this case (X. Zhang et al. 2026, 5 nm undoped GaN, 2 nm AlN, -1.5 V; Beckmann et al. 2023, nominally undoped GaN on a relaxed AlGaN buffer, 3.8, 0.9, -0.8, -2.3 V at 21.2, 18.0, 14.8, 11.6 nm) | first: -0.8 V without Mg in the barrier, 0.1 V with 4e12, difference within the unknown oxide charge. Second: 0.5 V per nm below 18 nm, 0.27 from the interface charge alone, the rest asks for 4 to 5e18 negative charges per cm^3, so not free of Mg | `run_threshold.py third fourth` |
| Undoped layers under the gate, 10, 7 and 5 nm left (X. Zhang et al., IEEE EDL 2026, measured 0.5, 0.4, -0.6 V) | 10 to 7 nm: 0.2 V calculated, 0.1 V measured, 0.5 V per nm in doped GaN. 7 to 5 nm, where the Al0.05GaN is gone: +0.07 or -0.83 V calculated from 5 to 7 nm, with or without the charge of its outer face, +1.0 V measured, not explained | `run_threshold.py fifth` |
| No Mg in the GaN under the gate, 4e12 per cm^2 in the barrier (prediction) | -1.6, -1.3, -1.0 V, ten times less change with the etch depth; at 3e12 holes at least 84 % sit within 4 nm of the barrier | `run_threshold.py map vary` |
| Is the second heat part tied to AlN or to many holes (23 gases, one at a time, 60 to 226 K; 1 = as in the GaN/AlN gases) | 11 gases on AlGaN with up to 1.45e13 holes -0.2 +- 0.2, Q1 and Wa (AlGaN, 2.0 and 1.5e13) 1.0 +- 0.3, 9 dense gases at AlN 1.0 +- 0.1, X5 (AlN, 0.8e13) 0.2 +- 0.6. Sum of squared errors 23 (density) against 38 (AlN). Caution: Q1 and Wa show 2.3 and 1.5 times the holes the density model gives | `run_new_platforms.py second` |
| Holes from the Hall voltage per Mg atom in the barrier (SIMS, 30 %), B, C, D, E | 0.80, 0.88, 0.96, 0.92 at 100 K; 1.12, 1.56, 1.53, 0.92 at 20 K | `make_figures.py` (figS17) |
| Share of its spin that a hole loses per collision (mixing of the hole bands) | in the plane 2.9 % (E), 4.4 (D), 4.7 (P3), 6.9 (P4), 7.6 (P2), 8.0 (P1); along the axis 0.2 %; largest, 20 %, near 4e12 cm^-2; 0.2 % at 5e13. Spin-orbit energy 12 to 22 meV instead of 17: x 0.5 to 1.5; charges instead of points: x 1.2 to 1.5 | `run_spin_mixing.py`, `run_spin_tests.py` |
| Six gases above g = 1 with these rates and the repulsion weakened as in InGaAs, nothing fitted for either | F = -0.384, rms 1.68 % (spins fixed -0.414, 2.30 %; P2 only from 16 K: 1.64 against 1.78 %). Variations F = -0.35 to -0.42. Three clean gases alone F = -0.40 (-0.30 to -0.43). Repulsion not weakened: F = -0.398, rms 1.69 % | `run_spin_theory.py`, `run_spin_tests.py` |
| P1 at 8 K, not used in any fit: g(8 K) - g(16 K) | measured -0.018 +- 0.014, with turning spins -0.016, without -0.077 | `run_spin_tests.py p1` |
| F and strength of the repulsion in InGaAs at the g_D of our gases (Minkov et al. 2007) | factor 0.35 (D) to 0.59 (P3), F = -0.44 to -0.47. Taking over F as well: rms 7.4 % | `run_repulsion_law.py` |
| F that grows on cooling (first order, from 56 K) | g from 16 to 4.4 K: P3 +0.11 to +0.14, P2 +0.16 to +0.20 (measured +0.23 and -0.06) | `run_repulsion_law.py` |
| Change of g from 16 to 4.4 K, measured / with turning / without | P2 -0.06 / -0.06 (-0.03 to -0.12) / -0.24; P3 +0.23 / -0.10 / -0.23, so P3 is not explained | `run_spin_theory.py`, `run_repulsion_law.py` |
| Change of g at 4.4 K in 3 T, interference only, without / with turning | P2 +0.17 / +0.01, P3 +0.21 / +0.04 | `run_spin_tests.py` |
| Older fit with a free link (2.1.0; repulsion not cut by the turning, so replaced) | alpha = 0.74 meV nm (largest calculated 0.26), rms 2.3 % (3.4 % with 0.26) | `run_spin_link.py` |
| What the papers report about their contacts | separate contacts for current and voltage in 10 of 11 groups of samples, Hall voltage against field in 4, contacts tested in the cold in 1 (Chang et al., clean) | `data/contact_checks.json` |
| Active share of the Mg in the caps of A to E, from the fit of Zhang et al. 2026, Fig. 4(b) | 79 to 83 % | `run_data_checks.py fit` |
| Holes in B to E with 80 % of the Mg active (cap and barrier) | 68 to 90 % of the measured ones (94 to 106 % with all active); all of them need 93 to 106 % active, or 72 to 81 % if SIMS reads 30 % too low | `run_data_checks.py density` |
| What scatters the holes with 80 % of the Mg active, the rest not scattering at all | known centres over Drude g 0.86 to 2.3 (B), at least 1.10, 1.26, 1.16, 1.24 (P1 to P4), 1.5 to 6.6 (C, D, E); neutral atoms scatter more than charged ones in C only above a share of 81 %, in D, E, P1 to P4 down to 45 % or less | `run_data_checks.py scatter` |
| All Hall counts of the Mg-capped gases wrong by one factor | order of the turning points and the loss (heat part free) do not change; seven of eight turning points stay within 25 % from 0.74 to 1.31; heat strength within 25 % from 0.77 to 1.29; calculated holes within 25 % from 0.85 to 1.25 | `run_data_checks.py limits` |
| Two gases read afterwards (X. Zhang et al. 2026), one number each, 100 to 225 K | the rule of the GaN/AlN gases misses by 1.7 % (Q1, no AlN at the holes) and 3.1 % (Q2) | `run_new_platforms.py heat` |
| How strongly heat acts in 28 gases (1 = as in the clean gases of Yu et al., loss k = 0.82) | 11 of 12 Mg-capped gases with up to 1.45e13 holes 0.68 to 1.22 (B 0.33); 5 dense gases with cold mobility above 45 cm^2/Vs 0.53 to 1.3; 8 dense gases with lower cold mobility 1.5 to 3.4. With the calculated instead of the Hall densities X2, X3, Q1, Q2, Wa would have 1.1 to 2.0 | `run_new_platforms.py strength` |
| Law of the seven GaN/AlN gases, dR = A(T) (1 + R0 / R*) | one R* = 3.0 kOhm for 60 to 300 K (2.2 to 3.4 with one gas left out), 11 % rms with 7 numbers, 10.8 % with six slopes (12 numbers); defects that scatter in proportion to T 17 %, to T^2 13 %; no effect of disorder 43 % | `run_new_platforms.py strength` |
| Could two kinds of holes sharing the current give this law | no, best fit 14.7 % rms with nine numbers against 11.0 % with one factor and seven | `run_new_platforms.py two_kinds` |
| Heavy and light holes with their measured numbers (Wang et al. 2025, terahertz light; Dill et al. 2025, Hall data) | sharing the current raises the heat part of a dirty gas by a factor of 1.00 to 1.14, against up to 4.3 found; a Hall voltage would show 3.1 instead of 5.25e13 holes in the clean gas | `run_new_platforms.py real_holes` |
| Outside check of the law of the dense gases, two gases of Dill et al. 2025 with their calculated 4.2 and 5.3e13 holes, nothing fitted | heat part at 60, 150, 295 K (first) and 50, 130 K (second): law over measured 0.89, 0.99, 0.88 and 1.12, 1.05 | `run_new_platforms.py real_holes` |
| What the one factor can mean | vibrations and defects together 0.010 to 0.015 R0 at 100 K (piezoelectric part at most 0.006), measured 0.2; PdCoO2 films (Barbalas et al. 2022, Table I) follow the same form, heat part up to 1.2 times; holes seen by terahertz light at room temperature in two GaN samples 0.93 +- 0.20 and 1.4 +- 0.6 of the calculated number, where fewer or heavier holes would give 0.79 and 0.54; if only part of the area of Wa carried current its true loss would be k = 1.8, against 0.9 in the others | `run_new_platforms.py light`, `run_heat_origin.py theory` |
| Loss in the cold of a poor gas without Mg (GaN/AlN with Si and O at the interface, Chaudhuri et al. 2021 A, g = 2.6) | k = 0.0 to 0.6, middle 0.3 (22 fits within 0.5 %, heat part from nine other gases); misfit 0.2 %, with k = 0 0.6 %, with k = 0.82 1.25 %. Theory with F = -0.414 of the Mg-capped gases: k = 0.17 to 0.51; with F from r_s 0.54 to 0.97 | `run_new_platforms.py no_mg` |
| Turning point of Wa with this law | 90 K (measured 85 to 100, 160 with the heat part of clean gases); seven of the eight turning points within 25 %, typical factor 1.24, 1.35 with the loss of P1 and P3 alone | `run_new_platforms.py strength turning` |
| Second heat part, found in seven GaN/AlN gases, R = R0 + A(T) 5e13/p + B(T) R0, taken unchanged for X2 to X5 (AlN at the holes, Hall densities), one number per gas, 90 to 198 K | misfit 0.77, 0.81, 1.0 and 0.88 %, 1.6 % at most with one of the seven left out; X1 (no AlN at the holes) 11.9 %, or k = 1.6 instead of 0.84 | `run_clean_heat.py second` |
| Is it there in P1 to P4, D, E (shared a, k and share b of the second part, 16 to 130 K) | b = -0.01 +- 0.17, a = 0.89, k = 0.73; D alone 0.23 +- 0.06 | `run_clean_heat.py second` |
| Densities of X2 and X3, Hall (5.2, 4.3e13 cm^-2) or calculated (1.9, 2.0e13) | heat does not decide: with the second part the Hall densities fit within 0.8 %, with the clean heat part alone and no loss the calculated ones within 0.7 and 1.9 % (1.83.0 and 1.84.0 said that heat speaks for the calculated ones, this was wrong) | `run_clean_heat.py second` |
| Scattering needed in X2 and X3 at their Hall densities (1e12 cm^-2) | 26 to 30 and 19 to 22; Al and neutral Mg give 7 to 17 and 2.9 to 8.9 | `run_clean_heat.py second` |
| Ten gases one by one, heat a and loss k free, all readings (Wa to 215 K) | a = 1.01 on average, scatter 0.45; k = 0.87, scatter 0.33; Wa a = 2.1, B k = 1.39, P1 k = 0.46. The scatter of k/a shifts a turning point by a factor of 1.35; the common rule misses by 1.39 | `run_clean_heat.py cold` |
| Three reasons for Mooij's rule, ten gases, two numbers per gas each: lower limit of the free path (1/R = 1/(R0 + heat) + 1/Rmax), heat part x a without a loss, clean heat part with a loss k | misfit 13.9, 9.5 and 2.9 % (rms); six gases with g > 1 3.5, 3.3 and 1.5 %. The first two can never give a lowest resistance | `run_clean_heat.py mooij` |
| Mooij's plot for 18 gases at 100 K, (1/R) dR/dT against R, no model | rank correlation -0.74, zero within 0.1 % per K in Wa at 41 kohm, positive in all gases below, negative in all above; the balance gives 47, 31, 21 kohm at 0.5, 1, 2e13 cm^-2 | `run_clean_heat.py mooij` |
| Heat part that P1 to P4, D, E and X1 seem to need without the loss / with k = 0.82 | 0.87, 0.61, 0.83, 0.70, 0.29, 0.29, 0.26 / 1.06, 0.86, 1.04, 0.93, 1.09, 0.86, 1.00 | `run_clean_heat.py mooij` |
| The same with errors only: 200 artificial sets, a = 1 and k = 0.82 for all, assumed errors 1 % (readings), 10 % (heat part), 15 % (density), 10 % (device size) | scatter 0.23 in a and 0.14 in k; data 0.23 without Wa (0.45 with it) and 0.34, so nine gases can share one heat part. The 1 % is too small for the curves read from figures, see the next rows | `run_clean_heat.py errors` |
| k of P1 to P4, D, E from 16 to 60 K with the full heat part, theory / data | mean 0.62 / mean 0.79; correlation 0.4 | `run_clean_heat.py errors` |
| The balance in gated MoSe2 (Kim et al. 2026): heat part of one curve, k = 0.82 from GaN, nothing fitted | ten hole curves 1.17 to 1.29 times the measured 6 to 13 K with the best curve, 0.69 to 0.99 times with those just above the crossover; fails above the crossover (6 to 7 K calculated, below 2 K measured) and for the electrons (5 to 8 K, measured above 11 K) | `run_clean_heat.py mose2` |
| Heat part of MoSe2 holes, 8 to 19 K, 2.1 to 2.3e12 against 6.2e12 cm^-2 | 2 to 5 times larger, so not the same at all densities | `run_clean_heat.py mose2` |
| Heat part of two MoS2 samples at four Hall densities each (Baugher et al. 2013) | two layers, 0.7 to 1.3e13 cm^-2: the same within 10, 5, 1 % at 100, 200, 300 K; one layer, 1.3 to 1.9e13: within 24, 6, 6 % | `run_clean_heat.py mos2` |
| Turning points there from the best curve and k = 0.82 | 0.44 and 1.1 times the measured ones (two layers), 2.4 times (one layer) | `run_clean_heat.py mos2` |
| P1 to P4, D, E from 16 to 130 K with two numbers for all | heat 0.96 +- 0.02 of the clean gases, loss k ln(T)/pi with k = 0.77 +- 0.04, misfit 1.2 to 2.7 %; k = 0.82 +- 0.02 with the full heat part. Below 16 K P2 loses 0.06 and P3 gains 0.23 in g, where the logarithm asks for a loss of 0.34. P1 alone would also fit T^2 without a loss | `run_clean_heat.py cold` |
| Seven GaN/AlN gases without Mg at the holes, about 5e13 cm^-2: added resistance against the cold one | 0.69 kOhm + 0.17 R0 (100 K), 1.95 + 0.54 R0 (200 K), 3.6 + 0.97 R0 (300 K) | `run_clean_heat.py dense` |
| Scattering at 100, 200, 300 K over cold, calculated at 5e13 cm^-2 | charges at the interface 0.99, 0.89, 0.78; small neutral defects that the holes hide 1.12, 1.24, 1.40 | `run_clean_heat.py hiding` |
| Turning points of ten gases from their largest g and density alone, one heat part and one loss for all (a = 1, k = 0.82), nothing fitted to single gases | C 144 K (measured 140 or more), X1 129 (126), D 77 (60 to 80), E 43 (20 to 60), P2 30 (24 to 40), P4 30 (24 to 48); misses: Wa 160 (85 to 100), B 63 (100 to 120), P1 27 (below 16), P3 26 (below 4.4) | `run_clean_heat.py turning` |
| The same eight turning points with the loss of P1 and P3 alone, which do not turn (k = 0.61 +- 0.03) | 0.48 (B) to 1.55 (Wa) times the measured ones, six within 25 %, typical factor off 1.39 (k = 0.82: 1.36); the measured points in all 40320 orders: 0.4 % as good | `run_clean_heat.py turntest` |
| Simpler rules for them, each gas from the other seven | typical factor off 1.81 (one temperature for all), 1.88 (a power of the density), 1.16 (a constant over g); the balance with one density for all 1.21 instead of 1.36, so the expected growth with the density does not show (without B and Wa 1.21 and 1.18) | `run_clean_heat.py turntest` |
| Measured turning point times g, eight gases | 52 to 80 K, mean 65 K, scatter 15 % | `run_clean_heat.py turning` |
| Why a gas turns near 65 K / g. Heat part as T^1.47 (30 to 165 K), so the balance asks for g^-1.1 to g^-1.2 and p^0.68 | eight gases g^(-1.03 +- 0.13) p^(0.11 +- 0.14); without B and Wa g^(-1.16 +- 0.09) p^(0.61 +- 0.17) | `run_turn_law.py` |
| How firm is it: two gases left out in all 28 ways; other materials with a gate | only without B and Wa a clear effect of p (next best p^0.28); power of g measured / balance: MoSe2 holes -0.59 / -0.35 to -0.55, ReS2 -0.53 / -0.66 to -0.94, WSe2 -1.93 / -0.4 to -1.2 | `run_turn_law.py` |
| Etched GaN p-channel at 25 C (Kim et al. 2026) | 3.4 to 4.3 MOhm per square, 40 to 50 times the same layers not etched, over 100 times the heat part of 1e13 holes per cm^2 (number of holes under the gate not known) | `run_etched_gate.py` |
| A gas measured down to 2 K, not used for the rules (T. Li et al. 2026) | strength of heat 1.1, loss of 0.29 in g from 150 to 50 K as expected, but only 0.05 from 50 to 2 K (theory 0.31), and no turn (expected near 50 K) | `run_cold_logic.py` |
| One spread of Al for all wafers | D and E need about 2 times, C about 5 times the Al of P1 to P4 | `run_al_common.py` |
| Two gases not used for the rules (Wang et al. 2023) | 50 to 225 K: misfit 3.1 to 4.2 % with one number each, 8 to 10 % without the loss; strength of heat 0.77 to 0.93 where the rule for dense gases asks for 1.8 to 2.3; 50 to 10 K: g changes by +0.03 +- 0.06, theory -0.29 to -0.33 | `run_new_gases.py` |
| Heat part against bulk GaN, measured from 130 to 450 K (Horita et al. 2017, data/gan_bulk_mobility.json) | 1.8 to 2.0 times the scattering of bulk holes from 130 to 230 K, both as T^1.7, 1.3 times at 290 K; 1.4 to 1.75 times the bulk value carried over to a layer as for acoustic vibrations. The constants of the usual layer formula would give 201 and 110 cm^2/Vs in bulk at 200 and 300 K (measured 86 and 31) | `run_clean_heat.py bulk` |
| Turning points from the energy edge with the clean heat part | X1 130 K (measured 126), Wa 130 (85 to 100), C 130 (140 or more), B 90, or 130 with a quarter of it (100 to 120) | `run_clean_heat.py edge` |
| B and C, uneven density with the clean heat part (a quarter of it in B) | spread 0.66 and 1.03, misfit 1.5 %, Hall density at 20 K 1.42 (1.40) and 1.81 (1.77) | `run_clean_heat.py patches` |
| Older heat law R = R0 (1 + c T^2) + published vibrations (1.73.0 to 1.75.0) | fits 12 gases within 2.5 % from 90 to 205 K, but misses the gases of Yu et al. by up to 12 % even when they are fitted too; superseded | `run_heat_law.py`, `run_heat_origin.py` |
| Uneven scattering in C on top of the density spread of random Mg | fitted to nothing (0.02 to 0.11); Hall density at 20 K 1.34 to 1.47 times that at 100 K, measured 1.77 | `run_uneven_disorder.py` |
| Al signal of SIMS in E (Ng et al. 2023, Fig. 3(a)): longest possible Al tail towards the holes; tail that E needs | 3.3 nm; at least 0.9 nm | `data/al_sims_ng2023.json`, `run_al_mixing.py` |
| Resistances of P2 and P3 in the supplementary table of Patelli et al. | stand one and three rows too high in temperature. Their Fig. 5(a) and their second table (18073 and 14995 ohm at 77 K) show the right rows. Corrected since version 2.0.0, printed values kept | `data/samples.json` (Patelli_SI_correction, Patelli_SI_as_printed) |
| Heating P1 to P4 (hydrogen) | removes 90 to 94 % of the hydrogen; the heated pieces conduct 2.3 to 2.5 times better at 500 K, but at 80 K they hold only 1.04 to 1.38 times the holes, with 7 to 16 % less mobility | `data/gan_anneal_patelli2026.json` |
| Room for more Al scattering in B and P1 (1e12 cm^-2), against a 1 nm tail | B 1.6 against 0.15 to 0.63; P1 0.57 to 1.46 against 0.48 to 1.95 | `run_al_room.py` |
| Al measured across X2 (T. Zhang et al. 2025): spread on the side of the holes, and its scattering in X4 and X5 against what is missing (1e12 cm^-2) | 2.2 to 2.6 nm (10 to 90 %), the other side sharp; X4 2.7 to 8.3 (6.3 at U = 0.7 eV) against 7.9 to 9.8, X5 0.8 to 3.3 (2.5) against 3.4 to 4.7 | `run_measured_al.py` |
| The same Al in X2 itself, with the neutral Mg of its cap, and in X3, against all scattering that is needed at the calculated density (1e12 cm^-2) | X2 7.2 to 17 (13.1 at U = 0.7 eV) against 8.8 to 10.4; X3 2.9 to 8.9 (6.8) against 8.3 to 9.6. Weaker test: the Hall densities (52 and 43) are over twice the calculated ones (19 and 20) | `run_measured_al.py sisters` |
| Share of the resistance of X4 and X5 at 90 K that heat adds, 0.75 to 1.25 times the clean heat part | 14 to 23 % and 24 to 40 %; missing small centres then 7.9 to 9.8 and 3.4 to 4.7e12 cm^-2 | `run_warm_share.py` |
| Uneven Al in the barrier (uneven fixed charge): rms Al fraction that would fill the gap | C 0.05 or more, D and E 0.1 or more; atom probe found 0.011 | `run_uneven_barrier.py` |
| Warm rise of the resistance against the lattice vibrations | GaN: 0.8 to 1.6 times the published strength in B, E, P2 to P4, 2.4 in D and P1, 3 to 5 in X1, X4, X5; MoSe2 holes: 14 kOhm from 6 to 19 K, vibrations at most 0.8 kOhm | `run_turning.py` |
| Activated form R = A T exp(D / T) (Babbar and Das Sarma, arXiv:2610.29260), lowest at T = D, fitted to the cold readings | B 68 K (measured 100 to 120), C 97 K (140 or more): too cold in both | `run_turning.py` |
| Rms height of steps (1.5 to 3 nm wide) that would close the gap of these gases | X5 0.13-0.25 (AlN at the holes), X4 1.3-1.9, S 0.47-2.6, Pa 3.4-5.3 nm | `run_spacer_series.py steps` |
| Is that temperature given by theory? | rank correlation with g -0.96; interference and interaction: P2, P4 12-16 K, E 20-26 K, D none; energy edge: X1 150-330 K, Wa above 210 K. No | `run_turning.py` |
| Most holes the stacks of X1, X2, X3 can hold with the Mg of the cap everywhere in the barrier, against the Hall density at 90 K | 5.4e12, 2.9e13, 3.0e13 against 8.9e12, 5.2e13, 4.3e13 | `run_spacer_series.py density` |
| Lattice vibrations with the published strength: resistance; share of the lowest resistance | 1.3 kOhm (P1, 56 K), 1.5 kOhm (E, 90 K), 4.5 kOhm (B, 100 K); B 10, C 7, D 4, E 3, P2 and P4 5, P1 and P3 1-2 % | `phonons.py`, `run_budget_xc.py` |
| Donors constant with depth, 5, 7 and 10 % of the Mg in the main part of the cap: hole density over measured | B 0.71, 0.57, 0.40; C 0.76, 0.67, 0.54; D 0.86, 0.80, 0.73 (AlN below), 0.91, 0.85, 0.77 (on top); E 0.82, 0.79, 0.75; in B and C 22 % more barrier Mg restores it at 5 % | `run_donor_limit.py` |
| All known centres with such donors, over the Drude g | B 0.76 to 1.4 (5 %), 0.67 to 1.2 (7 %): agrees; C 1.8 to 3.4 (5 %), 1.3 to 2.7 (10 %) | `run_donor_limit.py` |
| Most extra donors near the holes that the hole number allows (30 % more barrier Mg), and all known centres with them over the Drude g | C 1.6e18: 1.8 to 3.8; E 3.9e18: 1.1 to 2.5; D 3.3e18: 0.95 to 2.5 (AlN below), 1.8 to 3.6 (on top); half as many donors with two charges (Mg between the lattice sites) do no better. Replaces the numbers of v1.45.0 to v1.65.0, which put the charged Mg that goes with each donor next to the holes | `run_donor_limit.py` |
| Hall density at 20 K over 100 K on maps above random ions with 10 % constant donors | B 1.29 to 1.33 (measured 1.40), C 1.30 to 1.36 (1.77) | `run_donor_limit.py` |
| Two stacks that differ only in how the GaN channel was grown (Wu et al. 2024), mobility 53 and 36 cm^2/Vs at 2 K | all scattering 7.1 and 10.5e12 cm^-2 centres at the quantum limit, difference 3.4e12 (3.8e12 at 10 K), about what C, D and E miss | `run_missing_count.py` |
| Checks of how well the holes hide a charge | STLS theory with the thickness of the gas: charged centres 0.8 to 1.2 times as strong (1.7 in B); donors at a GaN/AlN interface (Chaudhuri et al. 2021): mobility 135 calculated, 350 with the average repulsion alone, about 30 measured | `run_extra_donors.py` |
| Self-consistent quantum density against the linear response | rms spread within 15 % (all gases; waves up to 2 k_F) | `run_quantum_uneven.py density` |
| Independent holes above the same random Mg: Hall density at 20 K over 100 K | B 1.01 +- 0.03 and 0.995 +- 0.009, C 1.10 +- 0.04 and 1.05 +- 0.01 for two broadenings (measured 1.40 and 1.77), and no strong rise of the resistance | `run_quantum_uneven.py hall` |
| Spread of the density (rms over mean) from single Mg ions at random places, holes that repel each other (exchange and correlation of a uniform gas), waves up to k_F to 2 k_F | thin gas: B 0.53-1.03, C 0.39-0.73, D 0.24-0.65 (both AlN placements), E 0.21-0.33, P3 0.20-0.41, P1, P2, P4 0.29-0.60; with the thickness of the gas (used in the papers): B 0.43-1.09, C 0.31-0.68, D 0.20-0.56, E 0.17-0.28, P3 0.15-0.35, P1, P2, P4 0.23-0.55; from the Al fraction as atom probe maps it (Ahmadi et al. 2014) 0.21 (B), 0.13 (C), 0.04-0.09 (others) | `run_ion_spread.py` |
| Maps of B and C above random single ions, only g_D and (kl)_c fitted | misfit 1.8 to 3.5 % (B), 9.5 to 12.3 % (C); Hall density at 20 K 1.20 to 1.32 (measured 1.40) and 1.18 to 1.28 (1.77). Holes that do not repel each other: 3.5 to 4.2 and 11.8 to 12.9 %. Groups of 4 to 32 ions in C (older repulsion): 7.6 to 3.3 % | `run_ion_maps.py` |
| The six gases above g = 1 with the calculated spread, only g_D per gas and one F fitted | Hall density missed by 5.7 to 7.0 % (even gas 8.9), resistance by 2.6 to 3.2 % (2.3). Rise, calculated / measured: D 8-20 / 33 (AlN below; 3-5 with it on top), E 1 / 0, P1 4-17 / 14, P2 4-15 / 4, P3 1-3 / 9, P4 3-11 / 8 % | `run_uneven_predicted.py` |
| Older maps with groups of Mg at one depth (corrected Hall average) | single ions 3.2 (B) and 11 % (C); best near 8 (B, 0.8 %) and 16 (C, 0.6 %) | `run_grouped_maps.py` |
| Scattering by such groups against single ions, exact | 0.8 to 1.9 times, so they would not fill the gap in g | `run_grouped_mg.py scatter` |
| Still not explained | most of the Hall rise of C; R of C at 20 K (1.5 times too high; a hopping current lowers this only to 1.4); Hall density of P1 at 8 K | `run_hall_followups.py`, `run_uneven_all.py` |
| Spin flips on neutral Mg | sigma_flip/sigma_tr = 0.15 to 0.25; adding them does not improve the fits, and does not exclude them | `run_spin_flip.py`, `run_full_interaction.py` |
| B and C with holes below k l = (k l)_c localized, g_D matched at 100 K, 30 to 100 K | (k l)_c = 1.88 and 1.09, rms 0.004 and 0.009 (without lattice vibrations, up to 1.50.0: 1.50 and 1.02, 0.014 and 0.012); overshoots at 20 K by 1.6 times (hopping left out) | `run_mobility_edge.py` |
| Newest gas, Wang et al. 2026, not used to build the model | rises 1.85 times to 20 K; the (k l)_c of C gives 2.2 to 3.0; own fit 0.85 to 0.98; needs barrier Mg for its density | `run_wang_check.py` |
| Lowest g the known centres allow over the Drude g (neutral Mg at the quantum limit, largest cap Mg of SIMS): with 1.3 times all neutral Mg / with a 1 nm Al tail | E 0.83 to 1.04 / 0.67 to 1.02; D, AlN below 0.91 to 1.26 / 0.74 to 1.24; D, AlN on top 1.12 to 1.55 / 0.78 to 1.35; P3 reached without either | `run_closure_drude.py` |
| Localization flow of the 2D Anderson model (hamop, L = 16 to 64) against the interpolation used for B and C | 21 slopes, g = 0.001 to 2.8, chi^2 per point 1.16 | `run_flow_check.py` |
| Six-band spin splitting of E at k_F with the k-linear term A7 (Rinke 2008: 0.046 eV A) of either sign and an Al0.25Ga0.75N barrier (linear or bowed parameters) | 0.08 to 0.45 meV, alpha = 0.05 to 0.26 meV nm (0.56 meV with A7 = 0.19); light bands alpha = 4.5, 4.7 meV nm; heavy hole no linear term | `run_hole_spin_orbit.py` |
| Own Cartesian six-band code against the PRB code (bulk) and kpenvelope (E) | 2.5e-9 eV; 0.1773 meV in all three | `run_hole_spin_orbit.py` |
| Hall rise from aligned Mg spins (candidate): 1/T term fitted to the Hall densities of P1-P4 up to 80 K; alignment of the neutral-Mg spins (g = 2.07) | rms 0.008 (P3), 0.017 (P4), within scatter (as for other smooth shapes); 0.046 (P1, noisy), 0.023 (P2, levels off below 16 K); 2.3 % aligned at 24 K and 0.8 T; sideways bias needed per aligned spin 0.8 to 7 %; at 4 K and 9 T the spin part falls to 0.59 of its low-field slope | `run_hall_spin.py` |
| Al tailing into the cap at the hole interface (exponential tail, 10-90 % width w; atom probe finds 1 nm at such interfaces, Mazumder et al. 2012), solved self-consistently | w = 1 nm (2 nm): alloy scattering x2.4-4.9 (x2.7-6.6), density -2.3 to +4.2 % (-5.4 to +9.1 %); in P3 mu ~ p^-0.76 (p^-0.56) instead of p^-1.58; with every Mg at the quantum limit and the largest cap Mg SIMS allows, E at 0.68-0.88 of its Drude value, D 0.75-0.97 (AlN below), 0.79-1.06 (on top), no SIMS calibration needed; with the computed Mg strength E, D still 1.9-3.2 times too conductive | `run_graded_interface.py` |
| Al spread evenly over the first 1-3 nm of the cap at a quarter to a third of the barrier Al (electron microscopy of MOCVD caps, Papamichail et al. 2024) | alloy scattering x2.5-6.4, about as much as the 1-2 nm tails, as the Al pushes the holes away; quantum-limit g between the values of the two tails; densities -1 to -9 % | `run_graded_interface.py --plateau` |
| Sample D with its 2 nm AlN layer as Al0.47Ga0.53N (atom probe of MOCVD AlN interlayers, Mazumder et al. 2013), either placement, abrupt or with a 1 nm tail | density within 4 %, quantum-limit g within 5 % of the pure-AlN values | `run_graded_interface.py --interlayer` |
| Dipole scattering from the random alloy of the barrier (Jena et al. 2000), screened, also with weakened screening and the hole sheet 0.3 nm from the interface | at most 3.3 % of the Drude scattering of D, E and P3 | `run_hall_spin.py` |
| Grid and window check of the six-band numbers of E (potential held fixed; 0.1, 0.05, 0.025 nm grids; 20 and 32 nm windows; sparse solver, same as dense to the digits stored) | splitting at k_F 0.1773 to 0.1782 meV (alpha 0.102 to 0.103 meV nm); light-hole share 10.3 to 10.4 % | `run_fine_grid.py` |
| hamop against a direct inversion; labplan against hand-made error bars and 300 simulations | 0.06 per cent; 4 per cent, same chi^2 excess (333.1), 300 of 300 rejections | `run_tool_checks.py` |
| Antilocalization of Yamada et al. (B_min = 40 mT) in the same interference form, measured heavy-hole mass 1.9 m0 | B_min = 3.4 to 4.8 B_so; alpha = 0.10 to 0.12 meV nm (0.16 to 0.19 for 1.2 m0), inside the six-band 0.05 to 0.26; their formula reproduces their 0.53 (1.6). The measured dip is over 100 times shallower than this form gives, so the value is not safe and not used in the papers | `run_wal_check.py` |
| Hall rise, further candidates (P1-P4, B, C) | density patches p_H/<p> = 1 + (k - 1) s^2 (checked against an exact layered gas): for s = 0.2, -0.3 to -1.6 % in P1-P4 with k = g_D/g (superseded: +1 to +2.4 % with the full density dependence, `run_hall_patches.py`), +6 and +9 % in B and C (edge picture, no fit); F(T) = F70 + b ln(70 K/T) fitted: -0.43 at 70 K, -0.37 at 24 K (rms 0.050 against 0.053), held at -0.62/-0.73/-0.85 at 24 K rms 0.29/0.59/0.74; P3 Hall-run resistance 1.08 times the printed one at 24 K; any parallel path: one that does not grow on cooling cannot raise p_H of P1, P3 and needs 39 and 80 % of the current for P2, P4; one absent at 48 K needs g = 0.03 to 0.15 at 24 K (electrons with their own Hall voltage g < 0.04), far below g = 1 where conduction falls on cooling; screened charged centres (Das Sarma and Hwang 2005) make 0.8 to 5 % of the Drude resistance and change the Hall density between 24 and 48 K (P3) or 20 and 70 K (D, E) by under 0.3 %, against 4 to 18 % measured | `run_hall_cause.py` |
| Mg clusters (atom probe, Lanjani et al. 2026: 1e17 cm^-3, 1-9 nm, 58 % of the Mg) | as scatterers 8 to 40 times short in D and E at the largest cross section their size allows (14 to 130 as hard discs); with 42 % (70 %) of the barrier and interface Mg as single acceptors, 28 to 47 % (59 to 69 %) of the measured densities; fully charged clusters (92 Mg each) raise the barrier scattering at most 53-fold, against 240 to 260 needed for E, 480 to 490 for D (AlN on top) and 2400 to 3100 for P3 (Ishikawa et al. 2026) | `run_mg_clusters.py` |
| Hall density 24 K / 80 K (P1-P4) | measured 1.13, 1.03, 1.10, 1.09; model 0.99 to 1.00; a parallel path with no Hall voltage needs 6.5, 1.8, 4.5, 4.4 % of the current at 24 K, electrons of 1000 cm^2/Vs 0.2 to 0.7 %; F unchanged without it | `run_hall_paths.py` |
| Model density / measured, samples B to E, SIMS cap, field-lowered barrier Mg level (self-consistent) | 0.86 to 1.04 | `run_density_pf_sc.py` |
| The same with the barrier Mg 0.04 eV deeper (Hall on MOCVD p-Al0.25Ga0.75N gives about 0.295 eV, Lanjani thesis 2025) or shallower | densities change by at most 6 % (E 0.82 to 0.90 of the measured value) | `run_density_deeper_mg.py` |
| Same, barrier Mg fully ionized (upper bound) | 0.94 to 1.06 | `run_density_sims.py` |
| Holes within 1.4 nm of the interface (sample E) | 90 per cent; 12 per cent in the barrier | `run_band_profile.py` |
| Strongest neutral Mg / 2D quantum limit (heavy holes) | 0.55 to 0.76 | `run_neutral_2d.py` |
| Thin-gas neutral-Mg rate / Erginsoy (s = 1) | 0.6 to 1.3 | `run_neutral_2d.py` |
| g limited by all identified scatterers | 3.1 to 11 (measured 0.37 to 2.26) | `run_budget.py` |
| Same with every neutral Mg in the gas at the quantum limit | 2.0 to 3.6 | `run_budget.py` |
| Mobility exponent mu ~ p^k: neutral / alloy / roughness / measured | +0.1 / -1.6 / -2.2 / -0.2 to -0.3 | `run_scaling_p.py`, `fit_anneal_scaling.py` |
| Light/heavy mobility, short-range centres with band mixing (Born) | 4.5 to 5.2 | `run_overlap_sixband.py` |
| Dislocations, 1e10 cm^-2, one charge per c | g above 100 (B) to 800 (E) | `run_extra_checks.py` |
| Compensating donors needed in the gas (D, E) | 50 to 70 times the Mg there | `run_extra_checks.py` |
| Superseded by phonons.py: phonon share of the resistance at 80 K (upper bound, anneal series) | 9 per cent | `run_extra_checks.py` |
| Gap to the second subband / Fermi energy | 39 to 59 meV / 4 to 13 meV | `run_extra_checks.py` |
| rms density variation from charged centres; density over percolation density | 16 to 50 per cent; 3.4 to 10 | `run_extra_checks.py` |
| Extra quantum-limit centres needed in D, E | 0.9 to 1.3e13 cm^-2 | `run_extra_checks.py` |
| Mg in the gas as a screened charge: strength at the hole centroid; g against the atom picture | 0.84 to 0.97 (0.90 to 1.0 with the Friedel sum rule); within 40 per cent for D, E, P3, about half for B, C | `run_screened_mg.py` |
| Second hole bound to a neutral Mg (model) / H- | 0.0253 / 0.0277 Ha*; 6.1 to 12.1 meV in bulk, 14 to 27 meV at the hole centroid (acceptor radii 0.407 and 0.2896 nm) | `run_aplus.py` |
| Fermi temperature / temperature of the lowest R_sh | B 51 K / 75 to 90 K, C 74 K / 110 K, D 128 K / 60 to 80 K, E 156 K / 20 K | `run_hot_gas.py` |
| Warm gases B, C: ionized barrier Mg g cold to warm; quantum-limit g with every allowance | 17 to 33, 32 to 58; 1.16 and 2.14 (cold 1.14 and 2.10) | `run_hot_gas.py` |
| Superseded by phonons.py: phonon share of the lowest R_sh, bounded by the resistance of E | B 1, C 3 per cent; D below the reading error | `run_hot_gas.py` |
| Roughness-limited g at a GaN/AlN interface at the density of D (if all GaN/AlN scattering were roughness); spin-relaxation time / scattering time | above 280; 3 to 1600 | `run_small_bounds.py` |
| Pyramidal defects D would need / found at 6.7e19 cm^-3 Mg | 0.9 to 2.4e18 / 1.9 to 8.9e16 cm^-3 | `run_pid_check.py` |
| Strongest neutral Mg / quantum limit: radius 0.29 to 0.41 nm, hole mass up to 2.3 times | at most 0.89; the limit needs a radius of about 0.7 nm | `run_strength_scan.py` |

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
1.2 to 2.0 times too conductive (`run_closure.py`). With the SIMS calibration and phonons also at their edges, E and D with the AlN below are reached and D with the AlN on top stays 1.2 to 1.5 times too conductive (1.1 to 1.4 if its 2 nm AlN, which SIMS cannot resolve, holds its share of the barrier Mg; `run_mg_in_aln.py`). Zhang et al. list every other stack from the top (p-GaN/AlGaN/GaN), so their "Al0.25Ga0.75N (7 nm)/AlN (2 nm)" most likely places the AlN below the AlGaN; both placements are kept. The microscopic model (`run_microscopic.py`) fixes the quantum corrections at 0.84 to 1.04; with them E is reached (0.87 to 0.99 of its Drude g), D with the AlN below comes to 0.99 to 1.17 and D with the AlN on top stays 1.22 to 1.44 times too conductive. That model uses the ballistic interaction term at k_B T tau/hbar = 0.06 to 0.85 and T/T_F up to 0.6, and weak localization at g = 1 to 2.3; `run_microscopic_ext.py` tests both (higher-order weak localization below 5 per cent at g >= 1.6, interaction shape within 7 per cent of linear up to 0.6 T_F) and adds phonons at their upper bound. B and C give F = -0.29 to -0.34 depending on how these warm, partly localized gases are treated, a spread as large as their gap to the six-gas value (-0.37), so the data cannot say whether their interaction is weaker (`run_followups.py`); the flow they rely on matches a direct lattice calculation (`run_flow_check.py`). The phonon strength allowed by the six curves themselves is up to 6 times the bound from E, for either sound speed, and F hardly moves. The resistance curves alone tie the spin-orbit strength to the dephasing rate: with the standard rate alpha = 0.9 to 1.2 meV nm, and the best fits have a rate 4 to 8 times faster with alpha = 1 to 3 meV nm and F = -0.34 to -0.36 (`run_so_dephasing.py`); with that rate B and C give the same F as the six gases. Heavy holes in bulk wurtzite have no k-linear spin splitting; the six-band model with the interface field, A7 and an AlGaN barrier gives 0.08 to 0.45 meV at k_F, below the 1.6 meV or more the fits need without spin flips (`run_hole_spin_orbit.py`). With spin flips on the paramagnetic neutral Mg, at the rate our neutral-Mg model brackets, the six curves fit as well as with faster collisions and need no more spin-orbit coupling than the six-band value (`run_spin_flip.py`); the spin-1/2 picture of the hole and of the bound hole makes that rate good to about a factor of two. Read with the measured heavy-hole mass and the conductance minimum placed by the same interference theory, the antilocalization of Yamada et al. gives 0.10 to 0.12 meV nm, inside the six-band range (`run_wal_check.py`); their printed Hall values put their samples at g = 0.65 and 0.09, so this is an order-of-magnitude reading. The full interference correction is removed only near B_tr = 19 to 95 T, so the earlier statement that a few tesla would remove it was wrong; a perpendicular field also aligns the Mg spins (which lowers g) and splits the hole spins (which can raise it through the interaction term), so it mixes effects; a field in the plane, which barely bends the orbits in a 1.8 nm gas and hardly splits heavy-hole spins, isolates the spin flips: with them g falls by 0.02 to 0.06 at 9 T and 10 K and by 0.25 to 0.36 at 4 K, without them by under 0.002 (`run_inplane_check.py`). The interaction term was first used in its ballistic form only, although k T tau/hbar is 0.06 to 0.9 here; with the full form of Zala, Narozhny and Aleiner (`run_full_interaction.py`) F becomes -0.45 (-0.48 with the other reading of t and -0.40 with t = f: the printed integral for t and its printed small-x limit disagree in the linear term, and reading one coefficient of h5, Eq. (3.41f), as (1/2 - F/2)(1+F)^2 instead of (1/2 - 2F)(1+F)^2 removes all of it; the printed integral is kept because its t falls steadily with x like f, while the other reading rises above 1 and turns negative for positive F, `run_bracket_checks.py`), the curves change by under 5 per cent, the Drude g rises (E 2.7 to 2.9, D 2.0 to 2.2) and the closure improves (E 0.85 to 0.89, D with the AlN below 0.92 to 0.99). No controlled theory of the interaction correction exists for g < 1 near T_F; B and C do not need one, as the localization edge alone describes them (`run_bc_robust.py`). The Hall densities rise on cooling (3 to 13 per cent in P1 to P4 from 80 to 24 K), which the model does not give; a minor parallel path (hopping, or a trace of fast electrons) is needed and is not in the model (`run_hall_paths.py`). Over the full printed temperature range (`run_hall_temperature.py`) the rise starts below about 40 K and differs between pieces of the same density (P1 14 %, P2 4 % at 24 K); the interaction alone would need F = -0.63 to -0.86, thermal light holes give the wrong order between pieces, and an energy-dependent collision time gives under 1.1 %, density patches lower the Hall density of a metallic gas on cooling (p_H/<p> = 1 + (k - 1) s^2 with k = d ln g / d ln p, which falls on cooling there) but raise it in the insulating B and C, and an F that changes with temperature is rejected by the resistance curves (rms 0.29 to 0.74 if it reaches the values the Hall rise needs, `run_hall_cause.py`), so the cause stays open for P1-P4; the two runs of P3 differ by 7.7 % at 24 K, about as much as its Hall density rises; a Hall rise beyond theory is also seen in dilute GaAs hole gases (Gao et al., Phys. Rev. Lett. 93, 256402 (2004)). Hall against field up to several tesla would separate a parallel path from the rest. For the missing scattering, a candidate that atom probe of these caps could check is Al reaching about 1 nm into the cap, as found at interfaces with negative polarization charge; with every Mg at the quantum limit it brings E and D to their data (`run_graded_interface.py`). A candidate not in the model is the spins of the neutral Mg: the Hall field aligns them (2.3 % at 24 K and 0.8 T), and skew scattering by aligned spins would add a Hall part growing as 1/T; that shape fits P3 and P4 within their scatter but not P1 (rms 0.046 against a scatter of 0.023) or P2 below 16 K, needs a sideways bias of 0.8 to 7 % per aligned spin, which is not computed, and would make the Hall voltage bend near 4 K and 9 T (`run_hall_spin.py`). Hopping in the cap is now ruled out for P1-P4: the etched control of Wang et al. (Appl. Phys. Lett. 129, 063306 (2026)), 50 nm p-GaN with the same 2e19 Mg, still freezes out at 167 K with 5.6e7 Ohm, 30 to 130 times above what the path needs (`run_wang_check.py`); the bound does not reach the 3 to 5e19 caps of B-D. The newest gas of that paper, not used to build the model, needs barrier Mg, sits on the insulating side and rises as the edge picture predicts with (k l)_c = 0.85 to 0.98, so the B and C values (1.24, 1.63) are upper values. The percolation density uses the classical estimate of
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
