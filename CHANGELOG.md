# Changelog

## 2.9.2 (2027-01)

- Same code, data and results as 2.9.1, whose archive on Zenodo failed while Zenodo was down.
- CORRECTED credit: Gerber et al. (Phys. Rev. B 94, 094202 (2016)) find a similar balance in granular metal films, but explain it by tunnelling between grains and not by interference. The entry of 1.79.0 and the papers said less clearly that the balance is known from thin metal films. The papers now say it correctly.

## 2.9.1 (2027-01)

- NEW TEST (run_spin_splitting.py): a stronger spin splitting, 2 alpha k_F with one alpha for all gases. Yamada et al. (2024) report alpha = 0.53 meV nm (antilocalization) and 2.0 to 2.1 meV nm (beating, for a hole mass of 1.2). With 2 meV nm the mismatch of L below 50 K is gone and that of Y1 and Y2 about halved, but the six gases fit worse (2.8 %) than without any turning (2.3 %), and P2 would gain on cooling. With 0.53 they fit almost as before (2.1 %), with little effect on Y1 and Y2.
- CORRECTED in the papers: the text of Yamada et al. gives 2 % for the change of the resistance up to 15 T, we read 1.3 % from their figure; both are now given. Mobilities near 80 K reach 60 cm^2/Vs (P1), not 55.
- One new test (113 in all).

## 2.9.0 (2027-01)

- NEW TEST: a Mg-capped gas measured down to 2 K (T. Li et al., Appl. Phys. Lett. 129, 263507 (2026); run_cold_logic.py, data/gan_cold_logic_lit2026.json), called L and not used for any rule. Heat acts on it as on clean gases (1.1 times) and from 150 to 50 K it loses 0.29 in g, as the logarithm asks.
- NOT EXPLAINED: L (g = 1.36) does not turn. 65 K / g and the balance put its turn near 50 K, but it improves down to 2 K. From 50 to 2 K its g without heat falls by 0.05, the theory with turning spins asks for 0.31. fig2(b) shows it.
- NEW CHECK (run_al_common.py): one and the same spread of Al does not fit all wafers. With the same assumptions for all gases, D and E need about 2 times (at least 1.4) and C about 5 times (at least 3.8) the Al of P1 to P4, which would all fit one tail of 1 nm.
- WARM HOLES (run_warm_holes.py): the measured heat part fixes how much power the holes can hand over. The contacts of L pass current only at a few volts at 2 K, where its holes may be at 15 to 25 K, so its lowest reading is not a clean test.
- BOTH LEVELS (run_spin_two_levels.py, run_spin_two_fit.py): the light holes, 10 meV above, were left out of the spin rates. With them the spin in the plane turns 2.4 to 3 times faster, along the axis still less than 0.6 % per collision. The six gases then give F = -0.362 and 2.0 % (1.7 % with one level, 2.3 % without turning), and the mismatch of Y1, Y2 and L below 50 K shrinks by 20 to 40 %.
- NOT EXPLAINED: Y1, Y2 and L ask for a loss of about 5 % in all directions (run_spin_all_ways.py). No cause was found.
- RULED OUT (run_two_level_repulsion.py): the extra channels of the repulsion that two levels bring in silicon. In GaN the levels lie too far apart (10 meV), the six gases fit slightly worse (2.1 %) and Y1, Y2 and L change by less than 0.06.
- RULED OUT (run_phase_loss.py): a faster loss of phase. Three times faster, the six gases fit a little better (1.65 %), but Y1, Y2 and L then ask for even more loss. Spins of Mg that flip in 10 to 30 % of the collisions help Y1 and Y2 in part, not L, and the six gases fit worse (2.1 to 2.5 %).
- LENGTH OF THE Al TAIL (run_al_common.py): P1 to P4 and B ask for 0.8 to 0.9 nm, D and E for more than 2 nm in the middle of the ranges. 2 nm fill 0.8 to 0.9 of the gap in D and E and 0.36 in C, with the Al scattering at its strongest.
- Four new tests (112 in all).

## 2.8.0 (2027-01)

- fig2(d) shows Y1 and Y2 (Wang et al. 2023), which are not fitted, beside the six fitted gases, from 4 to 225 K.
- NEW CHECK of the corrected rows of P3: the preprint of the same authors (SSRN 5265423, Fig. 4(a)) has 11.5 kOhm near 4 K and 13.3 kOhm at 24 K, as in our corrected data. The published table prints 11.4 kOhm at 24 K.
- One new test (108 in all).

## 2.7.1 (2027-01)

- The two gases of Wang et al. (2023) read again, now from the colour of the lines instead of by eye (up to 5 % different in the gas with AlN). The result stands: misfit 3.1 to 4.2 % with the loss, 7.8 to 9.8 % without, strength of heat 0.77 to 0.93, and g stays level from 50 to 10 K (+0.03 +- 0.06, theory -0.29 to -0.33).
- CORRECTED in the papers: a current in the doped top layer cannot hide the loss, since it would have to grow on cooling.

## 2.7.0 (2027-01)

- NEW TEST: two Mg-capped gases that were not used for the rules (Wang et al., Appl. Phys. Lett. 123, 262107 (2023); run_new_gases.py, data/gan_cold_pfet_wangyj2023.json). From 50 to 225 K the clean heat part and the loss k = 0.82 describe both with one number each, misfit 3.4 to 5.6 %, without the loss 8 to 10 %.
- CORRECTED: the rule that heat acts 1.5 to 3.4 times as strongly where many holes meet strong disorder holds for eight of ten gases. It fails for these two (0.7 to 0.9).
- NOT EXPLAINED: below 50 K they lose no conductance (+0.04 +- 0.07 in g to 10 K), the theory expects a loss of 0.3.
- figS9(c) shows the two gases. run_etched_gate.py also gives the transistor of this paper (0.18 MOhm per square). Some figures are a little less tall.
- One new test (107 in all).

## 2.6.0 (2027-01)

- NEW: an etched GaN p-channel against the limit that heat sets (run_etched_gate.py, data/gan_etched_gate_kims2026.json; Kim et al., Solid-State Electron. 238, 109407 (2026)). At 25 C the channel under the gate has 3.4 to 4.3 MOhm per square, 40 to 50 times the same layers where they are not etched. The number of holes under the gate is not known.
- One new test (106 in all).

## 2.5.0 (2027-01)

- CHECKS of the turning law of 2.4.0 (run_turn_law.py). Of the 28 ways to leave out two gases only B and Wa gives a clear effect of the number of holes (p^0.61, the next one p^0.28), so this effect is a hint only.
- Other materials with a gate, power of g measured / from the balance: MoSe2 holes -0.59 / -0.35 to -0.55, ReS2 -0.53 / -0.66 to -0.94, WSe2 -1.93 / -0.4 to -1.2. The explanation works roughly in the first and fails in the other two.

## 2.4.0 (2027-01)

- NEW: why a gas turns near 65 K / g (run_turn_law.py). The heat part grows as T^1.5, so the balance of heat and loss asks for a turning temperature that goes about as g^-1.2 and p^0.7. Eight gases: g^(-1.03 +- 0.13) and p^(0.11 +- 0.14). Without B (the balance fails) and Wa (heat acts more strongly) six gases give g^(-1.16 +- 0.09) and p^(0.61 +- 0.17). The two were left out after seeing the data.
- Some figures are a little less tall.
- One new test (105 in all).

## 2.3.0 (2026-12)

- NEW: the logarithm of the repulsion gets the factor 1 - 4/(pi g_D) that Minkov et al., Phys. Rev. B 76, 165314 (2007), measured in InGaAs hole gases of the same conductance (run_repulsion_law.py, data/ingaas_minkov2007.json, now part of run_spin_theory.py). No number is fitted for it. P2 then loses 0.064 in g from 16 to 4.4 K, 0.062 is measured (0.12 without the factor). F = -0.38.
- NEW CHECK: P1 at 8 K, from its Hall table and not used in any fit. Change of g from 16 to 8 K: measured -0.018 +- 0.014, theory -0.016 with turning spins, -0.077 without.
- P3 below 16 K: a repulsion that grows on cooling would lift P2 more than P3, which is not seen.
- CORRECTED: 2.1.0 and 2.2.0 quoted F of InGaAs as -0.40 to -0.43. The full paper gives -0.38 in good conductors and -0.44 to -0.47 at the conductance of our gases.
- fig3(a) takes the Drude g from the new theory (bars change by up to 3 % of the resistance). fig_spin is less tall.
- One new test (104 in all).

## 2.2.0 (2026-12)

- NEW: collisions turn the spin of the holes. run_spin_mixing.py computes how much of its spin a hole loses per collision, from the mixing of the hole bands (as Golub and Pedersen, Phys. Rev. B 65, 245311 (2002), for GaAs; their Fig. 1 is reproduced). 3 to 8 % in the plane, 0.2 % along the axis in the six gases above g = 1.
- NEW: run_spin_theory.py puts these rates into the theory of the loss, with no number fitted for the spin. Misfit of the six gases 1.7 % (2.4 % without), F = -0.40.
- CORRECTED: a turning spin also cuts part of the repulsion term at low temperature (Minkov et al., Phys. Rev. B 75, 193311 (2007)). run_spin_link.py (2.1.0) left this out. Its fit with a free link and its field test (a first fall of g near 2 T in P3) are replaced by run_spin_theory.py and run_spin_tests.py.
- NEW: run_spin_tests.py. Variations of the inputs, the clean gases, density dependence, turning points, and a test in a magnetic field (P2 at 4.4 K and 3 T, +0.17 without turning, +0.01 with it).
- New figure fig_spin (Fig. 3 of the Letter; the budget, fig3, is now its Fig. 4) and fig_spin_slide. figS4(a) uses the new theory.
- One new test (103 in all).

## 2.1.0 (2026-12)

- NEW: run_spin_link.py. P1 to P4 are fitted down to 4.4 K with the link between spin and motion free. A strong link explains why the loss stops in P2, but not all of the gain of P3 (0.21 at most against 0.23 in g). Also: F of the six gases if the repulsion term is smaller than theory says, as measured for holes in InGaAs.
- Figure S16 has two panels instead of three (the heat part needed with and without the loss is no longer shown). The numbers stay in clean_heat.json.
- The Supplement has a new order of figures: S1 = figS17, S2 = figS9, S3 = figS16, S4 = figS4, S5 = fig4.
- One new test (102 in all).

## 2.0.0 (2026-12)

A correction of the data. Statements that changed are listed here.

- CORRECTED: in the supplementary table of Patelli et al. (2026) the resistances of P2 (780 C) and P3 (860 C) stand one and three rows too high in temperature. Their Fig. 5(a) and their second table show the right rows. data/samples.json now has the corrected values, the printed ones are kept.
- CORRECTED: the Mg of P1 to P4 falls to 1.25e19 per cm^3 at the barrier, read from their depth profile. We had used the nominal 2e19.
- NEW: data/gan_anneal_patelli2026.json, the full tables of P1 to P4 up to 560 K, the hydrogen in the caps and the depth profiles.
- WHAT CHANGED: the loss in the cold is k = 0.82 +- 0.02 (was 0.88), and the six gases follow it more closely. The three best gases lose 0.59 +- 0.10 (was 0.47), so the hint that the loss fades is weaker. P3 was measured down to 4.4 K and still improves there, although the balance and the theory put its turn at 26 and 13 K. Known atoms explain B and P1 within the uncertainty and P2 to P4 up to 10 %.
- WHAT DID NOT: the order of the turning temperatures, seven of eight within 25 %, F = -0.41, and everything on B to E.
- Heating drives nine tenths of the hydrogen out of P2 to P4, but in the cold it hardly changes the sheet.
- Wang et al. (2026) and the supplement of Chaudhuri et al. (2019) read in full, contact_checks.json updated.
- Figure S17 (Fig. S4 of the Supplement) redrawn from measured data. Older scripts that the papers do not use were not run again; their results still rest on the printed table. Two new tests (101 in all).

## 1.99.0 (2026-12)

Two questions of a reader: is all the Mg active, and can the Hall data be trusted.

- NEW: data/contact_checks.json. What each source reports about its contacts, with the place in the paper, and the active Mg in the caps of Zhang et al. (2026), read from their Fig. 4(b).
- NEW: run_data_checks.py. Density and scattering with part of the Mg inactive (blocked by hydrogen, for example), and the main results with all Hall counts wrong by one factor.
- CHANGED STATEMENTS: the calculated numbers of holes (86 to 104 % of the measured ones) hold if all Mg is active. With 80 %, the share that Zhang et al. find in their caps, it is 68 to 90 %. That neutral atoms scatter more than charged ones is safe in six of eight gases, not seven (C is even at 80 %).
- What does not need the Hall counts: the order of the turning temperatures, and the loss in the cold when the heat part of each gas is free.
- New figure S17 (Fig. S4 of the Supplement). Two new tests (99 in all).

## 1.98.0 (2026-12)

The law of the dense gases checked on two gases that were not used for it.

- run_new_platforms.py real_holes: both gases of Dill et al., J. Appl. Phys. 137, 025702 (2025) and its supplement, read in full. With the numbers of holes calculated there and nothing fitted the law gives their heat part within 12 % at five temperatures (50 to 295 K). Replaces the rougher check of 1.97.0 at room temperature only.
- The ratio of light to heavy mobility when vibrations limit both is 2.9 to 4.0 in these two gases (2.9 used before). The factor from two kinds of holes stays 1.00 to 1.14.
- Papers: the same authors saw weak localization, that is interference, in a clean gas below 30 K in a small magnetic field. This fits the theory, in which interference is present in clean gases but hidden by the repulsion.
- 97 tests.

## 1.97.0 (2026-12)

Measured heavy and light holes in place of fitted ones.

- NEW: run_new_platforms.py real_holes. J. Wang et al., Appl. Phys. Lett. 126, 213102 (2025), read in full: 4.6e13 heavy and 0.65e13 light holes, mobilities 262 and 1242 cm^2/Vs at 8 K. With these and the ratios of Dill et al. (2025) the two kinds of holes, which share the current, can raise the heat part of a dirty gas by 14 % at most. Up to 4.3 times is found. This replaces the free fit of 1.95.0 (two_kinds) in the papers and rules this explanation out more firmly.
- NEW: outside check of the law of the dense gases, the gas of Dill et al., 5.1 kOhm at room temperature, law 4.4 to 5.0.
- Light holes make the Hall count too low (3.1 instead of 5.25e13 in the clean gas). So they cannot be the reason why five Mg-capped gases show more holes than calculated.
- Supplement: all symbols explained on the first page.
- One new test (97 in all).

## 1.96.0 (2026-12)

What the one factor of dense, disordered gases can mean, checked against two papers read in full.

- CORRECTED: 1.95.0 and its papers said that nobody has used terahertz light on GaN hole gases for this. Holes were seen in this way in a clean GaN/AlN gas (Wang et al. 2025) and in two samples with electrons and holes at room temperature (Condori Quispe et al. 2017). What is missing is a series with different disorder.
- NEW: run_new_platforms.py light. The two samples of Condori Quispe et al. show 0.93 +- 0.20 and 1.4 +- 0.6 of the calculated number of moving holes. Fewer or heavier holes would give 0.79 and 0.54, so this does not decide. If only part of the area of Wa carried current, its loss in the cold would be twice that of the other gases, so patches are unlikely there.
- The same script: PdCoO2 films (Barbalas et al., PRB 106, 115113, Table I) follow the same form of the law, with a heat part up to 1.2 times larger. The piezoelectric part of the theory (Sergeev, Reizer, Mitin, PRB 69, 075310, Eq. 1.2) is at most 0.006 R0 at 100 K. Eqs. (4.21) and (4.22) of the code were compared with the printed ones and agree.
- Letter: the paragraphs on heat in dense gases, on the loss without Mg, on theory and on transistors are shorter and plainer.
- One new test (96 in all).

## 1.95.0 (2026-12)

Does the Mg cause the loss in the cold, and what the one factor of 1.94.0 can mean.

- NEW: run_new_platforms.py no_mg. A gas without Mg that conducts almost as poorly as the best Mg-capped ones (GaN/AlN with Si and O at the interface, g = 2.6) loses less conductance in the cold than the poor Mg-capped gases, k = 0.3 (0.0 to 0.6). The theory with the F of the Mg-capped gases, not fitted to this gas, expects 0.2 to 0.5. With the ten Mg-capped and three clean gases: k = 0.9 (poorer seven), 0.5 (best three), 0.3 (this one), 0.0 (clean). So the loss seems to fade as gases conduct better, with or without Mg. A hint only: one gas, and it holds for a logarithm as the shape of the loss.
- NEW: run_new_platforms.py two_kinds. Two kinds of holes that share the current do not give the one factor by which heat acts more strongly in dense, disordered gases (14.7 against 11.0 % rms).
- CORRECTED: 1.94.0 read the one factor as a stronger scattering by heat itself. Resistance alone cannot tell this from a current carried by fewer or heavier holes than the Hall voltage shows, as found in PdCoO2 films (Barbalas et al. 2022). The interference of vibrations and defects (Sergeev and Mitin 2000, read in full; Sergeev, Reizer, Mitin 2004) gives less than a tenth of what is measured.
- Figure figS16(a) shows the gas without Mg.
- One new test (95 in all).

## 1.94.0 (2026-12)

A simpler rule for dense gases, and papers that are easier to follow.

- NEW: run_new_platforms.py strength. In the seven GaN/AlN gases heat acts more strongly the more the cold gas resists, by one factor 1 + R0 / (3.0 kOhm) at all temperatures from 60 to 300 K (seven numbers instead of twelve, same misfit). This replaces the "second heat part" with its own temperature curve.
- One strength of the heat part for each of 28 gases. It is about 1 unless many holes (above 1.46e13 per cm^2) and strong disorder (cold mobility below 45 cm^2/Vs) come together, then 1.5 to 3.4.
- LIMITS: in X2, X3, Q1, Q2 and Wa the Hall density is 1.5 to 2.7 times the calculated one. With the calculated densities their strength would be 1.1 to 2.0. The limit of density was chosen after seeing the data. The cause is open.
- Wa turns at 96 K with this rule (90 before, measured 85 to 100).
- Figures: fig2 of the Letter has four panels in the order of the text, with one gas taken apart into heat and the rest. figS9(b, c) show the new rule and the strength. Clearer labels in fig3(c).
- Supplement (10 pages) opens with a table of what each statement rests on and where it is weak.
- One new test (94 in all).

## 1.93.0 (2026-12)

A third device with undoped layers under the gate, and simpler papers.

- NEW: run_threshold.py fifth. X. Zhang et al., IEEE Electron Device Lett. 47, 712 (2026): 10, 7 and 5 nm of undoped layers left, 0.5, 0.4 and -0.6 V. The first step (0.1 V in 3 nm) agrees with the prediction of 1.91.0 that the voltage hardly depends on the depth without Mg (calculated 0.2 V, 0.5 V per nm in doped GaN). The second step (1.0 V), where the Al0.05GaN top layer is etched away, is not explained by the model.
- src/holegas/build.py: the top layer of a stack can now be AlGaN (x_pp).
- Figures: figS9 now shows what heat does, figS16 the loss in the cold and the turning temperature in other materials. The Hall figure (fig4) moved to the Supplement.
- Letter written again with three results, about 3,500 words, and one paragraph on what is not explained. Supplement (10 pages) in the order of the Letter.
- One new test (93 in all).

## 1.92.0 (2026-12)

Two more published gases as an outside test. The second heat part seems to belong to dense gases, not to AlN.

- NEW: run_new_platforms.py, data/gan_platforms_zhangxm2026.json (X. Zhang et al., ISPSD 2026, every plotted point). Q1, a plain stack without AlN at the holes, follows the rule of the seven GaN/AlN gases within 1.7 %, Q2 (AlN at the holes) within 3.1 %.
- CORRECTED: 1.83.0 to 1.91.0 tied the second heat part to AlN at the holes. One gas at a time it is there in dense gases (more than about 1.5e13 holes per cm^2), on AlN or not, and absent in all with fewer. With it Wa turns at 90 K (measured 85 to 100) instead of 167 K.
- LIMITS: this rests on Q1 and Wa, whose Hall densities are 2.3 and 1.5 times what the density model gives. With half the holes and no loss Q1 needs no second part. The limit was chosen after seeing the data. The cause is open.
- NEW: run_threshold.py third, fourth. Two transistors with undoped GaN under the gate. One is within the unknown oxide charge. The other (Beckmann et al. 2023) acts as if its nominally undoped GaN held 4 to 5e18 charges per cm^3, so the prediction of 1.91.0 is still untested, and undoped growth alone may not be enough.
- Letter rewritten in plainer words, Supplement cut from 13 to 10 pages. Figure of the loss and of the second heat part joined (figS16), figS17 removed.
- Two new tests (92 in all).

## 1.91.0 (2026-12)

Two checks of the field test of 1.90.0, and a gate on the density model.

- NEW: run_field_test.py spins. The energy that the field gives to the spins does not cancel the gain. With interference alone g still grows 2.1 to 4.0 times at 15 T, against -1.3 % measured.
- NEW: run_field_repulsion.py. Holes of C and B that repulsion locks in place: g changes by -1.9 to -9 % at 13 to 17 T (10 and 20 K, with the spins). Same sign as measured in another gas, and small. Moving holes at 20 K change as little, so this is no proof of the locked state.
- LIMIT FOUND: if the current includes the jumps that exchange allows, the locked state gives g = 0.09 to 0.14 (C) and 0.30 to 0.33 (B) at 20 K, two to four times the measured one, not 0.03 to 0.06 and 0.15 to 0.19. Moving holes give 0.6 to 0.7. Now in the Supplement.
- NEW: run_threshold.py. Gate voltage at which the hole channel switches off. An etch series (Chowdhury et al. 2019) is followed only if the GaN under the gate acts as if it held 4 to 6 times less Mg than nominal. With the nominal Mg the model fails for this wafer and for a second transistor (2020, 14 V against -0.5 V). The voltage at the oxide is not known, so only differences are a test.
- PREDICTION, not tested: without Mg in the GaN under the gate the voltage is 1 to 6 V lower and depends ten times less on the etch depth.
- Letter rewritten so that it reads as one story. The rule of alloys is now in the Supplement only. New paragraph on transistors.
- Supplement: every section starts with its result in plain words, new Sec. S5 on the gate, 13 pages.
- Two new tests (90 in all).

## 1.90.0 (2026-12)

Does interference stop the holes where g is below 1. Probably not.

- NEW: run_field_test.py, data/gan_field_yamada2024.json. A magnetic field undoes interference. In sample P of Yamada et al. 2024 (g = 0.65 at room temperature, 0.18 or 0.04 between 1.6 and 5 K) g falls by 1.3 % up to 15 T.
- With interference alone (exact transmission through squares with random obstacles) the field raises g in all 48 settings, by 7 % or more where the squares have g = 0.03 to 0.25, and 2.0 to 2.7 times where interference brings g down from 0.5 or more.
- LIMITS: one gas, exact temperature not given, its doped top layer may carry part of the current. Spins turned by the field and repulsion are left out of the calculation.
- One new test (88 in all).

## 1.89.0 (2026-12)

Do clean gases lose conductance in the cold too. It seems they do not, and the same theory expects this.

- NEW: run_clean_loss.py own, chance. Until now the curves of the three clean gases of Yu et al. were taken as pure heat. If heat adds the same scattering to each, their curves together fix a loss of their own. It is k = 0.0 +- 0.3 (-0.8 to 0.7 in 27 settings), against 0.88 in the Mg-capped gases with g between 1 and 2.3.
- NEW: run_clean_loss.py full, sets, joint. The full theory of interference and repulsion, fitted to the clean gases alone, gives F = -0.42, the Mg-capped gases gave -0.414 before. In poor gases interference wins, in clean ones repulsion makes up for it.
- LIMITS: the most resistive clean gas decides the result. No quantum effects at all would fit the clean gases as well. The theory is used partly above the temperatures for which it is safe.
- NEW: run_clean_loss.py aln. Six GaN/AlN gases with g of 7 to 120 show no loss (-0.7 +- 0.6). The one with g = 2.6 seems to lose.
- Fig. S2 (figS17) shows the clean gases too. One new test (87 in all).

## 1.88.0 (2026-12)

Is the disorder that poor growth adds neutral. One pair of samples says so, the other does not decide.

- CORRECTION: the second pair (GaN on AlN with and without Si and O at the interface, Chaudhuri et al. 2021) was taken as a sign of neutral defects, since the poorer sample holds 5 to 13 % more holes. These densities are for 300 K. At 100 K the ratio is 0.85 or 1.16, depending on the cleaner sample taken. Si and O are donors, so they are charged. The numbers of holes do not decide.
- NEW: run_neutral_test.py counts. The known donors would lower the density by only 9 to 10 %. In our calculation they scatter 5 to 8 times less than measured. If charges scattered 5 times more in all gases, they alone would make B more resistive than it is and would still not explain E.
- The first pair (Wu et al. 2024) stands. The charges needed would take more holes than there are. The Letter now says that the authors themselves blame doubly charged Mg and that this is one pair with g below 0.2.
- The sentence on growth is gone from the abstract and the summary of the Letter.
- One new test (86 in all).

## 1.87.0 (2026-12)

Why does the loss in the cold differ between the gases. Mostly it does not.

- NEW: run_common_loss.py. One loss for all (k = 0.83) matches eight of ten gases within 1.6 %, although g differs sixfold. An own loss for each gas improves this by at most 0.6 %.
- CORRECTION: the earlier estimate assumed 1 % reading errors for all gases. The curves of B to E and Wa were read from figures with about 3 %. With this the scatter of k is less telling than said (chance 6 %). If each gas is weighted with its own error, a small real difference is still likely (chance 1 % or less).
- HINT: the three gases with the largest g (E, P1, P3) seem to lose half as much (0.47 against 0.92). It depends on the shape assumed for the loss and may be a matter of selection.
- THEORY: in the cold the logarithm of the repulsion vanishes at F = -0.454, close to the values of these gases, so that interference alone is left, the same in all. At the temperatures of the data the full theory allows differences and gives roughly the measured order.
- Letter: the paragraph on what may stop the holes of B and C is now in the Supplement only.
- New Fig. S2 of the Supplement (figS17), the figures after it move by one. One new test (85 in all).

## 1.86.0 (2026-12)

The loss in the cold put to two tests.

- NEW: run_warm_gas.py shapes. The logarithm is not fixed by the resistance curves. A loss as sqrt(T) fits as well, and below 60 K a loss linear in T fits slightly better. All ten gases lose conductance on cooling with each shape. The turning points favor the logarithm (six of eight within 25 %, against four and two). The Letter said that one logarithm describes the gases, now it says that the curves do not fix the shape.
- NEW: run_warm_gas.py warm. The gases P1 to P4 are no longer cold at 130 K (Fermi temperature 94 to 126 K), and warm holes can conduct better without any quantum effect. With the scattering of neutral Mg solved at each energy this gives at most about a fifth of the loss (k = 0.78 +- 0.03 instead of 0.88).
- A loss linear in T would turn P1 and P3 at 13 to 14 K, below their coldest readings.
- One new test (84 in all).

## 1.85.0 (2026-12)

Heat and disorder where the holes touch AlN, and a correction.

- CORRECTION: 1.83.0 and 1.84.0 took the heat part as a sign that the Hall densities of X2 and X3 are too high. This overlooked the second heat part, known from GaN/AlN gases, whose holes touch AlN like those of X2 to X5. With it the Hall densities fit just as well. Heat does not decide, and both papers now say so.
- CONSEQUENCE: at their Hall densities Al (and Mg) give about half of the missing scattering in X2 and a third in X3. The abstract now says much, not most, of the missing scattering.
- NEW: run_clean_heat.py second. The rule of the seven GaN/AlN gases, taken unchanged, describes X2 to X5 within 1 % with one number per gas (0.8 to 5.2e13 cm^-2, another laboratory, Mg-doped cap). X1 of the same series, without AlN at the holes, misses it by 12 % or needs twice the usual loss.
- NEW: the second part is absent in P1 to P4, D and E (-0.01 +- 0.17 of its strength on AlN), so their loss in the cold is not a second heat part in disguise.
- NOW STATED: X1, X2 and X3 hold 1.6, 1.8 and 1.4 times what the density model allows at most.
- X2 to X5 are taken out of the average of the clean heat part (11 gases, 1.1 times, scatter 0.5).
- New Fig. S2 of the Supplement (figS16). One new test (83 in all).

## 1.84.0 (2026-12)

Is the agreement of the turning points a product of the fit.

- NEW: run_clean_heat.py turntest. Four of the eight gases that turn had helped to set the loss k. With k from P1 and P3 alone, which do not turn (0.76 +- 0.08), all eight turning points still come out within a factor of two and the same six within 25 %. Of all orders in which the measured points can be given to the gases, 0.4 % agree as well.
- NOW STATED: the plain rule 65 K / g is closer (16 %) but gives no reason, and the growth of the turning point with the density that the balance expects does not show in these gases, because of B and Wa.
- Letter and abstract: "without fitting any" is gone, as k had been fitted to four of these gases. The test with two other gases takes its place.
- Fig. 2(a): the word "calculated" ran into the gray band and its circle looked like a data point. It now stands next to a calculated point.
- One new test (82 in all).

## 1.83.0 (2026-12)

Both papers read from start to end, their main numbers checked against the stored results.

- CORRECTIONS in the Letter: interference alone lowers g by 6 to 41 % (was 5 to 41); steps in E at least 0.4 nm high (was 0.35, an older run); Hall density of B and C at 20 K within 3 % (was 6); charges scatter 1.4 to 3 times more than in the usual theory (was 1.5 to 2.8); P1 should turn near 28 K (was 27).
- CORRECTION in the Supplement: Hall mobility at 100 K 53 (B) and 18 cm^2/Vs (C), the 48 of before was the value at 80 K.
- NOW STATED: densities used for the heat part. P1 to P4 mean over the fitted range; X2 and X3 the calculated density, not the Hall density.
- NEW: with their Hall densities X2 and X3 would need 3.3 and 2.9 times the clean heat part, far outside all other gases. So the heat part speaks for the calculated densities.
- README: five rows brought to the values of the stored results.
- One new test that holds these numbers (81 in all).

## 1.82.0 (2026-12)

Mooij's paper read in full.

- CORRECTION: 1.81.0 spoke of a rule of metals. Mooij's rule is about disordered alloys, mostly of transition metals, near room temperature, with data up to 1100 K. The Letter now says so, and that the result for GaN does not settle the question for alloys.
- NEW: his own explanation, a lower limit of the free path, tested as a third reason (run_clean_heat.py mooij). It misses the readings of the ten gases by 13.9 % (weaker heat part 9.5 %, hidden loss 2.9 %).
- NEW: his plot for 18 GaN gases at 100 K, without a model. The temperature coefficient falls with the resistance and changes sign near 41 kohm (Wa, zero within 0.1 % per K). The balance puts this at 21 to 47 kohm, depending on the density. Gas by gas it is only rough and has the wrong sign for B and Wa.
- Supplement: the short check with independent holes on a lattice is left out for room (still in the code).
- One new test (80 in all).

## 1.81.0 (2026-12)

Why poor gases seem less sensitive to heat (Mooij's rule).

- NEW: run_clean_heat.py mooij. In metals the resistance rises less with heat the more resistive they are (Mooij 1973). Two reasons are debated, a heat part that disorder weakens (Ciuchi et al. 2018) and a loss from interference that hides it (Gantmakher 2011). With two numbers per gas each, the first misses the readings of the ten gases by 9.5 %, the second by 2.9 % (3.3 and 1.5 % for the six gases with g > 1). Without the loss the seven gases measured cold and warm seem to need 0.26 to 0.87 times the clean heat part, with it 0.80 to 1.13 times, without a trend.
- Tried and not claimed: slope of the resistance at 100 K of 15 gases against the expected loss. A line gives heat 0.94 +- 0.14 and k = 0.56 +- 0.24, but Wa and B lie far off.
- Letter: new paragraph, abstract and summary changed. The design rule (undoped GaN under the cap) and the list of g where the turning point vanishes are left out of the Letter; both are in the Supplement or the lesson.
- Supplement: Fig. S1(c) shows the seven gases without and with the loss. The paragraph on the usual rule for the crossover is left out (still in run_turning.py).
- Fig. 2(a): the word "crossover" stands to the right of the band, so that a calculated point next to it no longer looks like its symbol.
- One new test (79 in all).

## 1.80.0 (2026-12)

Hall densities of MoS2: the heat part checked in a second material.

- NEW DATA: data/mos2_baugher2013.json now has the Hall densities of samples M1 and B2 and the resistance of M1 against temperature (supporting information of Baugher et al. 2013, vector figures).
- NEW: run_clean_heat.py mos2. In both samples heat adds the same scattering at four densities, within 7 % from 200 to 300 K, as in the clean GaN gases. The turning points calculated with the loss from GaN are off by 0.44, 1.2 and 2.7 times.
- CORRECTION: 1.79.0 gave the turning points of MoSe2 holes as 1.19 to 1.31 times too high. That is with the heat part of the best curve. With the curves just above the crossover it is 0.69 to 0.99 times, because heat adds 2 to 5 times more there. The Letter now says within a third.
- CORRECTION: the turning point of one-layer MoS2 vanishes at g = 1.4 or more; sample M1 still turns at 28 K with g = 1.9.
- Supplement: Fig. S1(b) shows MoS2 too; the paragraph and the column of Table S4 on the scale of the turning point are left out (still in run_turning.py). One new test (78 in all).

## 1.79.0 (2026-12)

What errors alone can do, and the balance in a second material.

- NEW: run_clean_heat.py errors. With errors of ordinary size (assumed, listed in the script) nine of ten gases can share one heat part; Wa cannot. The loss in the cold differs more than such errors give. The theory expects losses of 0.34 to 0.96 for the six gases with g > 1 (data 0.47 to 1.19), but not in the same order.
- NEW: run_clean_heat.py mose2. The heat part of the best curve and the loss from GaN give the ten turning points of holes in gated MoSe2 1.19 to 1.31 times too high, with nothing fitted. It fails above the crossover and for the electrons.
- The other gated samples (MoS2, WSe2, ReS2, WS2) were tried too, but the result depends on densities that are not printed, so nothing is claimed for them.
- CREDIT: a balance of this kind is known from thin metal films (Gerber et al., arXiv:1609.06850), and a loss hidden by heat was proposed for silicon (Das Sarma et al., Phys. Rev. B 90, 125410 (2014)). Both are now cited in the Letter.
- CORRECTION: 1.78.0 named B, Wa and P1 as gases that differ. The heat part of B (0.6) is within the errors; its loss is not.
- Supplement: Fig. S1(a) has the calculated points for MoSe2. Two new tests (77 in all).

## 1.78.0 (2026-12)

Bulk GaN as a yardstick, and ten gases one by one.

- NEW DATA: data/gan_bulk_mobility.json, hole mobility of bulk GaN from 130 to 440 K (Horita et al. 2017, Fig. 3, vector figure). An older paper with the same title (2016) was retracted by its authors; its numbers are not used.
- NEW: from 130 to 230 K the heat part of the clean thin gases is 1.8 to 2.0 times the scattering of bulk holes and grows alike (T^1.7).
- NEW: heat a and loss k fitted for each of ten gases over all its readings. All show the loss; a = 1.0 and k = 0.86 on average. Their scatter (factor 1.64 in k/a) explains why the common rule of 1.77.0 misses single turning points (1.35 expected, 1.39 found).
- Wa now has its readings above 100 K, from density and mobility (Wang et al. 2026, Fig. 4(h)). It needs twice the heat part.
- CORRECTION: 1.76.0 and 1.77.0 said that B needs at most half of the heat part. That was with the loss of the other gases. With its own loss (k = 1.39) it needs 0.6.
- Supplement: Fig. S1(b) shows the heat part of the clean gases and bulk GaN; the older panel is Table S4. Two new tests (75 in all).

## 1.77.0 (2026-12)

The balance of heat and loss, tested on ten gases.

- NEW: run_clean_heat.py turning. From the largest g and the density of a gas alone, with one heat part and one logarithmic loss for all, the temperature of the lowest resistance comes out within 25 % for C, X1, D, E, P2 and P4 (C and X1 were not used to find the rule). It misses Wa (1.8 times too high),
  B (0.6 times) and P1 (28 K, but it still improves at 16 K). Measured, the product with g is 52 to 80 K in all eight gases that turn.
- NEW: run_clean_heat.py bulk. The heat part of the clean gases is 0.8 to 1.8 times what the mobility of holes in bulk GaN gives (Horita et al. 2017, Ponce et al. 2019). The usual formula for layers is too weak in bulk GaN too. So the strength of the heat part is no longer open.
- Letter: new title, "Heat and neutral disorder at the metal-insulator crossover of hole gases in GaN". The earlier wording that the turning point vanishes at the crossover is replaced by what was measured.
- Supplement: the comparison of B and C with scaling theory is left out (no result depends on it; code and tables stay here).
- Figure fig2(a): open circles, calculated turning points. Two new tests (73 in all).

## 1.76.0 (2026-12)

Heat, taken from clean gases instead of from a law.

- NEW DATA: data/gan_heat_curves.json, resistance and Hall density from 10 to 290 K of three clean N-polar gases (Yu et al. 2024, Fig. 3) and of three GaN/AlN gases (Chaudhuri et al. 2021, Fig. 3).
- CORRECTION: the heat law R0 (1 + c T^2) + published vibrations of 1.73.0 to 1.75.0 does not hold in the gases of Yu et al. (misfit up to 12 %). In gases of low density heat adds the same scattering to all, whatever the disorder: the three clean gases agree within 9 %,
  and 14 Mg-capped gases need 1.1 times as much on average (scatter 0.4; B at most half).
- NEW: run_clean_heat.py. Without this heat part P1 to P4, D and E all lose conductance on cooling, along one logarithm k ln(T)/pi with k = 0.73 to 0.88. So the direction on cooling is a balance of heat and this loss. For P1 and P3 it rests on the heat part of the clean gases.
  The same kind of loss in metallic-looking GaAs holes: Simmons et al., Phys. Rev. Lett. 84, 2489 (2000).
- In seven dense GaN/AlN gases heat adds a common part and a part in proportion to the cold resistance (0.17, 0.54 and 0.97 of it at 100, 200 and 300 K). Charged defects would scatter less when warm.
- Everything that used the law was calculated again: run_flat_line_test.py, run_budget_xc.py, run_missing_count.py, run_warm_share.py, run_al_mixing.py, run_measured_al.py, run_al_room.py, run_steps.py, run_donor_limit.py (ratios), run_dislocations.py, run_uneven_disorder.py.
  F = -0.41 (was -0.44); C, D, E fall 1.4 to 5.7 times short (was 1.3 to 4.8).
- Figures: fig2(c) shows g without heat, figS9(c) the amount of heat that each gas needs. Two new tests (71 in all).

## 1.75.0 (2026-12)

The heat law tested more strictly.

- CORRECTION: 1.73.0 and 1.74.0 said that the law holds although the cold resistance runs over a factor of 80. Much of that comes from the density, which enters both sides. With the density taken out (run_heat_origin.py rates) the scattering that heat adds grows as the 0.83th power (+- 0.16) of the
  cold scattering in 13 gases, and as the 0.58th (+- 0.16) in the Mg-capped gases alone. So it is only roughly in proportion to disorder, but clearly not the same in all gases.
- Direct evidence from one laboratory: three GaN/AlN samples with nearly the same density (Chaudhuri et al. 2021). Impurities raise the resistance 2.4 and 2.5 times at 77 K and still 1.9 and 2.6 times at 300 K. The same added scattering in each would give 1.3.
- Limits of the law: the cleanest gases (Chang et al. 2026, Yu et al. 2024) gain more on warming than it says.
- The extra resistance in the cold is also there with the strength c of each gas alone.
- data/gan_warm_mobility.json (new); make_figures.py: figS9(c) shows the added against the cold scattering. One new test (69 in all).

## 1.74.0 (2026-12)

Where the heat law comes from, and three open points tested further.

- run_heat_origin.py (new): (1) gas by gas, 16 gases with cold resistances from 0.1 to 45 kOhm: the added resistance goes as R0^(0.96 +- 0.06), c scatters by 24 % (three doubtful gases left out). The Mg-capped gases alone cannot tell this from R0^0.6 p^-0.5. (2) Films of Al, Be, NbC, Nb and Au follow
  the same law (Ptitsina et al., Phys. Rev. B 56, 10089 (1997)); Nb is almost as strong. (3) Theory for a layer (Sergeev et al., Phys. Rev. B 69, 075310 (2004)) gives at most 0.77 of the measured strength at low density and a tenth or less at high density. (4) Exact states of holes among
  defects in a frozen strained lattice: extra resistance in proportion to R0, but only a quarter to a half of the measured size at 100 K. (5) Warm holes scatter at most 5 % more at neutral Mg. So the form is known, the strength is not explained.
- run_uneven_disorder.py (new): uneven scattering does not raise the Hall density of C.
- run_six_holes.py (new): exact sheets with six holes. The conductance of these sheets does not fall on cooling.
- data/al_sims_ng2023.json (new): Al signal of the wafer of gas E. Its authors found Al outside the barrier. The spread is at most 3.3 nm; E needs at least 0.9 nm.
- Three new tests (68 in all).

## 1.73.0 (2026-12)

One law for the resistance that heat adds, and a correction of 1.72.0.

- CORRECTION: run_heat_part.py (1.72.0) used the theory of interference and interaction up to 104 K. It holds only for T well below the Fermi energy, here below about 30 to 50 K. The factors of 4 to 6 for D, E and P1 to P4 and the calculated turning points of D and E are withdrawn.
- run_heat_law.py (new): R = R0 (1 + c T^2) + lattice vibrations of the published strength, with one c = 2.0e-5 per K^2, fits twelve gases of five studies with and without Mg within 2.5 % from 90 to 205 K (vibrations alone 9.5 %). It holds for four gases that were not used (E within 2 %,
  Shao A and B within 8 %, Pardon at 300 K within 2 %; data/warm_gases_digitized.json). Continued into the cold it shows extra resistance below the crossover only: P4 and E 14 to 24 %, P2 30 %, D 50 %, against 0 in P1 and in GaN/AlN and 5 to 13 % in P3. Why it holds is not known.
- run_budget_xc.py, run_warm_share.py, run_measured_al.py, run_al_room.py and what follows from them: heat by this law. The known centres now suffice for B as well. X4 and X5 miss more than before (7.9 to 9.0 and 3.9 to 4.7e12 cm^-2), of which Al gives 0.75 and 0.58 in the middle of its range.
- make_figures.py: Fig. 2(c) shows the extra resistance in the cold, figS9(b) what sets the scale of the turning point (was Fig. 2(c)), figS9(c) the law.
- One new test (65 in all).

## 1.72.0 (2026-12)

Heat, an exact solution of small sheets, and three open points taken further.

- run_heat_part.py (new): when warm, ten Mg-capped gases from four groups gain resistance 4 to 6 times faster than lattice vibrations of the published strength allow. Gases without Mg give 0.9 to 2.1, in the order of their cold resistance. B and C give 1.7 and 1.6. With this
  heat part the turning points of D, E, X1 and Wa come out right (P2 and P4 still too low), and P1 gains 24 % on cooling (5 % with the published strength, 14 % measured). The table of P3 disagrees with itself: 16 % by its resistance, 9 % by density times mobility.
- run_exact_sheets.py (new): four holes on 6 x 6 and 7 x 7 sites solved exactly. The exact g at 20 K is 1.4 to 5 times below the moving state of run_screened_exchange.py. This speaks against that state but does not prove the stuck one. Checked against full diagonalization.
- run_exchange_hall.py (new): the stuck state of C does not explain the rise of its Hall density.
- run_al_room.py (new): B and P1 limit the Al next to the holes. One spread cannot fit both P1 and E.
- make_figures.py: Fig. 3(a) uses the heat part of each gas; figS9(c) shows it for all gases (was: calculated turning points).
- Three new tests (64 in all).

## 1.71.0 (2026-12)

What may stop the holes, now with a calculated instead of a fitted strength of the exchange.

- CORRECTION: run_exchange.py used the repulsion of the repeating sheet also for the exchange. That leaves out a part that falls only as one over the size, which is why the fitted strength drifted (0.5, 0.45, 0.4). With the repulsion of an endless plane one strength (0.3)
  follows B and C within a factor of two from 100 to 20 K on 15, 26 and 41 holes. But it would stop D and E too (5 to 14 times too small at 20 K), which was hidden before. So a fitted strength is no longer the main result.
- run_screened_exchange.py (new): moving holes weaken the repulsion between others, W = (1 + v chi)^-1 v with the response of the calculated states (static screened exchange with Coulomb hole). Cold sheets then have two states. In the one with many stuck holes g of
  C, B, D and E at 20 and 40 K is within a factor of two of the data, with no fitted strength (one disorder width per gas). Limits: g at 100 K 1.7 (C) and 2.8 (B) times too small; an energy estimate (random phase approximation) favors the moving state, by less than its
  known error; E depends strongly on its disorder width; errors of 0.45 (D) and 0.8 (E) on four sheets.
- make_figures.py: figS4(c) shows the four gases at 20 K against both states; the two effects for E are now figS15 (lesson).
- One new test (61 in all).

## 1.70.0 (2026-12)

The two newest results of 1.69.0 tested harder.

- run_measured_al.py sisters (new part): the Al profile in X2 itself, where it was measured, and in X3. X2 gets 7.2 to 17 (13.1 in the middle, 5.9 of it from the neutral Mg of its cap) against 10 to 12.5e12 cm^-2 needed, X3 2.9 to 8.9 (6.8) against 9.1 to 10.6,
  so X3 falls a little short. A weaker test than X4 and X5, because the Hall densities are over twice the calculated ones that are used.
- run_exchange.py size, big (new parts): sheets of 26 and 41 holes. One strength A still describes both B and C within about a factor of two from 100 to 20 K, but it falls with the size, 0.5, 0.45 and 0.4, and has not settled (41 holes with A = 0.35: up to 2.5 and 2.2 times too high).
- make_figures.py: Fig. 3(c) shows the scattering to be explained in X2 to X5 and what the Al gives; the two pairs of samples are now figS14 (lesson). figS4(b) shows the sheets of 41 holes.
- One new test (60 in all).

## 1.69.0 (2026-12)

The Al next to the holes has been measured in one series of samples, and it accounts for the missing scattering there.

- CORRECTION: version 1.68.0 and its paper said that nobody had measured the Al at the holes in these stacks. T. Zhang et al. (Fundam. Res. 5, 2901 (2025), Fig. 1(c)) show the element profile of X2, a sister sample of X4 and X5.
- data/al_profile_zhangt2025.json (new): the Al fraction read from that figure (0.155 in the barrier, nominal 0.15).
- run_measured_al.py (new). The side facing the channel below is as sharp as the blur of the picture (0.45 nm rms); on the side of the holes the Al falls off over 2.2 to 2.6 nm (10 to 90 %). Put into X4 and X5, with nothing fitted to the transport
  data, it gives 2.7 to 8.3 and 0.8 to 3.3e12 cm^-2 centres at the quantum limit, 6.3 and 2.5 at U = 0.7 eV. Missing are 5.5 to 6.5 and 1.7 to 3.2. Limits: the profile is of the sister sample, and the picture cannot tell mixed Al from steps.
- run_measured_al.py sims, data/al_sims_zhang2026.json (new): the Al signal of SIMS in B, C and D (H. Zhang et al. 2026, Fig. 2) limits the spread there to 2.1, 2.4 and 2.2 nm (10 to 90 %).
- run_exchange.py (new). What stops the holes in B and C: disorder and repulsion with the exchange between places (Hartree-Fock, times one number A). With A = 0.5 for all gases and one disorder width each, g of B and C follows within a factor of two from
  140 to 20 K on sheets of 15 holes (26 holes: up to three times too low at 20 K); A = 0.35 is too weak, 0.7 too strong, 0 gives no fall. The turning point falls with g as in the data, less steeply. D falls too fast at 20 K. A is fitted and the sheets are small, so this is a candidate.
- make_figures.py: Fig. 3(b) shows this profile; the old panel (one neutral Mg) is now figS13. figS4(b) shows B and C with exchange.

## 1.68.0 (2026-12)

What poor growth adds scatters strongly but takes no holes, and Al mixed into the GaN fits.

- run_neutral_test.py (new). Two published pairs of samples that differ in growth (Wu et al. 2024; Chaudhuri et al. 2021): the poorer one scatters 1.6 to 2.8 times more but holds 1.05 to 1.2 times as many holes. In the density model every positive
  charge near the holes takes 0.87 to 1.0 of a hole, also with Mg spread through the undoped layer. So the added defects are probably mostly neutral. Also: scattering of single charges (0.8 to 1.3 small centres in C and S, 3.5 in a gas of 1e12 cm^-2, so the first pair would need 1.5e12 charges, twice its holes) and of N vacancies (three charges), and an estimate for a N vacancy
  bound to three Mg, whose electric field reaches 7 to 41 % of the quantum limit.
- run_al_mixing.py (new). Al that spreads over 1 nm into the GaN next to the holes, as atom probe finds: the number of holes changes by -2 to +4 %, and the added alloy scattering is 4 to 37 % (C), 12 to 156 % (D), 16 to 114 % (E), 39 to 140 % (X4),
  20 to 148 % (X5) and 19 to 195 % (S) of what is missing. In GaN on AlN without Mg the same spread would add more than the best gases have in all, so there it must be below about 0.2 nm. The wide ranges come from the alloy potential and from how much of it the holes hide.
- run_warm_share.py (new). CORRECTION: in X4 and X5, measured from 90 K up only, 47 to 51 and 53 to 74 % of the resistance at 90 K grows with temperature, 4 to 6 times more than the published lattice vibrations taken out before. The scattering that is
  missing there falls from 9 to 10 to 5.5 to 6.5 (X4) and from 4.5 to 5.3 to 1.7 to 3.2e12 cm^-2 (X5).
- run_uneven_barrier.py (new). Uneven Al in the barrier makes the fixed charge uneven. To fill the gap the Al fraction would have to vary by 0.05 rms or more; atom probe found 0.011 (Ahmadi et al., J. Appl. Phys. 116, 133702 (2014)).
- run_dislocations.py: all known causes at their strongest, now also with this Al. C then comes within 7 % of the largest Drude g.
- data/gan_growth_wu2024.json: hole densities and sheet resistances of both samples added.
- make_figures.py: Fig. 3 has a third panel, the two pairs.

## 1.67.0 (2026-12)

Dislocations with their measured charge, and the cooling slope against scaling theory.

- run_dislocations.py (new). Dislocations in thick p-GaN hold 1.1 to 2.8 positive charges per lattice step (Kamiyama et al., J. Appl. Phys. 139, 075706 (2026)). The older estimate assumed one and used weak-scattering theory, which fails for
  such charges. Each line can empty a disc of at most 7 to 17 nm, so even 1e10 lines per cm^2 raise the resistance by at most about 20 % (B, C) or 10 % (D, E). With all known causes at their strongest together D and E can be explained, C cannot.
- run_turning_predict.py: the slope of g on cooling as b ln(g_c/g), the form that scaling theory expects (Dobrosavljevic et al., Phys. Rev. Lett. 79, 455 (1997)): b = 0.66 in B and C, 0.75 in MoSe2 holes, 0.84 in ReS2. With the b of MoSe2 holes B
  follows within 10 % from 140 to 30 K, C within a factor of 1.5.

## 1.66.0 (2026-12)

Extra donors near the holes: a mistake corrected, and an upper limit.

- MISTAKE in run_extra_donors.py (options sheets and double, v1.45.0 to v1.65.0): the charged Mg that goes with each extra donor was placed next to the holes. The self-consistent solution has it in the barrier or more than 10 nm up in the cap.
  Extra donors, and Mg between the lattice sites, therefore scatter less than stated there. The options, their results and the runs of run_spin_sheets.py that used them are removed.
- run_donor_limit.py (new). (a) Donors that do not fall with the Mg near the holes, as measured in thick Mg-doped GaN (Quinones et al., J. Appl. Phys. 140, 125704 (2026)): B then agrees with experiment, C does not. (b) The most extra donors
  that the hole number allows within the 30 % error of SIMS: they can fill the gap in D (AlN below) at the edge, not in C, E or D (AlN on top). (c) The Hall rise of C grows a little, from 1.18 to 1.28 to 1.30 to 1.36 (measured 1.77).
- build.stack: option Nd_cap, the same donor density everywhere in the cap.

## 1.65.0 (2026-12)

Three open points: the turning point, the steep rise of B and C, and the missing scattering.

- run_turning_predict.py (new): the turning point of a curve calculated from the other curves of its material (slope on cooling as a function of g, warm rise) and one cold reading of its own. Within 25 % for 20 of 23 curves of GaN, MoSe2 holes and
  ReS2; less safe in WSe2; fails in MoS2. A straight line through the other turning points does a little better, so this explains the turning point rather than predicts it best. The same slope of MoSe2 holes gives g of B and C from 140 to 30 K
  within a factor of 1.5, that of ReS2 within 2, that of WSe2 up to 3 times too high. So the steep rise is not special to Mg-capped GaN.
- run_extra_donors.py, new option double: Mg between the lattice sites as a donor with two charges (Miceli and Pasquarello 2016). To fill the gaps of C, D and E, at least 6 to 22 % of the Mg near the holes would have to sit there, and the calculated densities would fall by at least 11 to 33 %.
- run_missing_count.py, data/gan_growth_wu2024.json (new): two stacks that differ only in how the GaN channel was grown (Wu et al. 2024) differ by 3.4 to 3.8e12 cm^-2 centres at the quantum limit, about what C, D and E miss.
- run_hall_near_mg.py: Hall density with the fitted numbers of Dill et al. (J. Appl. Phys. 137, 025702 (2025), with its erratum), 0.48 to 0.70 of the true one near 10 K, against 0.47 in the gas on bulk AlN.
- make_figures.py: figS9 has three panels.

## 1.64.0 (2026-12)

The Hall density rises on cooling only where Mg is close to the holes.

- data/gan_aln_zhang2021.json (new): Hall density and mobility against temperature of a GaN/AlN hole gas without Mg on bulk AlN (Z. Zhang et al., Appl. Phys. Lett. 119, 162104 (2021), Fig. 4 and 5).
- run_hall_near_mg.py (new): the Hall density rises on cooling in 9 of the 10 gases with Mg within 5 nm of the holes (level in E) and in none of those without. The new gas has 1.5 times its lowest resistance at 71 K, close to the 72 K at
  which the Mg-capped gases turn, and shows that dislocations add at most 0.7e12 cm^-2 centres at the quantum limit.
- make_figures.py: Fig. 2(c), the GaN bar now covers three gases without Mg.

## 1.63.0 (2026-12)

Extra Si and O atoms by a measured yardstick.

- data/gan_no_mg.json (new): mobilities of GaN hole gases without Mg at the interface (Chaudhuri et al., arXiv:2106.15952; Chang et al. 2026; Yu et al. 2024), and the Si and O found by SIMS at one of these interfaces.
- run_missing_count.py, new parts. (a) All the scattering of these gases, 0.95 to 20e12 cm^-2 centres at the quantum limit. (b) About 4.8e12 Si and O atoms per cm^2 lowered the mobility of one of them from about 50 to 19 cm^2/Vs. If such atoms
  scatter as strongly in C, D, E, X4, X5, S and Pa, 0.6 to 4.1e12 would fill the gap. (c) Our theory gives 5 to 7 times less scattering by these atoms than measured. That cannot hold for all charges, since B allows at most 2.9 times more.

## 1.62.0 (2026-12)

Is the missing scattering tied to the Mg.

- run_missing_count.py, new part: the missing scattering of the gases 10 to 20 nm from the doped cap (X4, X5, S, Pa), as a number of small centres at the quantum limit, is 4.5 to 10e12 cm^-2, about as much as in C, D and E (1.7 to 7.5e12).
  All the scattering of two GaN/AlN gases without Mg at the interface (Chaudhuri et al. 2019) is 3.7 and 5.6e12.
- README: rows that still held numbers from before 1.51.0 (fit without the published lattice vibrations) brought up to date. The papers had the right ones.
- tests: every test now runs on its own as well.

## 1.61.0 (2026-12)

The turning point against the usual rule for the crossover.

- run_turning.py, new part: the g at which the turning point vanishes divided by the rule k_F l = 1, which gives g = (spins x valleys)/2. GaN, WSe2, one-layer MoS2 and the holes and electrons of MoSe2 lie at 0.48 to 2.3 times the rule. So the
  rule gives the size, not the exact value. Also the Fermi temperature (about 4 K) of the MoSe2 electrons that turn above 19 K, a possible reason why they are the exception of 1.60.0.

## 1.60.0 (2026-12)

An exception to the scale of the turning temperature, and a test whether it can be calculated.

- Corrected: 1.58.0 and 1.59.0 gave only a lower limit (above 19 K) for the temperature at which the best MoSe2 electron curve has 1.5 times its lowest resistance, because only the curves near the crossover had been read. The best curve of
  Fig. 2(A) of Kim et al. (46 in g) gives 11 K, while the curves at half of the g where the turning point vanishes turn above 19 K. So six of seven cases follow the scale, and the electrons of MoSe2 do not.
- data/mose2_kim2026.json: "best curves", the lowest curves of Fig. 2(A) and (D).
- run_turning.py, new part: the turning temperature calculated from the warm rise of the best curve and the cold rise of a poorer one. Off by a typical factor of 2.0 to 2.6 for four usual laws of the cold rise.
- make_figures.py: Fig. 2(c) shows the exception.

## 1.59.0 (2026-12)

GaN in the comparison of the temperature scales.

- data/gan_undoped_rt.json (new): sheet resistance against temperature of three GaN/AlN hole gases without Mg at the interface (Chaudhuri et al., Science 365, 1454 (2019), Fig. 3(A), two samples; Chang et al., Nat. Electron. 9,
  346 (2026), Fig. 1(d)).
- run_turning.py: these gases have no turning point and reach 1.5 times their lowest resistance at 86, 88 and (far cleaner) 37 K. The Mg-capped gases turn at 72 K at half of the g where the turning point vanishes. So GaN now fits the
  pattern with best samples that are different from the ones that turn. Of the 720 pairings of the six temperatures of each kind the true one fits best.
- make_figures.py: Fig. 2(c) shows this comparison; the turning temperature in the gated samples moved to Fig. S1 (figS9). The Hall density of X2 to X5 (now figS12) is no longer printed.

## 1.58.0 (2026-12)

What sets the scale of the turning temperature.

- run_turning.py, two new parts. (a) The best curves of five gated samples have no turning point. The temperature at which their resistance is 1.5 times its lowest value (9 to 249 K) gives the scale of the turning temperature
  of the more resistive curves: 0.65 to 1.07 times it at half of the g where the turning point vanishes, in the same order for every definition tried or nearly so. (b) The warm rise of the resistance in GaN against the published
  strength of the lattice vibrations, and an upper bound for vibrations in the MoSe2 holes, where they are about 18 times too weak.
- Corrected: the Letter said that lattice vibrations raise the resistance of every warm gas. That does not hold for MoSe2.
- make_figures.py: Fig. 1 slightly lower.

## 1.57.0 (2026-12)

Does repulsion make the resistance rise more steeply.

- run_turning.py, new part: rise of the resistance from the turning temperature to a quarter of it in B, Wa, MoSe2, ReS2 and WSe2. In GaN the gas with fewer holes (B, against Wa at nearly the same g) rises more steeply, but
  ReS2 and WSe2, with about 3 and 2e12 carriers per cm^2, rise 7.2 and 1.1 to 1.4 times. So there is no clear link with the repulsion between the carriers.

## 1.56.0 (2026-12)

Holes and electrons in one MoSe2 sample, and a check of repulsion.

- data/mose2_kim2026.json (new): sheet resistance of one gated two-layer MoSe2 sample from 2 to 20 K, 14 hole and 8 electron densities, measured without contacts (Kim et al., arXiv:2610.09036, Fig. 2, read from the image).
- run_turning.py, two new parts. For the holes the best temperature falls from 12.5 K (g = 0.48) to 5.8 K (1.9) and is the coldest point from 2.3 on; for the electrons of the same sample it is 15 K or more up to 3.2 and gone
  at 4.1. In the ten GaN gases the best temperature does not follow the density (rank correlation -0.15), so the strength of the repulsion does not set the order.
- make_figures.py: Fig. 1(b) is again one panel with two axes, with the labels next to the curves instead of a legend; Fig. 2(c) has MoSe2.
- The WS2 data are published in ACS Nano 8, 8174 (2014).

## 1.55.0 (2026-12)

Figures without clashes, and the turning temperature in two more materials.

- figstyle.py: `clashes()` checks every figure for text that touches other text, a symbol, a line, a coloured area, a tick or the frame, and for symbols cut by the frame. make_figures.py writes the result to
  results/figure_clashes.json, and a test requires it to be empty for the figures of the paper and the slides.
- make_figures.py: Fig. 1(b) has two panels (energy, densities) with direct labels in place of one panel with two axes and a legend; the symbols of Figs. 1(a), 2 and 4 no longer overlap; Fig. 2(c) shows WSe2, WS2, MoS2 and ReS2;
  Fig. S1 shows only the Hall density of X2 to X5 (all g and densities are in Table S1); labels of Figs. S2 and S3 moved into free space.
- data/res2_pradhan2015.json (new): conductivity of few-layer ReS2 at 14 gate voltages (Pradhan et al., Nano Lett. 15, 8377 (2015), Fig. 4(c), read from the vector figure).
- data/ws2_ovchinnikov2014.json (new): conductivity of one-layer WS2 at the 13 highest gate voltages (Ovchinnikov et al., arXiv:1408.4906, Fig. 4(c), read from the image).
- run_turning.py, two new parts. In ReS2 the best temperature falls from 350 K or more (g = 0.37) to 100 K (4.1) and the coldest point (4.5), in WS2 from about 150 K (0.3) to 80 K (0.7). The activated form of Babbar and
  Das Sarma (arXiv:2610.29260) fitted to the cold readings of B and C turns at 68 and 97 K, too cold in both.

## 1.54.0 (2026-12)

The turning temperature in single gated samples of two materials.

- data/mos2_castillo2023.json (new): best temperature against g in two more one-layer MoS2 samples (Castillo Arvelo et al., Nanotechnology 34, 335202 (2023), Fig. 3, the uppermost curve at each gate voltage).
- data/wse2_stanley2020.json (new): four-terminal conductivity of WSe2 at 21 gate voltages (Stanley et al., arXiv:2012.02873, Fig. 4(b), read from the vector figure).
- run_turning.py, two new parts. In one-layer MoS2 the best temperature steps from 300 K (g < 0.46) to 220, 180, 150, 120 K and the coldest point (g > 1.4); both samples step at the same g within 0.09, and the sample
  of Baugher et al. agrees. In WSe2 it falls from 90 K (g = 0.09) to 5 K (0.48) and is the coldest point from 0.6 on. So the order is the same, but the scale and the g at which the turn vanishes differ from material to
  material. The Fermi energy is not the scale. Pradhan et al., Nano Lett. 15, 8377 (2015), had noted a density-dependent temperature of highest conductivity in ReS2.
- make_figures.py: Fig. 2(c) now shows the materials; the change of g on cooling moved to figS10 (slides), its numbers are in Table S4.

## 1.53.0 (2026-12)

The turning temperature in one sample with a gate, and figures drawn at their printed size.

- data/mos2_baugher2013.json (new): four-terminal resistivity of MoS2, one and two layers thick, at five and seven gate voltages (Baugher et al., Nano Lett. 13, 4212 (2013), Fig. 2(e,f), read from the vector figure).
- run_turning.py, new part 'one sample with a gate': the temperature of the lowest resistance falls with g in both samples, from 280 to 300 K or more at g = 0.3 to 100 to 200 K at 1.15; at g = 2.3 (one layer) and
  6.8 (two layers) no clear turn is left. At equal g these temperatures are higher than in the GaN gases.
- make_figures.py, figstyle.py: every figure of the papers is drawn at the width at which it is printed, with no text below 8 pt (indices and powers aside); before, some text of the Supplement was printed at 4 pt.
  Fig. S1 has a new panel (c). Fonts are stored in the common form if ghostscript is present.

## 1.52.0 (2026-12)

The turning temperature tested against theory, steps in the gases far from the Mg, and the last fits redone with the published lattice vibrations.

- run_turning.py (new). The temperature of the lowest resistance and g have a rank correlation of -0.96 over ten gases (3 of 200000 random orders do as well). Theory does not give it: 12 to 16 K in P2 and P4
  (measured 24 to 48), none in D; the energy edge of B or C gives 150 K or more in X1 and more than 200 K in Wa (measured 126 and 90).
- run_spacer_series.py steps (new part). Alloy disorder and steps in the gases 10 to 20 nm from the doped cap. Steps of 0.13 to 0.25 nm would close the gap in X5, where AlN touches the holes; X4 would need
  1.3 nm or more, the gases of Shao and Pardon 0.47 and 3.4 nm or more. Version 1.51.0 called the cause unknown in all four.
- run_uneven_all.py, run_hall_followups.py and run_wang_check.py rerun with the lattice vibrations of phonons.py.

## 1.51.0 (2026-12)

Five new gases (T. Zhang et al., Fundam. Res. 5, 2901 (2025)), and the strength of the lattice vibrations corrected.

- data/samples.json: 'Zhang T 2025', resistance, Hall density and mobility of five gases (X1 to X5) from 90 to 198 K, read from their Fig. 2. The three panels agree within 1 % (5 % for X1).
- run_spacer_series.py (new). (1) The temperature of the lowest resistance falls steadily with g, from about 140 K at g = 0.37 to about 40 K at 1.6, and no minimum is seen above the crossover; X1 follows.
  (2) Gases with 10 to 20 nm of undoped GaN below the doped cap (X4, X5, Shao, Pardon) reach only g = 0.5 to 2.5. Neutral Mg would have to number 3 to 7e19 cm^-3 in the gas, about as much as in the cap
  or more, and the charged centres allow g = 16 or more. So the cap Mg is not the main missing cause. (3) The Hall density of X2 and X3 rises on cooling and is 1.4 to 1.8 times what the
  stack can hold; with 10 or 15 nm of undoped GaN it does not rise.
- CORRECTION, phonons.py (new): the resistance of acoustic phonons was bounded by the flat resistance of sample E (262 Ohm at 90 K). There interaction and interference hide it. Now the published strength
  for undoped GaN/AlN (Chaudhuri et al. 2021), 5.6 times larger, not fitted. run_phonons.py (new): the six gases above g = 1 fit slightly better (2.4 instead of 2.6 %), F = -0.44; a fitted strength is
  1.5 to 2 times the published one.
- With it, B and C (run_mobility_edge.py, run_hall_patches.py, run_ion_maps.py): (kl)_c = 1.88 and 1.09; the spread of the density that B needs is 0.68 (was 0.88), inside the range of random Mg.
- run_budget_xc.py, run_steps.py, run_flat_line_test.py, run_full_interaction.py, run_full_followups.py, run_bracket_checks.py, run_spin_limit.py, run_uneven_predicted.py: rerun. Not rerun
  (older phonons, not quoted): run_uneven_all.py, run_microscopic_ext.py, run_followups.py, run_hall_followups.py, run_wang_check.py.
- Figures: fig2(a) is new (lowest resistance), the map of all gases moved to figS9, lattice vibrations in fig3(a). Two new tests (41 in all).

## 1.50.0 (2026-12)

What is missing in C, D and E, and one claim of 1.49.0 narrowed.

- CORRECTION: the statement that unpaired spins hold back the holes of B and C holds only with extra disorder. The site energies of run_spin_sheets.py (W = 70 meV in C, 60 meV in B) were chosen to give
  about the measured g at 100 K, so they include the part of the resistance that is not explained; the papers did not say so. With the known centres only (W = 23.4 and 22.5 meV) 3 to 27 % of the spins are
  unpaired at 20 K and g is 0.96 to 3.8 times its value at 100 K, while the measured g falls 4 (B) and 11 times (C).
- run_phase_breaking.py (new): g of C against the rate at which holes lose their phase, 0.05 to 1 k_B T. With the known centres C stays a conductor. With the extra disorder and unpaired spins g at 20 K falls to 0.05
  or 0.39 (two ways to put in the thickness of the gas; measured 0.03). The Hall density does not rise as measured. A possible part of the answer, not an explanation.
- run_together.py (new): all known centres on the same sheets. g is 0.90 to 1.00 of what adding the rates gives at the temperatures of the table (0.74 to 0.93 for B and C at 20 K).
- run_missing_count.py (new): the fewest small centres that could fill the gap, 3.2 to 7.0 (C), 2.5 to 5.6 (E), 1.7 to 7.4e12 cm^-2 (D).
- run_spin_sheets.py: option donors=N. In C 3e18 cm^-3 extra donors give about the measured g at 100 K, but not its fall or the rise of the Hall density on cooling.
- figS8 redrawn: known centres only against extra disorder. Two new tests (39 in all).

## 1.49.0 (2026-12)

The repulsion between the holes settled with quantum Monte Carlo data. Two corrections of 1.48.0.

- The response of the holes to a charge now follows the local field fitted to quantum Monte Carlo data (Davoudi et al., Phys. Rev. B 64, 153101 (2001)), which grows with q up to about 2.5 k_F.
  1.48.0 reduced it by the thickness of the gas but still held it constant beyond k_F, which made charged centres scatter too weakly.
- The thickness is put in in two ways that bracket the energy: exchange only, and the first-order change with the pair structure (De Palo et al. 2005; run_thickness.py, new).
  The independent STLS theory with thickness lies between the two in B, C, D, E and P3.
- CORRECTION 1: charged centres scatter 1.5 to 2.8 times more than with the average repulsion alone (1.48.0: 1.6 to 4). The known scatterers explain P1 to P4; B is 1.04 to 2.2 times short.
- CORRECTION 2: unpaired spins. run_spin_sheets.py now uses the spin-dependent energies of Attaccalite et al. (2002) and the spin local field of Davoudi et al. (2001). At 20 K 47 to 78 % of the spins
  of C and 41 to 76 % of B are unpaired and hold the holes back; in the control P3 16 %, and its g grows on cooling. 1.48.0 had dropped this effect; it is there, but far too weak to
  explain the measured resistance of C.
- run_mg_level.py (new): a Mg level that depends on the doping changes the densities by 1.5 to 5.7 %.
- run_steps.py, run_extra_donors.py, run_budget_xc.py, run_ion_spread.py, run_ion_maps.py, run_uneven_predicted.py: same repulsion.
- One new test (37 in all).

## 1.48.0 (2026-12)

The thickness of the gas in the repulsion between the holes. One correction.

- CORRECTION: exchange and correlation were taken for an infinitely thin gas. run_quantum_uneven.thick (new) reduces them by the effect of the real thickness (1.8 nm) on the exchange
  energy. What changes:
  - Unpaired spins (run_spin_sheets.py): 1.46.0 said that they hold back the holes of B and C below 20 to 40 K. With the real thickness 11 % (not 61 %) of the spins of C are unpaired at
    20 K (34 % with stronger site energies), and g grows on cooling to 20 K. So they do not explain the rising resistance of B and C.
  - Charged Mg and donors (scatter): g is 1.6 to 2.1 times larger. The self-consistent theory of Singwi et al. for the same thickness (run_extra_donors.py) supports the old values
    instead, so all ranges now cover both. They scatter 1.6 to 4 times (not 3 to 4) more than with the average repulsion alone. The known scatterers explain P1 to P4 and, only at the strong end, B.
  - Uneven density (run_ion_spread.py, run_ion_maps.py, run_uneven_predicted.py): the spread is up to a third smaller; the calculated Hall rise changes little (B 1.21 to 1.33, C 1.19 to 1.33 at 20 K).
- run_budget_xc.py, run_steps.py: ranges with both treatments.
- make_figures.py: Fig. S3 (figS8) now shows sample C with both treatments and the measured g; Figs. 3(a) and 4 with the new ranges.
- One new test (36 in all); three with the new ranges.

## 1.47.0 (2026-12)

Can neutral Mg catch a second hole on cooling?

- run_aplus_gas.py (new): energy of a second hole on a neutral Mg inside the filled hole gas (run_aplus.py had it for the empty layer only), the share of holes caught in this
  way at 20 to 150 K, and the Hall density of sheets with caught holes. The estimate has 70 to 84 % of the holes of B and 30 to 51 % of C
  caught at 20 K, 0 to 21 % of E. Caught holes drop out of the Hall density, which rises in the data, and B would lose more holes than C, the more resistive gas. So the estimate is
  too high for B and C, and nothing shows that caught holes cause their resistance.
- make_figures.py: the legend of figS8(b) no longer touches a curve.
- One new test (35 in all).

## 1.46.0 (2026-12)

Strain around steps, spins of neutral Mg, and holes that repel each other.

- run_steps.py: the strain around a step (shift of the band edge and extra piezoelectric charge; Quang et al., Phys. Rev. B 72, 245303 (2005)), solved for a hexagonal crystal. Its two parts
  mostly cancel. It makes steps 1.1 to 2.3 times weaker in E and D (AlN below), so the conclusion of 1.45.0 stands.
- run_spin_limit.py (new): the theory with both quantum effects, fitted to all points from 4 K up, with neutral Mg that flips the spins of the holes in 0 to 15 % of the collisions.
  In every variant P1 and P3 conduct best at 8 to 16 K and worse below. The data neither show nor exclude the spin flips.
- run_spin_sheets.py (new): the holes of B and C above random Mg with average repulsion, exchange and correlation, spin-up and spin-down settled separately, the state of
  lowest free energy kept. In C and B most spins are unpaired at 12 K and g falls on cooling; in P3 hardly any are and g keeps rising. The Hall rise and the start of the
  resistance rise near 100 K are not explained by this.
- make_figures.py: new Fig. S3 (figS8); the light-hole and spacer figures (figS2, figS7) are no longer in print.
- Two new tests (34 in all).

## 1.45.0 (2026-12)

Steps at the interface, with the fixed charge that moves with them. One correction.

- CORRECTION: 1.44.0 said that steps of 0 to 0.6 nm at the interface would explain the missing resistance of all gases. It used the usual formula (height times the mean field
  of the holes). A step also moves the fixed polarization charge, which cancels most of its effect at an AlGaN interface. run_steps.py (new) puts this in. The steps
  would have to be 0.35 to 1.4 nm high in E and D (AlN below) and above 1 nm in C, against 0.16 to 0.25 nm measured at similar interfaces.
- run_steps.py is checked on a rippled grid ('corrugated'), for finite heights, against a published electron gas, and for changed inputs.
- run_extra_donors.py (new): 0.7 to 9e18 cm^-3 extra donors near the interface would close the gaps, but lower the calculated densities by 4 to 49 %. Also two checks of how well the holes
  hide charges (STLS theory; published GaN/AlN gases with and without donors at the interface).
- make_figures.py: the hatched part of Fig. 3(a) is now called "not explained".
- Two new tests (32 in all).

## 1.44.0 (2026-12)

What slows the holes, counted again. Two corrections.

- CORRECTION 1: the charged centres were taken with screening by the average repulsion only. Holes that keep apart (exchange and correlation, already
  used for the uneven density in 1.43.0) hide charges less well. From exact states above random ions (run_quantum_uneven.py scatter, new) they scatter
  about 3 to 4 times more than with the average repulsion alone, not about 1 % of the resistance as said before.
- CORRECTION 2: run_budget.py let the light holes carry a current of their own. For interface roughness this made the needed height 1.6 to 3.1 nm. The Hall
  data exclude such light holes. With one rate for all holes (run_budget_xc.py, new) steps of 0.1 to 0.6 nm are enough.
- Alloy disorder is now given with and without screening (Gold 2013); an Al tail in the cap matters only without.
- run_quantum_uneven.py density (new): the self-consistent quantum density confirms the spread from the linear response.
- run_quantum_uneven.py hall (new): independent holes above random Mg show a Hall rise of only 0 (B) to 10 % (C) and no strong rise of the resistance. The energy edge used for B and C
  is taken from the data, and its origin is open.
- make_figures.py: Fig. 3(a) shows what makes up the measured resistance of eight samples.
- make_figures.py: the functions for Figs. S1 to S7 except S4, lost by mistake in 1.43.0, are back.
- One new test (30 in all).

## 1.43.0 (2026-12)

Random Mg and holes that repel each other make the gas uneven. One correction.

- CORRECTION: run_hall_patches.network averaged the Hall part with the local fields. Where patches were only a few cells wide this gave a
  Hall density too low by up to 20 %. It now averages with the local currents, which converge fast (new test). All results that use the
  network were computed again: hall_patches, uneven_all (tests), hall_followups, grouped_maps. The fits with smooth patches change little (C:
  spread 1.02, was 1.15). The maps with groups change much: the best sizes are near 8 (B) and 16 (C), not 8 to 16 and 32 to 64.
- run_ion_spread.py (new): the spread of the density above single random ions with the hole profile, the depth of each ion and the
  repulsion between the holes (exchange and correlation of a uniform gas, Tanatar and Ceperley 1989). It is 1.3 to 2.0 times
  that of holes that do not repel each other. The spread from the measured variation of the Al fraction is small.
- run_ion_maps.py (new): maps of B and C with nothing fitted to the unevenness. B is described within 3 %, C is not.
- run_uneven_predicted.py (new): the six gases above g = 1 with the calculated unevenness. E comes out level, as measured.
- So groups of Mg are no longer needed in B, and are only one of several possible causes in C.
- make_figures.py: Fig. 4 shows the result for random Mg next to the data for eight gases.
- Two new tests (29 in all).

## 1.42.0 (2026-12)

What could make the hole density uneven.

- run_grouped_maps.py (new): the ionized barrier Mg of B and C placed at random, one by one or in groups. Groups of about ten
  (B) and thirty (C) ions give the resistance and the Hall density together; single ions do not.
- run_grouped_mg.py (new): group sizes from the spread of the density in all gases, Mg at dislocations, and the exact
  scattering by grouped ions (0.8 to 1.9 times that of single ions; the earlier bound of m times was far too high).
- One new test (27 in all).

## 1.41.0 (2026-12)

Uneven density above g = 1.

- run_uneven_all.py (new): the theory of the six gases above g = 1 at the local density of an uneven gas, fitted to the
  resistance and the Hall density together with one F for all. It gives most of the Hall rise of D and P1 to P4.
- Correction: version 1.40.0 said that an uneven density gives only 1 to 4 % of rise in P1 to P4 and fails for D. That test
  (run_hall_followups.py, above_g1) held F at the value fitted for an even gas. Fitted together, the rise is 4 to 11 % in
  P1 to P4 and about right in D; E should show a rise and does not.
- Even gases with their own F (-0.44 to -0.48) describe every resistance curve within about 2 %.
- make_figures.py: Fig. 4(b) shows the rise of the Hall density, measured and calculated.
- One new test (26 in all).

## 1.40.0 (2026-12)

Checks of the uneven-density picture of B and C, and a simpler Fig. 3.

- run_hall_quantum.py (new): exact Hall density of strongly disordered sheets of particles without interaction. Stuck
  particles still count (0.88 to 0.98 of the true density), and the Hall density does not rise on cooling by itself.
- run_hall_followups.py (new): the fits if stuck holes did not count (wrong direction); how the local density follows the
  barrier Mg, the Al fraction and the barrier thickness; a hopping current below the edge (removes only part of the excess
  of the resistance at 20 K); D and P1 to P4 with an uneven density (not explained).
- make_figures.py: Fig. 3(a) now shows the share of the measured resistance that the known centres explain; Fig. 3(b)
  without the second axis.
- One new test (25 in all).

## 1.39.0 (2026-12)

Why the Hall density rises on cooling.

- run_hall_patches.py (new): Hall densities of B, C and D at the plotted points of Fig. 3(c) of Zhang et al.; the split
  into Hall density and mobility; supply of holes by the barrier Mg; the parallel path of Zhang et al. against their
  sample A; an uneven density with one energy edge, solved on random resistor networks and fitted to the resistance
  and the Hall density together. It describes B and C from 100 to 30 K within 1 %, not D.
- Correction: density patches do not lower the Hall density of P1 to P4 on cooling. The earlier -0.3 to -1.6 % used
  k = g_D/g; with the full density dependence of the theory they raise it by 1 to 2.4 %, still too little.
- make_figures.py: new Fig. 4 (Hall density against temperature).
- One new test (24 in all).

## 1.38.0 (2026-12)

Correction of the data read for samples B to E, and a stricter test of the fits.

- data/zhang2026_fig3b_RT_digitized.json: earlier versions held readings every 5 K from 10 K. Fig. 3(b) of Zhang et
  al. has markers only at 20, 40, 60 K ... (B, D), 15, 20, 30, 40, 60 K ... (C), and the measurement starts at 20 K
  (15 K for C). The readings between markers followed connecting lines and marker edges and were not data. New
  script scripts/read_zhang_fig3b.py lists each marker. Lowest resistances: C 70, D 24.4, E 15.3 kOhm.
- All fits redone on the plotted points: six gases F = -0.455, alpha = 0.21 meV nm, rms 0.026 (was -0.453, 0.54,
  0.053); scaling law g_c = 1.56, z nu = 1.54, rms 0.025 (was 1.50, 1.52, 0.060).
- run_flat_line_test.py: the theory against a flat line per gas (rms 0.039), interference alone and interaction
  alone; the direction and size of each gas's change; how the change of P1 to P4 divides between Hall density
  and Hall mobility. The theory gives the direction of the larger changes but less than half of their size in
  P1 and P3. Spin flips or faster phase breaking no longer improve the fits.
- run_closure_drude.py: one table for how far the known centres are from the data.
- Figs. 2, S3 and S4 redrawn with the plotted points only (no smoothing).
- run_followups.py keeps only the six-band spin splitting of E by default; its other parts used the older form of
  the interaction term and are superseded by run_full_followups.py and run_flat_line_test.py (--old runs them).
- Two new tests (23 in all).

## 1.37.0 (2026-12)

- `scripts/make_figures.py`: plainer axis labels in the Supplement figures. Fig. S4: "Temperature (K)" instead of
  "T (K)" on all three panels; Fig. S5: "Hole density p (10^12 cm^-2)" instead of "p (10^12 cm^-2)"; Fig. S6: the
  shaded band reads "allowed by data". No numbers change. 21 tests.

## 1.36.0 (2026-12)

- `scripts/make_figures.py`: plainer labels. Fig. 1(b): the curve and axis read "band edge" ("Band edge,
  E_v - E_F (eV)") instead of the bare symbol. Fig. 2(a): the legend title reads "On cooling, resistance" with
  entries "falls", "stays flat", "rises slightly", "rises strongly". No numbers change. 21 tests.

## 1.35.0 (2026-12)

- `scripts/run_density_deeper_mg.py` (results in `results/density_deeper_mg.json`): how the hole density depends on
  the depth of Mg in the barrier. The model puts it at 0.17 + 0.34 x eV (0.255 eV at x = 0.25), lowered by the
  local field; temperature-dependent Hall on MOCVD p-Al0.25Ga0.75N gives an activation energy of about 0.295 eV
  (A. Lanjani, PhD thesis, University at Albany (2025), Sec. 7.4), and Ng et al. used 0.27 eV. With the zero-field
  depth 0.04 eV deeper the densities of B to E fall by 0 to 5.9 % (E from 0.86 to 0.82 of the measured value, D with
  the AlN below from 0.95 to 0.90); 0.04 eV shallower raises them by 0 to 5.0 %. The unshifted run reproduces
  `run_density_pf_sc.py`.
- `tests/test_basic.py`: `test_density_deeper_mg`. 21 tests.

## 1.34.0 (2026-12)

- `scripts/run_graded_interface.py --plateau` (adds `plateau` to `results/graded_interface.json`): Al spread
  evenly in the cap. Electron microscopy of MOCVD AlGaN/GaN transistors (Papamichail et al., Appl. Phys. Lett.
  125, 123505 (2024)) finds 12-20 % Al in the nominally pure GaN cap, a quarter to a third of the barrier Al
  (cap thickness and depth resolution not given). The first 1, 2 or 3 nm of the cap hold that share of the
  Al below, uniformly, in 0.1 nm layers solved self-consistently as for the exponential tails.
  - Alloy scattering rises 3.4-3.9 times in E, 3.7-4.4 in D with the AlN below, 2.5-2.7 in P3 and 4.2-6.4 in
    B and C, about as much as the 1-2 nm tails and hardly more for a thicker layer: the Al pushes the holes
    away (in E the hole centre moves from 0.54 to 0.96 and 1.60 nm above the interface for 1 and 3 nm).
    Densities fall 1-9 %.
  - With every neutral Mg at the quantum limit, g lies between its values for the 1 and 2 nm tails (E
    1.94-2.56, D AlN below 1.65-2.15, P3 1.45-1.81); for D with the AlN on top, whose cap would hold 25-33 %
    Al, 2.7-3.2 and up to 23 % more holes. The conclusion of 1.33.0 is unchanged: Al in the cap closes the
    gap only with Mg scattering at its strongest.
  - Alloy rates are now also stored as heavy-band-only g (`g_alloy_heavy_band_only_U=...`); the budget's alloy
    g counts both bands.
- `scripts/run_graded_interface.py --interlayer` (adds `interlayer_047`): atom probe of MOCVD AlGaN/AlN/GaN (Mazumder et
  al., Appl. Phys. Lett. 102, 111603 (2013)) finds nominal 0.7 and 2 nm AlN interlayers to be Al0.47Ga0.53N. With
  the 2 nm layer of sample D as Al0.47Ga0.53N, below or on top of the AlGaN, abrupt or with a 1 nm Al tail, the
  density changes by at most 4 % and g with every neutral Mg at the quantum limit by at most 5 %.
- `tests/test_basic.py`: `test_plateau_cap_al`, `test_interlayer_alloy_d`. 20 tests.

## 1.33.0 (2026-12)

- `scripts/run_graded_interface.py` (results in `results/graded_interface.json`): Al tailing into the cap.
  Atom probe of Ga-polar GaN/AlN/GaN (Mazumder et al., Appl. Phys. Lett. 101, 091601 (2012)) finds the
  interface with negative polarization charge (GaN grown on AlN, the kind the hole gases sit at) diffuse,
  the Al tailing toward the surface over 1 nm (10-90 %), against 0.35 nm at the positive interface, with rms
  roughness 0.16 nm. The first 3 nm of the cap are replaced by 0.1 nm layers with Al fraction
  x0 exp(-z/lambda), lambda = w/ln 9, each with its own polarization, band edges and cap Mg, and the stack
  is solved self-consistently again (B, C, D both AlN placements, E, P3).
  - For w = 1 nm (2 nm) alloy scattering rises 3.5 (4.1) times in E, 3.9 (4.6) in D with the AlN below,
    2.4 (2.7) in P3, 4.5-6.6 in B and C; densities change by -2.3 to +4.2 % (-5.4 to +9.1 %). The abrupt reference
    reproduces the alloy rates of `run_budget.py` exactly.
  - In the P3 stack the alloy-limited mobility varies as p^-0.76 (p^-0.56) instead of p^-1.58 (abrupt,
    reproduced), so the anneal series allows this disorder as part of the scattering.
  - With every neutral Mg at the quantum limit and the largest cap Mg SIMS allows, but without the SIMS
    calibration: E 0.68-0.88 of its Drude value, D 0.75-0.97 (AlN below), 0.79-1.06 (on top); with faster
    phase breaking 0.81-1.06, 0.94-1.25, 0.99-1.36. With the computed Mg strength E and D (AlN below) stay
    1.9-3.2 times too conductive. Whether these MOCVD caps have such a tail is not measured.
- `tests/test_basic.py`: `test_graded_interface_alloy`. 18 tests.

## 1.32.0 (2026-12)

- `scripts/run_hall_spin.py` (results in `results/hall_spin.json`), two checks:
  - The Hall rise as aligned Mg spins (a candidate, not a result). The Hall field aligns the spins of the
    neutral Mg (Curie law, g = 2.07 along c), and skew scattering by aligned paramagnetic centres adds a Hall
    part linear in B that grows as 1/T (seen in ZnO 2D electron gases, Maryenko et al., Nat. Commun. 8, 14777
    (2017); Mn-doped II-VI wells, Cumings et al., Phys. Rev. Lett. 96, 196404 (2006)). A 1/T term fitted to
    the Hall densities of P1-P4 up to 80 K leaves rms 0.008 (P3) and 0.017 (P4), within their scatter, as
    other smooth shapes also do; 0.046 for the noisy P1 and 0.023 for P2, which levels off below 16 K. The
    spins are 2.3 % aligned at 24 K and 0.8 T, so the 24 K rise needs a sideways bias of 0.8 to 7 % per fully
    aligned spin (all, or 40 %, of the scattering by such spins). Size and sign of that bias are not
    computed. Test: at 4 K and 9 T the spin part falls to 0.59 of its low-field slope.
  - Dipole scattering from the random alloy of the barrier (Jena, Gossard and Mishra, J. Appl. Phys. 88,
    4734 (2000)): at most 3.3 % of the Drude scattering of D, E and P3, even with the hole sheet 0.3 nm from
    the interface and the Hubbard local-field factor. Not the missing scattering.
- `tests/test_basic.py`: `test_hall_spin_and_dipole_checks`. 17 tests.

## 1.31.0 (2026-12)

- `scripts/run_fine_grid.py` (results in `results/fine_grid.json`): the six-band numbers of sample E on finer
  grids, with the sparse solver for the top states added in kpenvelope 0.42 (shift-invert Lanczos; the dense
  solve on the 0.1 nm grid gives the same numbers). The self-consistent potential of E is held fixed and solved
  on 0.1, 0.05 and 0.025 nm grids in a 20 nm and a 32 nm window (GaN set of Rinke et al. 2008). The spin
  splitting of the top subband at k_F = 0.868 nm^-1 moves from 0.1773 to 0.1782 meV (alpha 0.102 to
  0.103 meV nm), the light-hole share at 1.2e13 cm^-2 from 10.3 to 10.4 %; the window changes nothing. The
  paper's numbers (0.10 meV nm; light share 9 to 12 %) are therefore not limited by the grid.
- Checked with kpenvelope 0.43.0 installed: all earlier tests pass unchanged.
- Neutral Mg-vacancy complexes (three Mg and a nitrogen vacancy, proposed for N-polar GaN with more than about
  1.3e19 cm^-3 Mg by Kamiyama et al., arXiv:2510.04381) considered as the missing scatterers: each is far smaller
  than 1/k_F and so scatters at most like one centre at the quantum limit while using three Mg, below the bound
  for single Mg that already falls short (paper only; no new code).
- `tests/test_basic.py`: `test_fine_grid_six_band` (stored grid study converged; a fresh 0.1 nm solve repeats
  it; skipped without kpenvelope 0.42 or scipy). 16 tests.

## 1.30.0 (2026-12)

- `run_aplus.py`: the second-hole binding now uses the exact acceptor radii of `run_neutral_2d.py`
  (0.2896 and 0.407 nm) instead of 0.29 and 0.41 nm. Bulk: 6.12 to 12.1 meV (was 6.03 to 12.1); in the gas, at
  the hole centroid, 13.6 to 27.3 meV (was 13.5 to 27.2). The keys "0.29" and "0.41" in `results/aplus.json`
  are labels only.
- `tests/test_basic.py`: `test_main_fit_reruns_from_data` redoes the six-gas fit (full interaction form,
  F = -0.453) from the curves in `data/` and checks F and the misfit; `test_second_hole_uses_exact_radii`.
  15 tests.
- Printed values brought in line with the stored ones: screening length a_B/2 = 0.145 nm (README and
  `run_screened_mg.py` said 0.15); predicted rise for the Pardon et al. gas by 20 K 5.7 to 12 times (was "6 to 12").

## 1.29.0 (2026-12)

- `run_hall_cause.py --charged` (also run by default): screened charged centres as the cause of the Hall rise.
  Das Sarma and Hwang (Phys. Rev. Lett. 95, 016401 (2005)) proposed them for the Hall rise of dilute GaAs holes.
  Here they make 0.8 to 5 % of the Drude resistance (5 % only for D with its AlN below), and the Hall factor
  r_H = <tau^2>/<tau>^2 moves only as the square of that share: computed exactly for a degenerate 2D gas with a
  charged rate from E to E^-3, the Hall density changes by under 0.3 % between 24 and 48 K (P3) or 20 and
  70 K (D, E), against 4 to 18 % measured. Charged centres alone would give 10 % or more. Writes
  `screened_charges` to `results/hall_cause.json`.
- `tests/test_basic.py`: the new results and a check of the Hall-factor routine.

## 1.28.0 (2026-12)

- `run_mg_clusters.py`: charged clusters. In N-implanted GaN part of the Mg in clusters acts as acceptors
  (Ishikawa et al., Appl. Phys. Lett. 128, 252102 (2026)). A cluster of Z charges scatters up to Z^2 times as
  strongly as one, so grouping the barrier charge into fully charged clusters (92 Mg each, 58 % of the Mg)
  raises the barrier scattering at most 53-fold. E needs 240 to 260 times, D (AlN on top) 480 to 490 and P3 2400
  to 3100; only D with its AlN below (43 to 45) would be reached. Writes `charged` to `results/mg_clusters.json`.
- `tests/test_basic.py`: the new results.

## 1.27.0 (2026-12)

- New `run_mg_clusters.py`: Mg-rich clusters seen by atom probe in Mg-doped AlGaN/GaN (Lanjani et al., J. Appl.
  Phys. 139, 095305 (2026): about 1e17 cm^-3, 1 to 9 nm, mean 2.8 nm, 58 % of the Mg). Even scattering as strongly
  as a target of their size can, they fall 8 to 40 times short of the missing scattering in D and E (14 to 130
  times as hard discs). With only 42 % (70 %) of the barrier and interface Mg as single acceptors the model gives
  28 to 47 % (59 to 69 %) of the measured densities, so nearly all of that Mg must act as single acceptors unless
  clusters also give up holes. Writes `results/mg_clusters.json`.
- `tests/test_basic.py`: the new results.

## 1.26.0 (2026-12)

- `run_hall_cause.py --paths` (also run by default): any parallel path as the cause of the Hall rise of P1-P4. A
  path with no Hall voltage gives p_H = p (1 + x)^2, x = s / (sigma - s). A path that does not grow on cooling
  cannot raise the Hall density of P1 and P3 (their conductance grows on cooling) and, for P2 and P4, needs 39 and
  80 % of the current at 48 K. A path absent at 48 K needs g = 0.03 to 0.15 at 24 K; electrons with their own Hall
  voltage, g < 0.04. Spread over the sample, such a path is far below g = 1 and conducts less on cooling, so it
  cannot cause the rise; a metallic path confined to a small area is not excluded. Writes `parallel_path` to
  `results/hall_cause.json`.
- `tests/test_basic.py`: the new results.

## 1.25.0 (2026-12)

- `run_bracket_checks.py --mass`: also the heavy-hole mass from photoemission, 1.61 +- 0.20 m0 (Della Valle et al.,
  Commun. Mater. 7, 225 (2026)): F = -0.447 (rms 0.052); with 2.6 m0, -0.469. F spans -0.45 to -0.47 across the
  measured masses.
- `make_figures.py`: Supplemental figures S1 to S7 drawn at the size they are printed (7 pt tick labels, 6.8 to
  8 pt other text); labels moved off data points; plainer legends (S1), direct line labels instead of legends (S5,
  S7); S7 drops the off-grid Nakajima point (shown in S1).
- `tests/test_basic.py`: the 1.61 m0 result.

## 1.24.0 (2026-12)

- `run_bracket_checks.py`: the printed integral for the crossover function t (Zala, Narozhny and Aleiner 2001,
  Eqs. (3.41), (3.43)) and its printed small-x limit differ by (pi/3) ln(1+F)/(1+F) in the linear term; reading
  one coefficient of h5 as (1/2 - F/2)(1+F)^2 instead of (1/2 - 2F)(1+F)^2 gives the printed limit (`t_alt`).
  With it F = -0.482 (rms 0.051; -0.46 to -0.47 with spin flips). The printed integral stays the main reading
  (its t falls steadily with x; the other rises above 1 and turns negative for F > 0). Replaces the ad hoc
  "t forced" bracket in the text (its numbers stay in the json). `--mass`: the 2.6 m0 cyclotron mass of GaN/AlN
  (Wang et al., Appl. Phys. Lett. 126, 213102 (2025)) gives F = -0.469 (rms 0.060).
- New `run_hall_cause.py`: density patches (p_H/<p> = 1 + (k - 1) s^2, checked against an exact layered gas)
  lower the Hall density of P1-P4 on cooling and raise it in B and C; an F that changes with temperature is
  rejected by the resistance curves; the two runs of P3. Writes `results/hall_cause.json`.
- `tests/test_basic.py`: results of both.

## 1.23.0 (2026-12)

- `data/samples.json`: new entry 'Wang 2026' (H. Wang et al., Appl. Phys. Lett. 129, 063306 (2026)): stack, R(T)
  20-100 K and Hall density and mobility 41-215 K read from their Fig. 4(g), (h), and their etched control
  (Fig. 4(b)).
- New `run_wang_check.py`: the newest gas as a test of the model (not used to build it): g = 0.65, rise 1.85 to
  20 K; density model needs 1 to 2e19 barrier Mg (results/wang_density.json); edge picture (k l)_c = 0.85 to 0.98
  (B and C values over-predict the rise 2 to 8 times, so they are upper values); edge alone fits, the metallic-gas
  model does not; hopping in a 2e19 cap is 30 to 130 times too weak for the Hall-rise path of P1-P4; Pardon
  predictions with this edge (2.4 to 3.4 times by 20 K).
- `run_density_all.py`: skips data tables and supports an AlN interlayer below the barrier.
- `make_figures.py`: Fig. 2 shows the new gas (Wa).
- `tests/test_basic.py`: results of the new script.

## 1.22.1 (2026-12)

- `data/samples.json`: corrected the note on the 860 C table; 1/(e mu p) differs from the printed sheet resistance
  by 0.4 to 7.7 % (not 1.4 to 7.7 %; 0.4 % at 48 K, 7.7 % at 24 K). No number computed from the data changes.

## 1.22.0 (2026-12)

- `data/samples.json`: the Hall tables of Patelli et al. (supplementary, 4 to 128 K) for all four pieces, verbatim
  (`Patelli_SI_hall_vs_T`); the 860 C table disagrees with itself by up to 7.7 % at 24 K (noted).
- New `run_hall_temperature.py`: Hall density at every printed temperature (scatter 0.7 to 2.4 % at 48 to 80 K; rise
  of 4 to 14 % at 24 K); the interaction correction would need F = -0.62 to -0.85; thermal light holes give 1 to
  7 % but in the wrong order between pieces; the energy dependence of the neutral-Mg collision time keeps the Hall
  factor at 1.00 and changes g by under 1.1 %; P3 refitted with the resistance of its Hall run, F = -0.454.
- New `run_bracket_checks.py`: the crossover function t forced to its printed small-x limit gives F = -0.524
  (rms 0.048; -0.49 to -0.50 with spin flips), so F = -0.40 to -0.52 across t; thermal light holes in the
  conductance move F to -0.458 (r = 2) and -0.471 (r = 4.5).
- `tests/test_basic.py`: results of the two new scripts.

## 1.21.0 (2026-12)

- New `zna_full.py`: the interaction correction of Zala, Narozhny and Aleiner, Phys. Rev. B 64, 214204 (2001),
  Eqs. (2.16), at any k T tau/hbar (ballistic linear terms with the crossover functions f and t, and the
  diffusive logarithm), and their Hall correction, Phys. Rev. B 64, 201201 (2001), Eqs. (18)-(20). f reproduces
  both printed limits; t reproduces the printed x ln x term of its small-x limit but its linear term differs by
  (pi/3) ln(1+F)/(1+F), so t = f is used as a bracket. Until now only the ballistic form K g k T/E_F was used,
  although k T tau/hbar = 0.06 to 0.9 in these gases.
- New `run_full_interaction.py`: six gases with the full form, F = -0.453 +- 0.006 (rms 0.053; -0.397 with
  t = f; high-T form -0.36 to -0.38; T <= 0.30 T_F only, where the constant-F theory holds, -0.30 to -0.41;
  spin flips -0.39 to -0.44; triplet cut by flips -0.44 to -0.51 with a worse rms). One edge for all eight:
  F = -0.39 to -0.43, rms 0.13 to 0.17. Hall density: interaction under 3 %, holes below the edge carry no
  Hall voltage; model p_H(24 K)/p_H(80 K) = 0.99 to 1.00 for P1-P4 against 1.03 to 1.13 measured.
- New `run_bc_robust.py`: B and C (up to and beyond T_F) with the edge alone, rms 0.059 and 0.049; they need
  no interaction theory.
- New `run_hall_paths.py`: the parallel path the Hall rise requires (6.5, 1.8, 4.5, 4.4 % of the current at
  24 K with no Hall voltage; 0.2 to 0.7 % for electrons of 1000 cm^2/Vs); 24 K mobility exponent -0.34 +- 0.42
  with it removed.
- New `run_full_followups.py`: cross-group (F from P1-P4 -0.46, D and E rms 0.073 against 0.066), leave-one-out,
  predictions below 20 K, balance at 40 K (g = 1.45 to 2.3), scaling of model curves (g_c 1.46, z nu 1.48),
  parallel path (F unchanged), gated plan (F +- 0.003).
- New `run_full_orbital.py`; `run_inplane_check.py` adds the in-plane numbers with the full-form fits
  (0.02 to 0.05 at 10 K, 0.24 to 0.35 at 4 K, 9 T).
- `tests/test_basic.py`: limits of the crossover functions and of the full form; results of the new scripts.

## 1.20.0 (2026-12)

- New `run_inplane_check.py`: a magnetic field also aligns the spins of the neutral Mg (g_par = 2.06 to 2.08,
  g_perp = 1.99 to 2.01 in Mg-doped GaN films; 2.18 and 0.28 in unstrained free-standing crystals; Sunay et
  al., J. Phys.: Condens. Matter 31, 345702 (2019)), and aligned spins cannot flip. The interference
  correction with spin-1/2 defects polarized by the field follows Kashuba, Glazman and Fal'ko, Phys. Rev. B
  93, 045206 (2016), Eqs. (8), (9), (11) (the square root uses the spin-flip parts only, as their zero-field
  limit requires); at B = 0 it reproduces our model exactly (tested). In-plane field (heavy holes,
  J_z = +-3/2, are hardly split; orbital rate 0.002 to 0.004 meV at 9 T in a 1.8 nm gas, changing g by under
  0.002 without flips): with the spin-flip fits g falls at 9 T by 0.02 to 0.06 at 10 K, 0.25 to 0.36 at 4 K
  and 0.51 to 0.72 at 2 K (below the fitted range); under 0.002 at 10 K if g_perp = 0.28. Perpendicular
  field at 10 K: orbital rise and Mg alignment nearly cancel (-0.03 to +0.13 at 9 T for a hole g along c of
  0 to 4); the hole Zeeman splitting can add up to +0.07 to +0.21 through the interaction term (upper bound,
  two of three triplet channels removed). So the perpendicular-field statement of 1.19.0 (a rise of 0.02 to
  0.14 at 9 T telling the pictures apart) holds for the orbital part only; the in-plane field is the clean
  test.
- `tests/test_basic.py`: the zero-field limit and the sign of the in-plane effect.

## 1.19.0 (2026-12)

- New `run_wal_check.py`: (1) Yamada et al. (Appl. Phys. Lett. 124, 262102, 2024) estimate alpha =
  sqrt(hbar^3 e B_min)/m* from the conductance minimum at B_min = 40 mT (0.53 meV nm for 1.2 m0); the formula
  reproduces their numbers (0.50, 1.49). In the interference form of our model (tau/tau_so = (2 alpha k_F
  tau/hbar)^2, D = v^2 tau/2, B_so = 2 alpha^2 m^2/(e hbar^3)) the minimum lies at 3.4 to 4.8 B_so, so 40 mT
  means alpha = 0.10 to 0.12 meV nm for the measured heavy-hole mass 1.9 m0 (0.16 to 0.19 for 1.2 m0),
  inside the six-band range 0.05 to 0.26. Their printed Hall values give g = 0.65 and 0.09. (2) Small-field
  condition for an antilocalization dip with spin flips: tau/tau_so > 0.55 tau/tau_phi + 2.1 tau/tau_s
  (checked numerically). (3) Magnetoconductance of D, E, P3 from the interference term of the fitted model:
  no dip with the fitted spin flips; below 0.005 deep without; B_tr = 19 to 95 T, so the full correction
  (0.3 to 0.9) needs tens of tesla; at 9 T and 10 K the rise is 0.02 to 0.14 (spin flips), 0.04 to 0.05
  (standard rate) and below 0.005 (collisions 4 to 8 times faster). This corrects the earlier statement
  (from `run_microscopic.py`) that the correction is removed over B_phi = 1.7 to 3.4 T; B_phi is the onset,
  not the scale of full removal.

## 1.18.0 (2026-12)

- New `run_spin_flip.py`: a neutral Mg carries the spin of its bound hole, and the singlet and triplet phase
  shifts of the neutral-Mg model give a spin-flip cross section (1/2k) sum_m sin^2(delta_t - delta_s): 0.15 to
  0.25 of the transport cross section, hbar/tau_s = 0.45 to 0.92 meV from the computed Mg in D, E and P3.
  With these temperature-independent flips (Hikami-Larkin-Nagaoka: 2/tau_s singlet, 2/(3 tau_s) triplet)
  and the standard collision rate, the six gases fit at tau/tau_s = 0.07 to 0.15 (chi^2 0.108 to 0.116,
  against 0.132 without and 0.109 for the best faster-collision fit), F = -0.362 to -0.365, and any alpha up
  to 1.2 meV nm fits. Also: the triplet interaction term cut (rough), B and C, all eight, and the gated plan
  for telling spin flips from faster collisions.
- `run_microscopic_ext.py`: `g_model` takes `smag` (tau/tau_s) and `trip_sup`; defaults leave every earlier
  result unchanged.

## 1.17.0 (2026-12)

- New `run_hole_spin_orbit.py`: the six-band Hamiltonian written afresh in the Cartesian basis, with the
  k-linear parameter A7 (Takhtamirov form). Bulk check against the companion PRB code (2.5e-9 eV); in E the
  same 0.1773 meV as kpenvelope. With A7 = 0.046 eV A (Rinke et al. 2008) the light bands split with
  alpha = 4.5 and 4.7 meV nm and the heavy hole has no linear term. Top subband of E at k_F: 0.08 to 0.45 meV
  (alpha 0.05 to 0.26 meV nm) for either sign of A7 and an Al0.25Ga0.75N barrier (linear or with the bowing
  of Singh et al. 2025); 0.56 meV with A7 = 0.19 eV A (Dugdale et al. 2000).
- New `run_so_dephasing.py`: grid of spin-orbit strength (0.15 to 5 meV nm) and dephasing rate (0.5 to 16
  times the standard estimate), 10 to 70 K. Best fits: rate 4 to 8 times, alpha 1 to 3 meV nm, F = -0.336 to
  -0.359. B and C at those pairs: F = -0.33 to -0.35; all eight with one F: -0.336 to -0.343. Gated plan with
  the rate free: F +-0.004, alpha +-4 to 10 per cent, rate +-7 to 15 per cent.
- New `run_tool_checks.py`: hamop against a direct Green-function inversion with exact lead self-energies
  (0.06 per cent; clean strips give the open-channel count); labplan against hand-made error bars (4 per
  cent), cross fits (same chi^2 excess, 333.1) and 300 simulated data sets (300 rejections).

## 1.16.0 (2026-12)

- New `run_followups.py`: (1) B and C refitted under every variant of the model for warm, partly localized
  gases; F = -0.29 to -0.34, as wide as the gap to the six-gas value. (2) Profile of the misfit against the
  spin-orbit strength, 10 to 70 K: alpha = 1.0 (0.9 to 1.2 at one standard deviation) meV nm, spin relaxation
  overtakes dephasing below 5 to 16 K. (3) Six-band k.p (kpenvelope 0.38.1, GaN set of Rinke et al. 2008) in
  the self-consistent potential of E: spin splitting 0.177 meV at k_F, alpha_SIA = 0.10 meV nm. (4) Phonon
  profile for longitudinal and transverse sound (Polian et al. 1996): the six curves allow up to 6 times the
  bound from E at two standard deviations; F stays -0.36 to -0.375. (5) A plan for one gated sample with
  labplan 0.8.0: F to +-0.004 and alpha to +-5 per cent, and near-certain rejection of a true transition if
  the model holds (and the reverse).
- New `run_flow_check.py`: localization flow of the 2D Anderson model from the recursive Green function of
  hamop 0.17.1 (L = 16 to 64, contact resistance removed), against the interpolation used for B and C;
  chi^2 per point 1.16 over 21 slopes.

## 1.15.0 (2026-12)

- New `run_friedel_shape.py`: thermal smearing of the density ripple around short-range centres screened
  with the finite-temperature static polarizability (Maldague), Born scattering, at q_s/2k_F = 2.5, 3.5, 5.
  Shape S(t) of the interaction correction, S/t = 0.99 at t = 0.3, 0.93 to 0.96 at 0.6, 0.75 to 0.80 at 1.
- New `run_microscopic_ext.py`: the microscopic model with the four-loop weak-localization series
  (Wegner 1989; no t^3, t^4 terms), the shape S(t), and phonons at the upper bound set by E at 90 K
  (Bloch-Grueneisen, v = 8 km/s, scaled m^2 b/p); F stays -0.364 to -0.375. Out-of-sample tests (fit above
  20 K, predict below; fit on P1-P4 and describe D and E). B and C with holes below (k l)_c localized
  (F = -0.33, (k l)_c = 1.06). The scaling law fitted to the eight model curves gives g_c = 1.52,
  z nu = 1.56, and 1.35 to 1.55 on other windows.
- `make_figures.py`: Fig. S4 now has three panels (six gases, B and C, the two corrections for E).

## 1.14.0 (2026-12)

- New `run_microscopic.py`: a microscopic model of the six gases with g > 1 (D, E, P1 to P4). Weak
  localization with spin-orbit coupling (Hikami-Larkin-Nagaoka, Rashba splitting 2 alpha k_F), dephasing by
  hole-hole collisions (Altshuler-Aronov-Khmelnitsky), the Zala-Narozhny-Aleiner interaction term
  K g k_B T / E_F with K = 1 + 3F/(1+F); F and alpha shared, the Drude g fitted per gas. F = -0.369,
  alpha = 0.52 meV nm, rms 0.046 in ln R; checks over windows, dephasing x0.5 and x2, leave-one-out,
  T <= 0.35 T_F, no spin-orbit coupling, no interaction term, F fixed. Quantum corrections 0.84 to 1.04;
  closure against the lowest g the Mg can give; balance point T*, g*; the scaling law fitted to the model
  curves; predicted interference magnetoconductance at 20 K.
- `run_scaling_theory.py`: added the 10 to 70 K fit with a constant parallel conductance for B and C
  (z nu = 1.35, g_c = 1.46, rms 0.081).
- `make_figures.py`: new Fig. S4 (microscopic model); supplementary figures renumbered in the order they
  appear (S3 scaling, S4 model, S5 anneal series, S6 Hall ratio, S7 spacer design).

## 1.13.0 (2026-12)

- New `run_scaling_theory.py`: the standard scaling law of a 2D metal-insulator transition,
  R = R_c exp(A T^(-1/(z nu))), fitted to all eight low-temperature R(T) curves at once (shared R_c and
  z nu, one A per curve): g_c = 1.50, z nu = 1.52, rms 0.060 in ln R; leave-one-out, other temperature
  windows, g_c held at 1.42 and z nu held at 1, 2, 3, 5.46 and others.
- `make_figures.py`: new Fig. S6, the scaling collapse.

## 1.12.0 (2026-12)

- New `run_closure_vs_edge.py`: the closure test of `run_closure.py` with the Drude g of the mobility-edge
  picture (fitted only to B and C) as the target instead of quantum corrections of 0.51 to 0.95. D and E then
  stay 1.26 to 1.41 times too conductive (D with the AlN on top 1.5 to 1.7); P3 is still reached.

## 1.11.0 (2026-12)

- `run_mobility_edge.py`: thermopower of the spacer gas of Pardon et al. (2026) with only the holes above
  the edge carrying current (energy-independent scattering time, fixed density), and without an edge, for
  the +-11 per cent density range: 0.23 to 0.31 mV/K and nearly flat from 65 to 300 K with the edge, 0.15 to
  0.30 mV/K rising 1.8 times without it; measured 0.3 to 0.4 mV/K, nearly constant. Other results unchanged.

## 1.10.0 (2026-12)

- `data/samples.json`: the spacer gas of Pardon et al. (Appl. Phys. Lett. 128, 202107 (2026)) read from the
  full text: 52 kOhm at 77 K (g = 0.50), 131 kOhm at 300 K, Hall mobility saturating at 20 cm^2/Vs below
  150 K, density 5e12 cm^-2 constant from 77 to 300 K.
- `make_figures.py`: Fig. 2(a) shows that gas (grey, read only down to 77 K, as the gas of Shao et al.).
- `run_mobility_edge.py`: prediction for that gas, a rise of 1.7 to 2.0 times by 40 K and 6 to 12 times
  by 20 K if its scatterers are short-range; other numbers unchanged.

## 1.9.0 (2026-12)

- `build.stack`: optional Mg in the interlayer (`Na_interlayer`, Mg depth 0.51 eV for AlN, lowered
  by the local field like the rest of the barrier); default unchanged (no Mg).
- `gas_profiles.profile(..., mg_in_il=True)`: for sample D, the SIMS barrier Mg spread evenly over the
  AlGaN and its 2 nm AlN layer.
- New `run_mg_in_aln.py`: sample D with and without Mg in its AlN, both placements of the AlN; model
  density, neutral Mg in the gas, charged centres, quantum-limit g with every allowance, and the
  hydrogen-like neutral-Mg g. Reproduces budget.json and closure.json for the default case.
- New `run_small_bounds.py`: roughness bound at a GaN/AlN interface from the undoped GaN/AlN gas, and
  the spin-relaxation range from the spin splitting of Yamada et al. (2024).

## 1.8.0 (2026-12)

- New `run_hot_gas.py`: B and C are read above their Fermi temperatures. Thermal average of the
  conductance with the finite-temperature static polarizability (Maldague), exact partial waves at
  each energy; phonon bound for B, C and D from the measured resistance of E (constant Hall density).
- New `run_mobility_edge.py`: holes conduct only above the energy where k l = (kl)_c; (kl)_c fitted
  to the rise of B and C, then applied to D, E and the anneal series.
- New `run_pid_check.py`: density of Mg-rich pyramidal inversion domains that D and E would need,
  against the TEM densities of Papamichail et al. (2022).

## 1.7.0 (2026-12)

- New `run_screened_mg.py`: Mg inside the gas as a charge -e screened by the holes (form factors of
  the computed profile, static two-band screening, exact partial waves), with the 2D Friedel sum
  for a Mg at the hole centroid and the strength with that sum enforced to one.
- New `run_aplus.py`: the bound state of the fitted singlet well (0.0253 Ha*, H- 0.0277 Ha*) and the
  second hole bound to a neutral Mg in the gas.

## 1.6.0 (2026-12)

- `data/samples.json`: the N-polar hole gas of Yu et al. (Appl. Phys. Lett. 125, 232101 (2024)),
  5 nm of undoped GaN above Mg-doped GaN, 7.5e12 cm^-2 and 273 cm^2/Vs at 10 K (g = 8.5).
- `make_figures.py`: Fig. 2(a) shows that gas; the label of the second GaN/AlN point now reads
  "Mg 3 nm away" (Mg in the top 10 nm of 13 nm GaN, as in the caption).

## 1.5.0 (2026-12)

- `run_closure.py`: also the SIMS calibration (1.3 times all neutral Mg in the gas) and, for
  sample D, the phonon bound of `run_extra_checks.py` (9 per cent at most at its 60 to 80 K
  minimum).

## 1.4.0 (2026-12)

- `run_closure.py` rewritten: the largest cap Mg at the interface that the SIMS step allows
  (2 N_int - mean barrier Mg), the quantum corrections written with tau_phi/tau (the earlier
  docstring used L_phi/l by mistake; the numbers 0.51 to 0.95 are unchanged), and how far each
  sample stays from its data at the quantum limit.
- New `run_strength_scan.py`: the strongest neutral Mg against the acceptor radius and against
  an interaction-enhanced hole mass.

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
