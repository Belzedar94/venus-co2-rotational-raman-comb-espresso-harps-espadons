# Sunlight from Venus carries the rotational Raman lines of CO2

23 December 2026. Archive spectra only. Every number in `VERDICT.json` is checked against `results/` by `verify.py`.

## In short

When a CO2 molecule scatters sunlight, it can start to spin faster or slower and change the energy of the light by a fixed step. The light of Venus is therefore the Sun's spectrum plus many faint copies of it, shifted by those steps. The copies fill in the dark solar lines.

We see the separate steps in three spectrographs. Their spacing agrees with that of CO2 within 0.1 percent in each of five data groups, and only the lines that CO2 allows (even J) are there. Mirrors without an atmosphere (Vesta, Ceres, Ganymede, the Moon) show nothing.

This is gas physics. It says nothing about life.

## Claims

| | Claim | Proposed tier | How it was tested |
|---|---|---|---|
| C1 | The light of Venus carries separate rotational Raman lines of CO2 | `A · E1 · [PHYS]` | rule frozen before new spectra were opened; confirmed with a second method |
| C2 | Their strength agrees with a model with published clouds within about 40 percent, campaign by campaign, from 49 to 127 degrees of phase | `B · E1 · [PHYS]` | rule fixed first, but not blind |
| C3 | Light that came back from below the clouds can explain half or more of the filling that remains. A coloured glow can do the same, so this is not proven | `B · E1 · [PHYS]` | after the fact, depends on the model |
| C4 | The vibrational ghosts of CO2 (1285 and 1388 cm-1) are not seen: below 0.043 percent of the light (95 percent) | `B · E1 · [NULL]` | injected and recovered |
| C5 | The rotational temperature of the CO2 is 194 to 371 K (68 percent of all fair choices; five data sets have a median of 241 K) | `B · E1 · [PHYS]` | 45 variants |

**What would raise C1.** Grade E2 needs an adversarial audit by another party. Class `S` can be argued once Cochran (1981) has been read and shows no CO2 lines on Venus. The scale asks for the lower class until then.

**We do not claim** a first detection, a detection of fluorescence, or its exclusion. The question of what fills the lines was raised by Spacek (2026); the effect was predicted by Brinkmann (1968). Details are in `GATE_V0_REPORT.md`.

## Data

| Instrument | Venus spectra | Usable | Dates | Mirror |
|---|---|---|---|---|
| VLT/ESPRESSO, 1102.C-0744(C) | 32 (16 exposures, 2 fibres) | 32 | 2 and 3 Sep 2018 | Vesta, Ceres, Ganymede: 11 |
| ESO 3.6 m/HARPS, polarimetric mode | 88 (44 exposures, 2 fibres) | 53 | 2 Jun 2009, 7 Feb 2011 | Moon: 18, of which 16 have enough signal for the line scan |
| CFHT/ESPaDOnS, already used | 42 | 33 | six campaigns, 2009 to 2016 | Vesta: 10 usable |
| CFHT/ESPaDOnS, new | 24 | 22 | the same six campaigns | the same |

- One more ESPRESSO exposure was used to develop the method and is left out everywhere.
- HARPS: 22 spectra come from a fibre without light in 2011, 4 are saturated, and 9 are below the signal limit of 130.
- ESPaDOnS spectra drop out when the daylight sky gives more than 25 percent of the light or the signal to noise is below 150.
- Spectra of one night are not independent. There are 10 epochs: 2 with ESPRESSO, 2 with HARPS, 6 campaigns with ESPaDOnS.
- The 22 new ESPaDOnS spectra were never opened before, but 20 of them lie within 155 minutes of a spectrum already used. They test the rule on new noise, not on new epochs.
- We use the ESPRESSO fluxes before sky subtraction (`FLUX_EL`). The standard products subtract the second fibre, which also sits on Venus.

## C1. The lines

**The test.** Three smooth terms (a blurred Raman glow on each side and a flat glow) are free in every fit, so only separate lines can improve it. We then try line spacings from 0.80 to 1.20 times that of CO2. A spectrum passes if the best spacing is within 0.003 of 1, the gain in chi squared is at least 20, and it is at least twice that of any other peak. The strict rule also asks for even lines above 3 sigma and odd lines within 3 sigma of zero.

| Set | Pass (strict rule) | Range of best spacing | Even J, percent of light | Odd J (forbidden) |
|---|---|---|---|---|
| ESPRESSO | 32 of 32 | 0.9998 to 1.0005 | 2.50 | -0.08 |
| HARPS | 53 of 53 | 0.9992 to 1.0014 | 3.59 | -0.06 |
| ESPaDOnS, already used | 33 of 33 | 0.9993 to 1.0008 | 2.48 | -0.03 |
| **ESPaDOnS, new** | **22 of 22** | 0.9989 to 1.0009 | 2.41 (1.1 to 3.3) | 0.10 (median size) |
| All mirrors | 0 of 37 | | | |

The row of new spectra is the cleanest evidence. Its rule, code and file list were fixed and hashed before the download (`prereg/PREREG_LINES.md`). Its smallest gain in chi squared is 45. The hashes have no outside time stamp. The other rows were seen while the scan was designed.

- **A second method agrees.** A reviewer (an AI agent told to break the claim) wrote its own estimator without our fit code. It is now in `code/second_method.py`. The strongest period between 0.70 and 1.30 lies within 1 percent of CO2 in 139 of 140 Venus spectra (129 within 0.5 percent) and in 0 of 37 mirrors. Strengths: 2.5 percent (ESPRESSO), 3.6 (HARPS), 2.8 (ESPaDOnS).
- **The reference does not matter.** The same method with the Vesta spectrum of another spectrograph gives 32 of 32 for ESPRESSO and 53 of 53 for HARPS.
- **Defects do not make it.** The second method was run on Vesta spectra with 15 kinds of defect (other resolution, wavelength ripple, fringes at 3.12 cm-1, changed line depths, flat light, a halo, daylight with N2 lines). None gives more than 0.25 percent.
- **Rotational constant.** B = 0.3903 +/- 0.0002 cm-1 (spread of five data groups). Laboratory: 0.3902. HARPS fibre R alone is off by 0.10 percent.
- **Without any template.** A free fit of the energy shifts, which knows no gas, spacing or temperature, puts 28 of 28 predicted lines above their gaps in both ESPRESSO fibres, and 27, 28 and 27 of 28 in HARPS. Mirrors give 10 to 18, as chance does (figure 1).
- **Not stray light.** The cores of saturated terrestrial O2 lines near 7600 A hold 0.14 to 0.29 percent of the light in the 32 ESPRESSO spectra. This tests the red arm only; the blue arm (below 5250 A) has no such lines. Stray light has no line spacing, so it matters for C3 and not for C1.
- **Not Earth's CO2.** The mirrors were seen through the same air.

**Injection test.** We added the signal to mirror spectra: 25 of 27 pass, including all 22 with a strength of 1 percent or more. The two that fail had 0.35 and 0.38 percent. Spacing is recovered with an offset of 0.007 +/- 0.036 percent, and strength with an offset of 0.005 +/- 0.12 percent of the light. Nothing passes without a signal (0 of 9), nor with N2 lines, a smooth envelope or a flat glow (0 of 9 each).

**Significance.**
- Empirical: 22 of 22 new spectra against 0 of 37 mirrors. Eight of the Moon spectra have less signal than we ask of Venus. Without them it is 0 of 29, so the false-pass rate of a mirror is below 10 percent (95 percent). The spectra share nights and references, so no smaller number is claimed.
- Parametric: the gain in chi squared is 131 or more in every ESPRESSO spectrum and 175 or more in HARPS. These assume uncorrelated errors and are not turned into sigmas.

## C2. The strength

The model follows sunlight through the atmosphere photon by photon. The clouds are those of Haus et al. (2016). Nothing is fitted to the line strengths.

| Data | Phase (degrees) | Measured over model |
|---|---|---|
| ESPaDOnS new, six campaigns | 49 to 127 | 0.90, 0.87, 0.94, 0.99, 0.80, 1.07 |
| HARPS 2011 | 74 | 0.82 frozen run, 1.02 later run |
| HARPS 2009 | 93 | 1.08 frozen run, 1.36 later run |
| ESPRESSO | 103 | 1.08 |

- The rule for the new ESPaDOnS spectra was 0.7 to 1.4 in at least five of six campaigns. All six are inside. **This was not blind:** just before the rule was frozen we ran the complete test on the used spectra of the same campaigns and saw ratios of 0.87 to 1.10.
- The phase trend is not tested well. Within HARPS the lines are stronger at 93 degrees (3.7 percent) than at 74 degrees (3.2 percent); the model says the opposite.
- HARPS 2009 lies above the band of model variants in figure 3. The frozen run used less blue light because of a mask error (see below); both values are given.
- **One correction was made after seeing data.** Our first cloud layout had its top near 66 km and gave lines 1.8 times too strong for ESPRESSO. We replaced it with the published profile (top at 70.4 km). ESPRESSO is therefore no test of C2. HARPS came after that change, and its rule says that it is not blind to the ESPRESSO strength.
- The lines fade from blue to red. In ESPRESSO the ratio between 3900 to 4400 A and 4700 to 5300 A is 1.61 (median).

## C3. Light from below the clouds

The solar lines of Venus are 5.8 to 8.3 percent too shallow in the seven sums of spectra (ESPRESSO and HARPS). That is more than the separate lines explain. In the model the rest comes from light that crosses the clouds, scatters many times in the dense air and returns. There the lines are so wide that they merge into a smooth glow.

**What the model gives, without any fit.** It makes 67 to 91 percent of the measured filling. If nothing returns from below 47.5 km it makes only 31 to 41 percent. So light from below would explain 52 to 84 percent of what is left.

**Does the shape of the spectra prove it? No.** We compared the model with and without light from below. An extra glow (fluorescence, light scattered in the instrument) and the overall strength were free in both.

| Extra glow allowed | Gain in chi squared from light from below, seven sums | Tests with nothing below (30) | Tests with light from below (6) |
|---|---|---|---|
| one value for all wavelengths | 381 to 1493 | up to 1542 when the true glow has a colour: **misleading** | 808 or more |
| cubic in wavelength | -14 to 68 | -160 to -25 | 73 to 279 |
| free in every window | 8 to 27 | -137 to -38 | 42 to 111 |

- The first row was our original result. A reviewer showed that it fails when the glow has a colour: in 10 of 12 such tests it chose the wrong model. We no longer use it.
- In the other two rows Venus falls between the two kinds of test. This is a hint of light from below and not more.
- **Fluorescence is not limited in a useful way.** With light from below as in the model, a glow of up to about 3.5 percent remains. Without it, a glow of 2.1 to 6.3 percent, strongest near 5400 A, explains the same spectra.

**Dependence on phase.** The daylight spectra of ESPaDOnS show the same trend as the model. Up to 113 degrees the filling is larger than the model gives, at 126 degrees slightly smaller:

| Phase (degrees) | 49 | 54 | 69 | 77 | 113 | 126 |
|---|---|---|---|---|---|---|
| Measured filling, percent | 10.6 | 10.2 | 9.2 | 9.4 | 4.6 | 2.3 |
| Model | 7.7 | 7.6 | 7.2 | 6.7 | 3.8 | 2.6 |
| Model, nothing below | 3.5 | 3.4 | 3.2 | 3.0 | 1.9 | 1.3 |

It falls by a factor of 4.6 from 49 to 126 degrees; the model falls by 3.0, and by 2.7 with nothing below. This does not decide the question. The sky gives 5 to 25 percent of the light in five of the six campaigns, and any light source inside thick clouds fades toward the crescent.

**Choice of mirror.** The Moon spectrum of HARPS differs from the ESPRESSO spectrum of Vesta by a flat 0.4 to 0.6 percent. That is the size of the error from the mirror and the instrument.

## C4. Vibrational ghosts

CO2 can also take up 1285 or 1388 cm-1 as vibration. The cross sections come from Alvarez, Tejeda & Fernandez (2024).

- Expected with our model: 0.013 percent of the light in both ghosts together. This counts only light with one vibrational step and no rotational one, because rotation smears the ghost out. With the smeared part it would be 0.027 percent.
- Measured: -0.017 +/- 0.026 percent, after taking out the mean of the same fit at 108 wrong shifts (0.002). The error is the scatter of those fits.
- Limit (95 percent): 0.043 percent. If the ghosts are blurred by 2 cm-1 it is 0.16 percent.
- Control: 0.100 percent put in gives 0.097 percent back.

The limit is 3.3 times the expected strength. The ghosts should be there, below what these data can show.

## C5. Temperature

Five data sets give 233, 241, 216, 311 and 260 K. The median is 241 K and the spread is 37 K. The median of all 45 choices is 260 K. Over 45 choices of wavelength range, window, continuum order and blur the values go from 172 K to the end of the search at 420 K; 68 percent lie between 194 and 371 K.

The earlier value of 215 +/- 14 K had only a statistical error. It is replaced by this range. With the setup used then, the two ESPRESSO nights still give 207 and 233 K. The gas at 65 to 75 km is at 215 to 243 K, and the model, which adds warmer gas below, gives 274 K. All fit.

## Tests that failed, and mistakes

1. **First ESPaDOnS test: failed.** Only 2 of 18 spectra passed, because the daylight sky was not in the model. The corrected test was frozen again.
2. **The corrected ESPaDOnS test: passed as coded, failed as worded.** 16 of 18 spectra have the exact spacing (80 percent needed). The text also asks that the even comb beat the odd comb by more than 25 in at least 80 percent. The code of that run used a comb of all levels and called it odd: 17 of 18 pass. With a true odd comb it is 14 of 18, which is 78 percent. The later line scan settles the question: no Venus spectrum shows odd lines.
3. **HARPS, first condition: not met.** The rule asked for 4 of 4 stacks. Three passed. The fourth fibre had no light in 2011, which we had not checked.
4. **HARPS, second condition: half met.** 39 of 53 single spectra had their minimum at exactly 1.00 (74 percent, 80 needed). All 53 beat every rival by more than 25 in chi squared (90 percent needed).
5. **HARPS mask.** Empty spectra had cut the usable range to 58 percent. After repair the same old scan does worse: 2 of 3 stacks and 26 of 53 spectra at 1.00. The smooth glow pulls that scan, because it has no term for it. The new line scan was built for this reason and then tested on new spectra.
6. **The frozen line rule has a gap.** It does not ask for a positive strength. Odd-J lines alone pass it in 5 of 9 injections, and all-J lines in 7 of 9. The strict rule closes this (0 of 9 each). All real spectra pass both rules.
7. **Same label error for ESPRESSO.** Here both combs are tested. The even comb beats the all-J comb by at least 75 and the true odd comb by at least 373 in all 32 spectra.
8. **Colour rule for ESPRESSO.** 28 of 32 spectra lie inside the frozen range of 1.5 to 3.5. Four are just below (lowest 1.46).
9. **The 2025 campaign is missing.** 16 of the 40 new files are not public. The condition for that campaign could not be tested.
10. **Sky in campaign 56600.** The fit gives a sky share of about -5 percent, which is not physical. It is small and its strength is within the rule.
11. **HARPS twilight frames** hold too little light and were not used.
12. **Titan.** The first plan (`prereg/handoff/PREREG_A22.md`) had a control: Titan must show more filling in the blue. It failed as written, because the filling grows toward the red. By that rule the first look at Venus was only exploratory, and new rules were frozen after it. A follow-up test on Titan was frozen too; we have no record of its result. Titan is not used here.
13. **Errors found by the review and corrected:** the flat-glow argument for C3, the expected strength in C4 (it was 0.035 percent), the word "blind" for C2, and a gap in `verify.py` (compiled Python files were not checked).

## Predictions

| When | Prediction | What would contradict it |
|---|---|---|
| When the CFHT files of August 2025 become public (phase 56 to 57 degrees) | spacing 1.000 +/- 0.003 in at least 90 percent; even J at 3.4 percent (2.4 to 4.7); odd J within 0.25 percent of zero | another spacing, or no lines at high signal |
| 3 Jan 2027, phase 90 | even J at 2.7 percent (1.9 to 3.8) | the same |
| 1 Feb 2027, phase 75 | 3.1 percent (2.1 to 4.3) | |
| 1 Mar 2027, phase 62 | 3.3 percent (2.3 to 4.6) | |
| 1 Apr 2027, phase 50 | 3.5 percent (2.4 to 4.8) | |
| Spectra with about 100 times the information of these | the vibrational ghosts at 0.013 percent, at about 5 sigma | a limit well below 0.013 percent |

Venus is a morning object in this period. Spectra from a dark or twilight sky are better than daytime ones, and a Moon spectrum in the same setup is the best reference. For C3, a spectrum with a well measured scattered-light level in the blue is worth more than more signal.

## Inputs of the model

| Input | Source |
|---|---|
| Clouds: number density of modes 1, 2, 2p, 3 | Haus, Kappel & Arnold 2016, Icarus 272, 178. Our total depth at 0.55 um is 34.47 (published 34.72); depth 1 is reached at 70.40 km (published 70.45) |
| Earlier cloud layout, kept as a rejected case | Esposito et al. 1983, as in Kane et al. 2018, arXiv:1804.05889 |
| Pressure and temperature | Seiff et al. 1985, Adv. Space Res. 5(11), 3 |
| Size of cloud droplets | Crisp 1986, Icarus 67, 484 |
| Refractive index 1.44, no absorption | Palmer & Williams 1975, Appl. Opt. 14, 208; Hansen & Hovenier 1974 |
| Upper cloud absorber, set so that the Bond albedo is the measured one | Irvine et al. 1968, AJ 73, 807 (low); Mallama et al. 2017, Icarus 282, 19 (high) |
| S3 and S4 in the deep air | Krasnopolsky 2013, Icarus 225, 570; 1987, Adv. Space Res. 7(12), 25 |
| CO2 scattering cross section and anisotropy | Sneep & Ubachs 2005, JQSRT 92, 293, with one coefficient corrected (He et al. 2021, ACP 21, 14927) |
| Raman share | Chance & Spurr 1997, Appl. Opt. 36, 5224; check with Penney et al. 1974, JOSA 64, 712 |
| Raman line width | Schenk, Seeger & Leipertz 2005, Appl. Opt. 44, 6526; temperature exponent 0.7 is assumed, and half the width is tested |
| Vibrational cross sections | Alvarez, Tejeda & Fernandez 2024, Molecules 29, 5103 |
| Surface albedo 0.10 | Pieters et al. 1986, Science 234, 1379 |

Values that follow from these sources (checked in `tests/test_physics.py`):

| Quantity | 400 nm | 520 nm | 640 nm |
|---|---|---|---|
| Rayleigh cross section of CO2, cm2 | 4.35e-26 | 1.47e-26 | 6.26e-27 |
| Rotational Raman cross section of CO2, cm2 (share of the line above) | 4.31e-27 (9.9 percent) | 1.40e-27 (9.5) | 5.86e-28 (9.4) |
| Optical depth of the gas: above the clouds, inside, below 47.5 km | 0.023, 0.95, 59.9 | 0.008, 0.32, 20.2 | 0.003, 0.14, 8.6 |
| Optical depth of the clouds, total | 33.3 | 34.1 | 34.6 |
| Absorber depth in the upper cloud (57 to 71 km, cloud depth 12 to 13) | 0.188 | 0.025 | 0 |
| Single scattering albedo there (the droplets alone do not absorb) | 0.985 | 0.998 | 1 |

- Cloud top (depth 1): 70.4 km, 34 mbar, 229 K. Cloud base: 47.5 km, 1.45 bar, 368 K.
- Not in the model: the effect of high pressure on the shape of overlapping lines (line mixing).
- Variants: clouds 25 percent thinner or thicker, cloud top at 74 km, low and high albedo, no sulfur and twice the sulfur, half the line width.

## Repeat it

```
python verify.py --fast                 hashes, frozen rules, every number in VERDICT.json (seconds)
python verify.py                        recomputes everything from inputs/ (about 20 minutes with 4 processes)
python verify.py --stage lines,fresh    only some parts
python -B -m unittest discover tests    physics tests and tamper tests (-B: compiled files are not allowed in the bundle)
```

It needs Python 3 with numpy and scipy, and no network. `code/make_figures.py` also needs matplotlib. `manifest.sha256` shows changes, but it is not a signature. All results are identical byte for byte with 1 and 4 processes (Python 3.12.0, numpy 2.3.5, scipy 1.18.0, Windows).

The raw files are not in the bundle. `inputs/raw_files.json` lists names, sizes and SHA-256 for HARPS and ESPaDOnS; `prereg/handoff/links.csv` lists the ESPRESSO products. `code/reduce_*.py` turn raw files into the inputs.

## Figures

1. `fig1_lines_without_template.png`: the lines, found without telling the fit where to look
2. `fig2_spacing_and_parity.png`: spacing scan, and even against odd lines
3. `fig3_strength_and_phase.png`: strength against phase angle, with the model
4. `fig4_light_from_below.png`: filling with and without light from below the clouds, and why it is not proven
5. `fig5_temperature_and_vibration.png`: temperature, and the limit on the vibrational ghosts
