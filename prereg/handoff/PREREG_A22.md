# A22. Do Venus's clouds or Titan's haze glow in sunlight? ESPRESSO (frozen before any spectrum was opened)

## Why
Living pigments that absorb sunlight re-emit a little of it at longer wavelengths. From Earth orbit, plants are seen this way: the emitted light fills in the Sun's dark lines. Venus's clouds hold an unknown absorber of blue and ultraviolet light, and some authors propose airborne life there. If that absorber fluoresces, Venus's reflected solar lines must be too shallow, in a band of color. One search found no such test for Venus, Titan or Mars.

## Data
All public ESPRESSO spectra of Venus (17, nights of 2 and 3 September 2018) and Titan (4, in 2021 and 2025). Lifeless mirrors on the same instrument: Vesta (8), Ceres (2), Ganymede (1). Range 378 to 789 nm. ESPRESSO's fibers were changed in June 2019, so Venus is compared with the 2018 Vesta spectra first, and Titan with the later mirrors.
Holdout for Venus: ESPaDOnS (CFHT), about 4300 products from 2007 to 2026, not opened.

## Measurement
Same line-filling fit as A11: in each 10 nm bin, spectrum = scaled solar reference + slope terms + shift + broadening + constant. The constant divided by the scale is the filling f. Bins with strong lines of our air are masked. Reference = mean of the mirrors in the same fiber era, each mirror also tested against the others.

## Known physics that must appear first (control)
Gas molecules change the color of scattered light slightly (Raman scattering). That fills lines, more in the blue, close to wavelength to the power -4 for a thin gas layer.
- C1: Titan (nitrogen) must show blue filling at 3 sigma or more. If it does not, the method is not trusted.
- C2: Venus (CO2 above and inside the clouds). My rough estimate is 0.1 to 1 percent at 400 nm. Reported either way.
- C3: injected glow of 0.5, 1 and 2 percent, 40 nm wide, at 530, 600, 685 and 740 nm into the Venus spectra must be recovered. Smallest recovered level is the limit.

## Glow test
Model f = constant (stray light) + a * (400/wavelength)^4 + one Gaussian band (center 450 to 770 nm, width 20 to 80 nm).
- G1: band amplitude positive at 5 sigma, errors including the scatter between mirrors.
- G2: seen at 3 sigma on both nights.
- G3: no mirror shows the same band at 3 sigma.
- G4: not at the masked air bands, and not explained by stray light: it must not follow the difference in color between Venus and the mirrors.
- G5: confirmed in ESPaDOnS spectra.
A pass is a fluorescent cloud substance, first of all a chemical (sulfur compounds, iron salts, organic haze). Only a match with a pigment's band pair would raise the question of life.

## Opened: mirrors, injections, Titan. Venus still closed
- Mirrors agree within 0.1 to 0.3 percent below 660 nm. Injected glow of 2 percent at 530 nm is recovered at 8.5 sigma, 1 percent at 4.3. At 600 and 740 nm 2 percent gives 4.1 and 3.3 sigma, at 685 nm 2.2.
- C1 fails as written: Titan's filling is real (constant 1.7 percent, 14 sigma) but grows toward the red (0.6 percent at 400 nm, 1.7 at 600). My prediction ignored that Titan's haze absorbs blue light, so blue light never reaches the deep nitrogen. By the frozen rule the Venus result below can only be exploratory, and needs a new frozen test on ESPaDOnS.
- Added test, frozen now: Raman or glow? Fit Titan with two templates at once in windows of 30 nm between 390 and 610 nm: a flat constant (glow, stray light) and the solar spectrum blurred by the rotational Raman lines of N2 at 90 K (Raman). Mirrors get the same fit. Raman is confirmed if its template is preferred at 5 sigma over the flat one, or a chi2 gain of 25 or more, and mirrors do not show it.

---
## A22b. Outcome so far and new frozen test (written 23 Dec 2026, before opening further data)

**What went wrong in the first Venus look.** The standard ESPRESSO products (ES_SOBF) subtract the "sky" fibre. For Venus both fibres sit on the planet (sky fibre 115600 electrons, main fibre 220800, near 5530 A), so the product is a small difference of two bright spectra. The filling of 0 to 7 percent that jumped within minutes is that artifact. Twilight light was tested as an explanation and excluded (second solar component between -1.3 and +0.6 percent, no gain in fit).

**What the single exposure 2018-09-02T23:32:56 shows without subtraction (two frames, both fibres; exploratory).**
- Line filling 4 to 7 percent, repeatable to 0.05 percent between frames.
- Light left in the cores of saturated terrestrial O2 lines near 7600 A is 0.16 to 0.24 percent, so the extra light entered with the beam from Venus and is not stray light in the spectrograph.
- Free-form kernel: displaced light at 18 to 40 cm-1, stronger on the energy-loss side.
- CO2 rotational Raman comb: scan of the line spacing has its minimum at 1.00 times CO2, 167 to 330 in chi2 better than 0.98 and 1.02. Mirrors: nothing.
- A smooth remainder of 2 to 3 percent overall that peaks near 5000 to 5700 A. Not explained yet: many-times-scattered light from the dense lower atmosphere, or a glow.

**Prior work found.** Brinkmann 1968 (theory, Earth). Cochran 1981, Adv. Space Res. 1, 143, applied a cross-correlation search for Raman lines to visible spectra of Venus, Jupiter, Saturn and Uranus. Its Venus result is not in the abstract and the paper is behind a paywall. No claim of a first detection can be made until it is read.

**Frozen rules for the 15 other ESPRESSO exposures (first frame of each, fibres A and B, unsubtracted columns).** Code: `comb.py` functions `sh_, tpl, chi, gls, compare`, range 4000 to 6200 A, T = 240 K, reference = Vesta UHR 2018 (REFV). Nothing is retuned.
- R1: the spacing scan (0.86 to 1.14, step 0.02; envelope fixed) has its minimum at 1.00 in at least 90 percent of the spectra.
- R2: true comb plus flat beats smooth envelope plus flat by more than 25 in chi2 in at least 90 percent.
- R3: a comb made from odd rotation levels only (forbidden for 12C16O2) loses to the even comb by more than 25 in at least 90 percent.
- R4: mirrors (each against the others of its mode) pass R1 and R2 together in at most 1 of 11, and show a comb fraction below 0.6 percent.
- R5: the comb fraction falls from 3900-4400 A to 4700-5300 A by a factor between 1.5 and 3.5 (molecular scattering gives about 2.1).
- R6: second instrument, ESPaDOnS at CFHT, at least two nights: minimum at 1.00 on each.
Confirmed only if R1 to R5 hold; called two-instrument only if R6 holds as well. This is a statement about CO2, not about life.

**R1 to R5 outcome (23 Dec 2026, about 06:15 UTC).** 32 of 32 unseen spectra pass R1, R2 and R3. Mirrors 0 of 11 pass R1 and R2 together; their comb is at most 0.23 percent (R4 passes). R5: median ratio 1.61, 28 of 32 spectra inside 1.5 to 3.5, four just below (lowest 1.46). The rule did not say how to treat single spectra; I count it as passed on the median and state the four.

**R6 selection, fixed before opening any ESPaDOnS file.** Seven Venus campaigns, "star only" mode (no sky fibre): 54800s, 55600s, 56600s, 56700s, 57100s, 57400s, 60800s (MJD hundreds). From each campaign: sort by time, take the spectra at positions 25, 50 and 75 percent. Reference: all Vesta spectra in star-only mode. Same code and range as before. ESPaDOnS orders are normalised one by one and merged with weights from the measured signal. Mirror control: each Vesta campaign against the others. R6 passes if at least 6 of 7 campaigns have the scan minimum at 1.00 in at least 2 of 3 spectra.

**R6 outcome: FAILED as written.** Only 2 of 18 ESPaDOnS spectra had the minimum at 1.00 (three 2025 files are not public). Cause found afterwards: the CFHT Venus campaigns were made in daytime and the blue sky contributes 6 to 47 percent of the light, with solar lines displaced by the Venus to Earth velocity. With a sky component in the model (shifted Vesta spectrum plus its N2 Raman version) 13 of the same 18 go to 1.00. That is an after-the-fact repair and is not counted.

**R6b, frozen before opening further ESPaDOnS files.** New spectra at positions 10, 40, 60 and 90 percent of the six public campaigns (24 files). Code `day2.py` plus one fix: the expected velocity difference sky minus Venus comes from an ephemeris (`eph.py`); if the fitted second component has the opposite sign, the alignment had locked on the sky, and the spectrum is shifted so that Venus is at rest. Spectra with a sky share above 25 percent or signal to noise below 150 are left out. Pass: at least 5 of the 6 campaigns have usable spectra, at least 80 percent of all usable spectra have the minimum at 1.00, and the even comb beats the odd comb by more than 25 in at least 80 percent.

**R6b outcome (23 Dec 2026).** 18 of 24 spectra usable, all six campaigns represented. Minimum at 1.00 in 16 of 18 (89 percent). Even comb beats odd comb by more than 25 in 17 of 18. PASSED.

**The smooth remainder.** An untuned Monte Carlo (`mc.py`) of sunlight in the Venus atmosphere gives its size, colour and phase dependence without any glow. Limits on a glow: a smooth one of about 2 percent of the reflected light could still hide behind the uncertainty of the deep absorption.
**A22 closed for life.** The filling is CO2 Raman scattering.
