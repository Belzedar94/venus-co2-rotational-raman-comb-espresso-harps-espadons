# Attempts to break our own claims

Two rounds: our own attacks, then a separate AI agent with the order to break the bundle. It did not get our reasoning, but it could read the bundle and our work folder. It checked the corrected version once more. That agent is not another party in the sense of the scale, so grade E2 still needs an outside audit.

**Result of the second round.** C1 held, also with the agent's own method (now `code/second_method.py`). C2, C3 and C4 had to be corrected, one failed test had to be added to the report, and `verify.py` had to be closed against forged compiled files.

## C1, the lines

| Attack | Check | Outcome |
|---|---|---|
| The lines come from Earth's own CO2 | Mirrors seen through the same air | 0 of 37 mirrors pass |
| Stray light in the spectrograph fills the lines | Light in the cores of saturated O2 lines (ESPRESSO) | 0.14 to 0.29 percent, and stray light has no line spacing |
| A smooth glow fools the spacing scan | Three smooth terms are free at every spacing; smooth and flat signals injected | 0 of 18 pass |
| Any comb would fit | Odd J, all J and N2 lines injected | 0 of 27 pass the strict rule. The frozen rule lets 12 of 27 through, see below |
| The method finds what the template contains | Free fit without template | 28 of 28 lines (ESPRESSO), 27 to 28 (HARPS), 10 to 18 in mirrors |
| The rule was tuned on the data | Rule, code and file list hashed before the download of new spectra | 22 of 22 pass |
| One instrument has a defect | Three spectrographs on three telescopes | mean spacing 0.9995 to 1.0010 in all five data groups |
| The Vesta reference is special | HARPS against the Moon and against Vesta; ESPRESSO against Vesta from ESPaDOnS (second method) | same spacing in all cases |
| It is a quirk of our fit code | Second method, written without it | period within 1 percent of CO2 in 139 of 140 Venus spectra and 0 of 37 mirrors |
| Other resolution, wavelength ripple, fringes, changes of solar line depth, sky with N2 lines | 15 defects put into Vesta spectra, analysed with the second method (`results/second_method.json`) | none gives more than 0.25 percent |
| Daylight sky makes N2 lines | Sky term in the fit; N2 lines injected | 0 of 9 pass |
| Many spectra, few nights | Counted by epoch | 10 epochs, all show the lines |

**Weak points that remain**
- The frozen line rule had no condition on the sign. The strict rule was added after the new data were open. It changes no real result.
- The frozen HARPS replication was not fully met (dark fibre; 74 percent instead of 80 percent at the exact spacing). The report says so.
- The raw data were reduced once, with one code base. The second method starts from the same reduced spectra.
- The 22 new spectra come from campaigns already used, 20 of them from within 155 minutes of a used spectrum. A new epoch (the 2025 campaign or 2027) is the next real test.
- The hashes of the frozen rules have no outside time stamp.
- Cochran (1981) is unread. The priority is open.

## C2, the strength

| Attack | Outcome |
|---|---|
| The model was adjusted until it fitted | Partly true. The first cloud layout was replaced once, by a published profile. No number was fitted |
| The test on new spectra was blind | **No.** We had run the same test on other spectra of the same campaigns minutes before the rule was frozen. The wording was corrected and the class lowered from A to B |
| The range of 0.7 to 1.4 is wide | True. The claim is agreement within about 40 percent, not a test of cloud details |
| HARPS 2009 is off | True: 1.36 in the later run. It lies above all variants that we tried with the published profile, and the change between the two HARPS nights goes against the model |

## C3, light from below the clouds

| Attack | Outcome |
|---|---|
| A coloured glow does the same | **True. This attack succeeded.** With a glow that is cubic in wavelength the gain falls from 381 to 1493 down to -14 to 68. Our first statistic picks the wrong model in 10 of 12 tests with a coloured glow |
| Then nothing is left | A hint is left. With a free glow in every window Venus lies at 8 to 27, above all 30 tests with nothing below (highest -38) and below all 6 tests with light from below (lowest 42) |
| Fluorescence is limited to 3 percent | **Wrong as first written.** Without light from below, 2.1 to 6.3 percent of glow is allowed |
| The phase trend proves it | No. Daylight in the spectra and the similar fading of any deep source prevent that |

## C4, vibrational ghosts

| Attack | Outcome |
|---|---|
| The expected strength is too high | **True as first written** (0.035 percent). Light that also takes a rotational step is smeared out, and fewer photons arrive at the bluer source wavelength. The corrected value is 0.013 percent |
| The fit would miss a real signal | 0.100 percent put in, 0.097 percent recovered |
| The errors are too small | They come from 108 fits at wrong shifts, not from photon noise |
| The limit rules out the expected ghosts | No. The limit is 3.3 times the expected strength |

## C5, temperature

| Attack | Outcome |
|---|---|
| 215 +/- 14 K was too precise | True. The new range is 194 to 371 K. Some variants reach the end of the search at 420 K |
| It is the temperature of the cloud tops | Not shown. Warmer gas below adds to the lines |

## What would prove C1 wrong

- A mirror without an atmosphere that passes the strict rule.
- A dark-sky spectrum of Venus with a signal to noise above 200 and no lines at spacing 1.00.
- Odd-J lines as strong as even-J lines in new data.
