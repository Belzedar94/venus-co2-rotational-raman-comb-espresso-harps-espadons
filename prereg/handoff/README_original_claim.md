# Sunlight reflected by Venus carries the rotational Raman comb of its own CO2

Proposed label: `S · E1 · [PHYS]`, rising to E2 after an adversarial audit by someone other than the author of this run. Abiotic. This is not a biosignature.

## Claim, exactly
Solar absorption lines in visible sunlight reflected by Venus are 4 to 7 percent shallower than in sunlight reflected by Vesta. The missing depth is light moved in energy by spinning CO2 molecules. The line spacing (8B = 3.12 cm-1), the absence of odd levels, the loss to gain asymmetry and the implied gas temperature all match CO2 near the Venus cloud tops. A smooth remainder follows, in size, colour and phase angle, what an untuned light-scattering model gives for sunlight that crossed the clouds, scattered in the dense air below and came back.

## Evidence
| Test | Result |
|---|---|
| ESPRESSO, 16 unseen exposures x 2 fibres, spacing scan | minimum at 1.00 times CO2 in 32 of 32 |
| Even levels against odd levels (odd are forbidden) | even wins by 75 to 171 in chi2, 32 of 32 |
| Mirrors (Vesta, Ceres, Ganymede) | 0 of 11 show it, comb at most 0.23 percent |
| Template-free recovery of the line spectrum | 27 of 28 and 28 of 28 predicted lines stand above their gaps, mirror 13 of 28 |
| Period on each side separately | 3.11 to 3.12 cm-1 (CO2 3.122) |
| Rotational temperature, 4000 to 4500 A | 219 +/- 14 K and 211 +/- 14 K (statistical only) |
| Light left in saturated terrestrial O2 lines | 0.16 to 0.24 percent, so not stray light in the spectrograph |
| ESPaDOnS, corrected frozen test, 2009 to 2016 | 16 of 18 at 1.00, 17 of 18 prefer even levels, six campaigns |
| Clean-folder replay | identical numbers, 32 of 32 |

Smooth remainder against phase angle (ESPaDOnS): 1.0 percent at 127 deg, 3.7 at 113, 6.7 at 69 to 76, 7.3 to 7.4 at 49 to 54. Model without deep absorber, 450 to 615 nm: 1.1 to 2.1 at 127, 4.2 to 6.8 at 50. Model with black air below the clouds: 0.2 to 0.5 and 0.6 to 1.6, too small by a factor of about 3 to 10.

## What went wrong on the way
- The first ESPaDOnS test failed as frozen (2 of 18). Those spectra were taken in daytime and contain 6 to 47 percent blue sky. The corrected test was frozen again and run on new files.
- The first look at ESPRESSO used the standard products, which subtract a second fibre that also sits on Venus. They are unusable for this purpose. Use columns `FLUX_EL` of the ES_SFLA and ES_SFLB files.
- The comb fades from blue to red by a median factor 1.61 against an expected 2.1. 28 of 32 spectra are inside the frozen range 1.5 to 3.5 and four are just below.
- The model was run after the smooth remainder had been seen. Its inputs are textbook values and were not adjusted, but it is a comparison and not a blind prediction. The absorption inputs were set from memory of the published brightness of Venus and need references.

## Priority (Gate V0): OPEN, must be closed before any public wording
- Theory of the effect: Brinkmann 1968, ApJ 154, 1087. Kattawar, Young and Humphreys 1981, ApJ 243, 1049.
- **Cochran 1981, Adv. Space Res. 1, 143, doi 10.1016/0273-1177(81)90228-3** applied a cross-correlation search for Raman lines to visible spectra of Venus, Jupiter, Saturn and Uranus. The abstract does not give the Venus result and the paper is paywalled. If it reports CO2 on Venus, this work is a line-resolved confirmation and not a first detection.
- Oklopcic, Hirata and Heng 2016 (arXiv 1605.07185) list Raman detections for the gas planets only.
- Crossref, arXiv, NTRS and web searches on 23 Dec 2026: no published detection found. OpenAlex was over its limit and was not searched.
- Do not write "first detection" until Cochran 1981 has been read.

## Data
- ESPRESSO, ESO programme 1102.C-0744(C), 2 and 3 Sep 2018. Product and file IDs in `results/links.csv`. Mirrors: ADP.2021-04-13T13:26:21.364, ADP.2021-04-14T14:24:19.871, ADP.2021-04-14T14:24:19.877 (Vesta, same mode).
- ESPaDOnS, CFHT, from CADC. Venus file numbers are the keys of `results/conf_cfht.json` and `results/r6b.json`. Vesta: 1314918i, 1314919i, 1315224i, 1315225i, 1315901i, 1315902i, 1315904i, 1315905i, 1611093i, 852653i, 852768i, 852769i.

## Reproduce
Run from a folder that holds the scripts in `sif/` and `lib.py` in `scam/`: `get.py`, `prep.py` (mirrors), `getall.py` (Venus fibres), `conf.py mirrors`, `conf.py venus`, `fine.py`, `temp.py`, `cfht.py`, `cfht2.py`, `r6b.py`, `mc.py`.

## What could knock it down
A mirror target showing the same comb. A Venus spectrum with high signal, dark sky and no comb. A demonstration that Earth's CO2 makes it (it does not: the mirrors were seen through the same air).
