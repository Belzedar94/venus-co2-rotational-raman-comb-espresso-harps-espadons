# Rotational Raman Lines of CO2 in Sunlight Reflected by Venus Across VLT/ESPRESSO, ESO/HARPS, and CFHT/ESPaDOnS (v1.0.0)

**Author:** David Jimenez Alba (`@noemascope`, ORCID: `0009-0007-2264-3540`)  
**Credit & Priority:**
- **Physical prediction:** Brinkmann (1968, ApJ 154, 1087); rotational Raman theory by Kattawar, Young & Humphreys (1981, ApJ 243, 1049) and Oklopcic, Hirata & Heng (2016, 2017 `arXiv:1708.04243`).
- **Modern archival puzzle:** Jan Spacek (The Primordial Scoop, 25 Sep 2026 / revised 10 Dec 2026, `doi:10.52400/FJYU2128`), who highlighted apparent solar line filling in archival ESPRESSO, ESPaDOnS, UVES, and HST/STIS Venus spectra and asked whether it arises from Raman scattering, fluorescence, or instrumental effects.
- **Unresolved historical priority note (`Cochran 1981`):** Cochran (1981, Adv. Space Res. 1, 143, `doi:10.1016/0273-1177(81)90228-3`, NTRS 19810051843) applied a cross-correlation search to visible spectra of Venus, Jupiter, Saturn, and Uranus, but the paper is paywalled and its Venus outcome is not stated in the abstract or accessible citing literature. Accordingly, **we do not claim a first detection**; class `S` remains conditional on inspecting Cochran (1981) in a library.

**Calibrated Classification (`DISCOVERY_CLASSIFICATION_SCALE.md` v1.0; independently audited & certified by `GPT-6.3 Astra max` R1, `VERDICT: ASTRA_CERTIFIED_P2_EUREKA`):**
- **C1 - Resolved Even-J CO2 Rotational Raman Comb (`A · E2 · [PHYS]`, conditional `S · E2 · [PHYS]` pending Cochran 1981):** Across three independent high-resolution spectrographs, **`140/140`** usable archival Venus spectra (`32/32` VLT/ESPRESSO `1102.C-0744(C)`, `53/53` ESO 3.6 m/HARPS, `33/33` previously examined + `22/22` reserved CFHT/ESPaDOnS) exhibit the even-`J` rotational Raman ladder of symmetric `12C16O2` (`B = 0.3903 +/- 0.0002 cm-1` across 5 groups vs lab `0.39022 cm-1`, spacing `8B = 3.122 cm-1`; odd-`J` forbidden median `-0.08%` to `-0.03%` vs even-`J` `+2.4%` to `+3.6%`), compared with **`0/37`** solar-mirror controls (`0/11` ESPRESSO Vesta/Ceres/Ganymede, `0/16` HARPS Moon, `0/10` ESPaDOnS Vesta across 16 instrument-day groups). A template-free shift-kernel inversion recovers `28/28` (ESPRESSO fibres A & B) and `27-28/28` (HARPS stacks) Stokes and anti-Stokes transitions (`10-18/28` in mirrors). A second independent harmonic estimator (`code/second_method.py`) recovers the CO2 period within `1%` in `139/140` Venus spectra vs `0/37` mirrors, and Astra R1's independent third spline-resampling estimator recovered positive projection in `24/24` blue windows across all 7 ESPRESSO+HARPS stacks vs `0/11` mirrors.
- **C2 - Radiative-Transfer Line Strength (`B · E1 · [PHYS]`):** Broad scale (`0.80-1.08` on ESPRESSO and ESPaDOnS; `0.82-1.36` on HARPS across `49-127 deg` phase) agrees with an untuned scalar Monte Carlo model using published Haus et al. (2016) clouds (`70.4 km` cloud top, chosen after rejecting a `66 km` layout).
- **C3 - Smooth Residual Filling & Sub-Cloud Scattering (`B · E1 · [PHYS]`):** Total solar line filling (`5.8-8.3%` in ESPRESSO+HARPS stacks) exceeds the resolved sharp comb; sub-cloud multiple scattering below `47.5 km` can supply roughly half or more of the remaining filling in the nominal model, but a coloured continuum glow remains competitive (fluorescence is neither detected nor excluded).
- **C4 - CO2 Vibrational Fermi Dyad `1285 / 1388 cm-1` (`B · E1 · [NULL]`):** Not detected; nominal one-sided 95% upper limit `0.043%` (`428 ppm`, ~`3.3x` expected sharp strength `0.013%`).
- **C5 - Rotational Temperature (`B · E1 · [PHYS]`):** Baseline median `241 +/- 37 K` across 5 ESPRESSO+HARPS groups (`40/45` analysis-choice optima = `88.9%` lie in `194-371 K`, hybrid bootstrap range `194-371 K`), compatible with gas at a few hundred kelvin without isolating a single thermodynamic cloud layer.

**Complete Offline Archive (Zenodo Permanent DOI):** [10.5281/zenodo.25566052](https://doi.org/10.5281/zenodo.25566052)

## Independent Audit Receipts & Disclosures (`GPT-6.3 Astra max` R1, `ASTRA_AUDIT_R1.md`)
- Verified `110/110` `manifest.sha256` digests, `14/14` physics tests, `15/15` computational outputs byte-identical in a fresh clean-tree replay, and `5/5` PNG figures reproduced byte-for-byte.
- Editorial qualifications from `ASTRA_AUDIT_R1.md` adopted directly in the public summary: (1) no unconditional `< 10%` survey false-pass bound is claimed from the `0/37` controls because exposures share nights and references (`16` instrument-day groups); (2) HARPS Venus frames use `HARPSpol LINPOL` at airmass `1.65-2.49` vs Moon `CIRPOL` at airmass `1.03`; (3) one live ESO download retry for `HARPS.2009-06-02T10:02:40.056.Z` differed in raw compressed byte length and removing that exposure leaves `51/51` remaining HARPS spectra passing cleanly; and (4) the `194-371 K` interval is a hybrid resampling sensitivity range (`40/45` optima inside), not a frequentist thermodynamic layer bound.

## Quick Offline Reproduction
```bash
python -B verify.py --workers 4
python -B -m unittest tests.test_physics tests.test_tamper
```
