# Line scan on unseen ESPaDOnS spectra: rule frozen before the download

Written 2026-12-23T09:21:21Z. Hashes in PREREG_LINES.sha256. The list of spectra is fresh_list.json.

## Why a second test
The frozen spacing scan (first used on ESPRESSO, then on HARPS) has no term for the smooth glow under the Raman lines. That glow can pull the best spacing away from 1.00.
After the HARPS result we wrote a stricter scan: three smooth terms (blurred Stokes side, blurred anti-Stokes side, flat) are free at every trial spacing, so only separate lines can choose a spacing.
It was designed on data already seen (32 ESPRESSO, 53 HARPS and 42 ESPaDOnS spectra). This file fixes its rule for data nobody here has opened.

## Data
40 ESPaDOnS "star only" spectra of Venus from the CFHT archive, chosen by position in time order only:
16 at equal steps through the 99 spectra of August 2025 (a campaign never opened in this project) and 4 more (at 15, 35, 65, 85 percent of the list) from each of the six older campaigns.
Mirror: the same Vesta spectra as before. Reduction code unchanged (reduce_espadons.py).

## Rule
Usable: fitted sky share below 25 percent and S/N of at least 150 (same as before).
A spectrum passes when its best spacing is within 0.003 of the CO2 value, the gain in chi squared over "no lines" is at least 20, and this gain is at least twice that of the best other peak (more than 0.035 away).

- L1: at least 90 percent of the usable spectra pass. The 2025 campaign alone must also reach 90 percent, if 8 or more of its spectra are usable.
- L2: the odd-J comb, fitted next to the even-J comb, is within 3 sigma of zero in at least 90 percent of the usable spectra, and its median absolute size is at most 0.25 percent.
- L3: no Vesta spectrum (S/N of at least 150, against the other Vesta spectra) passes.
- L4: median strength of the even-J comb per campaign, corrected for the sky share, over the untuned model value at that phase angle lies between 0.7 and 1.4 in all campaigns but at most one.

Whatever comes out is reported, with failures first.
