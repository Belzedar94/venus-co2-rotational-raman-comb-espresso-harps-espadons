# HARPS replication: rule frozen before any HARPS Venus frame was downloaded

Written 2026-12-23T08:42:25Z. Hashes of the code and of the calibration files are in PREREG_HARPS.sha256.

## Data
- Test frames: all 44 raw science frames with target Venus in the ESO archive for HARPS in polarimetric mode (both fibres on the planet):
  22 frames of 2009-06-02 (083.D-1000(A), phase angle 92.6 deg) and 22 frames of 2011-02-07 (086.D-0240(A), phase angle 74.1 deg). That gives 88 spectra.
- Mirror: 9 Moon frames of 2011-05-20 (087.D-0771(A), same mode), same fibre as the test spectrum.
- What we know about the Venus frames: only the archive listing (time, exposure, mode). No reduced product exists in the archive.
- Order positions, wavelength corrections and order brightness profiles come from the Moon frames and the ESPRESSO Vesta spectrum only.

## Usable
- Peak below 60000 counts (raw, 99.9 percentile of a chip) and harness S/N above 20 to enter a stack.
- Single spectra are scored when S/N is at least 130. Injection of the predicted signal in Moon frames gave the exact spacing in 7 of 8 cases at S/N 136 to 184, but only 1 of 8 at S/N 100.

## Rule
A spectrum passes when the spacing scan (0.86 to 1.14 of the CO2 value, step 0.02) has its minimum exactly at 1.00 and the even-J comb beats each of three rivals by more than 25 in chi squared:
the smooth envelope (2 cm-1 blur), the odd-J-only comb, and the all-J comb. Same fit, windows, masks and template temperature (240 K) as in the ESPRESSO test.

- P1 (main): the 4 stacks (2 nights x 2 fibres) all pass. Fewer than 4 of 4 is a failure of the replication as a whole and will be reported so.
- P2: of the usable single spectra, at least 80 percent have the minimum at exactly 1.00 and at least 90 percent beat all three rivals by more than 25.
- P3: none of the 18 Moon spectra passes against a reference made of the other Moon frames.
- P4 (strength, from the untuned model with the published cloud profile): resolved comb S + A is 2.69 percent at 93 deg and 3.17 percent at 72 deg. Each night's mean must lie between 0.6 and 1.5 times this value.
- No threshold, mask or window may change after the first Venus frame is opened. Any later analysis will be labelled as later.

## Known limits
- The model cloud layout was changed once after seeing the ESPRESSO result (first layout: cloud top near 65 km; now the published profile with top at 70.4 km). P4 is a forward test for HARPS, but it is not blind to the ESPRESSO strength.
- The last frames of 2009-06-02 were taken close to sunrise. A small share of sky light is possible there; it is not in the fit.
- The HARPS chip gap (5260 to 5339 A) is masked.
