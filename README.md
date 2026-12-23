# Venus: rotational Raman lines of CO2 in reflected sunlight

Start with `report.md`. Prior work is in `GATE_V0_REPORT.md`, our own attacks on the claims are in `RED_TEAM_AUDIT.md`, and the claims with their numbers are in `VERDICT.json`.

```
python verify.py --fast      seconds
python verify.py             recomputes everything, about 20 minutes with 4 processes
```

Needs Python 3, numpy and scipy. No network.

| Folder | Content |
|---|---|
| `inputs/` | normalised spectra, HARPS calibration, hashes of the raw files |
| `prereg/` | rules, code and file lists frozen before the data were opened; `handoff/` holds the earlier run |
| `code/` | the analysis; `reduce_*.py` shows how the inputs were made from raw files |
| `results/` | everything the code writes |
| `figures/` | five figures, drawn by `code/make_figures.py` (needs matplotlib) |
| `tests/` | physics tests and tamper tests |

`prereg/handoff/README_original_claim.md` is the first version of the claim. Some of its statements have been corrected since; `report.md` is the valid one.

Spectra: ESO Science Archive (programmes 1102.C-0744, 083.D-1000, 086.D-0240, 087.D-0771) and the CFHT archive at CADC.
