# PFJ-FEA-GridPostProcessing

[![checks](https://github.com/carolinahaboba/PFJ-FEA-GridPostProcessing/actions/workflows/checks.yml/badge.svg)](https://github.com/carolinahaboba/PFJ-FEA-GridPostProcessing/actions/workflows/checks.yml)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-green)](LICENSE)
![version](https://img.shields.io/badge/version-0.1.0-blue)
![python](https://img.shields.io/badge/python-3.8%2B-blue)

**Grid-based post-processing of patient-specific patellofemoral finite element models.**

[PFJ-FEA](https://github.com/carolinahaboba/Patellofemoral-Joint-FEA) builds and runs
patient-specific Abaqus/Explicit models of the patellofemoral joint (squat, 0–90° of knee
flexion) and ends with generic CSV files of the contact results (`python -m pfj post`). This
repository turns those CSV files into analyses ready for statistics and figures:

* **3 × 3 contact grids** on the patella and on the femoral trochlea;
* **tables for statistics**: per frame, per grid cell and per 15° flexion band;
* **GIF** of the contact pressure through the squat;
* **15° window figures**: band-averaged cell pressures, centre of pressure and its path;
* **comparisons** between models of the same knee (e.g. automatic vs hand-built, or NoTTO vs
  TTO): differences, RMS differences, correlations and error tables.

Abaqus is not needed: everything runs on the CSV files.

**Contents:** [Requirements](#requirements) · [Install](#install-once) · [Use](#use) ·
[Outputs](#outputs) · [Validation](#validation-against-models-built-by-hand) ·
[Definitions](#definitions) · [Repository layout](#repository-layout) ·
[Related repositories](#related-repositories) · [Contact](#contact)

## Requirements

| | Version | Notes |
|---|---|---|
| Python | 3.8 or newer | any distribution (e.g. WinPython); not the Abaqus Python |
| Python packages | numpy, scipy, matplotlib, pillow | `python -m pip install -r requirements.txt` |
| PFJ-FEA | 1.0 or newer | only for the validation tools (`matchmanual`, `validation/validate_build.py`) |

All dependencies are open source. Tested on Windows; the code itself is platform independent.

## Install (once)

```
git clone https://github.com/carolinahaboba/PFJ-FEA-GridPostProcessing.git
cd PFJ-FEA-GridPostProcessing
python -m pip install -r requirements.txt
```

## Use

Run every command from the `PFJ-FEA-GridPostProcessing` folder. `"<patient folder path>"`
is the patient folder used with PFJ-FEA, in quotes.

| Command | What it does |
|---|---|
| `python -m pfjpost figures "<patient folder path>"` | tables, GIF and 15° window figures of one patient |
| `python -m pfjpost compare "<patient folder path>" --reference "<CSV folder>"` | one or more PFJ-FEA models against a reference model |
| `python -m pfjpost report "NoTTO=<CSV folder>" "TTO=<CSV folder>" --side R` | tables and figures from any folders of extraction CSVs |
| `python -m pfjpost matchmanual "<patient folder path>" --manual "<Job-####.inp>"` | validation: rebuild a patient with the choices of a hand-built model |
| `python -m pfjpost.jobdiff "<job A.inp>" "<job B.inp>"` | what differs between two Abaqus jobs of the same knee (positions, RPs, masses, MPFL, plane, steps, BCs, loads, materials) |
| `python -m pfjpost.cohort <step> "<cohort folder>"` | validation cohort: models B, C, D of every patient against the hand-built model A (steps `status`, `prepare`, `all`) |

`python -m pfjpost --help` lists every option.

### Figures and tables of one patient

After `python -m pfj post` in PFJ-FEA:
```
python -m pfjpost figures "<patient folder path>"
python -m pfjpost figures "<patient folder path>" --variants NoTTO,TTO --group Control
```
All variants of a patient share one colour scale.

### Compare models of the same knee

The reference is a folder of extraction CSVs. For a model built by hand, make it with PFJ-FEA:
`python -m pfj post "<patient folder path>" --odb "<hand-built .odb>"`.
```
python -m pfjpost compare "<patient folder path>" --reference "<CSV folder of the reference>" --variants NoTTO,HandMatch
python -m pfjpost compare "<patient folder path>" --reference "<CSV folder>" --add "Other=<another patient folder path>"
```

### Any folder of extraction CSVs

For models analysed before PFJ-FEA existed, or extracted elsewhere:
```
python -m pfjpost report "NoTTO=<CSV folder>" "TTO=<CSV folder>" --side R --patient P01
```

## Outputs

**`figures`** → `<patient folder path>\pfj_out\results\`:

| File | Content |
|---|---|
| `<patient>_<variant>_frames.gif` | contact pressure, frame by frame |
| `<patient>_<variant>_windows.png` | 15° window figure |
| `frames_….csv` | one row per frame and region (force, area, pressures, CoP, shares) |
| `cells_….csv` | one row per frame, region and grid cell |
| `bands_….csv` | one row per 15° band and region |
| `band_cells_….csv` | one row per 15° band, region and grid cell |
| `femur_grid_….csv` | trochlea grid of every femur facet |

**`compare`** → `<patient folder path>\pfj_out\compare\<models>\`:

| File | Content |
|---|---|
| curves and band bars (`.png`) | every metric against flexion, and per 15° band, for all models |
| `compare_<patient>.txt`, `compare_summary_….csv` | per metric: each model's difference, RMS difference and correlation r against the reference |
| `compare_errors_….csv` | per model and metric: error of the 0–90° mean; mean and maximum absolute error over the six 15° bands (and the worst band); mean and maximum difference over 0–90° degree by degree (and where the maximum is); RMS difference; r |
| `compare_differences_<patient>.png` | each model's difference from the reference at every degree of flexion |
| `compare_rom_….csv` | all curves and differences, degree by degree |

## Validation against models built by hand

How to check PFJ-FEA against a model of the same patient assembled by hand in Abaqus/CAE:
[docs/VALIDATION_HANDBUILT.md](docs/VALIDATION_HANDBUILT.md). For a whole cohort
(models A = hand-built, B = automatic with A's hand edits, C = automatic with the MRI points,
D = automatic without MRI points, for every patient, with cohort tables and Bland–Altman
plots), see its section
[A whole cohort at once](docs/VALIDATION_HANDBUILT.md#a-whole-cohort-at-once).

## Definitions

[docs/RESULTS_DEFINITIONS.md](docs/RESULTS_DEFINITIONS.md): contact metrics, 15° bands, the
patella grid and the trochlea grid (anterior femoral cartilage down to the top of the
intercondylar notch).

## Repository layout

```
pfjpost/              Python package
  __main__.py           command line (figures, compare, report, matchmanual)
  results.py            grids, per-frame / per-cell / per-band tables
  figures.py            GIF and 15-degree window figures
  compare.py            model comparisons and error tables
  match_manual.py       HandMatch variant from a hand-built Abaqus job
  jobdiff.py            differences between two Abaqus jobs of the same knee
  cohort.py             validation cohort: prepare, run, extract, compare, cohort summary
  handbuilt.py          finds the hand-built model's files; .inp from the .cae
  abaqus_cae_to_inp.py  Abaqus/CAE script used by handbuilt.py
  pfj_link.py           finds the PFJ-FEA package (validation tools only)
validation/
  validate_build.py     build check against a hand-built Abaqus job
docs/                 result definitions, validation procedure
```

## Related repositories

* [Patellofemoral-Joint-FEA](https://github.com/carolinahaboba/Patellofemoral-Joint-FEA)
  (PFJ-FEA): builds, runs and extracts the patient-specific models analysed here.
* [TKA-wear-simulation-FEA](https://github.com/carolinahaboba/TKA-wear-simulation-FEA):
  finite element wear simulation of total knee replacement inserts (ISO 14243-1).

## Citation

If you use this software, please cite it (see [CITATION.cff](CITATION.cff); GitHub shows a
"Cite this repository" button).

## Patient data

This repository contains code only. `.gitignore` blocks patient files (STL, point files,
models, results, images), so patient data stays on the lab computers.

## Licence

MIT, see [LICENSE](LICENSE).

## Contact

Questions or problems: please contact the author, Carolina Haboba
(carolina.haboba@hotmail.com), or open an issue on GitHub.
