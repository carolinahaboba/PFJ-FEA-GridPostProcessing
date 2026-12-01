# PFJ-FEA-RushPostProcessing

Post-processing of patellofemoral finite element models built and run with
[PFJ-FEA](https://github.com/carolinahaboba/PFJ-FEA).

PFJ-FEA ends with generic CSV files of the contact results (`python -m pfj post`). This
repository turns them into the analyses used at Rush:

* **3 × 3 contact grids** on the patella and on the femoral trochlea;
* **tables for statistics** (per frame, per grid cell, per 15° flexion band);
* **GIF** of the contact pressure through the squat;
* **15° window figures** (band-averaged cell pressures, centre of pressure and its path);
* **comparisons** between models of the same knee (e.g. automatic vs built by hand, or
  NoTTO vs TTO), with differences, RMS differences and correlations.

New analyses and graphs will be added here.

## Install (once)

```
git clone https://github.com/carolinahaboba/PFJ-FEA-RushPostProcessing.git
cd PFJ-FEA-RushPostProcessing
python -m pip install -r requirements.txt
```
Python ≥ 3.8. Abaqus is not needed.

## Use

Run from the `PFJ-FEA-RushPostProcessing` folder. Every time you see
`"<patient folder path>"`, type the path of the patient folder used with PFJ-FEA, in quotes.

**Figures and tables of one patient** (after `python -m pfj post` in PFJ-FEA):
```
python -m pfjpost figures "<patient folder path>"
python -m pfjpost figures "<patient folder path>" --variants NoTTO,TTO --group Control
```
→ `<patient folder path>\pfj_out\results\`:

| File | Content |
|---|---|
| `<patient>_<variant>_frames.gif` | contact pressure, frame by frame |
| `<patient>_<variant>_windows.png` | 15° window figure |
| `frames_….csv` | one row per frame and region (force, area, pressures, CoP, shares) |
| `cells_….csv` | one row per frame, region and grid cell |
| `bands_….csv` | one row per 15° band and region |
| `band_cells_….csv` | one row per 15° band, region and grid cell |
| `femur_grid_….csv` | trochlea grid of every femur facet |

All variants of a patient share one colour scale.

**Compare models of the same knee.** The reference is a folder of extraction CSVs. For a
model built by hand, make it with PFJ-FEA:
`python -m pfj post "<patient folder path>" --odb "<hand-built .odb>"`.
```
python -m pfjpost compare "<patient folder path>" --reference "<CSV folder of the reference>" --variants NoTTO,HandMatch
python -m pfjpost compare "<patient folder path>" --reference "<CSV folder>" --add "Other=<another patient folder path>"
```
→ `pfj_out\compare\<models>\`: curves vs flexion and 15° band bars of all models, and
`compare_<patient>.txt` / `compare_summary_….csv` with, for every metric, each model's
difference, RMS difference and correlation r against the reference, and
`compare_errors_….csv` with each model's errors: error of the 0–90° mean, mean and maximum
absolute error over the six 15° bands (and the worst band), mean and maximum difference over
0–90° degree by degree (and where the maximum is), RMS difference, r.
`compare_differences_<patient>.png` shows each model's difference from the reference at every
degree of flexion, and `compare_rom_….csv` has all curves and differences degree by degree.

**Any folder of extraction CSVs** (e.g. models analysed before PFJ-FEA existed):
```
python -m pfjpost report "NoTTO=<CSV folder>" "TTO=<CSV folder>" --side R --patient P01
```

## Validation against models built by hand

See [docs/VALIDATION_HANDBUILT.md](docs/VALIDATION_HANDBUILT.md).

## Definitions

See [docs/RESULTS_DEFINITIONS.md](docs/RESULTS_DEFINITIONS.md): contact metrics, 15° bands,
the patella grid and the trochlea grid (anterior femoral cartilage down to the top of the
intercondylar notch).

## Patient data

This repository contains code only. `.gitignore` blocks patient files (STL, point files,
models, results, images); patient data stays on the lab computers.

## Contact

Questions or problems: please contact the author, Carolina Haboba
(carolina.haboba@hotmail.com), or open an issue on GitHub.
