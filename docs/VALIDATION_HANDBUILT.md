# Validation against a model built by hand

To check PFJ-FEA against a model of the same patient assembled by hand in Abaqus/CAE.

Needs [PFJ-FEA](https://github.com/carolinahaboba/Patellofemoral-Joint-FEA) cloned next to this
repository, in a folder named `PFJ-FEA` or `Patellofemoral-Joint-FEA` (e.g.
`C:\AbaqusTemp\PFJ-FEA` and `C:\AbaqusTemp\PFJ-FEA-GridPostProcessing`), or its folder given
in the environment variable `PFJ_FEA`.

**1. Rebuild the patient with the hand-built model's choices, and extract the hand-built
model's results:**
```
cd C:\AbaqusTemp\PFJ-FEA-GridPostProcessing
python -m pfjpost matchmanual "<patient folder path>" --manual "<hand-built Job-####.inp>"
cd C:\AbaqusTemp\PFJ-FEA
python -m pfj all "<patient folder path>" --variants HandMatch
python -m pfj post "<patient folder path>" --odb "<hand-built Job-####.odb>"
```
* `matchmanual` reads the hand-built job and creates the variant `HandMatch` in the
  patient's `pfj_case.yaml`. It uses the hand-built model's tendon and VI nodes, patella
  position, femur axes, tibial plane and MPFL nodes. It prints what was adjusted by hand
  (e.g. "VI: instance moved in CAE: translation [-5, 0, 2]") and checks that the femur and
  patella meshes are the same.
* `post --odb` extracts the hand-built model into
  `<patient folder>\pfj_out\extracted\<odb name>\OUT\` (the `.odb` is only read).

**2. Compare the models**, with the hand-built one as the
reference:
```
cd C:\AbaqusTemp\PFJ-FEA-GridPostProcessing
python -m pfjpost compare "<patient folder path>" --reference "<patient folder path>\pfj_out\extracted\<odb name>\OUT" --variants NoTTO,HandMatch
```
→ `<patient folder>\pfj_out\compare\Auto_HandMatch\`: curves and 15° band bars of all models,
and `compare_<patient>.txt` with, for every metric, each model's difference, RMS difference
and correlation r against the hand-built model.

* **HandMatch vs hand-built** shows the error of the pipeline itself (same inputs).
* **Auto (NoTTO) vs hand-built** shows the effect of the choices made by hand.

A model from another patient folder (e.g. a copy built with other landmark points) is added
with `--add "Name=<other patient folder path>"`.

**Check of the build itself** (tendon/VI nodes, reference points, masses, femur axes against
the hand-built job):
```
python validation/validate_build.py "<patient folder path>" "<hand-built Job-####.inp>"
```

## A whole cohort at once

For several patients, `pfjpost.cohort` builds, runs and compares four models of every
patient:

| Model | What it is | Its difference from A shows |
|---|---|---|
| **A** | the hand-built model (Abaqus/CAE) | (the reference) |
| **B** | PFJ-FEA with the MRI points and every hand-made choice of A: tendon and quadriceps membrane as moved in A, patella position, femur axes, tibial plane, MPFL nodes | the error of the pipeline itself (same inputs) |
| **C** | PFJ-FEA with the MRI points, no further edits | the effect of the hand edits (and C vs B shows it directly) |
| **D** | PFJ-FEA without the MRI points: landmarks proposed on the segmentations | the effect of also leaving out the MRI points |

**Folders.** One cohort folder, one folder per patient (named as the patient ID), and in it
the folders `A`, `B`, `C`, `D`:
```
<cohort folder>\
  138904641170\
    A\   5 STLs, point folders, the hand-built job: one .odb + its .inp and/or the .cae
    B\   5 STLs, point folders (INFPAT, RF, SUPPAT, TIBTUB, VL, VM)
    C\   5 STLs, point folders
    D\   5 STLs (point folders not needed)
  0387950be170\
  ...
```
* Only one `.odb` in each `A` folder. If A has no `.inp`, it is written from the `.cae`.
* The knee side comes from a `.txt` file in the cohort folder that lists the patients with
  `(L)` / `(R)` (e.g. `validation.txt`), else from the STL names (`..._FEMB_L.stl`), else
  from the VM/VL points. If these disagree, or none tells, `prepare` asks at the start. It is
  saved in A, B, C and D.
* STL names: `_FEM-B`, `_FEMB`, `_FEM_B`, with or without `_L` / `_R`, mixed styles allowed.
* B uses the femur and patella meshes of A's own job (`mesh: from_inp` in B's
  `pfj_case.yaml`): A and B have the same mesh and the same articular contact surfaces
  (A's `CARTILAGEART` faces), so B vs A tests only the automatic set-up. The A-vs-B job
  check also compares those faces and the contact definitions.
  B also copies A's run settings: reference points, masses and rotary inertias of femur and
  patella, mass scaling of each step, tibia load (value and step), connector loads (value
  and amplitude), amplitudes that the template does not have, and the friction of each
  contact property.
  C and D share one Sculpt mesh (made once in C, copied to D).
* `--models B` limits `prepare`, `run`, `extract` and `compare` to some models (e.g. only
  B against A). A B built before this change is rebuilt by `prepare` with A's meshes.
* Each of B, C, D is a normal PFJ-FEA patient folder: its `pfj_case.yaml` holds what makes it
  B (A's choices, written by `prepare`) or D (`points_source: proposal`). Results are in its
  `pfj_out\NoTTO\`.

**Commands** (in the PFJ-FEA-GridPostProcessing folder):
```
python -m pfjpost.cohort status  "<cohort folder>"
python -m pfjpost.cohort prepare "<cohort folder>"
    -> open <cohort folder>\cohort_out\qc_overview.html and check every model
python -m pfjpost.cohort all     "<cohort folder>" --cpus 18
```
* `status`: a table of patients x steps (done / not yet / failed). Use it at any time.
* `prepare`: knee sides, meshes, hand-built `.inp`, B's settings from A (report in
  `B\pfj_out\B_from_A.txt`), D's settings, and the build of B, C and D. Ends with
  `qc_overview.html`: the QC images of B, C and D side by side for every patient, with the
  warnings. No Abaqus run yet.
* After building B, `prepare` also compares the two job files of A and B
  (`B\pfj_out\A_vs_B_jobs.txt`): positions of all parts, reference points, masses, MPFL,
  plane, contact surfaces and definitions, steps, amplitudes, boundary conditions, loads
  and materials. Lines with `!!` are
  differences. The same comparison for any two jobs:
  `python -m pfjpost.jobdiff "<job A.inp>" "<job B.inp>"`.
* `all` = `run` + `extract` + `compare`, which can also be started one at a time:
  * `run` runs B, C and D where not finished, one after the other, unattended. A job that
    fails is logged and the run goes on. After a fix (see PFJ-FEA TROUBLESHOOTING),
    `run --retry-failed` runs it again.
  * `extract` writes the CSVs of B, C, D and of the hand-built `.odb` in A.
  * `compare` compares, for each patient: B, C, D against A (`<patient>\compare_ABCD\vs_A\`);
    C, D against B (`vs_B\`); D against C (`vs_C\`). All with the same femur axes (those of
    B = those of A). Then it makes the cohort tables and figures.

Every step skips what is already done, so it can simply be started again after a crash, a
fix or a new patient. `--patients 138904641170 0387950be170` limits a step to some patients.
To leave a patient out, add its folder name to `<cohort folder>\cohort_exclude.txt` (one per
line, `# reason` allowed).

**Results** in `<cohort folder>\cohort_out\`:

| File | Content |
|---|---|
| `cohort_summary.txt` | readable: median [min, max] across patients for every comparison (B, C, D vs A; C, D vs B; D vs C) and the main metrics |
| `cohort_summary.csv` | every comparison x region x metric: median, quartiles, min, max and worst patient of the error of the 0–90° mean, of the mean and maximum error over 0–90°, of the band error, and of r |
| `cohort_errors_all.csv` | all per-patient error rows together (column `pair`, e.g. `D vs C`) |
| `cohort_errors_vs_A.png`, `cohort_errors_between_auto.png` | error of the 0–90° mean per comparison, one dot per patient (box = quartiles) |
| `cohort_bland_altman_vs_A.png`, `cohort_bland_altman_between_auto.png` | Bland–Altman plots (bias, ±1.96 SD) of patella area, mean pressure and force |
| `qc_overview.html` | QC images of B, C and D (from `prepare`) |
| `cohort_log.csv` | every action with date, result and notes |
| `patient_key.csv` | the anonymous labels P01, P02 … used in tables and figures, and the patient folders they stand for. **Keep it private.** |
