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
