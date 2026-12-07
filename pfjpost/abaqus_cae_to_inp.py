# Abaqus/CAE script (Python 2/3, runs inside Abaqus):  writes the input file of a job of a .cae
#   abaqus cae noGUI=abaqus_cae_to_inp.py -- <model.cae> <job name>
# The .inp is written in the current folder; the result is logged in cae_to_inp.log.
# Abaqus may drop the "--", so the arguments are recognised by their form.
import sys

from abaqus import mdb, openMdb
from abaqusConstants import OFF

log = open("cae_to_inp.log", "w")
args = [a for a in sys.argv[1:] if a != "--"]
cae = [a for a in args if a.lower().endswith(".cae")]
cae = cae[-1] if cae else None
rest = [a for a in args if not a.lower().endswith(".cae") and not a.startswith("-")
        and not a.lower().endswith(".py")]
want = rest[-1] if rest else None
try:
    openMdb(pathName=cae)
    jobs = list(mdb.jobs.keys())
    log.write("cae %s\njobs %s\nmodels %s\n" % (cae, jobs, list(mdb.models.keys())))
    if want in jobs:
        name = want
    elif len(jobs) == 1:
        name = jobs[0]
    elif jobs:
        name = jobs[0]
        log.write("NOTE several jobs and none named %s: using %s\n" % (want, name))
    else:
        model = list(mdb.models.keys())[-1]
        name = want or "Job-handbuilt"
        mdb.Job(name=name, model=model)
        log.write("NOTE no job in the .cae: new job %s for model %s\n" % (name, model))
    mdb.jobs[name].writeInput(consistencyChecking=OFF)
    log.write("WROTE %s.inp\n" % name)
except Exception as e:
    log.write("ERROR %s\n" % e)
log.close()
