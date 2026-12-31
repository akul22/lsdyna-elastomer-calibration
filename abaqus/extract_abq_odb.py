"""Read the history output of an Abaqus/Explicit bumper job and write a CSV.

Runs under Abaqus Python (Python 2.7 in Abaqus 2021), so it uses only the
standard library and odbAccess. Columns: time (s), impactor U3 (mm), V3 (mm/s),
A3 (mm/s^2), summed base reaction RF3 (N, quarter model), and the energies
ALLIE, ALLKE, ALLAE, ALLFD, ALLVD, ALLSE, ETOTAL (mJ, quarter model).

Usage, in the abaqus folder (plain Command Prompt):
    abaqus python extract_abq_odb.py abq_baseline
"""
from __future__ import print_function

import sys

from odbAccess import openOdb

RP = 999999
ENERGIES = ["ALLIE", "ALLKE", "ALLAE", "ALLFD", "ALLVD", "ALLSE", "ETOTAL"]


def series(region, name):
    return [(t, v) for t, v in region.historyOutputs[name].data]


def main():
    job = sys.argv[1] if len(sys.argv) > 1 else "abq_baseline"
    odb = openOdb(job + ".odb", readOnly=True)
    step = odb.steps[odb.steps.keys()[-1]]
    rp, rf, energy = None, {}, None
    for name, reg in step.historyRegions.items():
        outs = reg.historyOutputs.keys()
        if "U3" in outs and name.endswith("." + str(RP)):
            rp = reg
        elif "RF3" in outs:
            for t, v in series(reg, "RF3"):
                rf[t] = rf.get(t, 0.0) + v
        elif "ALLIE" in outs:
            energy = reg
    if rp is None or energy is None:
        sys.exit("Could not find the impactor reference node or the energy output in " + job + ".odb")
    u3, v3, a3 = series(rp, "U3"), series(rp, "V3"), series(rp, "A3")
    en = dict((k, dict(series(energy, k))) for k in ENERGIES if k in energy.historyOutputs.keys())
    out = open(job + "_history.csv", "w")
    out.write("time,U3,V3,A3,RF3_base," + ",".join(k for k in ENERGIES if k in en) + "\n")
    for (t, u), (_, v), (_, a) in zip(u3, v3, a3):
        row = [t, u, v, a, rf.get(t, float("nan"))] + [en[k].get(t, float("nan")) for k in ENERGIES if k in en]
        out.write(",".join("%.8e" % x for x in row) + "\n")
    out.close()
    odb.close()
    print("Wrote %s_history.csv (%d time points)" % (job, len(u3)))


if __name__ == "__main__":
    main()
