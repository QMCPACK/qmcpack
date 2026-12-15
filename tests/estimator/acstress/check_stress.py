#! /usr/bin/env python3

# Integration check for the ACStress (zero-variance zero-bias stress) estimator.
#
# The same strained diamond system is run for a few VMC blocks with a fixed seed, once with
# driver_version=legacy and once with driver_version=batch.  Complex builds use the twisted 20 Ry plane-wave
# orbitals of tests/solids/diamondC_1x1x1_pp_strained_cplx, real builds the Gamma point ones of
# tests/solids/diamondC_1x1x1_pp_strained_gamma, so each build type has its own reference tables.
# The final block of vmc.s000.scalar.dat is compared with reference values generated from these inputs.
# In complex builds the two drivers currently follow the same trajectory for these inputs (same seed, one walker per
# thread) and give the same values; in real builds they do not.  Each driver therefore keeps its own reference table.
# The ACStress estimator itself is checked against QMCHamiltonian::evaluateStrainDerivsFast in the unit tests
# "ACStress estimator columns" and "ACStress clones evaluate their own walker".
#
# Usage: check_stress.py <legacy|batch> <complex|real> [scalar_file]

import math
import sys

reference_vals = {
    "complex": {
        "legacy": {
            "LocalEnergy": -11.009800458,
            "ACStress_hf_0_0": 1.7605216561,
            "ACStress_pulay_0_0": 0.0,
            "ACStress_Ewfgrad_0_0": -3.9921790375,
            "ACStress_wfgrad_0_0": 0.36558474056,
            "ACStress_hf_1_1": 2.1337653848,
            "ACStress_pulay_1_1": 0.0,
            "ACStress_Ewfgrad_1_1": -1.4495773745,
            "ACStress_wfgrad_1_1": 0.16451065427,
            "ACStress_hf_2_2": 0.46415583177,
            "ACStress_pulay_2_2": 0.0,
            "ACStress_Ewfgrad_2_2": -2.0099693261,
            "ACStress_wfgrad_2_2": 0.1834251427,
            "ACStress_hf_0_1": 1.8746311045,
            "ACStress_pulay_0_1": 0.0,
            "ACStress_Ewfgrad_0_1": 0.29949284302,
            "ACStress_wfgrad_0_1": -0.034587268706,
            "ACStress_hf_0_2": -0.12146861273,
            "ACStress_pulay_0_2": 0.0,
            "ACStress_Ewfgrad_0_2": 0.81441297913,
            "ACStress_wfgrad_0_2": -0.068343569513,
            "ACStress_hf_1_2": 0.53731625618,
            "ACStress_pulay_1_2": 0.0,
            "ACStress_Ewfgrad_1_2": -0.17812618386,
            "ACStress_wfgrad_1_2": 0.00037745049229,
        },
        "batch": {
            "LocalEnergy": -11.009800458,
            "ACStress_hf_0_0": 1.7605216561,
            "ACStress_pulay_0_0": 0.0,
            "ACStress_Ewfgrad_0_0": -3.9921790375,
            "ACStress_wfgrad_0_0": 0.36558474056,
            "ACStress_hf_1_1": 2.1337653848,
            "ACStress_pulay_1_1": 0.0,
            "ACStress_Ewfgrad_1_1": -1.4495773745,
            "ACStress_wfgrad_1_1": 0.16451065427,
            "ACStress_hf_2_2": 0.46415583177,
            "ACStress_pulay_2_2": 0.0,
            "ACStress_Ewfgrad_2_2": -2.0099693261,
            "ACStress_wfgrad_2_2": 0.1834251427,
            "ACStress_hf_0_1": 1.8746311045,
            "ACStress_pulay_0_1": 0.0,
            "ACStress_Ewfgrad_0_1": 0.29949284302,
            "ACStress_wfgrad_0_1": -0.034587268706,
            "ACStress_hf_0_2": -0.12146861273,
            "ACStress_pulay_0_2": 0.0,
            "ACStress_Ewfgrad_0_2": 0.81441297913,
            "ACStress_wfgrad_0_2": -0.068343569513,
            "ACStress_hf_1_2": 0.53731625618,
            "ACStress_pulay_1_2": 0.0,
            "ACStress_Ewfgrad_1_2": -0.17812618386,
            "ACStress_wfgrad_1_2": 0.00037745049229,
        },
    },
    "real": {
        "legacy": {
            "LocalEnergy": -7.8519972147,
            "ACStress_hf_0_0": -1.0958109374,
            "ACStress_pulay_0_0": 0.0,
            "ACStress_Ewfgrad_0_0": -2.786226561,
            "ACStress_wfgrad_0_0": 0.33770381178,
            "ACStress_hf_1_1": -2.2240496418,
            "ACStress_pulay_1_1": 0.0,
            "ACStress_Ewfgrad_1_1": -1.8096839961,
            "ACStress_wfgrad_1_1": 0.25394125388,
            "ACStress_hf_2_2": -2.5698527503,
            "ACStress_pulay_2_2": 0.0,
            "ACStress_Ewfgrad_2_2": -1.5167737818,
            "ACStress_wfgrad_2_2": 0.19231531261,
            "ACStress_hf_0_1": 2.9824746007,
            "ACStress_pulay_0_1": 0.0,
            "ACStress_Ewfgrad_0_1": 0.44996366109,
            "ACStress_wfgrad_0_1": -0.024903144298,
            "ACStress_hf_0_2": -3.843208695,
            "ACStress_pulay_0_2": 0.0,
            "ACStress_Ewfgrad_0_2": -0.86634675919,
            "ACStress_wfgrad_0_2": 0.12078425297,
            "ACStress_hf_1_2": -1.1428696458,
            "ACStress_pulay_1_2": 0.0,
            "ACStress_Ewfgrad_1_2": -0.023066942524,
            "ACStress_wfgrad_1_2": -0.011214563803,
        },
        "batch": {
            "LocalEnergy": -8.403289224,
            "ACStress_hf_0_0": -0.95032296716,
            "ACStress_pulay_0_0": 0.0,
            "ACStress_Ewfgrad_0_0": -1.7696717028,
            "ACStress_wfgrad_0_0": 0.23540508809,
            "ACStress_hf_1_1": -3.5481054437,
            "ACStress_pulay_1_1": 0.0,
            "ACStress_Ewfgrad_1_1": -2.9803509741,
            "ACStress_wfgrad_1_1": 0.35059821919,
            "ACStress_hf_2_2": -1.3513441405,
            "ACStress_pulay_2_2": 0.0,
            "ACStress_Ewfgrad_2_2": -2.7921623011,
            "ACStress_wfgrad_2_2": 0.31407755752,
            "ACStress_hf_0_1": 2.2992264996,
            "ACStress_pulay_0_1": 0.0,
            "ACStress_Ewfgrad_0_1": 0.25108047194,
            "ACStress_wfgrad_0_1": 0.0051320214985,
            "ACStress_hf_0_2": -3.7463921609,
            "ACStress_pulay_0_2": 0.0,
            "ACStress_Ewfgrad_0_2": -1.865403609,
            "ACStress_wfgrad_0_2": 0.19087900415,
            "ACStress_hf_1_2": 0.1148240404,
            "ACStress_pulay_1_2": 0.0,
            "ACStress_Ewfgrad_1_2": 0.15655187029,
            "ACStress_wfgrad_1_2": -0.017364130887,
        },
    },
}

# Relative tolerance for comparing floating point values, plus a tiny absolute one for exact zeros.
REL_TOL = 1e-5
ABS_TOL = 1e-8


def read_last_row(fname):
    with open(fname, "r") as f:
        header = f.readline().lstrip("#").split()
        last = None
        for line in f:
            if line.strip():
                last = line.split()
    if last is None:
        raise RuntimeError("no data rows in " + fname)
    return dict(zip(header, map(float, last)))


if __name__ == "__main__":
    driver = sys.argv[1]
    build = sys.argv[2]
    fname = sys.argv[3] if len(sys.argv) > 3 else "vmc.s000.scalar.dat"
    ref = reference_vals[build][driver]
    row = read_last_row(fname)

    all_pass = True
    n_stress = 0
    for key, refval in ref.items():
        if key not in row:
            print("Error. Column %s missing from %s" % (key, fname))
            all_pass = False
            continue
        if key.startswith("ACStress"):
            n_stress += 1
        val = row[key]
        if not math.isfinite(val) or not math.isclose(refval, val, rel_tol=REL_TOL, abs_tol=ABS_TOL):
            print("Error. %s Ref = %r Val = %r" % (key, refval, val))
            all_pass = False
        if key.startswith("ACStress_pulay") and val != 0.0:
            print("Error. %s should be exactly zero, got %r" % (key, val))
            all_pass = False

    # 6 independent tensor components x (hf, pulay, Ewfgrad, wfgrad)
    if n_stress != 24:
        print("Error. Expected 24 ACStress columns, found %d" % n_stress)
        all_pass = False

    sys.exit(0 if all_pass else 1)
