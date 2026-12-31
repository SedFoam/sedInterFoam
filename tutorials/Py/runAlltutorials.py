#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Driver for the sedInterFoam tutorials.

Each tutorial is processed in its own directory via ``subprocess.run(..., cwd=)``
so that a failing case cannot corrupt the working directory of the next one.

Actions:
    run   - copy system/controlDict_CI over system/controlDict (when the CI
            file is present, mirroring the CI workflow), then call ./Allrun.
            The Allrun scripts are blocking and fail-fast (set -e), so a
            solver crash aborts the case with a non-zero exit status.
    check - assert that the run converged, with the same assertions as the CI
            test job: log.sedInterFoam ends with 'End', the endTime directory
            exists, and the log contains no nan/inf and no fatal error marker
            (FOAM FATAL, Segmentation fault, sigFpe).
    clean - call ./Allclean.

Usage:
    runAlltutorials.py [--action {run,check,clean}] [case ...]

With no case argument, every tutorial listed in caseList is processed.

Created on Tue Jan  5 14:01:08 2021

@author: chauchat
"""
import argparse
import pathlib
import re
import shutil
import subprocess
import sys

TOP = pathlib.Path(__file__).resolve().parents[2]

# Tutorials run by default. The heavy cases (swak4Foam + waves2Foam, ~1e6 cells)
# are listed last: they are not part of the CI and can take hours to run.
caseList = [
    "laminar/damBreak",
    "laminar/1DBedLoad",
    "laminar/1DSedim",
    "RAS/1DSheetFlow",
    "laminar/sloshingTank",
    "laminar/mixerAMI2D",
    "laminar/pistonBeach",
    "laminar/pistonPorousBeach",
    "RAS/Dohmen-Janssen2002",
    "RAS/Sumer2011",
    "LES/Sumer2011",
]

FATAL_RE = re.compile(r"FOAM FATAL|Segmentation fault|sigFpe")
NUMERIC_RE = re.compile(r"\b(nan|inf)\b", re.IGNORECASE)
ENDTIME_RE = re.compile(r"^\s*endTime\s+([0-9.eE+-]+)\s*;", re.MULTILINE)


def tutorial_dir(case):
    return TOP / "tutorials" / case


def run_action(case):
    d = tutorial_dir(case) / "system"
    ci_dict = d / "controlDict_CI"
    if ci_dict.exists():
        shutil.copy2(ci_dict, d / "controlDict")
    subprocess.run(["./Allrun"], cwd=str(tutorial_dir(case)), check=True)


def clean_action(case):
    subprocess.run(["./Allclean"], cwd=str(tutorial_dir(case)), check=True)


def check_action(case):
    d = tutorial_dir(case)
    log = d / "log.sedInterFoam"
    errors = []
    if not log.exists():
        print("FAIL  %s: missing log.sedInterFoam" % case)
        return False
    text = log.read_text()
    if not re.search(r"^End$", text, re.MULTILINE):
        errors.append("log does not end with 'End'")
    if NUMERIC_RE.search(text):
        errors.append("nan/inf found in log")
    if FATAL_RE.search(text):
        errors.append("fatal error marker found in log")
    match = ENDTIME_RE.search((d / "system" / "controlDict").read_text())
    if match:
        end_time = match.group(1)
        if not (d / end_time).is_dir():
            errors.append("endTime directory %s not found" % end_time)
    else:
        errors.append("could not read endTime from system/controlDict")
    if not errors:
        print("OK    %s" % case)
        return True
    print("FAIL  %s: %s" % (case, ", ".join(errors)))
    return False


def main(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--action", choices=("run", "check", "clean"),
                        default="run")
    parser.add_argument("cases", nargs="*")
    args = parser.parse_args(argv)

    cases = args.cases or caseList
    failed = 0
    for case in cases:
        d = tutorial_dir(case)
        if not d.is_dir():
            print("SKIP  %s: no such tutorial directory" % case)
            failed += 1
            continue
        try:
            if args.action == "run":
                run_action(case)
                print("OK    %s run" % case)
            elif args.action == "clean":
                clean_action(case)
                print("OK    %s cleaned" % case)
            else:
                if not check_action(case):
                    failed += 1
        except (subprocess.CalledProcessError, FileNotFoundError) as exc:
            print("FAIL  %s: %s" % (case, exc))
            failed += 1
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
