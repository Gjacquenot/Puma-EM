#!/usr/bin/env python3
"""End-to-end regression tests for Puma-EM.

Each case runs ./run.sh on the cubi target and compares the computed fields with
reference values. Build the code first (make libs).

The reference values were produced by the code as it was before its port to
Python >= 3.8 and Gmsh 4, with only those two incompatibilities patched.
E_obs_tot.txt is not compared: the first observation point of the sample input
coincides with the source dipole, so the total field there is nan.
"""
import math
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent
REFERENCE = ROOT / "tests" / "reference"
# relative L2 error allowed: meshes differ slightly from one Gmsh version to another
TOLERANCE = 1e-2
NUMBER = re.compile(r"[-+]?(?:\d+\.?\d*(?:[eE][-+]?\d+)?|nan|inf)")

PLANE_WAVE = """
params_simu.BISTATIC_EXCITATION_DIPOLES = 0
params_simu.BISTATIC_EXCITATION_PLANE_WAVE = 1
params_simu.theta_inc = pi/2.0
params_simu.phi_inc = 0.0
params_simu.E_inc_theta = 1.0+0.j
params_simu.E_inc_phi = 0.0j
"""

MONOSTATIC = """
params_simu.BISTATIC = 0
params_simu.MONOSTATIC_RCS = 1
params_simu.AUTOMATIC_PHIS = False
params_simu.USER_DEFINED_NB_PHI = 4
"""

# (name, reference directory, number of MPI processes, parameter overrides)
CASES = [
    ("bistatic dipole, 1 process", "bistatic_dipole", 1, ""),
    ("bistatic dipole, 2 processes", "bistatic_dipole", 2, ""),
    ("bistatic plane wave", "bistatic_plane_wave", 2, PLANE_WAVE),
    ("monostatic RCS", "monostatic_rcs", 2, MONOSTATIC),
]


def read_values(path):
    text = path.read_text()
    if text.startswith("("):  # Blitz array: the shape comes before the bracket
        text = text[text.index("["):]
    else:  # table with a header line
        text = text.split("\n", 1)[1]
    return [float(x) for x in NUMBER.findall(text)]


def relative_error(reference_dir, result_dir):
    error, norm = 0.0, 0.0
    for reference in sorted(reference_dir.iterdir()):
        expected = read_values(reference)
        computed = read_values(result_dir / reference.name)
        if len(expected) != len(computed):
            raise ValueError("%s: expected %d values, got %d" % (reference.name, len(expected), len(computed)))
        error += sum((c - e) ** 2 for c, e in zip(computed, expected))
        norm += sum(e ** 2 for e in expected)
    return math.sqrt(error / norm)


def run_case(reference_name, processes, overrides, workdir):
    inputs = workdir / "inputs"
    shutil.copytree(ROOT / "run_in_out", inputs, ignore=shutil.ignore_patterns("result", "__pycache__"))
    with open(inputs / "simulation_parameters.py", "a") as f:
        f.write(overrides)
    command = ["./run.sh", "-n", str(processes), "-i", str(inputs), "-s", str(workdir / "simu")]
    env = dict(os.environ, PYTHON=os.environ.get("PYTHON", sys.executable))
    run = subprocess.run(command, cwd=ROOT, env=env, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=600)
    if run.returncode != 0:
        log = run.stdout.decode(errors="replace").splitlines()
        raise RuntimeError("run.sh exited with %d\n%s" % (run.returncode, "\n".join(log[-60:])))
    return relative_error(REFERENCE / reference_name, inputs / "result")


def main():
    failures = 0
    for name, reference_name, processes, overrides in CASES:
        with tempfile.TemporaryDirectory(prefix="puma-test-") as workdir:
            try:
                error = run_case(reference_name, processes, overrides, pathlib.Path(workdir))
                ok = error <= TOLERANCE  # False for nan
                detail = "relative error %.2e" % error
            except Exception as exc:
                ok, detail = False, str(exc)
        failures += not ok
        print("%s  %s: %s" % ("PASS" if ok else "FAIL", name, detail), flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
