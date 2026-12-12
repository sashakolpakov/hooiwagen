"""Check this workspace using the existing, read-only Lean/mathlib setup."""
from pathlib import Path
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
SETUP = Path(os.environ.get("RUMOR_SETUP_ROOT", str(ROOT.parent / "rumor")))
LEAN = Path(os.environ.get("RUMOR_LEAN_BIN", str(
    SETUP / "round13_sources/lean-4.35.0-darwin_aarch64/bin/lean")))
PACKAGES = Path(os.environ.get("RUMOR_MATHLIB_PACKAGES", str(
    SETUP / "round13_sources/IsaacRudich-SubexponentialDeterministicFactoring-c91cc3f/.lake/packages")))
if not LEAN.is_file() or not PACKAGES.is_dir():
    raise SystemExit("Lean setup not found. Set RUMOR_LEAN_BIN and "
                     "RUMOR_MATHLIB_PACKAGES; see notes/REPRODUCING.md.")
BUILD = ROOT / "formalization/build"
BUILD.mkdir(parents=True, exist_ok=True)
search = [BUILD, ROOT / "formalization"]
search += sorted(p / ".lake/build/lib/lean" for p in PACKAGES.iterdir()
                 if (p / ".lake/build/lib/lean").is_dir())
env = os.environ.copy()
env["LEAN_PATH"] = os.pathsep.join(map(str, search))
files = sys.argv[1:] or ["Problem.lean", "Quadratic.lean", "Gluing.lean", "Gaussian.lean",
                        "Tower.lean", "Budget.lean", "Ramified.lean", "RamifiedProblem.lean",
                        "ScalarTransport.lean", "ScalarLift.lean", "ScalarSectors.lean",
                        "ScalarSectorExample.lean", "ScalarOrbit.lean", "OrbitCircuit.lean",
                        "UniformUnion.lean", "OrthogonalBlocks.lean", "QuarticReduction.lean",
                        "Prime17.lean", "ExactEnumeration.lean",
                        "DyadicCounterexampleData.lean", "DyadicCounterexample.lean",
                        "DyadicUnits.lean", "PhaseTower.lean",
                        "CoherentPhaseTower.lean", "PhaseTowerProblem.lean",
                        "GibbsLift.lean", "GibbsSpectral.lean", "ReplicaConsistency.lean",
                        "RotationAmplification.lean", "GibbsFinite.lean",
                        "ClassTower.lean", "IntegralMixing.lean", "TraceNormLift.lean",
                        "GraphModule.lean", "RamifiedSurjectivity.lean", "GibbsCooling.lean",
                        "SmallModulusRecovery.lean", "BinaryRamified.lean",
                        "OddDualCertificate.lean", "NonfreeCharacteristicData.lean",
                        "GeometricIsolation.lean", "Audit.lean"]
for name in files:
    path = Path(name)
    if not path.is_absolute():
        path = ROOT / "formalization" / path
    print(f"Checking {path.name}", flush=True)
    result = subprocess.run([str(LEAN), "-DwarningAsError=true", "-o",
                             str(BUILD / (path.stem + ".olean")), str(path)],
                            env=env, cwd=ROOT)
    if result.returncode:
        raise SystemExit(result.returncode)
