"""Run the exact GP control with a 60-second timeout and check its frozen output."""
from pathlib import Path
import subprocess
import sys

directory = Path(__file__).resolve().parent
result = subprocess.run(
    ["gp", "-fq", "replay.gp"], cwd=directory, text=True, capture_output=True, timeout=60
)
if result.returncode or not result.stdout.rstrip().endswith("PASS"):
    sys.exit(result.stderr + result.stdout)
if result.stdout != (directory / "output.txt").read_text():
    sys.exit("The replay differs from output.txt.\n" + result.stdout)
print(result.stdout, end="")
