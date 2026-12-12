#!/usr/bin/env python3
"""Run one explicitly selected Python replay from the historical code root."""
from pathlib import Path
import os
import subprocess
import sys

ROOT = Path(__file__).resolve().parent

def main():
    if len(sys.argv) < 2:
        raise SystemExit("usage: python3 code/run.py experiments/PROGRAM.py [arguments]")
    script = (ROOT / sys.argv[1]).resolve()
    if not script.is_relative_to(ROOT) or script.suffix != ".py" or not script.is_file():
        raise SystemExit("Choose an existing Python program under code/.")
    result = subprocess.run([sys.executable, "-B", str(script), *sys.argv[2:]], cwd=ROOT,
                            env=dict(os.environ))
    raise SystemExit(result.returncode)

if __name__ == "__main__":
    main()
