#!/usr/bin/env python3
"""Compatibility entry point for the four gadget/ideal article builds.

This delegates to the clean manuscript builder. It does not rebuild historical
ZIP bundles or run mathematical replay programs. The default/--check mode uses
temporary directories; --build publishes main.tex/main.pdf and central metadata.
"""
from pathlib import Path
import os
import sys

ROOT = Path(__file__).resolve().parents[2]
TITLES = ("small-carries", "decoding-theory", "power-gadgets", "dyadic-ideals")

if __name__ == "__main__":
    os.execv(sys.executable, [sys.executable, "-B",
                             str(ROOT / "code/build_manuscripts.py"),
                             *TITLES, *sys.argv[1:]])
