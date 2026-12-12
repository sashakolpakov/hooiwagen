#!/usr/bin/env python3
"""Typeset a named additional manuscript. No mathematical replays are invoked."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("driver", help="TeX path relative to the repository root")
    parser.add_argument("--output", help="PDF path relative to the repository root")
    parser.add_argument("--check", action="store_true", help="Do not publish the built PDF")
    args = parser.parse_args()
    driver = (ROOT / args.driver).resolve()
    papers = ROOT / "manuscripts"
    if not driver.is_relative_to(papers) or driver.suffix != ".tex" or not driver.is_file():
        parser.error("driver must be an existing TeX source under manuscripts/")
    output = (ROOT / args.output).resolve() if args.output else driver.with_suffix(".pdf")
    if not output.is_relative_to(papers) or output.suffix != ".pdf":
        parser.error("output must be a PDF under manuscripts/")
    with tempfile.TemporaryDirectory(prefix="hooiwagen-typesetting-") as tmp:
        build = Path(tmp)
        completed = subprocess.run(["latexmk", "-norc", "-pdf", "-halt-on-error",
                                    "-interaction=nonstopmode", "-outdir=" + str(build), driver.name],
                                   cwd=driver.parent, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True, errors="replace")
        if completed.returncode:
            raise SystemExit(completed.stdout[-8000:])
        log = (build / driver.with_suffix(".log").name).read_text(errors="replace")
        bad = re.findall(r"^.*(?:undefined references|undefined citations|multiply defined|Undefined control sequence).*$",
                         log, re.I | re.M)
        if bad:
            raise SystemExit("Unresolved LaTeX references:\n" + "\n".join(bad))
        pdf = build / driver.with_suffix(".pdf").name
        data = pdf.read_bytes()
        if not args.check:
            output.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(pdf, output)
        print(json.dumps({"driver": str(driver.relative_to(ROOT)),
                          "output": str(output.relative_to(ROOT)),
                          "sha256": hashlib.sha256(data).hexdigest(),
                          "bytes": len(data), "published": not args.check,
                          "unresolved_references": bad}, indent=2))

if __name__ == "__main__":
    main()
