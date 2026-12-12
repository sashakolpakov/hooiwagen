#!/usr/bin/env python3
"""Static catalogue/link and artifact checks; never runs mathematical code."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import urllib.parse

ROOT = Path(__file__).resolve().parents[1]
LINK = re.compile(r"!?\[[^\]\n]*\]\((<[^>\n]+>|[^\s)]+)[^)\n]*\)")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-notes", action="store_true", help="Also report historical note links")
    args = parser.parse_args()
    paths = [ROOT / "README.md", *(ROOT / name / "README.md" for name in
              ("notes", "manuscripts", "code", "formalization", "references"))]
    paths += list((ROOT / "notes/advent-2026-working").glob("*.md"))
    if args.all_notes:
        paths += list((ROOT / "notes").rglob("*.md"))
    broken = []; checked = 0
    for source in sorted(set(paths)):
        for match in LINK.finditer(source.read_text()):
            raw = match[1].strip("<>")
            parsed = urllib.parse.urlsplit(raw)
            if parsed.scheme or not parsed.path or parsed.path.startswith("/"):
                continue
            target = source.parent / urllib.parse.unquote(parsed.path)
            checked += 1
            if not target.exists():
                broken.append({"source": str(source.relative_to(ROOT)), "target": raw})
    manifest_path = ROOT / "manuscripts/release-manifest.json"
    bad_artifacts = []
    for name, record in json.loads(manifest_path.read_text())["artifacts"].items():
        artifact = ROOT / name
        if not artifact.is_file() or hashlib.sha256(artifact.read_bytes()).hexdigest() != record["sha256"]:
            bad_artifacts.append(name)
    layout = json.loads((ROOT / "notes/REPOSITORY_LAYOUT.json").read_text())
    missing = [item["new"] for item in layout["files"] if not (ROOT / item["new"]).is_file()]
    result = {"markdown_files": len(set(paths)), "local_links_checked": checked,
              "broken_links": broken, "artifact_mismatches": bad_artifacts,
              "missing_migrated_files": missing,
              "scope": "Static filesystem and byte checks only; no mathematical experiments or theorem verification."}
    print(json.dumps(result, indent=2))
    raise SystemExit(bool(broken or bad_artifacts or missing))

if __name__ == "__main__":
    main()
