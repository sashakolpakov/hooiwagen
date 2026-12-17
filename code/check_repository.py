#!/usr/bin/env python3
"""Static catalogue/link and artifact checks; never runs mathematical code."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import urllib.parse
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
LINK = re.compile(r"!?\[[^\]\n]*\]\((<[^>\n]+>|[^\s)]+)[^)\n]*\)")

def archived_source_matches(item, archives):
    old_path = Path(item["old"])
    # An edition originally published as standalone TeX can be archived when revised.
    if old_path.is_relative_to("manuscripts"):
        saved = ROOT / "references/manuscript-editions/2026-12-12-layout" / old_path.relative_to("manuscripts")
        package = saved.with_name(saved.stem + "-source.zip")
        if package.is_file() and package not in archives:
            archives = [*archives, package]
    for path in archives:
        members = [item["old"]]
        # Standalone source packages store paths relative to their own title.
        title_root = Path("manuscripts") / path.parent.name
        if old_path.is_relative_to(title_root):
            members.append(old_path.relative_to(title_root).as_posix())
        with ZipFile(path) as archive:
            for member in members:
                if member in archive.namelist() and hashlib.sha256(archive.read(member)).hexdigest() == item["sha256"]:
                    return True
    return False

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-notes", action="store_true", help="Also report historical note links")
    args = parser.parse_args()
    paths = [ROOT / "README.md", *(ROOT / name / "README.md" for name in
              ("notes", "manuscripts", "code", "formalization", "references"))]
    paths += list((ROOT / "notes/advent-2026-working").glob("*.md"))
    paths += list((ROOT / "manuscripts").glob("*/README.md"))
    paths += list((ROOT / "notes/manuscript").glob("*.md"))
    paths += list((ROOT / "notes/manuscript/guides").glob("*.md"))
    paths += [ROOT / "references/manuscript-editions/README.md"]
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
    manifest_path = ROOT / "notes/manuscript/build/current.json"
    bad_artifacts = []
    for name, record in json.loads(manifest_path.read_text())["artifacts"].items():
        artifact = ROOT / name
        if not artifact.is_file() or hashlib.sha256(artifact.read_bytes()).hexdigest() != record["sha256"]:
            bad_artifacts.append(name)
    layout = json.loads((ROOT / "notes/REPOSITORY_LAYOUT.json").read_text())
    publication = json.loads((ROOT / "notes/manuscript/PUBLICATION_LAYOUT.json").read_text())
    moved = {item["old"]: item["new"] for item in publication["files"]}
    def current_path(path):
        seen = set()
        while path in moved and path not in seen:
            seen.add(path)
            path = moved[path]
        return path
    missing = [current_path(item["new"]) for item in layout["files"]
               if not (ROOT / current_path(item["new"])).is_file()]
    missing += [item["new"] for item in publication["files"]
                if not (ROOT / item["new"]).is_file()]
    changed_preserved = []
    configured = json.loads((ROOT / "code/build/manuscripts.json").read_text())
    crosswalk = json.loads((ROOT / configured["consolidation_map"]).read_text())
    live_sources = {item["source"]: item["sha256"] for item in crosswalk["source_inventory"]}
    archives = [ROOT / item["new"] for item in publication["files"]
                if item["new"].startswith("references/manuscript-editions/")
                and item["new"].endswith(".zip") and (ROOT / item["new"]).is_file()]
    for item in publication["files"]:
        path = ROOT / item["new"]
        # For a revised shared fragment, verify both the live source and the
        # original member of a preserved publication package.
        if path.is_file() and not item["new"].startswith("notes/manuscript/guides/"):
            digest = hashlib.sha256(path.read_bytes()).hexdigest()
            if digest == item["sha256"]:
                continue
            if live_sources.get(item["new"]) == digest and archived_source_matches(item, archives):
                continue
            changed_preserved.append(item["new"])
    sprawl = []
    expected_titles = {item["id"] for item in configured["titles"]}
    actual_titles = {path.name for path in (ROOT / "manuscripts").iterdir() if path.is_dir()}
    if actual_titles != expected_titles:
        sprawl.append({"missing_titles": sorted(expected_titles - actual_titles),
                       "unexpected_titles": sorted(actual_titles - expected_titles)})
    for path in (ROOT / "manuscripts").iterdir():
        if path.is_file():
            if path.name != "README.md": sprawl.append(str(path.relative_to(ROOT)))
        elif set(p.name for p in path.iterdir()) != {"README.md", "main.tex", "main.pdf"}:
            sprawl.append(str(path.relative_to(ROOT)))
    consolidation_errors = []
    reference = (ROOT / "manuscripts/reference/main.tex").read_text()
    destinations = set(re.findall(r"\\hypertarget\{([^}]+)\}", reference))
    for item in crosswalk["source_inventory"]:
        source = ROOT / item["source"]
        if not source.is_file() or hashlib.sha256(source.read_bytes()).hexdigest() != item["sha256"]:
            consolidation_errors.append({"source_changed": item["source"]})
    for item in crosswalk["label_crosswalk"]:
        if item["destination"] not in destinations:
            consolidation_errors.append({"missing_destination": item["destination"]})
    # A Markdown equation indented as code survives Pandoc as a verbatim block.
    # Numbered formulas have both mathematical notation and a right-hand label.
    numbered_formula = re.compile(r"[=<>^_].*[ \t]{2,}\(\d+(?:\.\d+)*\)[ \t]*$", re.M)
    for title in configured["titles"]:
        text = (ROOT / "manuscripts" / title["id"] / "main.tex").read_text()
        for block in re.finditer(r"\\begin\{verbatim\}(.*?)\\end\{verbatim\}", text, re.S):
            match = numbered_formula.search(block[1])
            if match:
                line = text.count("\n", 0, block.start(1) + match.start()) + 1
                sprawl.append({"title": title["id"], "numbered_formula_in_verbatim": line})
        if title["id"] == "reference":
            continue
        for target in re.findall(r"#nameddest=([^}]+)", text):
            if target not in destinations:
                consolidation_errors.append({"title": title["id"], "missing_destination": target})
    result = {"markdown_files": len(set(paths)), "local_links_checked": checked,
              "broken_links": broken, "artifact_mismatches": bad_artifacts,
              "missing_migrated_files": missing,
              "changed_preserved_files": changed_preserved,
              "consolidation_errors": consolidation_errors,
              "publication_layout_errors": sprawl,
              "scope": "Static filesystem and byte checks only; no mathematical experiments or theorem verification."}
    print(json.dumps(result, indent=2))
    raise SystemExit(bool(broken or bad_artifacts or missing or changed_preserved or sprawl or consolidation_errors))

if __name__ == "__main__":
    main()
