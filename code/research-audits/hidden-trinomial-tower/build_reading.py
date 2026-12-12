"""Build the local reading PDF from the authoritative working Markdown note."""

import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile
from urllib.parse import quote


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = ROOT / "notes/UNKNOWN_HEIGHT_TRINOMIAL_TOWER.md"
# Editorial regeneration stays outside the reader-facing publication tree.
# Publish the standalone edition with code/build_manuscripts.py afterwards.
OUTPUT = ROOT / "notes/manuscript/src/hidden-trinomial-tower"
STEM = "reading-cyclotomic-filters"
BYLINE = "Alexander Kolpakov — Advent 2026"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    from pypdf import PdfReader

    source = SOURCE.read_text()
    if not source.startswith("# "):
        raise RuntimeError("Expected a single leading Markdown title")
    body = source.split("\n", 1)[1]
    body = body.replace(f"**{BYLINE}**\n", "", 1)

    def relocate_link(match):
        target = match.group(1)
        if ":" in target or target.startswith("#"):
            return match.group(0)
        path, separator, anchor = target.partition("#")
        absolute = SOURCE.parent / path
        if not absolute.exists():
            raise RuntimeError(f"Broken local source link: {target}")
        relative = absolute.resolve().relative_to(ROOT).as_posix()
        portable = "https://github.com/sashakolpakov/hooiwagen/blob/main/" + quote(relative)
        return f"]({portable}{separator}{anchor})"

    body = re.sub(r"\]\(([^)\s]+)\)", relocate_link, body)
    with tempfile.TemporaryDirectory(prefix="cyclotomic-filter-reading-") as tmp:
        build = Path(tmp)
        markdown = build / "reading.md"
        tex = build / f"{STEM}.tex"
        markdown.write_text(body)
        subprocess.run(
            [
                "pandoc", str(markdown), "--standalone",
                "--from=markdown+tex_math_single_backslash", "--to=latex",
                "--shift-heading-level-by=-1",
                "--metadata=title:Reading a Cyclotomic Filter from Its Ideal",
                f"--metadata=author:{BYLINE}",
                "--metadata=date:", "--variable=fontsize:11pt",
                "--variable=geometry:margin=0.9in", "--output", str(tex),
            ],
            check=True, capture_output=True, text=True,
        )
        for _ in range(2):
            completed = subprocess.run(
                ["pdflatex", "-interaction=nonstopmode", "-halt-on-error", tex.name],
                cwd=build, capture_output=True, text=True,
            )
            if completed.returncode:
                raise RuntimeError(completed.stdout + completed.stderr)
        log = (build / f"{STEM}.log").read_text()
        failures = re.findall(
            r"^.*(?:Overfull|undefined references|Undefined control sequence|LaTeX Warning).*$",
            log, re.MULTILINE,
        )
        if failures:
            raise RuntimeError("PDF quality checks failed:\n" + "\n".join(failures))

        pdf = build / f"{STEM}.pdf"
        reader = PdfReader(pdf)
        text = "\n".join(page.extract_text() or "" for page in reader.pages)
        for expected in ("1.835631619", "256", "128-bit", "32 mixed"):
            if expected not in text:
                raise RuntimeError(f"Updated proof/check missing from PDF: {expected}")
        # Replace artifacts only after compilation and content checks succeed.
        OUTPUT.mkdir(parents=True, exist_ok=True)
        (OUTPUT / f"{STEM}.tex").write_bytes(tex.read_bytes())
        (OUTPUT / f"{STEM}.pdf").write_bytes(pdf.read_bytes())
        (OUTPUT / f"{STEM}.log").write_text(log)
        info = {
            "source": str(SOURCE.relative_to(ROOT)),
            "source_sha256": sha(SOURCE),
            "pdf_sha256": sha(OUTPUT / f"{STEM}.pdf"),
            "tex_sha256": sha(OUTPUT / f"{STEM}.tex"),
            "pages": len(reader.pages),
            "latex_quality_warnings": failures,
            "scope": "Authored structured-family reading copy; no unrestricted exact-SVP claim.",
        }
        (OUTPUT / "build-info.json").write_text(json.dumps(info, indent=2) + "\n")
        print(json.dumps(info, indent=2))


if __name__ == "__main__":
    main()
