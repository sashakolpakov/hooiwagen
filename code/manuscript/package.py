#!/usr/bin/env python3
"""Build the four articles and their source bundles from the working tree.

Run python3 -B code/manuscript/package.py --check for a temporary build. Use
--build to publish in place, or --output-root DIR to publish under that root.
Needs latexmk, pdfLaTeX and pypdf. Numerical replays have their own dependencies.
"""

import argparse
import ast
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import NamedTemporaryFile, TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from pypdf import PdfReader


ROOT = Path(__file__).resolve().parents[2]
PAPER = Path("manuscripts")
NOTES_DIR = Path("notes")
CODE_ROOT = Path("code")
REPLAY_DIR = CODE_ROOT / "experiments"
FORMAL_DIR = Path("formalization")
CODE_PAPER = CODE_ROOT / "manuscript"
IDEAL = PAPER / "dyadic-decoding"
GADGET = PAPER / "power-gadget"
AREAS = (PAPER, IDEAL, GADGET)
CODE_AREAS = (CODE_PAPER, CODE_PAPER / "dyadic-decoding",
              CODE_PAPER / "power-gadget")
SOURCE_AREAS = (*AREAS, *CODE_AREAS)
SEARCH_AREAS = (Path("."), CODE_ROOT, NOTES_DIR, REPLAY_DIR, FORMAL_DIR, *SOURCE_AREAS)
DRIVERS = (PAPER / "exact-decoding.tex", IDEAL / "dyadic-companion.tex",
           IDEAL / "dyadic-decoding.tex", GADGET / "power-gadget.tex")
STANDALONE = PAPER / "hexagon-source.zip"
SUPPLEMENT = IDEAL / "dyadic-decoding.zip"
GADGET_ZIP = GADGET / "power-gadget.zip"
MANIFEST = PAPER / "release-manifest.json"

# Mathematical prerequisites and further details cited by the paper's proof
# notes. Historical links comparing other approaches live in the research repo.
NOTES = """
COEFFICIENT_REDUCTION COEFFICIENT_TREE CYCLOTOMIC_SIMILITUDE DYADIC_GRAPH_LIFT
DYADIC_NORM_COMPLETION FROBENIUS_NORM_COMPLETION IDEAL_CLASS_MINIMUM
RAMIFIED_BLOCK_TRANSFER SHIFTED_TRACE_BOUND_EXACT_SVP SINGLE_CHECK_TERNARY_SHELL
TRACE_BOUND_EXACT_SVP TRANSLATED_CONDUCTOR_EXAMPLES
""".split()

# Several papers discuss an experiment without naming its file. These are
# replay entry points, including independently implemented comparison routines.
REPLAYS = """
coupled_digits cyclic_syndrome_transform denominator_auxiliary_certificate
digit_density digit_filtration digit_matching dyadic_graph_lift frozen_metric_windows
generator_filter_svp hidden_window mixed_prime_block_cvp native_digit_slopes
radix_prime_cvp reciprocal_lee self_dual_negacyclic semilinear_block_decode
shifted_trace_bound sign_graph_decode single_check_cartesian_width
single_check_ternary_shell single_check_window small_denominator_svp
sparse_grid_coupling three_term_ideal_cvp trace_bound_certificates
uniform_module_check uniform_ring_graph unimodular_hyperbolic unimodular_native_lift
width_one_graph_replay
""".split()
FIXTURES = """
acquisition_inputs.json ramified_flag_holdout_inputs.json nonfree_input.json
cyclic_syndrome_gram_baseline.gp dyadic_norm_completion.gp exact_gram_ball.gp
jacobi_half_syndrome.gp
""".split()
TEX_INPUT = re.compile(r"\\input\s*\{([^}]+)\}")
INPUT_PATH = r"\makeatletter\def\input@path{{dyadic-decoding/}{power-gadget/}}\makeatother"
FILE_NAME = re.compile(r"(?<![\w.-])((?:[\w.-]+/)*[\w-]+\.(?:py|gp|json|md|lean))\b")
EXTERNAL = re.compile(r"https?://[^\s<>})]+")
EXECUTABLE_SOURCES = {".py", ".gp", ".lean"}
GUIDES = {Path("README.md"), NOTES_DIR / "manuscript/GUIDE.md", *(area / "README.md" for area in AREAS)}
BAD_LOG = re.compile(r"(?:undefined references|undefined citations|"
                     r"(?:Reference|Citation) .+ undefined|multiply defined)", re.I)


def local_path(path):
    """Return a repo-relative source path for publication, never a vendor file."""
    try:
        path = path.resolve().relative_to(ROOT)
    except ValueError:
        return None
    if path == MANIFEST:
        return None
    if len(path.parts) == 1 or path.parent in (NOTES_DIR, CODE_ROOT, REPLAY_DIR, FORMAL_DIR, *SOURCE_AREAS):
        if (ROOT / path).is_file():
            return path
    return None


def mentioned_files(relative, source):
    source = EXTERNAL.sub("", source.replace(r"\_", "_"))
    for name in FILE_NAME.findall(source):
        for directory in (relative.parent, *SEARCH_AREAS):
            found = local_path(ROOT / directory / name)
            if found:
                yield found
                break


def local_imports(relative, source):
    """Follow imports of our own helper programs, leaving packages like SymPy external."""
    for node in ast.walk(ast.parse(source, filename=str(relative))):
        if isinstance(node, ast.Import):
            modules = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and node.module:
            modules = [node.module]
        else:
            continue
        for name in modules:
            file = Path(*name.split(".")).with_suffix(".py")
            for directory in (relative.parent, *SEARCH_AREAS):
                found = local_path(ROOT / directory / file)
                if found:
                    yield found
                    break


def publication_sources():
    # Read only manuscript-level source files, and never include build logs,
    # frozen review PDFs, caches, third-party checkouts or previous release zips.
    sources = set(GUIDES)
    for area in SOURCE_AREAS:
        sources.update(path.relative_to(ROOT) for path in (ROOT / area).iterdir()
                       if path.suffix in {".tex", ".sty", ".bib", ".py", ".md"} and path.is_file())
    sources.update(NOTES_DIR / (name + ".md") for name in NOTES)
    sources.update(REPLAY_DIR / (name + ".py") for name in REPLAYS)
    sources.update(REPLAY_DIR / name for name in FIXTURES)
    for path in (Path("CITATION.cff"), Path("LICENSE")):
        if (ROOT / path).is_file():
            sources.add(path)

    # The documents and proof notes may point to other notes. Follow the
    # primary references once; recursively trace executable local dependencies.
    documents = {path for path in sources if path.suffix == ".tex" or path in GUIDES
                 or (path.parent in AREAS and path.suffix == ".md")}
    documents.update(NOTES_DIR / (name + ".md") for name in NOTES)
    for path in documents:
        sources.update(mentioned_files(path, (ROOT / path).read_text()))
    pending = [path for path in sources if path.suffix in EXECUTABLE_SOURCES]
    visited = set()
    while pending:
        path = pending.pop()
        if path in visited or path == CODE_PAPER / "package.py":
            continue
        visited.add(path)
        source = (ROOT / path).read_text()
        files = set(mentioned_files(path, source))
        if path.suffix == ".py":
            files.update(local_imports(path, source))
        elif path.suffix == ".lean":
            for module in re.findall(r"^import\s+(\w+)\s*$", source, flags=re.M):
                dependency = local_path(ROOT / FORMAL_DIR / (module + ".lean"))
                if dependency:
                    files.add(dependency)
        sources.update(files)
        pending.extend(p for p in files - visited if p.suffix in EXECUTABLE_SOURCES)
    return {path: (ROOT / path).read_bytes() for path in sorted(sources)}


def flatten(root, entry, parents=()):
    if entry in parents:
        raise ValueError(f"Recursive TeX input {entry}")

    def expand(match):
        name = Path(match[1])
        if not name.suffix:
            name = name.with_suffix(".tex")
        for directory in (entry.parent, *AREAS):
            candidate = (root / directory / name).resolve()
            if candidate.is_relative_to(root) and candidate.is_file():
                return flatten(root, candidate.relative_to(root), (*parents, entry)).rstrip()
        raise FileNotFoundError(f"{entry} inputs {name}")

    return TEX_INPUT.sub(expand, (root / entry).read_text()).replace(INPUT_PATH, "")


def build(source_dir, input_file, output_dir):
    output_dir.mkdir()
    proc = subprocess.run(
        ["latexmk", "-norc", "-pdf", "-halt-on-error", "-interaction=nonstopmode",
         "-outdir=" + str(output_dir), input_file.name], cwd=source_dir,
        stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
    )
    if proc.returncode:
        raise RuntimeError(f"{input_file} build failed\n{proc.stdout[-4500:]}")
    log = (output_dir / input_file.with_suffix(".log").name).read_text(errors="replace")
    warning = BAD_LOG.search(log)
    if warning:
        raise RuntimeError(f"{input_file} has an unresolved reference: {warning[0]}")
    return (output_dir / input_file.with_suffix(".pdf").name).read_bytes()


def zip_bytes(files):
    result = io.BytesIO()
    with ZipFile(result, "w") as archive:
        for path, data in sorted(files.items()):
            entry = ZipInfo(str(path.as_posix()), date_time=(1980, 1, 1, 0, 0, 0))
            entry.create_system = 3
            entry.external_attr = 0o100644 << 16
            archive.writestr(entry, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    with ZipFile(result) as check:
        if check.testzip() is not None:
            raise ValueError("Invalid zip member")
    return result.getvalue()


def pdf_text(pdf):
    return [page.extract_text() for page in PdfReader(io.BytesIO(pdf)).pages]


def inventory(files, source_count):
    manifest = {"artifacts": {}, "research_bundle_source_files": source_count}
    for path, data in files.items():
        item = {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}
        if path.suffix == ".pdf":
            item["pages"] = len(PdfReader(io.BytesIO(data)).pages)
        elif path.suffix == ".zip":
            with ZipFile(io.BytesIO(data)) as archive:
                item["members"] = len(archive.namelist())
        manifest["artifacts"][path.as_posix()] = item
    return manifest


def encoded_manifest(manifest):
    return (json.dumps(manifest, indent=2, sort_keys=True) + "\n").encode()


def artifacts(temp):
    sources = publication_sources()
    stage = temp / "source"
    for path, data in sources.items():
        destination = stage / path
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(data)

    result = {}
    for i, driver in enumerate(DRIVERS):
        result[driver.with_suffix(".pdf")] = build(stage / driver.parent, driver, temp / f"pdf{i}")

    single = flatten(stage, DRIVERS[0])
    if re.search(r"\\(?:input|include|includegraphics|bibliography)\s*\{", single):
        raise ValueError("Standalone article still needs an external TeX input")
    result[STANDALONE] = zip_bytes({Path("main.tex"): single.encode()})
    standalone = temp / "standalone"
    standalone.mkdir()
    with ZipFile(io.BytesIO(result[STANDALONE])) as archive:
        archive.extractall(standalone)
    pdf = build(standalone, Path("main.tex"), temp / "standalone-build")
    if pdf_text(pdf) != pdf_text(result[DRIVERS[0].with_suffix(".pdf")]):
        raise ValueError("Standalone and authored article have different page text")

    # The focused bundle keeps the original guide's relative links usable.
    # Both full-length articles and their editable TeX inputs accompany it.
    focused = {p: data for p, data in sources.items()
               if p.suffix in {".tex", ".sty", ".bib"} or p.parent in (GADGET, CODE_AREAS[2])}
    for driver in (DRIVERS[0], DRIVERS[1], DRIVERS[3]):
        pdf_path = driver.with_suffix(".pdf")
        focused[pdf_path] = result[pdf_path]
    focused[Path("README.md")] = (
        "# Power-gadget announcement\n\n"
        "Alexander Kolpakov — Advent 2026\n\n"
        "The [announcement and reproduction guide](manuscripts/power-gadget/README.md) "
        "includes decoder examples and exact verification commands.\n"
    ).encode()
    result[GADGET_ZIP] = zip_bytes(focused)
    # A ZIP cannot contain its own digest. The outer manifest adds that digest
    # to the inventory of PDFs and other bundles carried within the supplement.
    inner_manifest = encoded_manifest(inventory(result, len(sources)))
    bundle_sources = dict(sources)
    bundle_sources[Path("README.md")] = (
        "# Exact lattice decoding — source bundle\n\n"
        "**Alexander Kolpakov — Advent 2026**\n\n"
        "This release contains the four gadget/ideal articles and their selected proof and replay sources. "
        "It is not the complete research repository.\n\n"
        "- [Full paper](manuscripts/exact-decoding.pdf)\n"
        "- [Reference theory](manuscripts/dyadic-decoding/dyadic-companion.pdf)\n"
        "- [Power-gadget announcement](manuscripts/power-gadget/power-gadget.pdf)\n"
        "- [Ideal announcement](manuscripts/dyadic-decoding/dyadic-decoding.pdf)\n\n"
        "Build from the extracted root with `python3 code/manuscript/package.py --build`. "
        "Mathematical replays are separate; their historical working directory is `code/`.\n"
    ).encode()
    result[SUPPLEMENT] = zip_bytes({**bundle_sources, **result, MANIFEST: inner_manifest})
    manifest = inventory(result, len(sources))
    result[MANIFEST] = encoded_manifest(manifest)
    return result, manifest


def publish(result, output):
    # All four builds and the standalone text comparison pass before writing.
    # Use sibling temporaries so replacements work across mounted filesystems.
    pending = []
    try:
        for path, data in result.items():
            target = output / path
            target.parent.mkdir(parents=True, exist_ok=True)
            with NamedTemporaryFile(dir=target.parent, delete=False) as handle:
                scratch = Path(handle.name)
                pending.append((scratch, target))
                handle.write(data)
            scratch.chmod(0o644)
        for scratch, target in pending:
            os.replace(scratch, target)
    finally:
        for scratch, _ in pending:
            scratch.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--check", action="store_true",
                       help="build and verify in a temporary directory only (default)")
    group.add_argument("--build", action="store_true",
                       help="publish the verified PDFs, zips and manifest in the repository")
    parser.add_argument("--output-root", type=Path,
                        help="publish under this directory instead of the repository")
    args = parser.parse_args()
    if args.check and args.output_root:
        parser.error("--check does not write output; use --output-root without --check")
    if not shutil.which("latexmk"):
        parser.exit(1, "latexmk must be on PATH\n")
    with TemporaryDirectory(prefix="exact-decoding-package-") as workspace:
        result, manifest = artifacts(Path(workspace).resolve())
        if args.build or args.output_root:
            publish(result, (args.output_root or ROOT).resolve())
    print(json.dumps(manifest, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
