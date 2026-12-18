#!/usr/bin/env python3
"""Build clean standalone manuscripts; never run mathematical replay programs.

Default/--check: generate and compile selected titles only in temporary folders.
--build: publish verified main.tex/main.pdf, the reference crosswalk when
selected, and the central build receipt.
--verify-baseline: require archived visible content, allowing only verified
page-footer and whitespace differences when standalone layout reflows.

Editorial relative href targets retain their preserved original manuscripts/
location convention; publication copies turn them into portable absolute URLs.
"""
import argparse
import difflib
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from urllib.parse import quote, unquote, urlsplit

sys.dont_write_bytecode = True  # Keep check-mode imports out of the source tree.
sys.path.insert(0, str(Path(__file__).resolve().parent / "build"))
from consolidate_articles import focused_article

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "code/build/manuscripts.json"
INPUT = re.compile(r"\\input\s*\{([^}]+)\}")
HREF = re.compile(r"\\href\s*\{([^}]+)\}")
INPUT_PATH = r"\makeatletter\def\input@path{{dyadic-decoding/}{power-gadget/}}\makeatother"
EXTERNAL_INPUT = re.compile(
    r"\\(?:input|include|includegraphics|bibliography|addbibresource|"
    r"lstinputlisting|verbatiminput|inputminted|includepdf)\s*(?:\[[^\]]*\]\s*)?\{"
)
BAD_LOG = re.compile(
    r"^.*(?:undefined references|undefined citations|"
    r"(?:Reference|Citation) .+ undefined|multiply defined|"
    r"Undefined control sequence|Missing character:).*$", re.I | re.M
)
BYLINE = "Alexander Kolpakov"
DATE = "Advent 2026"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def repo_path(name):
    path = (ROOT / name).resolve()
    if not path.is_relative_to(ROOT):
        raise ValueError(f"Path escapes repository: {name}")
    return path


def read_config():
    config = json.loads(CONFIG.read_text())
    titles = config["titles"]
    ids = [title["id"] for title in titles]
    if len(ids) != len(set(ids)):
        raise ValueError("Duplicate manuscript ids")
    for title in titles:
        if not re.fullmatch(r"[a-z0-9]+(?:-[a-z0-9]+)*", title["id"]):
            raise ValueError(f"Invalid manuscript id: {title['id']}")
        if title["engine"] not in {"pdflatex", "xelatex"}:
            raise ValueError(f"Unsupported TeX engine: {title['engine']}")
        if ("source" in title) == ("generator" in title):
            raise ValueError("Each manuscript needs exactly one source or generator")
        if "baseline_pdf" not in title or (
            title["baseline_pdf"] is not None and not isinstance(title["baseline_pdf"], str)
        ):
            raise ValueError(f"{title['id']}: baseline_pdf must be a PDF path or null")
    return config


def link_map(config):
    layout = json.loads(repo_path(config["layout_manifest"]).read_text())
    result = {item["old"]: item["new"] for item in layout["files"]}
    result.update(layout["reader_links"])
    for title in config["titles"]:
        old_driver = title.get("old_driver", title.get("source"))
        result["manuscripts/" + old_driver] = f"manuscripts/{title['id']}/main.tex"
        if title["baseline_pdf"] is not None:
            result["manuscripts/" + title["baseline_pdf"]] = f"manuscripts/{title['id']}/main.pdf"
    for title in config.get("retired_titles", []):
        target = title["destination"]
        result["manuscripts/" + title["source"]] = f"manuscripts/{target}/main.tex"
        result["manuscripts/" + title["baseline_pdf"]] = f"manuscripts/{target}/main.pdf"
        for suffix in ("main.tex", "main.pdf", "README.md"):
            result[f"manuscripts/{title['id']}/{suffix}"] = f"manuscripts/{target}/{suffix}"
        result[f"manuscripts/{title['id']}"] = f"manuscripts/{target}"
    for old, target in list(result.items()):
        seen = {old}
        while target in result and target not in seen:
            seen.add(target)
            target = result[target]
        result[old] = target
    return result


def portable_links(text, original_path, config, changed):
    """Resolve local hrefs from the preserved source's former repository path."""
    mapping = link_map(config)

    def replace(match):
        raw = match[1]
        parsed = urlsplit(raw.replace(r"\_", "_").replace(r"\%", "%"))
        if parsed.scheme:
            base = config["repository_url"]
            if raw.startswith(base):
                suffix = urlsplit(raw[len(base):])
                target = mapping.get(unquote(suffix.path))
                if target:
                    url = base + quote(target, safe="/")
                    if suffix.fragment:
                        url += "#" + suffix.fragment
                    changed.append({"source": original_path.as_posix(), "old": raw, "new": url})
                    return r"\href{" + url.replace("%", r"\%") + "}"
            return match[0]
        if not parsed.path or raw.startswith("#"):
            return match[0]
        if raw.startswith("/") or "\\" in parsed.path:
            raise ValueError(f"Unresolved local TeX URL in {original_path}: {raw}")
        absolute = (ROOT / original_path.parent / unquote(parsed.path)).resolve()
        if not absolute.is_relative_to(ROOT):
            raise ValueError(f"TeX link escapes repository in {original_path}: {raw}")
        relative = absolute.relative_to(ROOT).as_posix()
        target = mapping.get(relative, relative)
        # Mapped publication outputs may not exist until this build is published.
        if relative not in mapping and not (ROOT / target).exists():
            raise FileNotFoundError(f"Broken TeX link in {original_path}: {raw}")
        url = config["repository_url"] + quote(target, safe="/")
        if parsed.query:
            url += "?" + parsed.query
        if parsed.fragment:
            url += "#" + parsed.fragment
        # hyperref accepts literal underscores in URL arguments, but percent is TeX syntax.
        url = url.replace("%", r"\%")
        changed.append({"source": original_path.as_posix(), "old": raw, "new": url})
        return r"\href{" + url + "}"

    return HREF.sub(replace, text)


def flatten(source, config, sources, changed, parents=(), *, expand=True):
    editorial = repo_path(config["editorial_root"])
    source = source.resolve()
    if not source.is_relative_to(editorial):
        raise ValueError(f"TeX input escapes editorial source tree: {source}")
    if source in parents:
        raise ValueError(f"Recursive TeX input: {source}")
    data = source.read_bytes()
    sources[source.relative_to(ROOT).as_posix()] = digest(data)
    original = Path("manuscripts") / source.relative_to(editorial)
    text = portable_links(data.decode(), original, config, changed)
    if not expand:
        return text.replace(INPUT_PATH, "")

    def expand(match):
        name = match[1]
        # This is the one directory macro in the preserved modular source.
        # Do not evaluate UnifiedDecoding or other mathematical conditionals.
        if name.startswith(r"\ReferenceGadgetDir/"):
            name = "power-gadget/" + name.split("/", 1)[1]
        elif "\\" in name:
            raise ValueError(f"Unsupported dynamic TeX input in {source}: {name}")
        relative = Path(name)
        if not relative.suffix:
            relative = relative.with_suffix(".tex")
        search = (source.parent, editorial, editorial / "dyadic-decoding",
                  editorial / "power-gadget")
        for directory in search:
            candidate = (directory / relative).resolve()
            if candidate.is_relative_to(editorial) and candidate.is_file():
                # Preserve the input file's final newline: trimming it can change
                # paragraph termination and pagination at an input boundary.
                return flatten(candidate, config, sources, changed, (*parents, source))
        raise FileNotFoundError(f"{source} inputs {name}")

    return INPUT.sub(expand, text).replace(INPUT_PATH, "")


def run(command, cwd):
    completed = subprocess.run(command, cwd=cwd, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, text=True, errors="replace")
    if completed.returncode:
        raise RuntimeError(f"Command failed: {' '.join(map(str, command))}\n"
                           + completed.stdout[-12000:])
    return completed.stdout


def prepare(title, config, work, staged_crosswalk=None):
    sources = {CONFIG.relative_to(ROOT).as_posix(): digest(CONFIG.read_bytes())}
    for path in (Path(__file__).resolve(), repo_path(config["layout_manifest"])):
        sources[path.relative_to(ROOT).as_posix()] = digest(path.read_bytes())
    changed = []
    if "generator" in title:
        generator = title["generator"]
        script = repo_path(generator["script"])
        source_dir = repo_path(generator["source"])
        generated = work / "generated"
        run([sys.executable, "-B", str(script), "--source", str(source_dir),
             "--output", str(generated), "--tex-only"], ROOT)
        text = (generated / generator["tex"]).read_text()
        generated_manifest = json.loads((generated / "source-manifest.json").read_text())
        sources.update({(Path(generator["source"]) / name).as_posix(): value
                        for name, value in generated_manifest["sources"].items()})
        for path in (script, script.parent / "format_tex.py", source_dir / "README.md"):
            sources[path.relative_to(ROOT).as_posix()] = digest(path.read_bytes())
        text = portable_links(text, Path("manuscripts") / title["old_driver"], config, changed)
    else:
        source = repo_path(config["editorial_root"]) / title["source"]
        text = flatten(source, config, sources, changed)
    map_name = config["consolidation_map"]
    map_path = repo_path(map_name)
    if title["id"] == "reference":
        from consolidate_reference import consolidate
        text, map_bytes = consolidate(text, config, flatten, sources, changed)
        sources[map_name] = digest(map_bytes)
        if staged_crosswalk is not None:
            staged_crosswalk[Path(map_name)] = map_bytes
        elif not map_path.is_file() or map_path.read_bytes() != map_bytes:
            raise ValueError(f"{map_name} is missing or stale; run --title reference --build")
    else:
        text = focused_article(text, title["id"], config)
        for reader_section in title.get("reader_sections", []):
            anchor = reader_section.get("before") or reader_section["replace_paragraph"]
            if text.count(anchor) != 1:
                raise ValueError(f"{title['id']}: missing or ambiguous reader section placement: {anchor}")
            fragment = repo_path(config["editorial_root"]) / reader_section["source"]
            addition = flatten(fragment, config, sources, changed).rstrip()
            start = text.index(anchor)
            end = text.index("\n\n", start) if "replace_paragraph" in reader_section else start
            text = text[:start] + addition + "\n\n" + text[end:].lstrip("\n")
        if map_path.is_file():
            sources[map_name] = digest(map_path.read_bytes())
    for name in ("code/build/consolidate_reference.py", "code/build/consolidate_articles.py"):
        path = repo_path(name)
        if path.exists():
            sources[name] = digest(path.read_bytes())
    style = repo_path("code/build/publication-style.tex")
    sources[style.relative_to(ROOT).as_posix()] = digest(style.read_bytes())
    text = text.replace(r"\begin{document}", style.read_text() + r"\begin{document}", 1)
    if EXTERNAL_INPUT.search(text):
        raise ValueError(f"{title['id']}: flattened TeX still requires a local input")
    if BYLINE not in text or DATE not in text:
        raise ValueError(f"{title['id']}: required author/byline missing")
    return text, sources, changed


def page_text(data):
    import io
    from pypdf import PdfReader
    return [page.extract_text() or "" for page in PdfReader(io.BytesIO(data)).pages]


def check_title_credit(title, pages):
    credit = re.compile(r"Alexander\s*Kolpakov\s*[—–-]\s*Advent\s*2026")
    if len(credit.findall(pages[0])) != 1:
        raise ValueError(f"{title['id']}: expected one dated byline on the title page")
    subtitle = title.get("subtitle")
    if subtitle and subtitle not in " ".join(pages[0].split()):
        raise ValueError(f"{title['id']}: expected subtitle on the title page: {subtitle}")
    running_credit = "".join((title["title"] + BYLINE).split()).casefold()
    for number, page in enumerate(pages[1:], 2):
        lines = page.lstrip().splitlines()
        heading = "".join(lines[0].split()).casefold() if lines else ""
        if credit.search(page) or heading == running_credit:
            raise ValueError(f"{title['id']}: repeated author credit on page {number}")


def compare_page_text(old_pages, new_pages):
    """Prefer exact pages; permit only the reviewed pagination-only fallback."""
    if old_pages == new_pages:
        return {"page_text_equal": True, "content_sequence_equal": True,
                "comparison": "exact_page_text", "verified_footers_removed": 0}

    def without_verified_footers(pages):
        bodies = []
        for number, page in enumerate(pages, 1):
            lines = page.rstrip().splitlines()
            # Do not guess roman numbering, headers, or an arbitrary last number.
            if not lines or lines[-1].strip() != str(number):
                return None
            bodies.append("".join("".join(lines[:-1]).split()))
        return "".join(bodies)

    old = without_verified_footers(old_pages)
    new = without_verified_footers(new_pages)
    equal = old is not None and new is not None and old == new
    return {"page_text_equal": False, "content_sequence_equal": equal,
            "comparison": ("verified_page_footer_and_whitespace_only" if equal
                           else "different_visible_content"),
            "verified_footers_removed": (len(old_pages) + len(new_pages) if equal else 0)}


def build_one(title, config, workspace, verify_baseline, staged_crosswalk=None):
    work = workspace / title["id"]
    work.mkdir()
    text, sources, changed = prepare(title, config, work, staged_crosswalk)
    isolated = work / "standalone"
    isolated.mkdir()
    tex = isolated / "main.tex"
    tex.write_text(text)
    output = work / "latex"
    output.mkdir()
    engine = "-xelatex" if title["engine"] == "xelatex" else "-pdf"
    run(["latexmk", "-norc", engine, "-halt-on-error", "-interaction=nonstopmode",
         "-outdir=" + str(output), tex.name], isolated)
    log = (output / "main.log").read_text(errors="replace")
    bad = BAD_LOG.findall(log)
    if bad:
        raise RuntimeError(f"{title['id']}: unresolved TeX diagnostics\n" + "\n".join(bad))
    pdf = (output / "main.pdf").read_bytes()
    new_pages = page_text(pdf)
    check_title_credit(title, new_pages)
    baseline = baseline_sha256 = comparison = None
    if title["baseline_pdf"] is not None:
        baseline = repo_path(config["baseline_root"]) / title["baseline_pdf"]
        old_pdf = baseline.read_bytes()
        baseline_sha256 = digest(old_pdf)
        old_pages = page_text(old_pdf)
        comparison = compare_page_text(old_pages, new_pages)
        if verify_baseline and not comparison["content_sequence_equal"]:
            different = [i + 1 for i, (old, new) in enumerate(zip(old_pages, new_pages))
                         if old != new]
            diagnostics = Path(tempfile.mkdtemp(prefix=f"hooiwagen-{title['id']}-difference-"))
            (diagnostics / "main.tex").write_text(text)
            (diagnostics / "main.pdf").write_bytes(pdf)
            (diagnostics / "page-text.diff").write_text("".join(difflib.unified_diff(
                "\n\f\n".join(old_pages).splitlines(keepends=True),
                "\n\f\n".join(new_pages).splitlines(keepends=True),
                fromfile="archived-page-text", tofile="new-page-text")))
            raise ValueError(f"{title['id']}: visible PDF text differs from the archived baseline; "
                             f"pages {len(old_pages)} -> {len(new_pages)}, "
                             f"first changed pages {different[:10]}; diagnostics: {diagnostics}. "
                             "Visible content must agree exactly after, at most, removing verified "
                             "page-number footers and whitespace; no punctuation or math is normalized.")
    destination = Path("manuscripts") / title["id"]
    result = {destination / "main.tex": text.encode(),
              destination / "main.pdf": pdf}
    record = {
        "title": title["title"], "engine": title["engine"],
        "tex": (destination / "main.tex").as_posix(),
        "pdf": (destination / "main.pdf").as_posix(),
        "tex_sha256": digest(text.encode()), "pdf_sha256": digest(pdf),
        "pages": len(new_pages), "source_sha256": sources,
        "baseline_pdf": baseline.relative_to(ROOT).as_posix() if baseline else None,
        "baseline_pdf_sha256": baseline_sha256,
        "visible_page_text_matches_baseline": comparison["page_text_equal"] if comparison else None,
        "visible_content_sequence_matches_baseline": comparison["content_sequence_equal"] if comparison else None,
        "baseline_comparison": comparison,
        "baseline_equality_required": verify_baseline,
        "local_hyperlinks_made_portable": changed,
        "unresolved_tex_diagnostics": [],
        "scope": "Document generation and static/text preservation checks only; no mathematical replays."
    }
    return result, record


def publish(result):
    pending = []
    try:
        for relative, data in result.items():
            target = repo_path(relative)
            target.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as handle:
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
    config = read_config()
    choices = {title["id"]: title for title in config["titles"]}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("titles", nargs="*", metavar="TITLE",
                        help="Title ids to build (default: all); use --list to see ids")
    parser.add_argument("--title", action="append", default=[], metavar="TITLE",
                        help="Select a title (repeatable; alias for positional title ids)")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true",
                      help="Build and compare in temporary directories only (default)")
    mode.add_argument("--build", action="store_true",
                      help="Publish verified main.tex/main.pdf, the selected reference crosswalk and central metadata")
    parser.add_argument("--list", action="store_true", help="List title ids and exit")
    parser.add_argument("--verify-baseline", action="store_true",
                        help="Require archived visible content (only verified footers/whitespace may differ)")
    args = parser.parse_args()
    if args.list:
        for key, title in choices.items():
            print(f"{key}\t{title['title']}")
        return
    requested = args.titles + args.title
    unknown = set(requested) - choices.keys()
    if unknown:
        parser.error("unknown titles: " + ", ".join(sorted(unknown)))
    selected = list(dict.fromkeys(requested)) or list(choices)
    if args.verify_baseline:
        missing = [key for key in selected if choices[key]["baseline_pdf"] is None]
        if missing:
            parser.error("--verify-baseline requires a historical PDF for every selected title. "
                         "No historical baseline for " + ", ".join(missing))
    if not shutil.which("latexmk"):
        parser.error("latexmk is required")
    try:
        import pypdf  # noqa: F401; fail before an expensive compilation
    except ModuleNotFoundError:
        parser.error("pypdf is required for PDF page-text preservation checks")
    result, records = {}, {}
    staged_crosswalk = {} if args.build else None
    with tempfile.TemporaryDirectory(prefix="hooiwagen-manuscripts-") as temporary:
        workspace = Path(temporary)
        for key in selected:
            print(f"Building {key}...", file=sys.stderr, flush=True)
            outputs, record = build_one(choices[key], config, workspace,
                                        args.verify_baseline, staged_crosswalk)
            result.update(outputs)
            records[key] = record
            print(f"PASS {key}: {record['pages']} pages; "
                  + ("new title, no historical baseline" if record["baseline_pdf"] is None
                     else "baseline text identical" if record["visible_page_text_matches_baseline"]
                     else "baseline text content identical, pagination differs"
                     if record["visible_content_sequence_matches_baseline"]
                     else "baseline text changed (comparison not required)"),
                  file=sys.stderr, flush=True)
    if args.build:
        # Titles may have been built before the reference in this same batch.
        for relative, data in staged_crosswalk.items():
            map_hash = digest(data)
            for record in records.values():
                record["source_sha256"][relative.as_posix()] = map_hash
        metadata_path = Path(config["metadata"])
        existing = repo_path(metadata_path)
        previous = json.loads(existing.read_text()) if existing.exists() else {}
        entries = {key: value for key, value in previous.get("titles", {}).items()
                   if key in choices}
        entries.update(records)
        artifact_records = {key: value for key, value in previous.get("artifacts", {}).items()
                            if Path(key).parts[1] in choices}
        for relative, data in result.items():
            artifact_records[relative.as_posix()] = {
                "sha256": digest(data), "bytes": len(data)
            }
        for record in records.values():
            artifact_records[record["pdf"]]["pages"] = record["pages"]
        metadata = {"format": 1, "byline": BYLINE + " — " + DATE,
                    "catalogue": CONFIG.relative_to(ROOT).as_posix(),
                    "catalogue_sha256": digest(CONFIG.read_bytes()),
                    "artifacts": artifact_records, "titles": entries}
        result.update(staged_crosswalk)
        result[metadata_path] = (json.dumps(metadata, indent=2, sort_keys=True) + "\n").encode()
        publish(result)
    print(json.dumps({"published": args.build, "titles": records}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
