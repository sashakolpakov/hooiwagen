"""Assemble the proof-bearing reference without changing its editorial sources.

The Pandoc working manuscript remains the opening part.  Article drivers supply
complete bodies, with shared input files retained at their first occurrence.
The generated map is an audit trail, not a second editable manuscript.
"""

from __future__ import annotations

from collections import defaultdict
import hashlib
import json
from pathlib import Path
import re


ROOT = Path(__file__).resolve().parents[2]
MARKER = "% Six-title reference consolidation."
INPUT = re.compile(r"\\input\s*\{([^}]+)\}")
LABEL = re.compile(r"\\label\s*\{([^}]+)\}")
BIBITEM = re.compile(r"\\bibitem(?:\[[^\]]*\])?\s*\{([^}]+)\}")
BIB = re.compile(r"\\begin\{thebibliography\}\{[^}]*\}(.*?)\\end\{thebibliography\}", re.S)
REFERENCE = re.compile(r"\\(ref|eqref|pageref|autoref|nameref)\*?\s*\{([^}]+)\}")
CITE = re.compile(r"\\(cite\w*\*?)(\s*(?:\[[^\]]*\]\s*)*)\{([^}]+)\}")
DECLARATION = re.compile(r"\\(?:newcommand|renewcommand|providecommand|DeclareMathOperator)\*?\s*\{\\([A-Za-z@]+)\}")
THEOREM = re.compile(r"\\newtheorem\{([^}]+)\}(?:\[([^\]]+)\])?\{([^}]+)\}(?:\[([^\]]+)\])?")

# Ordering is deliberate: the companion owns the shared complete proofs.
CHAPTERS = (
    ("decoding-theory", "Reference theory for exact lattice decoding", "dyadic-decoding/dyadic-companion.tex"),
    ("small-carries", "Small Carries: algorithmic foundations and the gadget--ideal comparison", "exact-decoding.tex"),
    ("cyclotomic-balls", "Values and lines in short cyclotomic lattice balls", "hybrid-trace-line/paper.tex"),
    ("code-lattices", "Code lattices without coordinates", "hidden-code-lattices/shortest-vectors-without-the-coordinates.tex"),
    ("random-principal-ideals", "Inside a random principal ideal", "random-principal-ideals/paper.tex"),
    ("cyclotomic-filters", "Reading a cyclotomic filter from its ideal", "hidden-trinomial-tower/reading-cyclotomic-filters.tex"),
)


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _balanced(text, start):
    """Read one literal braced TeX argument, allowing nested/escaped braces."""
    if start >= len(text) or text[start] != "{":
        raise ValueError("Expected a braced TeX argument")
    depth = 1
    i = start + 1
    while i < len(text):
        if text[i] == "\\":
            i += 2
            continue
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1:i], i + 1
        i += 1
    raise ValueError("Unbalanced TeX argument in an editorial driver")


def _declarations(preamble):
    """Keep mathematical declarations, excluding title and bibliography macros."""
    declarations = []
    extra_bibliography = ""
    for match in DECLARATION.finditer(preamble):
        pos = match.end()
        while pos < len(preamble) and preamble[pos].isspace():
            pos += 1
        while pos < len(preamble) and preamble[pos] == "[":
            end = preamble.find("]", pos)
            if end < 0:
                raise ValueError("Unclosed optional macro argument")
            pos = end + 1
            while pos < len(preamble) and preamble[pos].isspace():
                pos += 1
        body, end = _balanced(preamble, pos)
        name = match[1]
        if name == "GadgetReferences":
            extra_bibliography = body
        elif name not in {"paperauthor", "paperbyline", "tightlist", "xmpquote"}:
            declaration = preamble[match.start():end]
            if declaration.startswith(r"\DeclareMathOperator"):
                # amsopn's declaration is preamble-only.  The equivalent
                # operatorname wrapper can be defined within the chapter's
                # group and therefore cannot leak into another import.
                star = "*" if declaration.startswith(r"\DeclareMathOperator*") else ""
                declaration = ("\\newcommand{\\" + name + "}{"
                               + r"\operatorname" + star + "{" + body + "}}")
            declarations.append((name, declaration))
    return declarations, extra_bibliography


def _body(text):
    if text.count(r"\begin{document}") != 1 or text.count(r"\end{document}") != 1:
        raise ValueError("Expected one standalone article driver")
    preamble, body = text.split(r"\begin{document}", 1)
    return preamble, body.split(r"\end{document}", 1)[0]


def _frontmatter(body, chapter):
    body = body.replace(r"\maketitle", "").replace(r"\tableofcontents", "")
    if chapter == "small-carries":
        # Only the opening title block, never mathematical centered displays.
        body, count = re.subn(r"^\s*\\begin\{center\}.*?\\end\{center\}", "", body, count=1, flags=re.S)
        if count != 1:
            raise ValueError("Small Carries title block changed")
    body = body.replace(r"\begin{abstract}", r"\begin{quote}\small\noindent\textbf{Overview.} ")
    body = body.replace(r"\end{abstract}", r"\end{quote}")
    # Article appendices must not reset the containing book's chapter counter.
    body = body.replace(r"\appendix", r"\section*{Additional proofs}")
    return body


class _Assembly:
    def __init__(self, config, callback, sources, changed):
        self.config = config
        self.callback = callback
        self.sources = sources
        self.changed = changed
        self.editorial = (ROOT / config["editorial_root"]).resolve()
        self.raw = {}
        self.inventory = {}
        self.first_owner = {}
        self.uses = defaultdict(list)
        self.label_records = []
        self.skipped = []
        self.chapters = []
        self.bibliography = []
        self.bib_by_text = {}
        self.bib_crosswalk = []

    def read(self, source):
        source = source.resolve()
        if not source.is_relative_to(self.editorial):
            raise ValueError(f"Consolidation source escapes editorial tree: {source}")
        if source not in self.raw:
            data = source.read_bytes()
            self.raw[source] = self.callback(source, self.config, self.sources, self.changed, expand=False)
            text = data.decode()
            self.inventory[source] = {
                "source": source.relative_to(ROOT).as_posix(),
                "sha256": _sha(data), "bytes": len(data),
                "original_labels": LABEL.findall(text),
                "proof_environments": len(re.findall(r"\\begin\{proof\}", text)),
                "sections": len(re.findall(r"\\section\*?\{", text)),
                "bibliography_keys": BIBITEM.findall(text),
            }
        return self.raw[source]

    def resolve(self, source, name):
        if name.startswith(r"\ReferenceGadgetDir/"):
            name = "power-gadget/" + name.split("/", 1)[1]
        elif "\\" in name:
            raise ValueError(f"Unsupported dynamic input: {name}")
        relative = Path(name)
        if not relative.suffix:
            relative = relative.with_suffix(".tex")
        for directory in (source.parent, self.editorial, self.editorial / "dyadic-decoding", self.editorial / "power-gadget"):
            candidate = (directory / relative).resolve()
            if candidate.is_relative_to(self.editorial) and candidate.is_file():
                return candidate
        raise FileNotFoundError(f"{source} inputs {name}")

    def register_labels(self, source, text, owner):
        for label in LABEL.findall(text):
            self.label_records.append({
                "source": source.relative_to(ROOT).as_posix(),
                "original": label, "chapter": owner,
                "destination": f"ref:{owner}:{label}",
            })

    def expand_text(self, text, source, owner, parents=(), bibliography=False):
        def replace(match):
            target = self.resolve(source, match[1])
            return self.expand(target, owner, (*parents, source), bibliography)
        return INPUT.sub(replace, text)

    def expand(self, source, owner, parents=(), bibliography=False):
        if source in parents:
            raise ValueError(f"Recursive editorial input: {source}")
        text = self.read(source)
        if source not in self.uses[owner]:
            self.uses[owner].append(source)
        bibliography = bibliography or "references" in source.stem
        if not bibliography and source in self.first_owner:
            self.skipped.append({"chapter": owner, "source": source.relative_to(ROOT).as_posix(),
                                 "retained_in": self.first_owner[source]})
            return "% Shared source retained in ref:" + self.first_owner[source] + ": " + source.name + "\n"
        if not bibliography:
            self.first_owner[source] = owner
            self.register_labels(source, text, owner)
        return self.expand_text(text, source, owner, parents, bibliography)

    def extract_bibliography(self, body, owner):
        local = {}
        def collect(match):
            entries = match[1]
            marks = list(BIBITEM.finditer(entries))
            for index, mark in enumerate(marks):
                end = marks[index + 1].start() if index + 1 < len(marks) else len(entries)
                entry = entries[mark.start():end].strip()
                key = mark[1]
                # Ignore the key when matching exactly repeated entry text.
                normalized = re.sub(r"\s+", " ", entry[mark.end() - mark.start():]).strip()
                if normalized in self.bib_by_text:
                    final = self.bib_by_text[normalized]
                else:
                    final = f"ref:{owner}:{key}"
                    if final in {item[0] for item in self.bibliography}:
                        raise ValueError(f"Conflicting bibliography key {final}")
                    self.bib_by_text[normalized] = final
                    entry = entry[:mark.start() - mark.start()] + BIBITEM.sub(
                        lambda m: m[0].replace("{" + m[1] + "}", "{" + final + "}"), entry, count=1)
                    self.bibliography.append((final, entry, owner))
                if key in local and local[key] != final:
                    raise ValueError(f"Conflicting local bibliography key {owner}:{key}")
                local[key] = final
                self.bib_crosswalk.append({"chapter": owner, "original": key, "destination": final})
            return ""
        return BIB.sub(collect, body), local

    def add_chapter(self, chapter, title, filename):
        source = (self.editorial / filename).resolve()
        raw = self.read(source)
        preamble, body = _body(raw)
        self.uses[chapter].append(source)
        self.first_owner[source] = chapter
        self.register_labels(source, body, chapter)
        declarations, extra = _declarations(preamble)
        body = self.expand_text(body, source, chapter)
        if extra:
            extra = self.expand_text(extra, source, chapter, bibliography=True)
            body = body.replace(r"\ifdefined\GadgetReferences\GadgetReferences\fi", extra)
        body = _frontmatter(body, chapter)
        body, citations = self.extract_bibliography(body, chapter)
        if chapter == "decoding-theory":
            old = ("The full paper \\emph{Small Carries, Large Moduli} gives exact decoding\n"
                   "algorithms for two families and shows how coupling two easy digit strings\n"
                   "can make the closest-vector problem hard. This reference also develops\n"
                   "the changes of coordinates, extensions to modules, self-dual code\n"
                   "classification and restrictions on uniform decoding. Definitions and\n"
                   "proofs for the two main families are included here.\n"
                   "The two focused papers are research announcements; this reference and\n"
                   "the full paper are the proof-bearing versions. Here we also develop\n"
                   "results beyond the announcements and identify the remaining open problems.")
            new = ("This chapter contains the complete shared proofs for power gadgets and\n"
                   "dyadic cyclotomic decoding, followed by the module extensions, hidden\n"
                   "metrics and further reductions. Chapter~\\ref{ref:small-carries}\n"
                   "retains the complementary algorithmic foundations and gadget--ideal\n"
                   "comparison from \\emph{Small Carries, Large Moduli}. Shared input\n"
                   "fragments occur once in this reference.")
            if body.count(old) != 1:
                raise ValueError("Companion publication-routing paragraph changed")
            body = body.replace(old, new, 1)
            old_bgp = r"to partial Fourier recovery \cite{bgp}."
            new_bgp = (r"to partial Fourier recovery \cite{bgp}. Their Theorem~3.1 also uses "
                       r"the stabilizer criterion for approximate Hermite-SVP \cite[Theorem~3.1]{bgp}.")
            if body.count(old_bgp) != 1:
                raise ValueError("Companion BGP attribution changed")
            body = body.replace(old_bgp, new_bgp, 1)
        elif chapter == "small-carries":
            start = body.index(r"\noindent\textbf{Full paper.}")
            end = body.index(r"\section{", start)
            body = (body[:start] + r"\noindent\textbf{Place in the reference.} " + "\n"
                    + "The complete shared proof fragments appear in Chapter~\\ref{ref:decoding-theory}.\n"
                    + "This chapter retains the additional algorithmic foundations and the\n"
                    + "comparison between gadget carries and ideal residue states.\n\n" + body[end:])
        theorem_names = {}
        prefix = "ref" + "".join(part.title() for part in chapter.split("-"))
        theorem_declarations = []
        style = "plain"
        positions = sorted([(m.start(), "theorem", m) for m in THEOREM.finditer(preamble)]
                           + [(m.start(), "style", m) for m in re.finditer(r"\\theoremstyle\{([^}]+)\}", preamble)])
        for _, kind, match in positions:
            if kind == "style":
                style = match[1]
                continue
            old_name, sibling, printed, _ = match.groups()
            name = prefix + old_name
            theorem_names[old_name] = name
            declaration = r"\theoremstyle{" + style + "}\n" + r"\newtheorem{" + name + "}"
            if sibling:
                declaration += "[" + prefix + sibling + "]{" + printed + "}"
            else:
                declaration += "{" + printed + "}[section]"
            theorem_declarations.append(declaration)
        self.chapters.append({"id": chapter, "title": title, "driver": source,
                              "body": body, "declarations": declarations,
                              "theorem_names": theorem_names,
                              "theorem_declarations": theorem_declarations,
                              "citations": citations})

    def label_map(self, chapter):
        used = {source.relative_to(ROOT).as_posix() for source in self.uses[chapter]}
        mapping = {f"ref:{item[0]}": f"ref:{item[0]}" for item in CHAPTERS}
        for record in self.label_records:
            if record["source"] in used:
                original = record["original"]
                if original in mapping and mapping[original] != record["destination"]:
                    raise ValueError(f"Ambiguous label {chapter}:{original}")
                mapping[original] = record["destination"]
        return mapping

    def rewrite(self, text, chapter, citations):
        mapping = self.label_map(chapter)
        def reference(match):
            if match[2] not in mapping:
                raise ValueError(f"Unresolved imported reference {chapter}:{match[2]}")
            return match[0].replace("{" + match[2] + "}", "{" + mapping[match[2]] + "}")
        text = REFERENCE.sub(reference, text)
        old_targets = set(re.findall(r"\\hypertarget\{([^}]+)\}", text))
        def label(match):
            final = mapping[match[1]]
            anchor = "" if match[1] in old_targets else r"\hypertarget{" + final + "}{}"
            return anchor + r"\label{" + final + "}"
        text = LABEL.sub(label, text)
        text = re.sub(r"\\(hypertarget|hyperlink)\{([^}]+)\}",
                      lambda m: "\\" + m[1] + "{" + mapping.get(m[2], m[2]) + "}", text)
        def cite(match):
            keys = [key.strip() for key in match[3].split(",")]
            missing = [key for key in keys if key not in citations]
            if missing:
                raise ValueError(f"Unresolved imported citations {chapter}: {missing}")
            return "\\" + match[1] + match[2] + "{" + ",".join(citations[key] for key in keys) + "}"
        return CITE.sub(cite, text)

    def render(self):
        output = [MARKER, r"\clearpage", r"\setcounter{chapter}{47}",
                  r"\setcounter{secnumdepth}{2}", r"\numberwithin{equation}{section}",
                  r"\part*{Complete proofs and specialized developments}",
                  r"\addcontentsline{toc}{part}{Complete proofs and specialized developments}"]
        for chapter in self.chapters:
            ident = chapter["id"]
            body = self.rewrite(chapter["body"], ident, chapter["citations"])
            for old, new in chapter["theorem_names"].items():
                body = body.replace(r"\begin{" + old + "}", r"\begin{" + new + "}")
                body = body.replace(r"\end{" + old + "}", r"\end{" + new + "}")
            macros = []
            for name, declaration in chapter["declarations"]:
                macros.extend(["\\let\\" + name + r"\relax", declaration])
            output.extend([r"\begingroup", r"\chapter{" + chapter["title"] + "}",
                           r"\hypertarget{ref:" + ident + "}{}" + r"\label{ref:" + ident + "}",
                           r"\renewcommand{\theHequation}{\theHsection.\arabic{equation}}",
                           *macros, body, r"\clearpage", r"\endgroup"])
        # Bibliography entries retain the local mathematical notation they used.
        output.extend([r"\backmatter", r"\begin{thebibliography}{999}"])
        chapter_lookup = {chapter["id"]: chapter for chapter in self.chapters}
        for _, entry, owner in self.bibliography:
            chapter = chapter_lookup[owner]
            entry = self.rewrite(entry, owner, chapter["citations"])
            # \bibitem itself must not be grouped: its label is written globally.
            head = BIBITEM.match(entry)
            if not head:
                raise ValueError("Malformed consolidated bibliography entry")
            macros = []
            for name, declaration in chapter["declarations"]:
                macros.extend(["\\let\\" + name + r"\relax", declaration])
            output.extend([head[0], r"\begingroup", *macros, entry[head.end():], r"\endgroup"])
        output.append(r"\end{thebibliography}")
        return "\n".join(output) + "\n"

    def write_map(self, original_text, final_text):
        inventory = []
        for source, record in sorted(self.inventory.items(), key=lambda pair: pair[1]["source"]):
            item = dict(record)
            item["used_by"] = [chapter for chapter, paths in self.uses.items() if source in paths]
            item["body_owner"] = self.first_owner.get(source)
            inventory.append(item)
        announcements = []
        for filename, owner in (("power-gadget/power-gadget.tex", "decoding-theory"),
                                ("dyadic-decoding/dyadic-decoding.tex", "decoding-theory")):
            path = self.editorial / filename
            self.read(path)
            announcements.append({"source": path.relative_to(ROOT).as_posix(),
                                  "sha256": _sha(path.read_bytes()),
                                  "disposition": "historical announcement; complete statements and proofs retained in shared fragments",
                                  "destination": "ref:" + owner})
        record = {
            "schema_version": 1,
            "generated_by": "code/build/consolidate_reference.py",
            "byline": "Alexander Kolpakov — Advent 2026",
            "policy": {"editorial_sources_unchanged": True,
                       "shared_body_fragments": "first source occurrence, with all later labels routed to that owner",
                       "specialist_bodies": "complete; no proof-environment-only extraction",
                       "theorem_and_citation_namespaces": "ref:<chapter-id>:<original-key>",
                       "article_appendices": "Additional proofs divider; book counters not reset",
                       "bibliography": "exact repeated entries shared; differing entries and operative locators retained",
                       "working_chapters": "original generated body preserved verbatim"},
            "generated_input_sha256": _sha(original_text.encode()),
            "generated_output_sha256": _sha(final_text.encode()),
            "chapters": [{"id": chapter["id"], "title": chapter["title"],
                          "driver": chapter["driver"].relative_to(ROOT).as_posix(),
                          "destination": "ref:" + chapter["id"],
                          "retained_proof_environments": len(re.findall(r"\\begin\{proof\}", chapter["body"])),
                          "retained_sections": len(re.findall(r"\\section\*?\{", chapter["body"]))}
                         for chapter in self.chapters],
            "source_inventory": inventory,
            "label_crosswalk": sorted(self.label_records, key=lambda item: (item["source"], item["original"])),
            "citation_crosswalk": self.bib_crosswalk,
            "shared_inputs_not_repeated": self.skipped,
            "announcement_crosswalk": announcements,
            "editorial_bridges": ["Companion and Small Carries proof-routing paragraphs updated without changing mathematical content",
                                  "Boudgoust--Gachon--Pellet-Mary approximate Hermite-SVP attribution and Theorem 3.1 locator retained from the announcement"],
        }
        path = ROOT / "notes/manuscript/CONSOLIDATION_MAP.json"
        serialized = json.dumps(record, indent=2, ensure_ascii=False, sort_keys=True) + "\n"
        if self.config.get("_update_consolidation_map", False):
            path.write_text(serialized)
        elif not path.is_file() or path.read_text() != serialized:
            raise ValueError("CONSOLIDATION_MAP.json is missing or stale; regenerate it explicitly with _update_consolidation_map=True")


def consolidate(text, config, flatten_callback, sources, changed):
    """Return one standalone book and regenerate its source/label crosswalk.

    ``flatten_callback(..., expand=False)`` records source hashes and rewrites
    local links using their original locations; this module owns input dedup.
    """
    if MARKER in text:
        raise ValueError("Reference is already consolidated")
    if text.count(r"\begin{document}") != 1 or text.count(r"\end{document}") != 1:
        raise ValueError("Expected a standalone generated reference")
    assembly = _Assembly(config, flatten_callback, sources, changed)
    for chapter in CHAPTERS:
        assembly.add_chapter(*chapter)
    preamble = [MARKER, r"\usepackage{amsthm,mathtools,enumitem}"]
    for chapter in assembly.chapters:
        preamble.extend(chapter["theorem_declarations"])
    preamble.append(r"\theoremstyle{plain}")
    result = text.replace(r"\begin{document}", "\n".join(preamble) + "\n" + r"\begin{document}", 1)
    insertion = assembly.render()
    if result.count(r"\backmatter") != 1:
        raise ValueError("Expected exactly one final reference backmatter marker")
    result = result.replace(r"\backmatter", insertion, 1)
    # Publication cleanup only: never rewrite the authored editorial inputs.
    result = re.sub(r"[ \t]+$", "", result, flags=re.M)
    if INPUT.search(result):
        raise ValueError("Consolidated reference contains an external TeX input")
    labels = LABEL.findall(result)
    if len(labels) != len(set(labels)):
        duplicates = sorted(label for label in set(labels) if labels.count(label) > 1)
        raise ValueError(f"Duplicate consolidated labels: {duplicates}")
    assembly.write_map(text, result)
    return result
