"""Assemble the focused editions and link to their collected proofs."""

from urllib.parse import quote


REFERENCE_TITLE = "Integral metrics, tensor tags, and exact lattice readout"
MARKER = "% Six-title focused-article destinations."


def _link(config, destination, caption):
    base = config["repository_url"].rstrip("/") + "/"
    path = quote("manuscripts/reference/main.pdf", safe="/")
    return r"\href{" + base + path + "#nameddest=" + destination + "}{" + caption + "}"


def _insert_after(text, marker, addition):
    count = text.count(marker)
    if count != 1:
        raise ValueError(f"Focused-article marker must occur once ({count}): {marker}")
    return text.replace(marker, marker + "\n" + addition + "\n", 1)


def focused_article(text, title_id, config):
    """Return standalone TeX with precise reference links and intact proofs."""
    if MARKER in text:
        return text
    if title_id not in {
        "small-carries", "code-lattices", "random-principal-ideals",
        "cyclotomic-filters", "quantum-readout", "tensors-and-torsors",
    }:
        return text

    if title_id == "small-carries":
        old = (r"\noindent\textbf{Full paper.}" + "\n"
               "This article gives the proofs of the main results announced in\n"
               r"\emph{Exact closest vectors for power gadgets at arbitrary moduli} and" + "\n"
               r"\emph{Exact decoding of dyadic cyclotomic ideals beyond common subfield descent}." + "\n"
               r"The accompanying \emph{Reference Theory for Exact Lattice Decoding}" + "\n"
               "develops the module extensions, hidden metrics and further reductions.")
        if text.count(old) != 1:
            raise ValueError("Small Carries announcement paragraph changed")
        text = text.replace(old, "", 1)
        destination = "ref:decoding-theory"
    elif title_id == "code-lattices":
        # These independent applications have their supporting theorems in the volume.
        start = "% Begin collected edition supplement\n"
        end = "% End collected edition supplement\n"
        parts = text.split(start)
        if len(parts) == 1 or end in parts[0] or any(part.count(end) != 1 for part in parts[1:]):
            raise ValueError("Code Lattices supplements have unmatched editorial markers")
        text = parts[0] + "".join(part.split(end, 1)[1].lstrip("\n") for part in parts[1:])
        destination = "ref:code-lattices"
    elif title_id == "random-principal-ideals":
        destination = "ref:random-principal-ideals"
    elif title_id == "cyclotomic-filters":
        text = _insert_after(
            text, r"multiplying this \(\alpha\) by the indicated field element.",
            r"The \hyperlink{filter-worked-example}{degree-sixteen example} starts with "
            "the two input matrices and ends with the complete list of shortest vectors.")
        destination = "ref:cyclotomic-filters"
    elif title_id == "quantum-readout":
        # The preserved Quantum source also printed its author in the running head.
        text = text.replace(r"\fancyhead[R]{\small Alexander Kolpakov}", "", 1)
        destination = "ref:decoding-theory"
    else:
        destination = "ref:decoding-theory"

    note = (r"\par\smallskip\noindent Related material appears in "
            + _link(config, destination, REFERENCE_TITLE) + ".\n")
    if title_id != "small-carries":  # Its source already includes the disclosure.
        role = ("the exposition and the checks of the worked examples"
                if title_id in {"quantum-readout", "tensors-and-torsors"} else
                "the mathematical arguments, drafting and computational checks")
        note = r"\par\smallskip\noindent OpenAI Codex assisted with " + role + ".\n" + note
    return text.replace(r"\end{document}", note + r"\end{document}", 1).replace(
        r"\begin{document}", MARKER + "\n" + r"\begin{document}", 1)
