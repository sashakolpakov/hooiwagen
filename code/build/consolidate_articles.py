"""Add one-way reference destinations to the generated focused articles.

The preserved editorial TeX remains the authority for statements and proofs.
This transformation changes publication routing only: it replaces the obsolete
Small Carries announcement paragraph and adds links beside the relevant local
sections.  Destination names agree with consolidate_reference.py; they are
explicit PDF named destinations, not guessed printed theorem numbers.
"""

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


def _reference_note(config, destination, caption):
    return (r"\noindent\emph{Reference destination:} "
            + _link(config, destination, caption) + ".\n")


def focused_article(text, title_id, config):
    """Return standalone TeX with precise reference links and intact proofs."""
    if MARKER in text:
        return text
    if title_id not in {
        "small-carries", "code-lattices", "random-principal-ideals",
        "cyclotomic-filters", "quantum-readout",
    }:
        return text

    if title_id == "small-carries":
        old = (r"\noindent\textbf{Full paper.}" + "\n"
               "This article gives the proofs of the main results announced in\n"
               r"\emph{Exact closest vectors for power gadgets at arbitrary moduli} and" + "\n"
               r"\emph{Exact decoding of dyadic cyclotomic ideals beyond common subfield descent}." + "\n"
               r"The accompanying \emph{Reference Theory for Exact Lattice Decoding}" + "\n"
               "develops the module extensions, hidden metrics and further reductions.")
        new = (r"\noindent\textbf{Place in the collection.}" + "\n"
               "This article develops the complete algorithmic narrative and proofs\n"
               "for power gadgets and ideal decoding. The same authoritative proof\n"
               "fragments are integrated once in "
               + _link(config, "ref:decoding-theory", r"\emph{" + REFERENCE_TITLE + "}")
               + ", alongside the module extensions, hidden metrics and further\n"
               "reductions. The links below identify their reference destinations;\n"
               "the former Power Gadgets and Dyadic Cyclotomic Ideals announcements\n"
               "are preserved as historical editions.")
        if text.count(old) != 1:
            raise ValueError("Small Carries publication-routing paragraph changed")
        text = text.replace(old, new, 1)
        routes = [
            (r"\section{The congruence as a family of hyperplanes}",
             "ref:decoding-theory:thm:scalar", "The congruence as a family of hyperplanes"),
            (r"\section{When the coefficients belong to another lattice}",
             "ref:decoding-theory:thm:tensor", "When the coefficients belong to another lattice"),
            (r"\section{Two strings coupled by one multiplier}\label{sec:two-strings}",
             "ref:decoding-theory:sec:two-strings", "Two strings coupled by one multiplier"),
            (r"\label{sec:three-shifts}",
             "ref:decoding-theory:sec:three-shifts", "Two and three nonzero generator coefficients"),
            (r"\label{sec:trinomial-svp}",
             "ref:decoding-theory:sec:trinomial-svp", "Exact shortest vectors for trinomials of bounded coefficient height"),
            (r"\section{One lattice seen both ways}",
             "ref:small-carries", "Small Carries: algorithmic foundations and the gadget--ideal comparison"),
            (r"\section{Which ideals can we decode?}",
             "ref:decoding-theory:thm:ideal-product", "Exact decoding with signed prime factors"),
            (r"\section{The algorithm from an ideal basis}\label{sec:profile}",
             "ref:decoding-theory:sec:profile", "The algorithm from an ideal basis"),
            (r"\section{An arithmetic bound for the measured width}\label{sec:cost}",
             "ref:decoding-theory:sec:cost", "An arithmetic bound for the measured width"),
            (r"\section{Where the gain occurs}",
             "ref:decoding-theory", "Ideal-decoding examples and the two prime-sampling laws"),
            (r"\section{Shortest vectors for a uniform ring multiplier}\label{sec:uniform-graph}",
             "ref:decoding-theory:sec:uniform-graph", "Shortest vectors for a uniform ring multiplier"),
        ]
    elif title_id == "code-lattices":
        routes = [
            (r"\section{The two search problems}",
             "ref:code-lattices", "Code Lattices Without Coordinates"),
            (r"\section{Recovering a cube through the code hull}\label{sec:hull}",
             "ref:code-lattices:sec:hull", "Recovering a cube through the code hull"),
            (r"\section{Finding an isometry between two presentations}\label{sec:code-isometry}",
             "ref:code-lattices:sec:code-isometry", "Finding an isometry between two presentations"),
            (r"\label{sec:guarded-fibers}",
             "ref:code-lattices:sec:guarded-fibers", "Half-rate lattices with a growing minimum"),
        ]
    elif title_id == "random-principal-ideals":
        routes = [
            (r"\section{The problem}",
             "ref:random-principal-ideals", "Inside a Random Principal Ideal"),
            (r"\label{sec:acquisition}",
             "ref:random-principal-ideals:sec:acquisition", "Recovering a generator from its conjugate ratio and sum"),
            (r"\label{sec:random-principal-probability}",
             "ref:random-principal-ideals:sec:random-principal-probability", "The typical spectrum and the cost of exact enumeration"),
            (r"\section{Sparse ternary filters}\label{sec:sparse-ternary}",
             "ref:random-principal-ideals:sec:sparse-ternary", "Sparse ternary filters"),
        ]
    elif title_id == "cyclotomic-filters":
        text = _insert_after(
            text, "multiplying this \\(\\alpha\\) by the indicated field element.",
            r"For a numerical example, Section~\ref{filter-reader-coordinates} "
            "starts with a Gram matrix and works back to all its shortest vectors.")
        routes = [
            (r"\label{an-integer-congruence-from-an-ideal}",
             "ref:cyclotomic-filters:an-integer-congruence-from-an-ideal", "An integer congruence from an ideal"),
            (r"\label{reconstructing-and-distinguishing-the-filters}",
             "ref:cyclotomic-filters:reconstructing-and-distinguishing-the-filters", "Reconstructing and distinguishing the filters"),
            (r"\label{from-the-recovered-factors-to-all-minimizers}",
             "ref:cyclotomic-filters:from-the-recovered-factors-to-all-minimizers", "From the recovered factors to all minimizers"),
        ]
    else:
        # The primer is intentionally standalone. Link its lattice discussion
        # to actual structured algorithms, not to a nonexistent imported primer.
        marker = r"\section{How do we know the table covers a shortest vector?}"
        note = ("For structured lattice algorithms with proved coverage and explicit\n"
                "costs, see the reference volume's "
                + _link(config, "ref:decoding-theory", "chapter on exact lattice decoding")
                + ". The elementary examples here are self-contained.")
        text = _insert_after(text, marker, note)
        routes = []

    for marker, destination, caption in routes:
        text = _insert_after(text, marker, _reference_note(config, destination, caption))
    return text.replace(r"\begin{document}", MARKER + "\n" + r"\begin{document}", 1)
