"""Compare completed, method-attributed runs with every stored public posting."""
import argparse
import csv
from collections import Counter
from math import isqrt
from pathlib import Path
import sqlite3
import sys


REGISTRY = Path(__file__).resolve().parents[3] / "entries.sqlite3"
SOURCES = ("project", "public_derived")
SCOPES = ("dimension", "same_input")


def comparisons(db):
    # Lengths are canonical nonnegative decimal strings in the archive.
    # Sorting by digit count first preserves their exact order.
    best = {}
    candidates = db.execute("""
        SELECT r.hall, i.rank, i.idx, i.seed, r.source_group, e.q,
               e.vector_file, e.id
        FROM routed_entries r
        JOIN entries e ON e.id = r.entry_id
        JOIN inputs i USING (hnf_sha)
        JOIN method_credit c ON c.entry_id = e.id
        WHERE (r.source_group = 'project' AND c.classification = 'hooiwagen_method')
           OR (r.source_group = 'public_derived' AND c.classification = 'public_derived')
        ORDER BY length(e.q), e.q, e.id
    """)
    for hall, rank, idx, seed, source, q, vector, entry in candidates:
        choice = int(q), vector, entry
        best.setdefault((hall, rank, source), choice)
        best.setdefault((hall, rank, source, idx, seed), choice)

    for posting in db.execute("""
        SELECT hall, position, rank, idx, seed, entrant, public_score, public_q,
               public_url, snapshot_sha FROM current_public_entries ORDER BY hall, position
    """):
        row = dict(posting)
        for source in SOURCES:
            key = row["hall"], row["rank"], source
            for scope in SCOPES:
                lookup = key if scope == "dimension" else (*key, row["idx"], row["seed"])
                candidate = best.get(lookup)
                prefix = f"{source}_{scope}_"
                row[prefix + "q"] = candidate[0] if candidate else ""
                row[prefix + "word"] = candidate[1] if candidate else ""
                row[prefix + "entry_id"] = candidate[2] if candidate else ""
                status = ""
                if candidate:
                    q = candidate[0]
                    score = (isqrt(4 * q) + 1) // 2
                    status = int(q < int(row["public_q"]) and score < row["public_score"])
                row[prefix + "strict_win"] = status
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", action="store_true", help="print the comparison for every posting as CSV")
    args = parser.parse_args()
    with sqlite3.connect(REGISTRY.as_uri() + "?mode=ro", uri=True) as db:
        db.row_factory = sqlite3.Row
        rows = list(comparisons(db))
    if args.rows:
        if rows:
            writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        return

    totals = Counter(row["hall"] for row in rows)
    counts = Counter()
    for row in rows:
        for scope in SCOPES:
            winners = [s for s in SOURCES if row[f"{s}_{scope}_strict_win"] == 1]
            for source in winners:
                counts[row["hall"], source, scope] += 1
            if winners:
                counts[row["hall"], "either", scope] += 1
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("hall", "postings", "source", *SCOPES))
    for hall in sorted(totals):
        for source in (*SOURCES, "either"):
            writer.writerow((hall, totals[hall], source, *(counts[hall, source, scope] for scope in SCOPES)))


if __name__ == "__main__":
    main()
