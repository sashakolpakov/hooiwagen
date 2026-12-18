"""Compare reviewed signed vectors with the best current posting on each original input."""

from collections import Counter
from decimal import Decimal
from fractions import Fraction


def _percent(reduction):
    pct = 100 * reduction
    return "<0.01%" if pct < Decimal("0.01") else f"{pct:.2f}%"


def _reductions(old, new):
    # Rationalize 1 - sqrt(new/old) to retain precision for near ties.
    q_drop = Decimal(old - new) / Decimal(old)
    length_drop = q_drop / (1 + (Decimal(new) / Decimal(old)).sqrt())
    return _percent(q_drop), _percent(length_drop)


def format_gains(db, format_table):
    # q is positive canonical decimal text. Length then text gives exact order.
    fixtures = db.execute("""
        WITH public AS (
            SELECT p.hall, p.rank, p.idx, p.seed, p.q, e.hnf_sha,
                   row_number() OVER (
                       PARTITION BY p.hall, p.rank, p.idx, p.seed
                       ORDER BY length(p.q), p.q, e.id IS NULL, p.position
                   ) AS place
            FROM organizer_postings p JOIN active_captures USING (hall, snapshot_sha)
            LEFT JOIN entries e ON e.id = p.matched_entry_id
        ), reviewed AS (
            SELECT DISTINCT s.hall, e.hnf_sha, e.q
            FROM strict_qualified s JOIN entries e ON e.id = s.entry_id
        ), best AS (
            SELECT *, row_number() OVER (
                PARTITION BY hall, hnf_sha ORDER BY length(q), q
            ) AS place FROM reviewed
        )
        SELECT p.hall, p.rank, p.idx, p.seed, p.hnf_sha, p.q, b.q
        FROM public p LEFT JOIN best b
          ON b.hall = p.hall AND b.hnf_sha = p.hnf_sha AND b.place = 1
        WHERE p.place = 1
    """)
    counts = Counter()
    leaders = {}
    public_inputs = {}
    gains = []
    for hall, rank, index, seed, hnf_sha, public_q, local_q in fixtures:
        public_q = int(public_q)
        key = (hall, rank)
        leaders[key] = min(leaders.get(key, public_q), public_q)
        if hnf_sha:
            public_inputs[hall, rank, hnf_sha] = public_q
        counts[hall, "posted"] += 1
        if local_q is None:
            continue
        local_q = int(local_q)
        counts[hall, "compared"] += 1
        if local_q < public_q:
            counts[hall, "shorter"] += 1
            gains.append((Fraction(local_q, public_q), hall, rank, index, seed, public_q, local_q))
        elif local_q == public_q:
            counts[hall, "equal"] += 1
        else:
            counts[hall, "longer"] += 1

    coverage = []
    for hall in ("SVP", "Approx-SVP"):
        posted = counts[hall, "posted"]
        compared = counts[hall, "compared"]
        coverage.append((hall, posted, compared, counts[hall, "shorter"], counts[hall, "equal"],
                         counts[hall, "longer"], posted - compared))
    output = ["Current postings grouped by hall and original input",
              format_table(("Hall", "Posted inputs", "Compared", "Shorter", "Equal", "Longer",
                            "No match"), coverage)]
    if gains:
        rows = []
        for _, hall, rank, index, seed, old, new in sorted(gains):
            leader = leaders[hall, rank]
            if new < leader:
                status = "beats on same input" if old == leader else "beats on other input"
            elif new == leader:
                status = "ties"
            else:
                status = "longer"
            rows.append((hall, rank, index, seed, old, new, *_reductions(old, new), status))
        output += ["", "Every same-input improvement, largest relative length reduction first",
                   format_table(("Hall", "Rank", "Index", "Seed", "Public q", "Reviewed q",
                                 "q drop", "Length drop", "Vs. rank leader"), rows)]
    replacements = []
    for hall, rank, index, seed, sha, q in db.execute("""
        SELECT p.hall, p.rank, p.idx, p.seed, e.hnf_sha, e.q
        FROM strict_pending p JOIN entries e ON e.id = p.entry_id
        WHERE p.comparison IN ('strict', 'shorter_exact_display_tied')
    """):
        old, new = leaders[hall, rank], int(q)
        same = public_inputs.get((hall, rank, sha)) == old
        row = (hall, rank, index, seed, old, new, *_reductions(old, new),
               "yes" if same else "no verified match")
        replacements.append((Fraction(new, old), row))
    if replacements:
        output += ["", "Pending dimension-leader replacements, largest relative length reduction first",
                   format_table(("Hall", "Rank", "Index", "Seed", "Leader q", "Reviewed q",
                                 "q drop", "Length drop", "Same leader HNF"),
                                [row for _, row in sorted(replacements)])]
    return "\n".join(output)
