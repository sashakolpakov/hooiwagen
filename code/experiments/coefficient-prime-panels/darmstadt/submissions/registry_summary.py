"""Read the two published registry indexes without rebuilding either one."""
from collections import Counter
from contextlib import closing
from hashlib import sha256
import sqlite3


def format_table(headers, rows):
    """Return a plain ASCII table, with labels on the left and figures on the right."""
    lines = [list(map(str, headers)), *[list(map(str, row)) for row in rows]]
    widths = [max(map(len, column)) for column in zip(*lines, strict=True)]
    lines.insert(1, ['-' * width for width in widths])
    return '\n'.join('  '.join(cell.ljust(width) if i == 0 else cell.rjust(width)
                               for i, (cell, width) in enumerate(zip(line, widths))).rstrip()
                     for line in lines)


# Resolve the origin in the view once per dimension. DISTINCT keeps the
# planner from inlining the posting lookup into every qualifying record.
LISTED = """
    SELECT DISTINCT hall, rank FROM dimension_opportunities
    WHERE dimension_origin IN ('download', 'posted')
"""


def slot_counts(db):
    """Read the slot view once and deduplicate selected ranks across both halls."""
    counts = {'SVP': Counter(), 'Approx-SVP': Counter()}
    listed, examples = [], []
    for hall, rank, origin, posts, comparison, entry, minimum in db.execute("""
        SELECT s.hall, s.rank, d.dimension_origin, s.posting_count, s.pending_comparison,
               s.pending_entry_id, m.hnf_sha IS NOT NULL
        FROM strict_slot_status s JOIN dimension_opportunities d USING (hall, rank)
        LEFT JOIN entries e ON e.id = s.pending_entry_id
        LEFT JOIN proofs.minima m ON m.hnf_sha = e.hnf_sha AND m.minimum_q = e.q
    """):
        if origin not in ('download', 'posted'):
            if origin == 'online_generator' and entry is not None:
                examples.append(rank)
            continue
        c = counts[hall]
        c['slots'] += 1
        c['posts'] += posts or 0
        c['occupied'] += (posts or 0) > 0
        c['vacant'] += posts == 0
        c['replace'] += comparison in ('strict', 'shorter_exact_display_tied')
        c['fill'] += comparison == 'vacant'
        c['minimum'] += minimum
        if entry is not None:
            c['ready'] += 1
            listed.append(rank)

    fields = ('slots', 'posts', 'occupied', 'vacant', 'replace', 'fill', 'ready', 'minimum')
    counts['Total'] = counts['SVP'] + counts['Approx-SVP']
    slots = [(hall, *(c[f] for f in fields)) for hall, c in counts.items()]
    return slots, len(listed), len(set(listed)), len(examples), len(set(examples))


def qualifier_counts(db):
    """Count each signed identity and each original input once, including across halls."""
    halls = ('SVP', 'Approx-SVP', 'Both')
    # Each qualifying row contributes to its own hall and the combined group.
    # A signed word or HNF may recur, so use DISTINCT within each group.
    rows = db.execute(f"""
        WITH listed AS ({LISTED}), groups(label) AS (VALUES ('SVP'), ('Approx-SVP'), ('Both'))
        SELECT g.label, count(DISTINCT e.id), count(DISTINCT e.hnf_sha),
               count(DISTINCT e.id) FILTER (WHERE m.hnf_sha IS NOT NULL), count(DISTINCT m.hnf_sha)
        FROM strict_qualified s JOIN entries e ON e.id = s.entry_id
        JOIN listed USING (hall, rank)
        LEFT JOIN proofs.minima m ON m.hnf_sha = e.hnf_sha AND m.minimum_q = e.q
        CROSS JOIN groups g WHERE g.label IN (s.hall, 'Both')
        GROUP BY g.label
    """)
    counts = {hall: values for hall, *values in rows}
    return [(hall, *counts.get(hall, (0, 0, 0, 0))) for hall in halls]


def format_census(db):
    inventory = []
    for label, hall_ids, proof_ids in (
        ('Signed words', 'SELECT id FROM entries',
         'SELECT witness_entry_id FROM proofs.certificates UNION SELECT entry_id FROM proofs.shell_words'),
        ('Original HNFs with words', 'SELECT DISTINCT hnf_sha FROM entries', 'SELECT hnf_sha FROM proofs.minima'),
    ):
        hall, proof, shared = db.execute(f"""
            WITH h(id) AS ({hall_ids}), p(id) AS ({proof_ids})
            SELECT (SELECT count(*) FROM h), (SELECT count(*) FROM p),
                   (SELECT count(*) FROM h JOIN p USING (id))
        """).fetchone()
        inventory.append((label, hall, proof, shared, hall + proof - shared))

    observations, sources = db.execute("""
        SELECT count(*), count(DISTINCT nullif(source_sha,'')) FROM observations
    """).fetchone()
    trials, timed, fixtures, timing_receipts = db.execute("""
        SELECT count(*), count(*) FILTER (WHERE measured_cpu_s IS NOT NULL AND case_wall_s IS NOT NULL),
               count(DISTINCT nullif(hnf_sha,'')), count(DISTINCT nullif(timing_sha,''))
        FROM benchmark_trials
    """).fetchone()
    # A trial can report two scores. Opposite signs and multiple observations
    # with the same score must not multiply the number of trial results.
    # Include length(q) so EXISTS can use all columns of the entry_input index.
    coverage = db.execute(f"""
        WITH listed AS ({LISTED}), bands(hall, rank, hnf_sha, q) AS (
            SELECT 'SVP', rank, hnf_sha, best_svp_q FROM benchmark_trials
            WHERE batch GLOB 'hooiwagen-stock-free/*' AND best_svp_q IS NOT NULL
            UNION ALL
            SELECT 'Approx-SVP', rank, hnf_sha, best_approx_q FROM benchmark_trials
            WHERE batch GLOB 'hooiwagen-stock-free/*' AND best_approx_q IS NOT NULL
        )
        SELECT b.hall, count(*), sum(EXISTS (
            SELECT 1 FROM entries e WHERE e.hnf_sha = b.hnf_sha
              AND length(e.q) = length(b.q) AND e.q = b.q
        ))
        FROM bands b JOIN listed USING (hall, rank)
        GROUP BY b.hall ORDER BY b.hall DESC
    """)
    coverage = [(hall, n, hits, n - hits) for hall, n, hits in coverage]
    certs, complete, shell_words = db.execute("""
        SELECT (SELECT count(*) FROM proofs.certificates),
               (SELECT count(*) FROM proofs.minima WHERE signed_shell_count IS NOT NULL),
               (SELECT count(*) FROM proofs.shell_words)
    """).fetchone()

    slots, listed, listed_ranks, examples, example_ranks = slot_counts(db)
    qualifiers = qualifier_counts(db)
    captures = [f'{hall}  {observed}  {digest}' for hall, observed, digest in db.execute(
        'SELECT hall, observed, snapshot_sha FROM active_captures ORDER BY hall')]
    return '\n'.join([
        'Signed inventory (word identities include the original HNF and the sign)',
        format_table(('Inventory', 'Hall', 'Proof', 'Shared', 'Distinct total'), inventory),
        f'Hall observations / distinct source receipts: {observations} / {sources}.',
        f'Trial rows / original HNFs / rows with both clocks / distinct timing receipts: '
        f'{trials} / {fixtures} / {timed} / {timing_receipts}.',
        f'Full-input certificates / complete first shells / signed shell entries: {certs} / {complete} / {shell_words}.', '',
        'Reported best scores in listed hooiwagen-stock-free trials',
        format_table(('Hall', 'Reported', 'Same HNF and score', 'Missing'), coverage),
        'Matching squared lengths alone cannot establish vector identity or method credit.', '',
        'Organizer standings in advertised or previously posted dimensions',
        format_table(('Hall', 'Slots', 'Postings', 'Occupied', 'Vacant', 'Replace', 'Fill', 'Ready', 'At minimum'), slots),
        f'Listed dimensions with selections = {listed_ranks} (pending slots = {listed}).',
        f'Unlisted dimensions with teaching examples = {example_ranks} (excluded slots = {examples}).',
        'At minimum counts ready vectors whose squared norm equals the certified minimum on the same HNF.', '',
        'Reviewed qualifying words on listed inputs',
        format_table(('Hall', 'Signed words', 'Inputs', 'Words at minimum', 'Inputs at minimum'), qualifiers), '',
        'Organizer snapshots (UTC and SHA-256)', *(captures or ['No organizer snapshot recorded.']),
    ])


def registry_summary(home, *, gains=False, theory=False, mmap=False):
    paths = (home / 'entries.sqlite3', home / 'certified-minima.sqlite3')
    # The writers publish complete SQLite files by atomic replacement. Verify that
    # the file identities used for the digests survive the entire read transaction.
    before = [p.stat() for p in paths]
    with closing(sqlite3.connect(paths[0].as_uri() + '?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute('ATTACH DATABASE ? AS proofs', (paths[1].as_uri() + '?mode=ro',))
        if mmap:
            # Connection-local. SQLite may lower this limit or disable mapping.
            db.execute('PRAGMA main.mmap_size=134217728')
        db.execute('PRAGMA query_only=ON')
        db.execute('BEGIN')
        report = format_census(db)
        if gains:
            from benchmark_gains import format_gains
            report += '\n\n' + format_gains(db, format_table)
        if theory:
            from registry_theory import format_theory
            report += '\n\n' + format_theory(db, home, format_table)
        pins = []
        for path in paths:
            digest = sha256()
            with path.open('rb') as source:
                for block in iter(lambda: source.read(1024 * 1024), b''):
                    digest.update(block)
            pins.append(f'{path.name}  {digest.hexdigest()}')
        for path, old in zip(paths, before):
            new = path.stat()
            if (old.st_dev, old.st_ino, old.st_size, old.st_mtime_ns) != (
                new.st_dev, new.st_ino, new.st_size, new.st_mtime_ns
            ):
                raise ValueError(f'{path.name} changed while reading the snapshot; rerun summary')
    return '\n'.join(['Registry snapshot (SHA-256)', *pins, '', report])
