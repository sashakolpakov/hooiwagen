"""Read the two published registry indexes without rebuilding either one."""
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
    coverage = db.execute("""
        WITH bands(hall, rank, hnf_sha, q) AS (
            SELECT 'SVP', rank, hnf_sha, best_svp_q FROM benchmark_trials
            WHERE batch GLOB 'hooiwagen-stock-free/*' AND best_svp_q IS NOT NULL
            UNION ALL
            SELECT 'Approx-SVP', rank, hnf_sha, best_approx_q FROM benchmark_trials
            WHERE batch GLOB 'hooiwagen-stock-free/*' AND best_approx_q IS NOT NULL
        ), scores AS (
            SELECT DISTINCT hnf_sha, q FROM entries
        )
        SELECT b.hall, count(*), count(s.q), count(*) - count(s.q)
        FROM bands b JOIN dimension_opportunities d USING (hall, rank)
        LEFT JOIN scores s ON s.hnf_sha = b.hnf_sha AND s.q = b.q
        WHERE d.dimension_origin IN ('download', 'posted')
        GROUP BY b.hall ORDER BY b.hall DESC
    """).fetchall()
    certs, complete, shell_words = db.execute("""
        SELECT (SELECT count(*) FROM proofs.certificates),
               (SELECT count(*) FROM proofs.minima WHERE signed_shell_count IS NOT NULL),
               (SELECT count(*) FROM proofs.shell_words)
    """).fetchone()

    slots = []
    for hall in ('SVP', 'Approx-SVP'):
        slots.append((hall, *db.execute("""
            SELECT count(*), coalesce(sum(s.posting_count),0),
                   count(*) FILTER (WHERE s.posting_count > 0), count(*) FILTER (WHERE s.posting_count = 0),
                   count(*) FILTER (WHERE s.pending_comparison IN ('strict','shorter_exact_display_tied')),
                   count(*) FILTER (WHERE s.pending_comparison = 'vacant'),
                   count(s.pending_entry_id), count(m.hnf_sha)
            FROM strict_slot_status s JOIN dimension_opportunities d USING (hall, rank)
            LEFT JOIN entries e ON e.id = s.pending_entry_id
            LEFT JOIN proofs.minima m ON m.hnf_sha = e.hnf_sha AND m.minimum_q = e.q
            WHERE s.hall = ? AND d.dimension_origin IN ('download', 'posted')
        """, (hall,)).fetchone()))
    slots.append(('Total', *map(sum, zip(*(row[1:] for row in slots)))))
    listed, listed_ranks, examples, example_ranks = db.execute("""
        SELECT count(*) FILTER (WHERE d.dimension_origin IN ('download', 'posted')),
               count(DISTINCT s.rank) FILTER (WHERE d.dimension_origin IN ('download', 'posted')),
               count(*) FILTER (WHERE d.dimension_origin = 'online_generator'),
               count(DISTINCT s.rank) FILTER (WHERE d.dimension_origin = 'online_generator')
        FROM strict_slot_status s JOIN dimension_opportunities d USING (hall, rank)
        WHERE s.pending_entry_id IS NOT NULL
    """).fetchone()
    qualifiers = []
    for hall in ('SVP', 'Approx-SVP', None):
        counts = db.execute("""
            SELECT count(DISTINCT e.id), count(DISTINCT e.hnf_sha),
                   count(DISTINCT CASE WHEN m.hnf_sha IS NOT NULL THEN e.id END),
                   count(DISTINCT m.hnf_sha)
            FROM strict_qualified s JOIN entries e ON e.id = s.entry_id
            JOIN dimension_opportunities d USING (hall, rank)
            LEFT JOIN proofs.minima m ON m.hnf_sha = e.hnf_sha AND m.minimum_q = e.q
            WHERE d.dimension_origin IN ('download', 'posted') AND (? IS NULL OR s.hall = ?)
        """, (hall, hall)).fetchone()
        qualifiers.append((hall or 'Both', *counts))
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


def registry_summary(home, *, gains=False, theory=False):
    paths = (home / 'entries.sqlite3', home / 'certified-minima.sqlite3')
    # The writers publish complete SQLite files by atomic replacement. Verify that
    # the file identities used for the digests survive the entire read transaction.
    before = [p.stat() for p in paths]
    with closing(sqlite3.connect(paths[0].as_uri() + '?mode=ro', uri=True)) as db:
        db.row_factory = sqlite3.Row
        db.execute('ATTACH DATABASE ? AS proofs', (paths[1].as_uri() + '?mode=ro',))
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
