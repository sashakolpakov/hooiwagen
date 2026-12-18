"""Build copy-ready organizer comments from reviewed acquisitions and exact minima."""
from contextlib import closing
import re
import sqlite3

from hall_assessment import svp_limit
from strict_campaign import strict_observation
from verification import Basis, wire_bytes

REPOSITORY = "https://github.com/sashakolpakov/hooiwagen"
PROOF_ARCHIVE = (
    f"{REPOSITORY}/tree/darmstadt-submission-registry/code/experiments/"
    "coefficient-prime-panels/darmstadt/submissions/certified-minima"
)


def cutoff_limits(home, proofs, row, known):
    sha, rank, index, seed = row
    limits = known.get(sha)
    if limits is not None:
        return limits
    path = home / "inputs" / f"{sha}.hnf.gz"
    if not path.is_file():
        from certified_minima import source_path

        source = proofs.execute(
            """SELECT s.path FROM certificates c JOIN sources s ON s.source_id=c.hnf_source
               WHERE c.hnf_sha=? ORDER BY c.certificate_id LIMIT 1""", (sha,)
        ).fetchone()
        if source is None:
            raise ValueError(f"Certified fixture {index}/{seed} has no archived HNF")
        path = source_path(home, home / 'certified-minima', source[0])
    basis = Basis.read(wire_bytes(path))
    if (basis.sha, basis.rank, basis.index, basis.seed) != (sha, rank, index, seed):
        raise ValueError(f"Certified fixture HNF mismatch for {index}/{seed}")
    return svp_limit(rank, basis.column[0]), basis.cutoff


def add_cutoff_comments(db, home):
    db.execute("""CREATE TABLE certified_cutoff_comments(
        hnf_sha TEXT NOT NULL, hall TEXT NOT NULL, rank INTEGER NOT NULL,
        idx INTEGER NOT NULL, seed INTEGER NOT NULL, scope TEXT NOT NULL, cutoff_q TEXT NOT NULL,
        minimum_q TEXT NOT NULL, gap_q TEXT NOT NULL, certificate_id TEXT NOT NULL,
        proof_url TEXT NOT NULL, submission_comment TEXT NOT NULL,
        PRIMARY KEY(hnf_sha,hall))""")
    database = home / 'certified-minima.sqlite3'
    if not database.is_file():
        return {}
    limits = {sha: (int(svp), int(approx)) for sha, svp, approx in db.execute(
        'SELECT hnf_sha,svp_q_max,approx_q_max FROM hall_cutoffs WHERE svp_q_max IS NOT NULL')}
    listed_ranks = {rank for rank, in db.execute('SELECT DISTINCT rank FROM dimension_opportunities')}
    comments = {}
    with closing(sqlite3.connect(database.resolve().as_uri() + '?mode=ro', uri=True)) as proofs:
        for sha, rank, index, seed, q, certificate in proofs.execute("""
            SELECT m.hnf_sha,m.rank,m.conductor,m.seed,m.minimum_q,
                   (SELECT c.certificate_id FROM certificates c WHERE c.hnf_sha=m.hnf_sha
                    ORDER BY c.signed_shell_count IS NULL,c.certificate_id LIMIT 1)
            FROM minima m ORDER BY m.rank,m.conductor,m.seed
        """):
            low = int(q)
            bounds = cutoff_limits(home, proofs, (sha, rank, index, seed), limits)
            listed = rank in listed_ranks
            scope = 'listed_dimension' if listed else 'generator_only'
            input_kind = 'organizer' if listed else 'generator-only'
            for hall, bound in zip(('SVP', 'Approx-SVP'), bounds, strict=True):
                if low <= bound:
                    continue
                gap = low - bound
                note = (
                    f"On {input_kind} index {index}, seed {seed}, the certified shortest squared norm "
                    f"is {low:,}. The organizer {hall} squared cutoff is {bound:,}, which is "
                    f"{gap:,} below the minimum. No vector on this input can qualify for {hall}."
                )
                if certificate is None:
                    raise ValueError(f"Certified minimum {sha} has no proof record")
                db.execute('INSERT INTO certified_cutoff_comments VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
                           (sha,hall,rank,index,seed,scope,str(bound),str(low),str(gap),certificate,
                            PROOF_ARCHIVE,f"{note} Proof archive {PROOF_ARCHIVE}"))
                comments.setdefault(sha, []).append(note)
    return comments


def clock_text(cpu, elapsed, scope):
    def seconds(value):
        return f'{value:.6f}'.rstrip('0').rstrip('.') if 0 < value < .01 else f'{value:.2f}'

    scope = ' '.join(scope.split())
    scope = re.split(r'\.\s+(?:Independent generator receipt|Roster SHA256|Generator timing receipt)',
                     scope, maxsplit=1)[0].rstrip('.')
    text = f"Recorded timing was {seconds(cpu)} CPU seconds and {seconds(elapsed)} seconds elapsed."
    return f'{text} {scope[:1].upper()}{scope[1:]}.' if scope else text


def already_has_clock(note, cpu, elapsed):
    numbers = {float(match) for match in re.findall(r'(?<![\w.,])\d+(?:\.\d+)?(?![\w,]|\.\d)', note)}
    return all(any(round(value, digits) in numbers for digits in (2, 3, 4, 5, 6))
               for value in (cpu, elapsed))


def add_submission_comments(db, home, rows):
    cutoff = add_cutoff_comments(db, home)
    db.execute("""CREATE TABLE submission_comments(
        entry_id TEXT NOT NULL, source_sha TEXT NOT NULL, timing_sha TEXT,
        repository_url TEXT NOT NULL, submission_comment TEXT NOT NULL,
        PRIMARY KEY(entry_id,source_sha),
        FOREIGN KEY(entry_id,source_sha) REFERENCES acquisition_reviews(entry_id,source_sha)) WITHOUT ROWID""")
    clocks = {}
    for hnf, receipt, cpu, elapsed, scope in db.execute("""
        SELECT hnf_sha,timing_sha,measured_cpu_s,case_wall_s,clock_scope FROM benchmark_trials
        WHERE measured_cpu_s IS NOT NULL AND case_wall_s IS NOT NULL
    """):
        clocks.setdefault((hnf,receipt),set()).add((cpu,elapsed,scope or ''))
    entries = {r['id']: r for r in rows}
    for entry, source, supporting, q in db.execute(
        'SELECT entry_id,source_sha,supporting_sha,q FROM strict_pending ORDER BY entry_id,source_sha'
    ):
        record = entries[entry]
        hnf = record['hnf_sha']
        observation = strict_observation(record, source)
        method = observation['method'].rstrip('.')
        note = observation.get('form_note') or f"{method}. Squared norm {q}."
        receipt = None
        for sha in (source, supporting):
            matches = clocks.get((hnf,sha),set())
            if len(matches)==1:
                cpu,elapsed,scope = next(iter(matches))
                if 'basis refinement' in scope:
                    note = note.replace('Final search stage', 'Final recorded stage')
                if not already_has_clock(note,cpu,elapsed):
                    note = f'{note} {clock_text(cpu,elapsed,scope)}'
                receipt = sha
                break
        pieces = [note, *cutoff.get(hnf, ())]
        if hnf in cutoff:
            pieces.append(f'Proof archive {PROOF_ARCHIVE}')
        if REPOSITORY not in note:
            pieces.append(f'Hooiwagen repository {REPOSITORY}')
        db.execute('INSERT INTO submission_comments VALUES(?,?,?,?,?)',
                   (entry,source,receipt,REPOSITORY,' '.join(pieces)))
    db.execute("""CREATE VIEW strict_submission_comments AS
        SELECT s.*,c.timing_sha AS submission_timing_sha,c.repository_url,c.submission_comment
        FROM strict_pending s JOIN submission_comments c USING(entry_id,source_sha)""")
