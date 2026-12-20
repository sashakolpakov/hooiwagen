"""Build copy-ready organizer comments from reviewed acquisitions and exact minima."""
from contextlib import closing
import json
import re
import sqlite3

from hall_assessment import svp_limit
from strict_campaign import strict_observation
from verification import Basis, wire_bytes

REPOSITORY = "https://github.com/sashakolpakov/hooiwagen"
GENERATOR = "https://www.latticechallenge.org/ideallattice-challenge/generator.php"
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
    """Read one proof snapshot for both the cutoff warnings and the Hall notes."""
    db.execute("""CREATE TABLE certified_cutoff_comments(
        hnf_sha TEXT NOT NULL, hall TEXT NOT NULL, rank INTEGER NOT NULL,
        idx INTEGER NOT NULL, seed INTEGER NOT NULL, scope TEXT NOT NULL, cutoff_q TEXT NOT NULL,
        minimum_q TEXT NOT NULL, gap_q TEXT NOT NULL, certificate_id TEXT NOT NULL,
        proof_url TEXT NOT NULL, submission_comment TEXT NOT NULL,
        PRIMARY KEY(hnf_sha,hall))""")
    database = home / 'certified-minima.sqlite3'
    if not database.is_file():
        return {}, {}
    limits = {sha: (int(svp), int(approx)) for sha, svp, approx in db.execute(
        'SELECT hnf_sha,svp_q_max,approx_q_max FROM hall_cutoffs WHERE svp_q_max IS NOT NULL')}
    dimensions = dict(db.execute('SELECT DISTINCT rank,dimension_origin FROM dimension_opportunities'))
    comments = {}
    minima = {}
    with closing(sqlite3.connect(database.resolve().as_uri() + '?mode=ro', uri=True)) as proofs:
        for sha, rank, index, seed, q, certificate in proofs.execute("""
            SELECT m.hnf_sha,m.rank,m.conductor,m.seed,m.minimum_q,
                   (SELECT c.certificate_id FROM certificates c WHERE c.hnf_sha=m.hnf_sha
                    AND c.minimum_q=m.minimum_q AND c.proof_domain='full_original_hnf'
                    ORDER BY c.signed_shell_count IS NULL,c.certificate_id LIMIT 1)
            FROM minima m ORDER BY m.rank,m.conductor,m.seed
        """):
            low = int(q)
            if certificate is None:
                raise ValueError(f"Certified minimum {sha} has no matching full-input proof")
            minima[sha] = (q, certificate)
            bounds = cutoff_limits(home, proofs, (sha, rank, index, seed), limits)
            origin = dimensions.get(rank)
            scope = ('online_generated_dimension' if origin == 'online_generator' else
                     'listed_dimension' if origin else 'generator_only')
            input_kind = 'organizer' if origin else 'generator-only'
            for hall, bound in zip(('SVP', 'Approx-SVP'), bounds, strict=True):
                if low <= bound:
                    continue
                gap = low - bound
                note = (
                    f"On {input_kind} index {index}, seed {seed}, the certified shortest squared norm "
                    f"is {low:,}. The organizer {hall} squared cutoff is {bound:,}, which is "
                    f"{gap:,} below the minimum. No vector on this input can qualify for {hall}."
                )
                db.execute('INSERT INTO certified_cutoff_comments VALUES(?,?,?,?,?,?,?,?,?,?,?,?)',
                           (sha,hall,rank,index,seed,scope,str(bound),str(low),str(gap),certificate,
                            PROOF_ARCHIVE,f"{note} Proof archive {PROOF_ARCHIVE}"))
                comments.setdefault(sha, []).append(note)
    return comments, minima


def minimum_note(q, minimum, hall, note, has_cutoff_warning):
    """Distinguish the organizer's category from an exact minimum on this HNF."""
    if minimum is None:
        if hall == 'SVP':
            return 'This word meets the SVP cutoff. No minimum certificate is linked to this input.'
        return ''
    grade, low = int(q), int(minimum)
    if grade < low:
        raise ValueError(f"Signed squared norm {grade} contradicts certified minimum {low}")
    if has_cutoff_warning:
        # The warning already states the certified minimum.
        return ''
    if grade > low:
        if str(grade) in note.replace(',', ''):
            return f'The certified minimum on this input is lower, at squared norm {low:,}.'
        return f'This entry has squared norm {grade:,}. The certified minimum on this input is {low:,}.'
    if (str(low) in note.replace(',', '') and
            re.search(r'certified squared (minimum|norm)', note, re.I)):
        return ''
    return f'This word attains the certified minimum on this input (squared norm {low:,}).'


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


def run_timing_receipt(home, hnf, source):
    """Resolve an original-input timing receipt named by a checked signed event."""
    path = home / 'evidence' / f'{source}.gz'
    if not path.is_file():
        return None
    try:
        proof = json.loads(wire_bytes(path))
    except (UnicodeDecodeError, json.JSONDecodeError):
        return None
    if not isinstance(proof, dict) or proof.get('hnf_sha') != hnf:
        return None
    run = proof.get('run')
    receipt = run.get('result_sha') if isinstance(run, dict) else None
    return receipt if isinstance(receipt, str) and re.fullmatch(r'[a-f0-9]{64}', receipt) else None


def add_submission_comments(db, home, rows):
    cutoff, minima = add_cutoff_comments(db, home)
    db.execute("""CREATE TABLE submission_comments(
        entry_id TEXT NOT NULL, source_sha TEXT NOT NULL, timing_sha TEXT,
        repository_url TEXT NOT NULL, submission_comment TEXT NOT NULL,
        certified_minimum_q TEXT, minimum_certificate_id TEXT,
        CHECK ((certified_minimum_q IS NULL) = (minimum_certificate_id IS NULL)),
        PRIMARY KEY(entry_id,source_sha),
        FOREIGN KEY(entry_id,source_sha) REFERENCES acquisition_reviews(entry_id,source_sha)) WITHOUT ROWID""")
    clocks = {}
    for hnf, receipt, cpu, elapsed, scope in db.execute("""
        SELECT hnf_sha,timing_sha,measured_cpu_s,case_wall_s,clock_scope FROM benchmark_trials
        WHERE measured_cpu_s IS NOT NULL AND case_wall_s IS NOT NULL
    """):
        clocks.setdefault((hnf,receipt),set()).add((cpu,elapsed,scope or ''))
    entries = {r['id']: r for r in rows}
    for entry, source, supporting, q, origin, hall in db.execute("""
        SELECT s.entry_id,s.source_sha,s.supporting_sha,s.q,d.dimension_origin,s.hall
        FROM strict_pending s JOIN dimension_opportunities d USING(hall,rank)
        ORDER BY s.entry_id,s.source_sha
    """):
        record = entries[entry]
        hnf = record['hnf_sha']
        observation = strict_observation(record, source)
        method = observation['method'].rstrip('.')
        note = observation.get('form_note') or f"{method}. Squared norm {q}."
        receipt = next((sha for sha in (source, supporting) if len(clocks.get((hnf, sha), ())) == 1), None)
        if receipt is None:
            linked = run_timing_receipt(home, hnf, source)
            if len(clocks.get((hnf, linked), ())) == 1:
                receipt = linked
        if receipt is not None:
            cpu, elapsed, scope = next(iter(clocks[hnf, receipt]))
            if 'basis refinement' in scope:
                note = note.replace('Final search stage', 'Final recorded stage')
            if not already_has_clock(note, cpu, elapsed):
                note = f'{note} {clock_text(cpu, elapsed, scope)}'
        pieces = [note, *cutoff.get(hnf, ())]
        low, certificate = minima.get(hnf, (None, None))
        if origin in ('download', 'posted'):
            detail = minimum_note(q, low, hall, note, hnf in cutoff)
            if detail:
                pieces.append(detail)
        else:
            low, certificate = None, None
        if origin == 'online_generator':
            pieces.append(f"The original input was downloaded from the organizer's online generator {GENERATOR}")
        if hnf in cutoff or certificate is not None:
            pieces.append(f'Proof archive {PROOF_ARCHIVE}')
        if REPOSITORY not in note:
            pieces.append(f'Hooiwagen repository {REPOSITORY}')
        db.execute('INSERT INTO submission_comments VALUES(?,?,?,?,?,?,?)',
                   (entry,source,receipt,REPOSITORY,' '.join(pieces),low,certificate))
    db.execute("""CREATE VIEW strict_submission_comments AS
        SELECT s.*,d.dimension_origin,c.timing_sha AS submission_timing_sha,c.repository_url,c.submission_comment,
               c.certified_minimum_q,c.minimum_certificate_id,
               CASE WHEN c.certified_minimum_q IS NULL THEN NULL
                    WHEN c.certified_minimum_q=s.q THEN 'at_minimum' ELSE 'above_minimum' END AS minimum_status
        FROM strict_pending s JOIN submission_comments c USING(entry_id,source_sha)
        JOIN dimension_opportunities d USING(hall,rank)""")
