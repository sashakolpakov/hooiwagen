"""Read the published follow-up records as data. Never extract or run their code."""
import base64
import gzip
from hashlib import sha256
import json


TENSOR = '7d09e2c83d43f905ebb5c06fd4b8e12b83ae09f4819cf6a6fe52b95145f6f68c'
LABELS = 'f3baa89f40055d464771b0f4a25ed0f0f9f61e4590e3efa347ff41af70e87fbc'


def checked_json(raw, digest):
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f'Archive digest mismatch for {digest}')
    return json.loads(raw)


def receipt(home, digest):
    path = home / 'evidence' / (digest + '.gz')
    return checked_json(gzip.decompress(path.read_bytes()), digest)


def check_trial(db, digest, batch, fixture, hnf, cutoff, cpu, wall):
    """Require the same timing, input, and full Approx cutoff in the Hall index."""
    rows = db.execute("""
        SELECT t.measured_cpu_s, t.case_wall_s, c.approx_q_max
        FROM benchmark_trials t
        JOIN inputs i USING (hnf_sha, rank, idx, seed)
        JOIN hall_cutoffs c USING (hnf_sha)
        WHERE t.timing_sha=? AND t.batch=? AND t.rank=? AND t.idx=? AND t.seed=?
          AND t.hnf_sha=? AND t.scored_rows=0
    """, (digest, batch, *fixture, hnf)).fetchall()
    if len(rows) != 1 or tuple(rows[0]) != (cpu, wall, str(cutoff)):
        raise ValueError(f'Trial, input or cutoff mismatch for {fixture} ({digest})')


def tensor_report(db, home):
    summary = receipt(home, TENSOR)
    outcome = summary['proof_outcomes']
    cutoff = outcome['modular_official_approx_q']
    prime, tensor = summary['stages'][:2]
    for stage in (prime, tensor):
        timing = receipt(home, stage['timing_sha256'])
        check_trial(db, stage['timing_sha256'], stage['batch'], (320, 425, 0),
                    summary['hnf_sha256'], cutoff, stage['case_cpu_s'], stage['case_wall_s'])
        if (timing['source_receipt_sha256'] != stage['source_receipt_sha256']
                or timing['hnf_sha256'] != summary['hnf_sha256']):
            raise ValueError('Timing and source receipt disagree')

    # The timing summary names the smaller public score. The two archived
    # bounds that support the full-ball statement are in the linked proof.
    archive = receipt(home, summary['replay']['archive_sha256'])
    source = tensor['source_receipt_sha256']
    proof_file, = [f for f in archive['files']
                   if f['path'].endswith('/proof.json') and f['sha256'] == source]
    proof = checked_json(base64.b64decode(proof_file['bytes_b64'], validate=True), source)
    public = outcome['tensor_rank_one_excluded_through_q']
    ranks = [v['rank'] for v in proof['integer_minor_checks_for_literal_signed_words']]
    if (proof['fixture'] != dict(rank=320, index=425, seed=0, hnf_sha256=summary['hnf_sha256'])
            or proof['exact_original_squared_caps']['Smith'] != public
            or not proof['prime_proof']['proved_prime']
            or (proof['outer']['dimension'], proof['child']['dimension']) != (5, 64)
            or any(int(proof[k]['integer_lower_q']) <= cutoff for k in ('outer', 'child'))
            or ranks != outcome['tensor_tested_flattening_ranks'] or ranks != [5] * 4):
        raise ValueError('Rank-320 evidence does not support the archived scope')
    return [
        'Tensor products and matrix rank on 320/425/0',
        'The 5 x 64 coefficient rearrangement preserves squared length. All four recorded arrays have rank 5.',
        f'The timing summary references public q={public:,}. The archived proof covers Approx q<={cutoff:,}.',
        'Nonzero rank-one lattice vectors are excluded throughout that ball. Ranks 2 through 4 remain open.',
        f"Tensor check {tensor['case_cpu_s']:.3f} CPU s / {tensor['case_wall_s']:.3f} elapsed s.",
        f"Separate primality check {prime['case_cpu_s']:.3f} CPU s / {prime['case_wall_s']:.3f} elapsed s.",
    ]


def label_row(db, home, case):
    fixture = case['fixture']
    digest = case['receipt_sha']
    record = receipt(home, digest)
    hnf = case['original_hnf_sha']
    cap = case['organizer_approx']
    cpu, wall = case['clocks']['cpu'], case['clocks']['wall']
    check_trial(db, digest, 'hooiwagen-arithmetic/original-root-hensel-labels',
                fixture, hnf, cap, cpu, wall)
    arithmetic = record['arithmetic']
    scope = case['scope']
    certified = {'full organizer ball': arithmetic['full_ball_unique_by_hensel_digits'],
                 'tagged words or canonical signed orbits':
                     arithmetic['canonical_or_tag_full_ball_unique_by_one_digit']}
    if (record['fixture'] != fixture or record['orig_hnf_sha'] != hnf
            or arithmetic['organizer_squared_approx'] != cap
            or not certified.get(scope) or case['label_digits'] != arithmetic['exponent'] - 1
            or record['numerical_searches'] or record['new_signed_words']):
        raise ValueError(f'Label receipt mismatch for {fixture}')
    inside = 0
    examples = record['archived_examples']
    for word in examples:
        row = db.execute('SELECT q FROM entries WHERE id=? AND hnf_sha=?',
                         (word['entry_id'], hnf)).fetchone()
        if row is None or int(row[0]) != word['q'] or (word['q'] <= cap) != word['within_organizer_approx']:
            raise ValueError(f'Unexpected signed example for {fixture}')
        inside += word['within_organizer_approx']
    if (inside, len(examples)) != (case['in_band_archived_examples'], case['signed_examples']):
        raise ValueError(f'Example counts disagree for {fixture}')
    return ('/'.join(map(str, fixture)), case['label_digits'], scope,
            f'{inside}/{len(examples)}', f'{cpu:.3f}', f'{wall:.3f}')


def format_theory(db, home, table):
    labels = receipt(home, LABELS)
    rows = [label_row(db, home, case) for case in labels['cases']]
    return '\n'.join([
        'Archived follow-up checks (receipt hashes and registry metadata, no proof rerun)',
        *tensor_report(db, home), '',
        'Torsors and supplied residue labels',
        table(('Rank/index/seed', 'Base-P digits', 'Uniqueness scope', 'In ball/supplied',
               'CPU s', 'Elapsed s'), rows),
        'A supplied label has at most one match in the stated scope. It may have none.',
        f"Label checks recorded {labels['numerical_searches']} searches, "
        f"{labels['new_signed_words']} new words and {labels['certified_minimum_additions']} new minima.",
        'These checks followed acquisition. They establish no speedup or share of the measured length gain.',
        f'Tensor evidence SHA-256  {TENSOR}', f'Label evidence SHA-256   {LABELS}',
    ])
