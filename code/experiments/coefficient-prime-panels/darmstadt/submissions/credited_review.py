"""Export archived public-vector transformations for offline, attributed review."""
from collections import defaultdict
import io
from pathlib import Path
import re
import sqlite3

from exporter import HALL_LINKS, REVIEW_MEMBER, _check_archive, _json_bytes, _write_zip
from hall_assessment import display, provenance, svp_limit
from registry import HOME, atomic, audit, entry_id, fixture, load_rows, vecfile
from verification import Basis, digest, parse_vector, vector_text, wire_bytes

FORMAT = 'hooiwagen.darmstadt.credited-review.v1'
POSTING_URL = re.compile(
    r'https://www\.latticechallenge\.org/ideallattice-challenge/solution\.php'
    r'\?id=\d+&filename=(?:alpha)?svphalloffame\.txt'
)


class MissingProvenance(Exception):
    """Required source evidence is absent from the archive."""


def sources(obs, postings, current):
    # A posting's URL contains a rank position, which can change between captures.
    urls = set(POSTING_URL.findall(' '.join(obs.get(k, '') for k in ('link', 'method', 'note'))))
    snapshots = {p['snapshot_sha'] for p in postings if p['observed'] == obs.get('observed')}
    if not urls or not snapshots:
        raise MissingProvenance('Source URL or matching historical capture is unavailable')
    donors = []
    for url in sorted(urls):
        matches = [p for p in postings if p['snapshot_sha'] in snapshots and p['url'] == url]
        if len(matches) > 1:
            raise ValueError(f'Ambiguous source capture at {url}')
        if not matches or not matches[0]['matched_entry_id']:
            raise MissingProvenance(f'Signed source is unavailable for {url}')
        original = matches[0]
        payload = original['payload'].encode()
        word = parse_vector(original['payload'])
        if (digest(payload) != original['payload_sha']
                or digest(vector_text(word).encode()) != original['vector_sha']
                or sum(x*x for x in word) != int(original['q'])):
            raise ValueError(f'Captured signed donor disagrees with its receipt for {url}')
        if original['entrant'] not in obs['attribution']:
            raise ValueError(f'Source credit disagrees with the capture for {url}')
        now = next((p for p in current if p['hall'] == original['hall']
                    and p['matched_entry_id'] == original['matched_entry_id']
                    and p['entrant'] == original['entrant']), None)
        donor = {key: original[key] for key in ('rank', 'idx', 'seed', 'entrant', 'q', 'score',
                 'hall', 'payload_sha', 'vector_sha', 'snapshot_sha', 'matched_entry_id', 'url')}
        donor['current_url'] = now['url'] if now else None
        donors.append(donor)
    # Older transformation receipts sometimes pin the original bytes explicitly.
    quoted = obs.get('method', '') + ' ' + obs.get('note', '')
    pinned = set(re.findall(r'(?:"payload_sha256":\s*"|signed payload )([0-9a-f]{64})', quoted))
    if pinned and pinned != {d['payload_sha'] for d in donors}:
        raise ValueError('Recorded donor digest disagrees with the resolved historical posting')
    return donors


def verified_observation(home, row, rows, postings, current):
    observations = sorted((o for o in row['observations'] if provenance(o) == 'public_derived'),
                          key=lambda o: (o['source'].endswith('/manual-queue.json'), o['source'], o['method']))
    reasons = []
    for obs in observations:
        try:
            donors = sources(obs, postings, current)
            if not obs.get('source_sha'):
                raise MissingProvenance('Operation receipt is unavailable')
            checks = {row['id']: dict(row, observations=[obs])}
            for donor in donors:
                original = rows.get(donor['matched_entry_id'])
                if original is None:
                    raise MissingProvenance('Donor vector record is unavailable')
                if (original['vector_sha'], original['index'], original['seed'], original['q']) != (
                        donor['vector_sha'], donor['idx'], donor['seed'], donor['q']):
                    raise ValueError('Published donor identity mismatch')
                checks[original['id']] = original
            audit(home, list(checks.values()))
            return obs, donors
        except MissingProvenance as exc:
            reasons.append(str(exc))
        except FileNotFoundError as exc:
            reasons.append(f'Missing archive file {Path(exc.filename).name}')
    raise MissingProvenance(' / '.join(dict.fromkeys(reasons)) or 'Attribution evidence is unavailable')


def build(home, db):
    rows = {row['id']: row for row in load_rows(home / 'catalog.jsonl')}
    postings = [dict(p) for p in db.execute('SELECT * FROM organizer_postings')]
    captures = {r['hall']: r for r in db.execute('SELECT * FROM active_captures')}
    current = [p for p in postings if p['hall'] in captures
               and p['snapshot_sha'] == captures[p['hall']]['snapshot_sha']]
    leaders = defaultdict(list)
    for p in current:
        leaders[p['hall'], p['rank']].append(p)
    blocked = {r[0] for r in db.execute(
        "SELECT entry_id FROM submission_events WHERE lower(status) IN ('submitted','accepted','listed')")}
    blocked.update(p['matched_entry_id'] for p in postings if p['matched_entry_id'])
    pending = {tuple(r) for r in db.execute('SELECT hall,rank FROM review_candidates')}
    choices = defaultdict(list)
    for ident,hall in db.execute("""SELECT entry_id, hall FROM routed_entries
                  WHERE source_group='public_derived' AND hall IN ('SVP','Approx-SVP')"""):
        row = rows[ident]
        slot = hall, row['rank']
        public = leaders[slot]
        if ident in blocked or not public:
            continue
        q = int(row['q'])
        if q >= min(int(p['q']) for p in public) or display(q) >= min(p['score'] for p in public):
            continue
        choices[slot].append(row)

    entries = []
    waiting = []
    contents = {}
    for (hall, n), candidates in sorted(choices.items(), key=lambda pair: (-pair[0][1], pair[0][0])):
        for row in sorted(candidates, key=lambda item: (int(item['q']), item['id'])):
            try:
                word = parse_vector((home / vecfile(row)).read_text())
                opposite_sha = digest(vector_text([-v for v in word]).encode())
                if entry_id(row['hnf_sha'], opposite_sha) in blocked:
                    continue
                obs, donors = verified_observation(home, row, rows, postings, current)
                break
            except (MissingProvenance, FileNotFoundError) as exc:
                reason = (f'Missing archive file {Path(exc.filename).name}'
                          if isinstance(exc, FileNotFoundError) else str(exc))
                waiting.append(dict(hall=hall, rank=n, id=row['id'], q=row['q'], reason=reason))
        else:
            continue
        basis = Basis.read(wire_bytes(home / fixture(row['hnf_sha'])))
        small = svp_limit(n, basis.column[0])
        q = int(row['q'])
        if small is None or q > basis.cutoff or hall != ('SVP' if q <= small else 'Approx-SVP'):
            raise ValueError(f"Hall cutoff failed for {row['id']}")
        leader = min(leaders[hall,n], key=lambda p:(int(p['q']), p['position']))
        prefix = f"{hall}/rank-{n}/index-{row['index']}/seed-{row['seed']}"
        record = {k:row[k] for k in ('id','rank','index','seed','q','hnf_sha','vector_sha')}
        record.update(hall=hall, score=display(q), svp_cutoff=str(small), approx_cutoff=str(basis.cutoff),
                      sources=donors, method=obs['method'], attribution=obs['attribution'],
                      ideal_use=obs['ideal_use'], operation_evidence_sha=obs['source_sha'],
                      registry_observation=obs['source'], target_leader_q=leader['q'],
                      target_leader_score=leader['score'], target_leader_entry_id=leader['matched_entry_id'],
                      captured=leader['observed'], snapshot_sha=leader['snapshot_sha'],
                      also_in_project_queue=(hall,n) in pending, file=prefix+'/vector.txt',
                      form_file=prefix+'/form.txt')
        entries.append(record)
        contents[record['file']] = (home / vecfile(row)).read_bytes()
        contents[record['form_file']] = sheet(record)

    guide = [
        'Darmstadt credited results for offline review', '',
        'Each entry uses previously published vectors. Each sheet names the original contributor,',
        'identifies the source and gives the operation credited to Hooiwagen. The sheets document',
        'standings comparisons. Contributor permission and organizer acceptance are unconfirmed.', '',
        'One verified result per hall and dimension, ordered by decreasing dimension.', '',
    ]
    guide.extend(f"{r['form_file']}   score {r['score']} vs {r['target_leader_score']}" for r in entries)
    if waiting:
        guide.extend(['', 'Awaiting source evidence'])
        guide.extend(f"{r['hall']} rank {r['rank']}, squared length {r['q']}: {r['reason']}" for r in waiting)
    contents['START-HERE.txt'] = ('\n'.join(guide)+'\n').encode()
    manifest = {'format':FORMAT, 'entries':entries,
                'files':{name:digest(body) for name,body in sorted(contents.items())}}
    if waiting:
        manifest['pending_sources'] = waiting
    contents['manifest.json'] = _json_bytes(manifest)
    return contents,manifest


def sheet(r):
    lines = [
        f"{r['hall']}, rank {r['rank']}, target index {r['index']}, seed {r['seed']}",
        f"Squared length {r['q']}, displayed score {r['score']}.",
        f"Captured leader in this hall and dimension: {r['target_leader_q']} squared, displayed {r['target_leader_score']}.",
        f"Standings observed {r['captured']}. {HALL_LINKS[r['hall']]}",
        '', f"Recorded operation: {r['method']}", f"Credit: {r['attribution']}",
        f"Ideal structure as recorded: {r['ideal_use']}", '',
    ]
    for donor in r['sources']:
        q, source_q = int(r['q']), int(donor['q'])
        comparison = 'shorter' if q < source_q else 'longer' if q > source_q else 'equal in length'
        lines.extend([
            f"Original public entrant: {donor['entrant']}",
            f"Donor: {donor['hall']}, rank {donor['rank']}, index {donor['idx']}, seed {donor['seed']}.",
            f"Donor squared length {source_q}. The target is {comparison} compared with this donor.",
            f"Signed donor SHA-256: {donor['vector_sha']}",
            f"Source URL in historical capture {donor['snapshot_sha']}: {donor['url']}",
            f"Source URL in latest verified capture: {donor['current_url'] or 'unresolved'}", '',
        ])
    return ('\n'.join(lines)+'\n').encode()


def export_credited_review(home):
    """Regenerate a deterministic offline archive from a completed registry database."""
    with sqlite3.connect((home.resolve()/'entries.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
        db.row_factory = sqlite3.Row
        db.execute('BEGIN')
        contents,manifest = build(home, db)
    write_credited_archive(home, contents)
    return manifest


def write_credited_archive(home, contents):
    """Publish the exact contents returned by build via a single local rename."""
    out = home/'Darmstadt-Credited-Review.zip'
    if out.exists() or out.is_symlink():
        _check_archive(out, FORMAT, REVIEW_MEMBER)
    packed = io.BytesIO()
    _write_zip(packed, dict(sorted(contents.items())))
    atomic(out, packed.getvalue())


if __name__ == '__main__':
    result = export_credited_review(HOME)
    print(f"{len(result['entries'])} credited results")
