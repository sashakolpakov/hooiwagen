"""Build the offline index of reviewed minimum proofs on original Darmstadt inputs."""
from collections import Counter
from contextlib import closing
import gzip
from itertools import permutations
import json
from math import prod
from pathlib import Path
import re
import sqlite3
import tempfile

from registry import atomic, dump, entry_id, fixture
from verification import Basis, digest, vector_text, wire_bytes


SCHEMA = """
PRAGMA foreign_keys=ON;
CREATE TABLE minima (
    hnf_sha TEXT PRIMARY KEY, rank INTEGER NOT NULL, conductor INTEGER NOT NULL,
    seed INTEGER NOT NULL, minimum_q TEXT NOT NULL, signed_shell_count INTEGER,
    witness_sha TEXT NOT NULL, witness_entry_id TEXT NOT NULL, witness TEXT NOT NULL,
    UNIQUE(rank,conductor,seed)
);
CREATE TABLE certificates (
    certificate_id TEXT PRIMARY KEY, hnf_sha TEXT NOT NULL REFERENCES minima,
    proof_kind TEXT NOT NULL, producer TEXT NOT NULL, minimum_q TEXT NOT NULL,
    signed_shell_count INTEGER, witness_sha TEXT NOT NULL, witness_entry_id TEXT NOT NULL,
    witness TEXT NOT NULL, proof_domain TEXT NOT NULL CHECK(proof_domain='full_original_hnf'),
    witness_provenance TEXT, hnf_source TEXT REFERENCES sources, signed_shell_sha256 TEXT
);
CREATE INDEX certificates_by_input ON certificates(hnf_sha);
CREATE TABLE sources (
    source_id TEXT PRIMARY KEY, path TEXT NOT NULL, sha256 TEXT NOT NULL
);
CREATE TABLE certificate_sources (
    certificate_id TEXT NOT NULL REFERENCES certificates,
    position INTEGER NOT NULL, source_id TEXT NOT NULL REFERENCES sources,
    selector TEXT NOT NULL, PRIMARY KEY(certificate_id,position)
);
CREATE TABLE shell_words (
    hnf_sha TEXT NOT NULL REFERENCES minima, vector_sha TEXT NOT NULL,
    entry_id TEXT NOT NULL, signed_vector TEXT NOT NULL, PRIMARY KEY(hnf_sha,vector_sha)
);
"""


def require(condition, message):
    if not condition:
        raise ValueError(message)


def source_path(home, folder, relative):
    path = Path(relative)
    require(not path.is_absolute(), f'absolute proof source path: {path}')
    # Published fixtures can be in sibling benchmark directories in this checkout.
    repo = next((p for p in (home, *home.parents) if (p / '.git').exists()), home)
    local = (folder / path).resolve()
    installed = (home / 'certified-minima' / path).resolve()
    path = local if local.exists() else installed
    require(path.is_relative_to(repo) or path.is_relative_to(folder),
            f'proof source outside manifest or repository: {relative}')
    return path


def descend(document, selector):
    require(isinstance(selector, list), 'source selector must be a JSON array')
    for key in selector:
        if type(key) is int and isinstance(document, list) and 0 <= key < len(document):
            document = document[key]
        elif isinstance(key, str) and isinstance(document, dict) and key in document:
            document = document[key]
        else:
            raise ValueError(f'missing proof source selector {selector!r}')
    return document


def matches(node, **fields):
    return isinstance(node, dict) and all(
        type(node.get(k)) is type(v) and node[k] == v for k, v in fields.items())


def find_record(nodes, **fields):
    for node in nodes:
        if matches(node, **fields):
            return node
    raise ValueError(f'missing matching proof record for {list(fields)}')


def word_identity(basis, word, q):
    basis.verify(word, q)
    text = vector_text(word)
    sha = digest(text.encode())
    return sha, entry_id(basis.sha, sha), text.rstrip('\n')


def check_published_cases(kind, basis, q, shell, evidence):
    # The published replay pins the entire set of original wires by compressed digest.
    replay = next((doc for doc, _ in evidence if isinstance(doc, dict) and
                   'full_search' in doc and 'signed_permutations' in doc and 'hashes' in doc), None)
    require(replay is not None, 'missing non-dyadic proof replay')
    archive_hash = replay['hashes']['cases.json.gz']
    cases = next((doc for doc, sha in evidence if sha == archive_hash), None)
    require(isinstance(cases, dict) and basis.seed == 0, 'non-dyadic input corpus mismatch')
    target = cases[str(basis.index)]
    require(target['sha256'] == digest(target['input_text'].encode()) == basis.sha
            and target['word'] in shell and len(shell) == 2, 'non-dyadic case or shell mismatch')
    conductor = basis.index if kind == 'published_non_dyadic_ball' else basis.index // 2
    source = cases[str(conductor)]
    record = find_record(replay['full_search'], conductor=conductor, squared_minimum=q, signed_firsts=len(shell))
    require(source['cap'] >= q and source['through'] == record['nonzero_through_cap']
            and record['visits'] > 0, 'incomplete non-dyadic source search')
    if kind == 'signed_isometry_transfer':
        require([conductor, basis.index] in replay['signed_permutations'], 'missing signed isometry')
        original = Basis.read(source['input_text'].encode())
        require(original.sha == source['sha256'] and original.index == conductor and original.seed == basis.seed
                and original.rank == basis.rank and original.column[0] == basis.column[0],
                'isometry source and target inputs disagree')
        original.verify(source['word'], q)


def check_rank_four_rotation_basis(basis, q, witness, shell, nodes):
    """Verify the supplied four-dimensional basis and exclude other shortest vectors."""
    require((basis.rank, basis.index) == (4, 8), 'expected a rank-four conductor-eight input')
    record = find_record(nodes, format='hooiwagen.archived-rank4-native-shell.v1',
                         hnf_sha=basis.sha, rank=4, index=8, seed=basis.seed,
                         minimum_q=q, complete=True, terminal_status=0)
    rotations = [tuple(witness)]
    for _ in range(3):
        w = rotations[-1]
        rotations.append((-w[-1], *w[:-1]))
    signed = set(rotations) | {tuple(-x for x in w) for w in rotations}
    require(len(signed) == 8 and signed == set(map(tuple, shell)), 'rotation shell mismatch')
    native = record['native_output']
    require(matches(native, minimum=q, mu=q) and all(
        sorted(words) == sorted(shell) for words in (native['signed_shell'], record['signed_shell'])
    ), 'native signed return differs from the manifest')

    # Membership and norms are checked against the original HNF by the importer.
    # Equal covolumes then certify that the rotations span the entire input.
    det = 0
    for order in permutations(range(4)):
        inversions = sum(a > b for i, a in enumerate(order) for b in order[i+1:])
        det += (-1)**inversions * prod(row[j] for row, j in zip(rotations, order))
    require(abs(det) == basis.column[0], 'rotations do not span the original HNF')
    # A coefficient vector other than zero or a signed unit has squared norm
    # at least two. Gershgorin's bound must put every such vector strictly above q.
    for i, row in enumerate(rotations):
        radius = sum(abs(sum(a*b for a, b in zip(row, other)))
                     for j, other in enumerate(rotations) if j != i)
        require(2*(q-radius) > q, 'rotation Gram bound does not certify this first shell')


def check_receipt(kind, basis, q, witness, shell, nodes, unwrapped_hashes, evidence):
    """Read the archived proof's own completion fields separately from the manifest."""
    sha, count = basis.sha, len(shell)
    require(bool(shell) == (kind != 'proved_one_vector'), 'proof kind and shell status disagree')
    coordinates = frozenset(tuple(word) for word in shell)
    if kind == 'proved_one_vector':
        receipt = find_record(nodes, hnf_sha256=sha, key=[basis.rank, basis.index, basis.seed], proved=True)
        stages = receipt['stages']
        require(len(stages) >= 2 and all(s.get('full_det') is True for s in stages[:-1]),
                'missing original full-basis determinant checks')
        require(matches(stages[-1], cmd=['fplll', '-a', 'svp', '-m', 'proved'], returncode=0, q=q),
                'proved SVP stage did not finish with this minimum')
        require(matches(receipt['best'], q=q) and receipt['best']['word'] == witness,
                'proved SVP witness disagrees with archived winner')
        replay = find_record(nodes, wire=sha, seed=basis.seed, complete=True, proved=True, q=q)
        require(replay['result_sha256'] in unwrapped_hashes, 'independent replay names another result')
        require(replay['signed_sha256'] == digest(dump(witness).encode()), 'independent witness mismatch')
    elif kind == 'archived_closed_ball':
        record = find_record(nodes, format='hooiwagen.archived-closed-ball.v1', complete=True, hnf_sha=sha,
                             rank=basis.rank, index=basis.index, seed=basis.seed, squared_minimum=q,
                             signed_shortest=count)
        result = record['archived_result']
        require(record['cap'] >= q and result['nodes'] > 0 and result.get('complete', True) is True
                and matches(result, input_sha256=sha, rank=basis.rank, cap=record['cap'], squared_minimum=q),
                'unfinished or different closed ball')
        grades = Counter()
        actual = set()
        for word in record['words']:
            grade, _ = basis.verify(word)
            require(q <= grade <= record['cap'], 'closed-ball grade outside reported limits')
            grades[str(grade)] += 1
            if grade == q:
                actual.add(tuple(word))
        require(len(record['words']) == len(set(map(tuple, record['words']))) == record['signed_count']
                and grades == record['grade_counts'] and actual == coordinates, 'closed-ball inventory mismatch')
    elif kind in ('published_dyadic_ball', 'published_rotated_ball'):
        if kind == 'published_dyadic_ball':
            record = find_record(nodes, input_sha256=sha, rank=basis.rank, squared_minimum=q, signed_shortest=count)
            require(record['cap'] >= q and record['population'] == sum(record['grade_counts'].values())
                    and min(map(int, record['grade_counts'])) == q and record['grade_counts'][str(q)] == count
                    and record['timing']['project']['nodes'], 'inconsistent completed dyadic ball')
        else:
            record = find_record(nodes, input_sha256=sha, status='complete', returncode=0,
                                 squared_minimum=q, shell_size=count)
            require(record['nodes'] > 0, 'missing completed traversal')
        require(digest(dump(sorted(shell)).encode()) == record['shell_sha256'], 'published signed shell differs')
    elif kind == 'sharded_rotation_ball':
        record = find_record([n for n in nodes if isinstance(n, dict) and 'shard_caps' in n],
                             source_sha=sha, rank=basis.rank, conductor=basis.index, seed=basis.seed,
                             minimum_squared=q, complete_signed_count=count)
        require(record['nodes'] > 0 and record['shard_caps'] and min(record['shard_caps']) >= q,
                'incomplete sharded proof')
        require(any(sha == record['shell_sha256'] and sorted(doc) == sorted(shell) for doc, sha in evidence),
                'sharded signed shell differs')
    elif kind == 'hnf_only_control_ball':
        record = find_record(nodes, original=sha, rank=basis.rank, conductor=basis.index, seed=basis.seed,
                             index=str(basis.column[0]), minimum=q, signed=count)
        require(record['cap'] >= q and min(record['nodes'], record['leaves']) > 0 and record['one'] in shell
                and record['all_sha256'] == digest(dump(sorted(shell)).encode()), 'control shell mismatch')
        require(record['reduced_basis_sha256'] in unwrapped_hashes, 'missing authenticated control basis')
    elif kind == 'rank_four_rotation_basis':
        check_rank_four_rotation_basis(basis, q, witness, shell, nodes)
    elif kind == 'streamed_reference_ball':
        record = find_record(nodes, hnf_sha=sha, n=basis.rank, seed=basis.seed, mu=q, signed_count=count,
                             nonzero_below=0)
        require(record['cap'] >= q and min(record['nodes_closed'], record['nodes_below']) > 0
                and set(map(tuple, record['signed_shell'])) == coordinates, 'incomplete reference shell')
    elif kind in ('published_non_dyadic_ball', 'signed_isometry_transfer'):
        check_published_cases(kind, basis, q, shell, evidence)
    else:
        raise ValueError(f'unsupported full original proof kind: {kind}')


def export_certified_minima(home, manifest_dir=None, destination=None):
    """Verify the archived manifest and atomically export its SQLite index. Return counts."""
    home = Path(home).resolve()
    folder = Path(manifest_dir or home / 'certified-minima').resolve()
    destination = Path(destination or home / 'certified-minima.sqlite3')
    manifest, index = folder / 'minima.jsonl', folder / 'sources.json'
    if not folder.exists() and manifest_dir is None:
        old_path = home / 'certified-minima.sqlite3'
        if old_path.exists():
            with closing(sqlite3.connect(old_path.as_uri() + '?mode=ro', uri=True)) as old:
                require(old.execute('SELECT count(*) FROM minima').fetchone() == (0,),
                        'missing manifest for a previously populated minimum database')
        records, sources = [], {}
    else:
        records = [json.loads(line) for line in manifest.read_text().splitlines() if line.strip()]
        sources = json.loads(index.read_text())
    decoded, hashes, raw = {}, {}, {}
    for identifier, info in sorted(sources.items()):
        data = source_path(home, folder, info['path']).read_bytes()
        require(digest(data) == info['sha256'], f'proof source digest mismatch: {identifier}')
        while data.startswith(b'\x1f\x8b'):
            data = gzip.decompress(data)
        raw[identifier] = data
        hashes[identifier] = digest(data)
    inputs, proofs, references, signed, bases = {}, {}, {}, {}, {}
    for row in records:
        sha = row['hnf_sha']
        require(isinstance(sha, str) and re.fullmatch('[0-9a-f]{64}', sha), 'invalid HNF SHA-256')
        require(row['domain'] == 'full_original_hnf', 'minimum is not proved on the full original HNF')
        if sha not in bases:
            path = home / fixture(sha)
            data = wire_bytes(path) if path.exists() else raw[row['hnf_source']]
            bases[sha] = Basis.read(data)
        basis = bases[sha]
        if row.get('hnf_source'):
            require(hashes.get(row['hnf_source']) == sha, 'archived HNF source mismatch')
        require((basis.rank, basis.index, basis.seed, basis.sha) ==
                (row['rank'], row['index'], row['seed'], sha), 'organizer HNF identity mismatch')
        q = int(row['minimum_q'])
        require(q > 0 and str(q) == str(row['minimum_q']), 'noncanonical minimum')
        witness = row['witness']
        witness_ids = word_identity(basis, witness, q)
        require(witness_ids[:2] == (row['witness_sha'], row['witness_entry_id']), 'witness identity mismatch')
        count = row['signed_shell_count']
        shell = row.get('signed_shell') or []
        shell_sha = None
        if count is not None:
            require(type(count) is int and count > 0 and len(shell) == count, 'complete shell count mismatch')
            words = set(map(tuple, shell))
            require(len(words) == count and tuple(witness) in words
                    and all(tuple(-x for x in w) in words for w in words), 'incomplete signed shell')
            shell_sha = digest(dump(sorted(shell)).encode())
            require(row.get('signed_shell_sha256', shell_sha) == shell_sha,
                    'manifest shell identity disagrees with signed coordinates')
            shell_rows = sorted(word_identity(basis, w, q) for w in shell)
            require(sha not in signed or signed[sha] == shell_rows, 'conflicting exact shells for one input')
            signed[sha] = shell_rows
        else:
            require(not shell, 'one-vector proof cannot assert a complete shell')
        proof_refs = []
        nodes = []
        for ref in row['proof_sources']:
            source, selector = ref['id'], ref.get('selector', [])
            if source not in raw:
                raise ValueError(f'unknown proof source {source}')
            if source not in decoded:
                try:
                    decoded[source] = json.loads(raw[source])
                except (UnicodeDecodeError, json.JSONDecodeError):
                    decoded[source] = None
            nodes.append(descend(decoded[source], selector))
            proof_refs.append((source, dump(selector)))
        require(proof_refs, 'missing proof sources')
        kind, producer = row['proof_kind'], row['producer']
        require(isinstance(producer, str) and producer.strip(), 'missing proof attribution')
        evidence = [(decoded[s], sources[s]['sha256']) for s, _ in proof_refs]
        check_receipt(kind, basis, q, witness, shell, nodes, {hashes[s] for s, _ in proof_refs}, evidence)
        if sha in inputs:
            previous_q, previous_witness = inputs[sha]
            require(previous_q == q, 'conflicting certified minima for one original HNF')
            inputs[sha] = q, min(previous_witness, witness_ids)
        else:
            inputs[sha] = q, witness_ids
        proof_refs = sorted(set(proof_refs))
        identifier = digest(dump([sha, kind, producer, witness_ids[0], proof_refs]).encode())
        proofs[identifier] = (identifier, sha, kind, producer, str(q), count, *witness_ids, row['domain'],
                              row.get('witness_provenance'), row.get('hnf_source'), shell_sha)
        references[identifier] = [(identifier, i, *ref) for i, ref in enumerate(proof_refs)]
    # Write a fresh database in deterministic key order. Keep the previous file until all checks pass.
    with tempfile.TemporaryDirectory() as tmp:
        dbfile = Path(tmp) / 'minima.db'
        with closing(sqlite3.connect(dbfile)) as db:
            db.executescript(SCHEMA)
            db.executemany('INSERT INTO sources VALUES(?,?,?)',
                           [(k, sources[k]['path'], sources[k]['sha256']) for k in sorted(sources)])
            for sha in sorted(inputs):
                q, witness_ids = inputs[sha]
                basis = bases[sha]
                shell = signed.get(sha, [])
                if shell:
                    require(witness_ids in shell and all(p[6:9] in shell for p in proofs.values() if p[1] == sha),
                            'a certified witness is absent from the complete shell')
                db.execute('INSERT INTO minima VALUES(?,?,?,?,?,?,?,?,?)',
                           (sha, basis.rank, basis.index, basis.seed, str(q), len(shell) or None, *witness_ids))
                db.executemany('INSERT INTO shell_words VALUES(?,?,?,?)', [(sha, *r) for r in shell])
            for identifier in sorted(proofs):
                db.execute('INSERT INTO certificates VALUES(?,?,?,?,?,?,?,?,?,?,?,?,?)', proofs[identifier])
                db.executemany('INSERT INTO certificate_sources VALUES(?,?,?,?)', references[identifier])
            db.commit()
            require(db.execute('PRAGMA integrity_check').fetchone() == ('ok',), 'SQLite integrity error')
        atomic(destination, dbfile.read_bytes())
    return {'inputs': len(inputs), 'certificates': len(proofs), 'complete_shells': len(signed),
            'shell_words': sum(map(len, signed.values()))}


def verify_certified_minima(home):
    """Recheck evidence and compare logical SQLite records to an isolated rebuild."""
    home = Path(home).resolve()
    path = home / 'certified-minima.sqlite3'
    with tempfile.TemporaryDirectory() as tmp:
        expected = Path(tmp) / 'expected.db'
        counts = export_certified_minima(home, destination=expected)
        with closing(sqlite3.connect(path.as_uri() + '?mode=ro', uri=True)) as db:
            db.execute('ATTACH DATABASE ? AS expected', (expected.as_uri() + '?mode=ro',))
            require(db.execute('PRAGMA main.integrity_check').fetchall() == [('ok',)], 'SQLite integrity error')
            require(not db.execute('PRAGMA main.foreign_key_check').fetchall(), 'SQLite foreign key error')
            tables = 'SELECT name FROM {schema}.sqlite_schema WHERE type=\'table\' ORDER BY name'
            actual = db.execute(tables.format(schema='main')).fetchall()
            require(actual == db.execute(tables.format(schema='expected')).fetchall(), 'SQLite table inventory mismatch')
            for (name,) in actual:
                # Compare derived schema semantics independently of SQLite's on-disk format.
                for pragma in ('table_info', 'foreign_key_list'):
                    require(db.execute(f'PRAGMA main.{pragma}({name})').fetchall() ==
                            db.execute(f'PRAGMA expected.{pragma}({name})').fetchall(),
                            f'certified minimum schema differs for {name}')
                for source, target in [('main', 'expected'), ('expected', 'main')]:
                    row = db.execute(f'SELECT * FROM {source}.{name} EXCEPT SELECT * FROM {target}.{name} LIMIT 1').fetchone()
                    require(row is None, f'certified minimum database differs in {name}')
                require(db.execute(f'SELECT count(*) FROM main.{name}').fetchone()
                        == db.execute(f'SELECT count(*) FROM expected.{name}').fetchone(),
                        f'certified minimum database has duplicate rows in {name}')
        return counts
