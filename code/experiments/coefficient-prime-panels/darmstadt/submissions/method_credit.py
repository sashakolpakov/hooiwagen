"""Attribute archived candidate production separately from stock baselines and proof."""
import csv
import gzip
import io
import json
from contextlib import closing, nullcontext
from functools import lru_cache
from pathlib import Path
import sqlite3

from hall_assessment import display, provenance
from registry import HOME, atomic, entry_id, fixture, load_rows, vecfile
from verification import Basis, cyclotomic, digest, parse_vector, vector_text, wire_bytes

NATIVE = 'hooiwagen_method'
STOCK = 'stock_baseline'
METHOD_AND_STOCK = 'hooiwagen_method_and_stock'
PROOF = 'proof_only'
UNKNOWN = 'unresolved'
PRIORITY = (NATIVE, STOCK, PROOF, UNKNOWN, 'public_derived', 'public_reference')

ORBIT_FORMAT = 'hooiwagen.coefficient-orbit.result.v1'
RANK16_FORMAT = 'hooiwagen.archived-rank16-replay.v1'
RANK16_EVIDENCE = 'e78b7caa169a723e1489b21b4d0fc1655c91f1830aa5cd3955041413e467a5e2'
PHASE_ARCHIVE = Path('benchmark-runs/2026-12-17/hooiwagen-readouts/archive-row-phase/retention.json')
PHASE_RETENTION = '9ae213b27911f6243fa9f945f3cd5c37fb559e5b99edfda6f9dfc3ce8a155253'
RANK220_RECEIPT = '0343c263e386e245ef7f81d9e15e43a836d88d1ead972ff3d4a4a10ccb710cb4'
RANK220_BASIS = 'caed27b9de2eec14752f99222c4acf8168288545dbfc9de0afe35077157bf0b0'
RANK220_HNF = 'ff9013348b0fc9d97f8d60a686d15fe77f3a3ef60795ed8f072de3398952f072'
RANK220_READER = '498d9d2b385da84f6cfca4564f63e00e452cc8d8de7e5a7aee7727807e2c8d26'
GENERATOR_CONTROL_RECEIPTS = {
    '0fb0091634cb5be9904a81435024855fc9ab20b16b846f6d78e78ee2bcf219b5',
    'c1bb309f9c83a7bd4fd1ad61ede5867c80a87e03e4f4250f295bc1cf96b0e29c',
}
REVIEWED_GUARDED_RETURNS = {
    '51a12d0fdcc1dfe461f469405cface6725bfc5b75590cbc13e87390614e2f3c1',
}
REVIEWED_CLOSED_BALL_RECEIPTS = {
    'a2dcf7c2c766065c3e096d0fc57aca2f5047747f08db45c1f2177465c4442bd9',
    '7ce418ecd98a674e77061a999d0fb6edd623e097872d345ca5c1b38101a4daf6',
    '6d1ac6bb1860d8aabe1db412870ecce5b639b9bddd19b954cdb2da26ee0e854d',
    '46c5ff2f28083e862194f9c1652ca9d6e04d4466ba6092ba0de5841bc78691a5',
    '4a368e892c9962be9d9e4c2739a3824047f275c2063d78e331fda8948d39fa00',
}
ARCHIVED_PHASE_RECEIPTS = {
    'd2cfdc9b84095f5c6120e980adf986b5bea756ff26e702cb425ee64687ed07b7',
    '125087fc74d214da4a3371647ea9233751f8a4e454dfcce1d6f7445efc0648a6',
    '25dc54117d846df5224334cf0bf234842df6dcb03503ea18f4c1e4253ef9fee8',
    # Signed rank-72 phase and literal-bank returns, verified against the five original inputs.
    'bc8b4085d20b88f4e88fbf71bb6057533caa3d14976b7fc4e6e20b285c9dbe3d',
    'dacb5924a974ecf90867124c8c0722141a985369d9d3995db28ace69014cdd77',
    '9500b84422b9ac0f6034b31980958c213912404449babde5b816c9a3e433319f',
    'fb068485abfc2e26bd4e43370613cf345f08bf44314bb80689c3dfc6050e650c',
    '698a448bda0a2de98f87e3608a0d8b101260a0ef0d43010bc535babea14e1beb',
    '550c5714ed3b9c6f3537e80c0f7fe860dd8756c8794896b2dac2c4e3532c9ab9',
    'e5c6fabe9f77fd3cfa9f459d2afcff0d5c89ad78f778e8a377dd0ce5e65ea433',
    '171af496d7390282c1fc28efad78c0f0a7a3bf0be97fc80a2749959d2e8ec365',
    'add37617f17ea18f7ce0ff0cfcfa1e875ed96476b96185416e2943c698223d60',
    'f55603360c0f8370dd24931aaea6d759cec9a0bf658836aae2a22fbf80f9ec89',
    '8dde82f91b642e087b7a94609cc99b545cc61d85898c639be5b98764edb96030',
    '99e1e0516d9adfcda05625a81fee2aa8c88851d8e317547d7677ae41f417f259',
}
ORBIT_SOURCE = '51284fa44115bc21a8c9e3fd0d8e7d9b51b88a48018eeb41a8b28b359fa9e406'
ORBIT_BUILDS = {
    '38a555c4fffbd0df9a9190545a07c1c2f1e6b75c85b45fe2e3852a82e4965d63',
    '80f22a7e56ab7f7b69afa903c6f64f92618904df988bccce36aa088ffe4697b4',
}


def recorded_shift(index, exponent, parent):
    """Verify the supplied identity only, with the signed organizer coordinates."""
    if type(exponent) is not int or not 0 <= exponent < index:
        raise ValueError('Orbit receipt has an invalid exponent')
    poly = cyclotomic(index)
    if len(parent)+1 != len(poly):
        raise ValueError('Orbit receipt has the wrong dimension')
    product = [0]*exponent + parent
    for i in range(len(product)-1,len(parent)-1,-1):
        factor = product[i]
        if factor:
            offset = i - len(parent)
            for j, coefficient in enumerate(poly):
                product[offset+j] -= factor * coefficient
    return product[:len(parent)]


def check_signed_shift(index, exponent, parent, returned):
    if recorded_shift(index, exponent, parent) != returned:
        raise ValueError('Signed output disagrees with its recorded exponent')


def has_public_parent(base, parent, records):
    opposite_sha = digest(vector_text([-x for x in parent]).encode())
    opposite = records.get(entry_id(base['hnf_sha'],opposite_sha),{})
    return any(provenance(o)!='project' for o in base['observations'] + opposite.get('observations',[]))


def check_orbit_receipt(home, row, receipt, word, records):
    base = records.get(receipt['input_id'])
    if base is None:
        raise ValueError(f'Unknown orbit source for {row["id"]}')
    parent = parse_vector((home/vecfile(base)).read_text())
    parent_sha = digest(vector_text(parent).encode())
    output_sha = digest(vector_text(word).encode())
    if (any(base[k]!=row[k] or row[k]!=receipt[k] for k in ('rank','index','seed','hnf_sha'))
            or parent_sha != base['vector_sha'] or parent_sha != receipt['input_sha']
            or entry_id(row['hnf_sha'],parent_sha) != receipt['input_id']
            or output_sha != row['vector_sha'] or output_sha != receipt['output_sha']
            or entry_id(row['hnf_sha'],output_sha) != row['id']
            or sum(x*x for x in parent) != int(base['q']) or int(base['q']) != int(receipt['input_q'])
            or sum(x*x for x in word) != int(row['q']) or int(row['q']) != int(receipt['output_q'])
            or vector_text(receipt['word']) != vector_text(word) or receipt['source_sha256'] != ORBIT_SOURCE):
        raise ValueError(f'Invalid signed orbit evidence for {row["id"]}')
    versioned = receipt.get('format') == ORBIT_FORMAT
    if versioned and (vector_text(receipt['input_word']) != vector_text(parent) or receipt['output_id'] != row['id']):
        raise ValueError(f'Invalid signed v1 orbit receipt for {row["id"]}')
    binary_sha = receipt['binary_sha256']
    if not isinstance(binary_sha,str) or len(binary_sha)!=64 or any(c not in '0123456789abcdef' for c in binary_sha):
        raise ValueError(f'Invalid binary digest for {row["id"]}')
    if binary_sha not in ORBIT_BUILDS:
        return UNKNOWN, 'The recorded binary digest does not match a reviewed orbit executable.'
    parent_sources = [o for o in base['observations'] if provenance(o)=='project']
    if not parent_sources or (versioned and not any(o['source_sha']==receipt['input_source_sha']
                                                   and o['source']==receipt['input_source'] for o in parent_sources)):
        raise ValueError(f'Unverified project source for {row["id"]}')
    if has_public_parent(base,parent,records):
        return UNKNOWN, 'The donor also has public provenance on this input.'
    exponent = receipt['output_exponent']
    check_signed_shift(row['index'],exponent,parent,word)
    if exponent and int(row['q']) < int(base['q']):
        return NATIVE, f'Project-input coefficient-orbit replay, exponent {exponent}, q {base["q"]} to {row["q"]}.'
    return UNKNOWN, 'Identity or non-improving replay supplies no method credit.'


def rank220_basis(home, raw):
    original = Basis.read(wire_bytes(home/fixture(RANK220_HNF)))
    if original.sha != RANK220_HNF or (original.rank, original.index, original.seed) != (220,253,0) or digest(raw)!=RANK220_BASIS:
        raise ValueError('Changed rank-220 input or prepared basis')
    rows = [parse_vector(line) for line in raw.decode('ascii').strip()[1:-1].strip().splitlines()]
    if len(rows)!=original.rank:
        raise ValueError('Incomplete rank-220 prepared basis')
    grades = [original.verify(w)[0] for w in rows]
    return original, rows, grades, {tuple(w) for w in rows}


def archive_phase_returns(home, sha, receipt):
    manifest = home / PHASE_ARCHIVE
    if not manifest.exists():
        return None
    raw = manifest.read_bytes()
    if digest(raw) != PHASE_RETENTION:
        raise ValueError('Changed archived phase inventory')
    pinned = json.loads(raw)['fixture_archive_sha256']
    key = receipt['fixture']
    name = '/'.join(('fixture-results', '-'.join(map(str, key)) + '.json.gz'))
    if pinned.get(name) != sha:
        return None
    basis = Basis.read(wire_bytes(home / fixture(receipt['hnf_sha'])))
    if (basis.sha != receipt['hnf_sha'] or list((basis.rank, basis.index, basis.seed)) != key
            or receipt['routine_sha'] != RANK220_READER):
        raise ValueError('Changed archived phase input or routine')

    matrices = {m['path']: [None] * basis.rank for m in receipt['matrices']}
    stock = set()
    for item in receipt['results']:
        parent = item['row']
        basis.verify(parent, item['q'])
        stock.add(tuple(parent))
        stock.add(tuple(-v for v in parent))
        if not item['sources']:
            raise ValueError('Archived phase donor has no stock row')
        for address in item['sources']:
            matrix, i, sign = address['matrix'], address['row'], address['row_sign']
            if (matrix not in matrices or type(i) != int or not 0 <= i < basis.rank
                    or type(sign) != int or sign not in (-1, 1) or matrices[matrix][i] is not None):
                raise ValueError('Invalid archived phase donor address')
            matrices[matrix][i] = [sign * x for x in parent]
    for m in receipt['matrices']:
        rows = matrices[m['path']]
        if m['rows'] != len(rows) or None in rows:
            raise ValueError('Incomplete archived phase donor matrix')
        # The original producers differ in whether they include a space before the closing bracket.
        lines = [vector_text(row) for row in rows]
        encoded = '[' + ''.join(lines) + ']\n'
        spaced = '[' + ''.join(line[:-2] + ' ]\n' for line in lines) + ']\n'
        if m['matrix_sha'] not in (digest(encoded.encode()), digest(spaced.encode())):
            raise ValueError('Archived phase donor matrix digest mismatch')
    evidence = {}
    for item in receipt['results']:
        word, parent, recipe = item['word'], item['row'], item['recipe']
        q, first = basis.verify(word, item['out_q'])
        if first != item['first_hnf_coefficient']:
            raise ValueError('Archived phase return has the wrong HNF coefficient')
        if len(recipe) == 2 and recipe[0] == 'rotate':
            check_signed_shift(basis.index, recipe[1], parent, word)
        elif len(recipe) == 4 and recipe[0] == 'two rotations' and type(recipe[2]) == int and recipe[2] in (-1, 1):
            a = recorded_shift(basis.index, recipe[1], parent)
            b = recorded_shift(basis.index, recipe[3], parent)
            if [x + recipe[2] * y for x, y in zip(a, b)] != word:
                raise ValueError('Archived signed two-rotation identity differs')
        else:
            raise ValueError('Unreviewed archived phase operation')
        overlap = tuple(word) in stock
        if (q < item['q'] or 'in_literal_banks' in item) and item.get('in_literal_banks') != overlap:
            raise ValueError('Archived phase stock overlap disagrees with the authenticated matrices')
        if q < item['q']:
            address = item['sources'][0]
            credit = METHOD_AND_STOCK if overlap else NATIVE
            reason = (f"Hooiwagen {recipe} on stock {address['matrix']} row {address['row']} "
                      f"(donor sign {address['row_sign']:+d}), q {item['q']} to {q}.")
        else:
            credit = STOCK if overlap else UNKNOWN
            reason = 'The recorded operation did not improve its stock donor.'
        evidence[tuple(word)] = credit, reason, q
    return basis, evidence


def acquisition(home, row, obs, evidence, word, records, archived_phases=None):
    group = provenance(obs)
    if group == 'public_derived':
        return 'public_derived', 'Uses a credited public donor.'
    if group is None:
        return 'public_reference', 'Archived public posting.'
    source = obs['source']
    q = int(row['q'])
    if '/archive-row-phase/fixture-results/' in '/' + source:
        sha = obs['source_sha']
        checked = archived_phases(sha) if archived_phases else archive_phase_returns(home, sha, evidence(sha))
        if checked is None:
            return UNKNOWN, 'This fixture is absent from the reviewed phase inventory.'
        basis, outputs = checked
        item = outputs.get(tuple(word))
        if (item is None or item[2] != q or row['hnf_sha'] != basis.sha
                or (row['rank'], row['index'], row['seed']) != (basis.rank, basis.index, basis.seed)
                or row['id'] != entry_id(basis.sha, digest(vector_text(word).encode()))):
            raise ValueError('Phase observation does not match its signed output and original input')
        return item[:2]
    receipt = evidence(obs['source_sha'])
    if obs['source_sha'] in GENERATOR_CONTROL_RECEIPTS:
        original = Basis.read(wire_bytes(home / fixture(row['hnf_sha'])))
        original.verify(word, q)
        if (receipt['one'] != word or receipt['minimum'] != q or original.sha != receipt['original']
                or original.sha != row['hnf_sha']
                or (receipt['rank'], receipt['conductor'], receipt['seed']) != (original.rank, original.index, original.seed)
                or (row['rank'], row['index'], row['seed']) != (original.rank, original.index, original.seed)
                or row['id'] != entry_id(original.sha, digest(vector_text(word).encode()))):
            raise ValueError('Generator control does not match its signed archived output and input')
        matrix_sha = receipt['reduced_basis_sha256']
        data = (home / 'certified-minima' / 'assets' / (matrix_sha + '.txt')).read_bytes()
        if digest(data) != matrix_sha:
            raise ValueError('Generator control has a changed stock basis')
        rows = [parse_vector(line) for line in data.decode('ascii').strip()[1:-1].strip().splitlines()]
        if len(rows) != original.rank or min(original.verify(r)[0] for r in rows) != receipt['cap']:
            raise ValueError('Generator control disagrees with its archived stock cap')
        overlap = word in rows or [-x for x in word] in rows
        credit = METHOD_AND_STOCK if overlap else NATIVE
        return credit, (f"Stock flatter and BKZ supplied the full basis and cap {receipt['cap']}. "
                        f"Hooiwagen's closed-ball enumeration returned this signed minimum at {q}.")

    def matches(item):
        return isinstance(item, dict) and item.get('word') == word

    if obs['source_sha']==RANK220_RECEIPT or source.endswith('/hooiwagen-returned-220/returned.json'):
        if (obs['source_sha'] != RANK220_RECEIPT or receipt['basis_sha256'] != RANK220_BASIS
                or receipt['fixture'] != [220,253,0] or receipt['hnf_sha256'] != RANK220_HNF
                or receipt['routine_sha256'] != RANK220_READER or row['hnf_sha'] != RANK220_HNF
                or (row['rank'],row['index'],row['seed']) != (220,253,0)):
            raise ValueError('Changed rank-220 return receipt or fixture')
        original, donors, grades, stock = evidence(RANK220_BASIS)
        item = next((r for r in receipt['strict_eligible_returns'] if matches(r)),None)
        if item is None or type(item['row']) is not int or not 0<=item['row']<len(donors):
            raise ValueError('Missing signed rank-220 return or invalid source row')
        i = item['row']
        if (item['q'] != q or original.verify(word) != (q,item['t0']) or grades[i] != item['donor_q']
                or not q < grades[i] or item['recipe'][0]!='rotate' or len(item['recipe'])!=2):
            raise ValueError('Rank-220 donor, grade or recorded operation disagrees')
        exponent = item['recipe'][1]
        check_signed_shift(253,exponent,donors[i],word)
        stock_match = tuple(word) in stock or tuple(-v for v in word) in stock
        if item['incoming_up_to_sign'] != stock_match:
            raise ValueError('Rank-220 stock attribution disagrees with the actual prepared rows')
        credit = METHOD_AND_STOCK if stock_match else NATIVE
        return credit, f'Prepared flatter row {i}, signed rotation {exponent}, q {grades[i]} to {q}; best literal q {min(grades)}.'
    if isinstance(receipt, dict) and receipt.get('format') == 'hooiwagen.archived-guarded-leaves.v1':
        if obs['source_sha'] not in REVIEWED_GUARDED_RETURNS:
            return UNKNOWN, 'The signed return awaits review of its recorded output.'
        record = next((item for item in receipt['records'] if matches(item)), None)
        if (any(receipt[k] != row[k] for k in ('rank', 'index', 'seed', 'hnf_sha'))
                or receipt['complete'] is not False or receipt['supplied_word'] is not False
                or receipt['exit_code'] != 1 or receipt['guard_reason'] != 'node budget exhausted'
                or record is None or record['kind'] != 'emitted_leaf'
                or record['entry_id'] != row['id'] or record['q'] != q
                or not 0 < q <= receipt['cap'] or not 1 <= record['line'] <= receipt['raw_emitted_lines']):
            raise ValueError('Signed result does not match a recorded return from the incomplete run')
        reason = f"Released Hooiwagen worker emitted this signed vector on line {record['line']} before reaching its node limit."
        if any(record['stock_terminal_rows_by_sign'].values()):
            return METHOD_AND_STOCK, reason + ' The archived stock bank also contains it up to sign.'
        return NATIVE, reason

    if isinstance(receipt,dict) and receipt.get('format') == 'hooiwagen.archived-closed-ball.v1':
        if obs['source_sha'] not in REVIEWED_CLOSED_BALL_RECEIPTS:
            return UNKNOWN, 'Closed-ball output is archived pending review of its acquisition evidence.'
        run = receipt['archived_result']
        words = receipt['words']
        ball_hash = digest(json.dumps(words,separators=(',',':')).encode())
        if (any(receipt[k] != row[k] for k in ('rank','index','seed','hnf_sha'))
                or receipt['complete'] is not True or receipt['supplied_word'] is not False
                or run['task'] != 'complete_closed_ball' or run['input_sha256'] != row['hnf_sha']
                or run['ball_sha256'] != ball_hash or run['population'] != len(words)
                or word not in words or q != sum(x*x for x in word) or q > run['cap']):
            raise ValueError('Signed result does not match the reviewed closed-ball return')
        if receipt.get('prepared_frame_file_sha256'):
            return NATIVE, f"Released Hooiwagen enumerator returned this vector on a verified full basis of the organizer lattice ({len(words)} signed returns through squared length {run['cap']})."
        return NATIVE, f"Released Hooiwagen enumerator returned this signed vector on the original HNF; {len(words)} words through squared length {run['cap']}."

    if isinstance(receipt,dict) and receipt.get('format') == 'hooiwagen.archived-phase-return.v1':
        if obs['source_sha'] not in ARCHIVED_PHASE_RECEIPTS:
            raise ValueError('Unreviewed archived bank receipt')
        if (any(receipt[k] != row[k] for k in ('rank','index','seed','hnf_sha'))
                or receipt['output_word'] != word or receipt['output_id'] != row['id']
                or receipt['output_q'] != q):
            raise ValueError('Archived bank receipt belongs to a different signed result')
        basis = Basis.read(wire_bytes(home / fixture(row['hnf_sha'])))
        parent, literal = receipt['input_word'], receipt['literal_word']
        input_q, _ = basis.verify(parent,receipt['input_q'])
        basis.verify(literal,receipt['literal_q'])
        check_signed_shift(row['index'],receipt['exponent'],parent,word)
        matches_stock = word == literal or word == [-x for x in literal]
        if q >= input_q or not receipt['exponent']:
            return (STOCK if matches_stock else UNKNOWN), 'The recorded phase did not shorten its source row.'
        reason = f"Phase {receipt['exponent']} shortened bank row {receipt['bank_row']} from {input_q} to {q}."
        if matches_stock:
            return METHOD_AND_STOCK, reason + f" Stock row {receipt['literal_row']} also returned this vector up to sign."
        return NATIVE, reason

    if isinstance(receipt,dict) and receipt.get('format') == RANK16_FORMAT:
        if obs['source_sha'] != RANK16_EVIDENCE:
            raise ValueError('Rank-16 shell receipt differs from the reviewed replay')
        docs = receipt['files']
        verified = json.loads(docs['verified.json'])
        panel = json.loads(docs['panel.json'])
        shell = json.loads(docs['signed-ball.json'])
        shell_sha = digest(json.dumps(shell,separators=(',',':')).encode())
        cold = [t for t in verified['cold_trials'] if t['arm']=='project']
        complete = [t for t in panel['trials'] if t['task']=='complete_closed_ball']
        if (row['hnf_sha'] != verified['input_sha256'] or panel['input_sha256'] != row['hnf_sha']
                or (row['rank'],row['index'],row['seed']) != (16,32,0) or q != verified['squared_minimum']
                or len(shell)!=32 or word not in shell or len(cold)!=3 or len(complete)!=6
                or not all(t['shell_sha256']==shell_sha and t['shell_size']==len(shell) for t in cold)
                or not all(t['status']=='complete' and t['ball_sha256']==shell_sha and t['population']==len(shell) for t in complete)
                or {t['engine'] for t in complete} != {'project','fplll'}):
            raise ValueError(f'Signed entry does not match the rank-16 trial outputs: {row["id"]}')
        return METHOD_AND_STOCK, 'Member of the cold Hooiwagen signed shell (three matching digests); supplied-cap stock fplll also returned the full shell.'
    if '/archived-small-orbits/records/project-' in source and (not isinstance(receipt,dict) or receipt.get('format') != ORBIT_FORMAT):
        raise ValueError(f'Invalid archived orbit receipt format for {row["id"]}')
    if isinstance(receipt,dict) and (receipt.get('format') == ORBIT_FORMAT
                                      or '/hooiwagen-replay/public-rotations/project-' in source):
        return check_orbit_receipt(home,row,receipt,word,records)
    if source.endswith('/hooiwagen-existing-84-128/results.json.gz') and isinstance(receipt,list):
        for item in receipt:
            if item['hnf_sha'] != row['hnf_sha'] or item['after'] != word or not item['novel_shorter']:
                continue
            base = records[item['id']]
            parent = item['before']
            parent_sha = digest(vector_text(parent).encode())
            if (any(base[k]!=row[k] or row[k]!=item[k] for k in ('rank','seed','index','hnf_sha'))
                    or entry_id(row['hnf_sha'],parent_sha)!=base['id'] or parent_sha!=base['vector_sha']
                    or sum(x*x for x in parent)!=int(base['q']) or item['before_q']!=int(base['q'])
                    or sum(x*x for x in word)!=q or item['q']!=q or not 0 < q < item['before_q']):
                raise ValueError(f'Invalid archived project-parent receipt for {row["id"]}')
            if has_public_parent(base,parent,records):
                return UNKNOWN, 'The donor also has public provenance on this input.'
            kind, exponent = item['recipe']
            if kind=='rotate':
                check_signed_shift(row['index'],exponent,parent,word)
                return NATIVE, f'Signed project-parent phase {exponent}, q {base["q"]} to {q}.'
        return UNKNOWN, 'No verified shortening receipt matches this signed word.'

    if '/leaderboard-campaign/' in source:
        if isinstance(receipt, dict):
            if '/hooiwagen-form-returns/' in source:
                for item in receipt.get('results', []):
                    if not matches(item):
                        continue
                    literal = item['source_word']
                    recipe = item['recipe']
                    if (receipt['hnf'] != row['hnf_sha'] or receipt['key'] != [row['rank'],row['index'],row['seed']]
                            or len(literal) != row['rank'] or sum(x*x for x in literal) != item['input_q']
                            or item['q'] != q or not receipt['reader_sha'] or not item['source_basis_sha']):
                        raise ValueError(f'Invalid signed basis-row receipt for {row["id"]}')
                    if recipe[0]=='rotate' and recipe[1] % row['index'] and q < item['input_q']:
                        return NATIVE, f'{item["stage"]} row {item["source_row"]}, rotation {recipe[1]}, q {item["input_q"]} to {q}.'
                    return STOCK, 'The stored output is the literal basis row or an identity read.'
            for stage in receipt.get('stages', []):
                if not isinstance(stage,dict):
                    continue
                phase, literal = stage.get('phase'), stage.get('literal')
                if matches(phase) and literal and phase['phase'] % row['index'] and q < literal['q']:
                    return NATIVE, f'Phase {phase["phase"]}, bank row {phase["bank_row"]}; best literal q {literal["q"]}.'
            arms = receipt.get('arms')
            for arm in arms if isinstance(arms,list) else ():
                if not isinstance(arm,dict) or not matches(arm.get('phase')) or not arm.get('phase_recipe'):
                    continue
                bank_row, recipe = arm['phase_recipe']
                if recipe[0]=='rotate' and recipe[1] % row['index'] and q < arm['raw']['q']:
                    return NATIVE, f'{arm["source"]}, row {bank_row}, rotation {recipe[1]}; best literal q {arm["raw"]["q"]}.'
            phase, literal = receipt.get('phase'), receipt.get('stock')
            if matches(phase) and literal and phase.get('rotation',0) % row['index'] and q < literal['q']:
                return NATIVE, f'Rotation {phase["rotation"]} of project sieve output; best literal q {literal["q"]}.'
        families = ('/stock-list-164/', '/stock-literal-', '/stock-two-hall-', '/fresh58/',
                    '/fresh-stock-wide/', '/fresh54/', '/fresh-low/', '/fresh-mid/', '/fresh54-stock/')
        if any(f in source for f in families) or source.endswith(('-cold.json','-trial.json','-svp.json')):
            return STOCK, 'Recorded stock output or identity phase read. No separately verified nonidentity acquisition.'

    if isinstance(receipt,list):
        for item in receipt:
            if not matches(item) or 'i' not in item or 'j' not in item:
                continue
            correction = item.get('head_delta',item.get('correction',[]))
            if isinstance(correction,list) and any(correction):
                return NATIVE, f'Signed pair {item["i"]}, {item["j"]}; nonzero integral head adjustment (l1={sum(map(abs,correction))}).'
            if (source.endswith('/direct-words.json') and item['i']!=item['j']
                    and item.get('sign') in (-1,1) and item.get('hnf')==row['hnf_sha']):
                return NATIVE, f'Direct signed combination of distinct terminal rows {item["i"]} and {item["j"]}; no head correction claimed.'
    if isinstance(receipt,dict):
        if (matches(receipt) and '/ideal-reconstruction/anchor-' in source and
                receipt.get('conductor')==row['index'] and receipt.get('best')==q < receipt['basis_min']):
            recipe = receipt['recipe']
            if recipe['kind']=='field-root':
                exponent, bank_row = divmod(recipe['index'],row['rank'])
                if exponent % row['index']:
                    return NATIVE, f'Original-input phase {exponent} of reduced row {bank_row}; literal basis minimum {receipt["basis_min"]}.'
            if recipe['kind']=='pair' and recipe['a']!=recipe['b'] and recipe['sgn'] in (-1,1):
                return NATIVE, f'Signed pair of project-source phases {recipe["a"]}, {recipe["b"]}; literal minimum {receipt["basis_min"]}.'
        if matches(receipt) and 'i' in receipt and 'j' in receipt and any(receipt.get('correction',[])):
            return NATIVE, f'Signed rows {receipt["i"]}, {receipt["j"]}; recorded nonzero head correction.'
        if matches(receipt) and 'pair' in receipt and 'source' in receipt:
            raw_pairs = evidence(receipt['source'])
            if isinstance(raw_pairs,list):
                for p in raw_pairs:
                    if matches(p) and [p.get('i'),p.get('j'),p.get('sign')]==receipt['pair'] and any(p.get('head_delta',[])):
                        return NATIVE, f'Pair {receipt["pair"]}; {len(p["head_delta"])} head coordinates, l1={sum(map(abs,p["head_delta"]))}.'
        # These acquisition families have signed endpoint and published frame checks.
        if matches(receipt) and '/full512-wave/focus224/' in source and len(receipt.get('coeff224',[]))==224:
            tail = sum(bool(c) for c in receipt['coeff224'][112:])
            if tail:
                return NATIVE, f'Projected windows on 224 rows before stock G6K; {tail} added coefficients nonzero.'
        if matches(receipt) and '/full256-cold/' in source and any('/'+p in source for p in ('deep-256-','wide-256-','direct-slab-256-','slab-256-')):
            return NATIVE, 'Recorded projected-panel input to stock sieve; see ../benchmarks/rank256-cold/README.md.'
        if matches(receipt) and '/full256-cold/' in source and any('/'+p in source for p in ('direct-256-','direct-whole-256-','whole-256-')):
            return STOCK, 'Direct or conventional whole-frame comparison and stock readout.'
        if matches(receipt) and '/full512-wave/heads/' in source and receipt.get('solver') in ('minus','plus'):
            return NATIVE, f'Wave-prepared frame and {receipt["solver"]} metric with pinned input and endpoint.'
        if '/streamed-first/small/reference-' in source and receipt.get('stock_signed') == word:
            return PROOF, 'Stock fplll supplied this archived word; separate shell proof verified the minimum.'
        if '/pump-return/' in source and '-ordinary/signed.json' in source and any(matches(receipt.get(k)) for k in ('all','fresh')):
            return UNKNOWN, 'Ordinary G6K on a previously acquired BKZ62 frame; this signed readout does not establish method-specific acquisition.'
    if source.endswith('/shortest-vectors.json.gz') or 'complete first shell' in obs['method'] or 'complete signed enumeration' in obs['method']:
        return PROOF, 'The archived shell alone does not distinguish the acquisition of this particular vector.'
    return UNKNOWN, 'Endpoint recorded; method-specific acquisition requires more specific signed evidence.'


def classify_entries(home, db=None, rows=None, only_ids=None):
    """Return credit by ID. Pass the staged catalog rows before their replacement on disk."""
    home = Path(home)
    if rows is None and db is None:
        rows = load_rows(home/'catalog.jsonl')
    if rows is None:
        # Staged rebuilds may contain inputs that are not yet in the on-disk catalog.
        rows = [dict(r,observations=[]) for r in db.execute("""SELECT e.id,e.q,e.vector_sha,e.hnf_sha,
                    i.rank,i.idx AS 'index',i.seed FROM entries e JOIN inputs i USING(hnf_sha)""")]
        by_id = {r['id']:r for r in rows}
        grouped = {}
        for ident, source_group in db.execute('SELECT entry_id,source_group FROM routed_entries'):
            grouped.setdefault(ident,set()).add(source_group)
        for obs in db.execute('SELECT * FROM observations'):
            o = dict(obs)
            group = grouped.get(o['entry_id'],set())
            if len(group)==1 and o['disposition']!='reference':
                o['source_group'] = next(iter(group))
            by_id[o['entry_id']]['observations'].append(o)
    records = {r['id']:r for r in rows}
    selected = records.keys() if only_ids is None else dict.fromkeys(only_ids).keys()
    missing = selected - records.keys()
    if missing:
        raise ValueError(f'Missing archived record {min(missing)}')

    @lru_cache(maxsize=16)
    def evidence(sha):
        raw = wire_bytes(home/'evidence'/(sha+'.gz'))
        if digest(raw) != sha:
            raise ValueError(f'Changed evidence {sha}')
        if sha == RANK220_BASIS:
            return rank220_basis(home,raw)
        if raw.startswith(b'\x1f\x8b'):
            raw = gzip.decompress(raw)
        if not raw.lstrip().startswith((b'{',b'[')):
            return None
        try:
            return json.loads(raw)
        except (UnicodeDecodeError,json.JSONDecodeError):
            return None  # Includes literal signed output matrices.

    @lru_cache(maxsize=None)
    def archived_phases(sha):
        return archive_phase_returns(home, sha, evidence(sha))

    @lru_cache(maxsize=None)
    def signed_credit(ident):
        r = records[ident]
        word = parse_vector((home/vecfile(r)).read_text())
        audits = []
        for o in r['observations']:
            label, reason = acquisition(home,r,o,evidence,word,records,archived_phases)
            stock = label in (STOCK,METHOD_AND_STOCK)
            if label == METHOD_AND_STOCK:
                label = NATIVE
            audits.append((PRIORITY.index(label),o['source'],label,reason,o,stock))
        _, _, label, reason, o, _ = min(audits,key=lambda a:(a[0],a[1],a[3]))
        credit = dict(entry_id=r['id'],rank=r['rank'],idx=r['index'],seed=r['seed'],q=r['q'],
                      classification=label,reason=reason,source=o['source'],source_sha=o['source_sha'],
                      attribution=o['attribution'],also_stock=any(a[5] for a in audits),
                      vector_file=vecfile(r))
        opposite_sha = digest(vector_text([-x for x in word]).encode())
        return credit, entry_id(r['hnf_sha'],opposite_sha)

    results = {}
    for ident in selected:
        credit, opposite = signed_credit(ident)
        if not credit['also_stock'] and opposite in records:
            opposite_credit, _ = signed_credit(opposite)
            if opposite_credit['also_stock']:
                credit = dict(credit, also_stock=True)
        results[ident] = credit
    return results


def method_candidates(home, credits=None, db=None):
    home = Path(home).resolve()
    if credits is None:
        credits = classify_entries(home,db=db)
    connection = nullcontext(db) if db is not None else closing(
        sqlite3.connect((home/'entries.sqlite3').as_uri()+'?mode=ro',uri=True))
    with connection as con:
        if db is None:
            con.row_factory = sqlite3.Row
            con.execute('BEGIN')
        seen = {r[0] for r in con.execute('SELECT DISTINCT entry_id FROM submission_events')}
        postings = list(con.execute('SELECT p.* FROM organizer_postings p JOIN active_captures USING(hall,snapshot_sha)'))
        slots = {(s['hall'],s['rank']):s for s in con.execute('SELECT * FROM dimension_opportunities')}
        candidates = list(con.execute("""SELECT r.hall,i.rank,i.idx,i.seed,e.id,e.q,e.hnf_sha
                            FROM routed_entries r JOIN entries e ON r.entry_id=e.id JOIN inputs i USING(hnf_sha)
                            WHERE r.source_group='project' AND r.hall IN ('Approx-SVP','SVP')
                            ORDER BY length(e.q),e.q,e.id"""))
    chosen = {}
    for r in candidates:
        key = r['hall'],r['rank']
        c = credits[r['id']]
        if key in chosen or key not in slots or c['classification'] != NATIVE or r['id'] in seen:
            continue
        q,slot = int(r['q']),slots[key]
        if slot['public_q'] is not None and (q >= int(slot['public_q']) or display(q) >= slot['public_score']):
            continue
        if any(p['idx']==r['idx'] and p['seed']==r['seed'] and int(p['q']) <= q for p in postings):
            continue
        word = parse_vector((home/c['vector_file']).read_text())
        if entry_id(r['hnf_sha'],digest(vector_text([-a for a in word]).encode())) in seen:
            continue
        chosen[key] = dict(c,hall=r['hall'],score=display(q),method_reason=c['reason'],
                           reason='strict' if slot['public_q'] is not None else 'vacant')
    return [chosen[k] for k in sorted(chosen)]


def write_method_credit(home, credits=None):
    data = classify_entries(home) if credits is None else credits
    out = io.StringIO(newline='')
    fields = ('entry_id','rank','idx','seed','q','classification','reason','source','source_sha',
              'attribution','also_stock','vector_file')
    writer = csv.DictWriter(out,fieldnames=fields,lineterminator='\n')
    writer.writeheader()
    writer.writerows(sorted(data.values(),key=lambda r:(r['rank'],r['idx'],r['seed'],int(r['q']),r['entry_id'])))
    atomic(Path(home)/'method-credit.csv',out.getvalue().encode())
    return len(data)


if __name__ == '__main__':
    print(f'{write_method_credit(HOME)} archived vector classifications')
