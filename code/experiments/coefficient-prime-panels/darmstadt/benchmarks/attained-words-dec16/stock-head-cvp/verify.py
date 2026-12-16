"""Replay the archived fplll outputs on the two published rank-512 panels."""
import argparse
import gzip
import hashlib
import json
import struct
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXAMPLES = 'a694ad99516921d1f32eef139822de90623f32d57314b3e32c902ecdaa15c128'
FIXTURES = 'c9bebd10b25202e08c4928272d1685ecd213fef954515c126fcac35aeca3f813'
RESULTS = (
    '686738561e13b6cafb5b83bee556fc381c6673b7f97ce2f94e5df60d533ef7fe',
    'b0cba8f2e0173d605a4415103ede8654d395463482922adce683bc0b97bc3cb8',
)
ORGANIZERS = (
    '3dc8cd4c6e4c68869c96ca8bb7b9e17f1088a70e979860abeae92b4facab12cf',
    '19d52d8f7dfd33519108f26020af59fdb73d4430901798b3f018216c4881ff6d',
)


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def dot(x, y):
    return sum(a*b for a,b in zip(x, y, strict=True))


def combination(coefficients, columns):
    return [dot(coefficients, col) for col in columns]


def organizer_hash(seed, modulus, powers):
    state = hashlib.sha256(b'[')
    for i in range(512):
        first = modulus if i == 0 else (-powers[i]) % modulus
        tail = ('1' if i == j else '0' for j in range(1, 512))
        state.update(('[' + str(first) + ' ' + ' '.join(tail) + ']\n').encode())
    state.update(f']\n512 1024 {seed}\n'.encode())
    state.update(('['+' '.join(['1'] + ['0']*511 + ['1'])+']\n').encode())
    return state.hexdigest()


def prepare(seed, prefix, timing):
    raw = (timing/'examples.json.gz').read_bytes()
    require(digest(raw) == EXAMPLES, 'head-timing examples digest')
    panel = json.loads(gzip.decompress(raw))[seed]
    raw = (prefix/'fixtures.json').read_bytes()
    require(digest(raw) == FIXTURES == panel['fixture'], 'prefix-codes fixtures digest')
    fixture = json.loads(raw)[seed]
    require(fixture['seed'] == panel['seed'] == seed, 'seed')
    p = int(fixture['modulus'], 16)
    root = int(fixture['root'], 16)
    powers = [pow(root, j, p) for j in range(512)]
    require(0 < root < p and root*powers[-1] % p == p-1, 'cyclotomic root')
    require(organizer_hash(seed, p, powers) == ORGANIZERS[seed] == fixture['hnf_sha'] == panel['hnf'], 'organizer HNF')
    raw = (prefix/f'frame-{seed}.gz').read_bytes()
    require(digest(raw) == panel['frame'], 'compressed frame')
    frame = gzip.decompress(raw)
    require(len(frame) == 430080 and digest(frame) == fixture['physical_raw_sha'], 'physical frame')
    basis = [list(v) for v in struct.iter_unpack('<512i', frame[:160*512*4])]
    require(all(dot(row, powers) % p == 0 for row in basis), 'basis membership')
    bank = panel['banks']['first64']
    labels = bank['labels']
    require(len(labels) == 64 and all(len(v) == 112 for v in labels), 'ordered labels')
    require(digest(b''.join(struct.pack('<112i', *v) for v in labels)) == bank['bytes_sha'], 'panel bytes')
    require(bank['cap'] == fixture['incumbent'], 'squared incumbent')
    tail_columns = list(zip(*basis[48:]))
    tails = [combination(v, tail_columns) for v in labels]
    words = [*basis[:48], *[[-a for a in t] for t in tails]]
    flat = ' '.join(str(x) for row in words for x in row)
    packet = (f'48 512 64 {bank["cap"]}\n' + flat + '\n').encode()
    return basis, bank, tails, packet, p, powers


def bareiss(matrix, allow_swaps):
    """Return the fraction-free factors and signed determinant."""
    f = [list(row) for row in matrix]
    sign, previous = 1, 1
    for k in range(len(f)-1):
        if f[k][k] == 0 and allow_swaps:
            i = next((i for i in range(k+1,len(f)) if f[i][k]), None)
            require(i is not None, 'singular transform')
            f[k], f[i] = f[i], f[k]
            sign = -sign
        pivot = f[k][k]
        require(pivot != 0 if allow_swaps else pivot > 0, 'pivot')
        for i in range(k+1, len(f)):
            for j in range(k+1, len(f)):
                f[i][j], remainder = divmod(f[i][j]*pivot - f[i][k]*f[k][j], previous)
                require(remainder == 0, 'fraction-free division')
        previous = pivot
    return f, sign*f[-1][-1]


def check_basis(u, head):
    require(len(u) == 48 and all(len(row) == 48 for row in u), 'transform dimension')
    require(abs(bareiss(u, True)[1]) == 1, 'unimodular LLL transform')
    head_columns = list(zip(*head))
    reduced = [combination(row, head_columns) for row in u]
    gram = [[dot(a,b) for b in reduced] for a in reduced]
    f, det = bareiss(gram, False)
    require(det > 0, 'head Gram')
    for i in range(48):
        for j in range(i):
            require(100*abs(f[i][j]) <= 51*f[j][j], 'LLL size')
        if i:
            a = f[i-2][i-2] if i >= 2 else 1
            require(99*f[i-1][i-1]**2 <= 100*(a*f[i][i] + f[i][i-1]**2), 'LLL Lovasz')
    return reduced


def replay(seed, prefix, timing, archived):
    basis, bank, tails, packet, p, powers = prepare(seed, prefix, timing)
    require(digest(packet) == archived['data_sha'], 'historical input bytes')
    require(archived['hnf'] == ORGANIZERS[seed] and archived['targets'] == bank['bytes_sha'] and archived['cap'] == bank['cap'], 'historical original case')
    log = (HERE/f'public-{seed}.log').read_bytes()
    require(digest(log) == archived['log'], 'native transcript')
    lines = iter(line.split() for line in log.decode().splitlines())
    lll = next(lines)
    require(lll[:2] == ['lll','0'] and float(lll[2]) == archived['lll']['cpu'] and float(lll[3]) == archived['lll']['wall'], 'stock LLL return')
    transform = []
    for _ in range(48):
        row = next(lines)
        require(row[0] == 'U', 'printed transform')
        transform.append(list(map(int, row[1:])))
    require(transform == archived['reduced_transform'], 'archived transform')
    reduced = check_basis(transform, basis[:48])
    ucols = list(zip(*transform))
    rcols = list(zip(*reduced))
    original_columns = list(zip(*basis))
    accepted_grades = []
    for index, rec in enumerate(archived['answers']):
        require(next(lines) == ['start', str(index)], 'target order')
        items = next(lines)
        require(items[:3] == ['answer', str(index), '0'] and len(items) == 54, 'proved return')
        z = list(map(int, items[6:]))
        require(rec['idx'] == index and rec['coeff_reduced'] == z, 'solution coordinates')
        require(float(items[4]) == rec['solver_cpu'] and float(items[5]) == rec['solver_wall'], 'archived return timing')
        coeff = combination(z, ucols) + bank['labels'][index]
        physical = combination(coeff, original_columns)
        direct = [a+b for a,b in zip(tails[index], combination(z, rcols), strict=True)]
        require(physical == direct == rec['word'] and coeff == rec['coeff160'], 'signed readback')
        grade = dot(physical, physical)
        require(grade == int(items[3]) == rec['grade'] and dot(physical, powers) % p == 0, 'norm and original membership')
        require(grade > bank['cap'], 'incumbent decision')
        accepted_grades.append(grade)
    count = len(accepted_grades)
    require(next(lines) == ['start', str(count)] and next(lines, None) is None, 'interrupted target')
    require(archived['returncode'] == -27 and archived['status'] == 'CPU_guard', 'process exit')
    require(count == archived['completed'] == archived['interrupted'] and count+1 == archived['begun'] and 63-count == archived['unvisited'], 'guard count')
    require(min(accepted_grades) == archived['min_returned'] and archived['passed_through_cap'] == 0, 'result count')
    print(f'Seed {seed}: {count}/64 proved returns, all above {bank["cap"]}; minimum returned {min(accepted_grades)}, interrupted index {count}.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prefix-codes', type=Path, default=HERE.parent/'prefix-codes')
    parser.add_argument('--head-timing', type=Path, default=HERE.parent/'head-timing')
    parser.add_argument('--emit-input', type=int, choices=(0,1), help='write the exact native solver input to stdout')
    args = parser.parse_args()
    data = json.loads(gzip.decompress((HERE/'results.json.gz').read_bytes()))
    require(tuple(data['original_sha256']) == RESULTS == tuple(digest((json.dumps(r,separators=(',',':'))+'\n').encode()) for r in data['reports']), 'archived reports')
    if args.emit_input is not None:
        s = args.emit_input
        packet = prepare(s, args.prefix_codes, args.head_timing)[3]
        require(digest(packet) == data['reports'][s]['data_sha'], 'historical native job')
        sys.stdout.buffer.write(packet)
    else:
        for seed, report in enumerate(data['reports']):
            replay(seed, args.prefix_codes, args.head_timing, report)


if __name__ == '__main__':
    main()
