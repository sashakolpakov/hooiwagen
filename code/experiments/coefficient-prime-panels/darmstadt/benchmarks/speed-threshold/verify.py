"""Reconstruct all native stock emissions in the two conductor-512 organizer HNFs."""
import argparse
import gzip
import hashlib
import json
import tarfile
import time
from pathlib import Path


HERE = Path(__file__).resolve().parent
N = 256
TARGET = 601161490
FIXTURE = '101c7fd95ef103613c94568a308567f40b288384e3935952502692fe554226f8'
INPUTS = (
    'c33b9817dc9763cab77f6bd3f778c2558da25ea335d428f44eb6766363814f71',
    'a25d1ded44a9242ff7ea16f059241a57b20b254ac750ea260df986d4df5cecc0',
)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def organizer(spec, seed):
    p, r = int(spec['p'], 16), int(spec['r'], 16)
    col = [p] + [-pow(r, j, p) % p for j in range(1, N)]
    h = hashlib.sha256()
    for j, v in enumerate(col):
        row = [v] + [int(i == j) for i in range(1, N)]
        h.update((('[' if j == 0 else '')+'['+' '.join(map(str, row))+']\n').encode())
    h.update((f']\n{N} 512 {seed}\n['+' '.join(['1']+['0']*(N-1)+['1'])+']\n').encode())
    check(pow(r, N, p) == p-1 and h.hexdigest() == spec['official'] == INPUTS[seed], 'organizer HNF')
    return p, r, col


def member(word, p, r, col):
    check(len(word) == N and all(type(x) is int for x in word), 'word dimensions')
    a, rem = divmod(word[0]-sum(x*y for x, y in zip(word[1:], col[1:])), p)
    residue = 0
    for x in reversed(word):
        residue = (residue*r+x) % p
    check(rem == residue == 0, 'HNF and evaluation')
    return a


def replay(arm, ideal):
    check(arm['official'] == INPUTS[arm['seed']], 'input binding')
    rows = arm['head']
    check(len(rows) == 112, 'head width')
    for w in rows:
        member(w, *ideal)
    columns = list(zip(*rows))
    labels, prices = {}, []
    for coeff in arm['emissions']:
        check(len(coeff) == 112 and all(type(t) is int for t in coeff), 'stock coefficients')
        word = [sum(a*b for a,b in zip(coeff, col)) for col in columns]
        row0 = member(word, *ideal)
        q = sum(v*v for v in word)
        check(q > 0, 'nonzero stock return')
        labels[tuple(coeff)] = word, row0, q
        prices.append(q)
    for item in arm['records']:
        check(labels[tuple(item['coeff'])] == (item['word'], item['hnf_row0'], item['q']), 'retained signed record')
    for item in arm['full_command_stock_same']:
        _, row0, q = labels[tuple(item['coeff'])]
        check((q,row0)==(item['q'],item['b0']), 'single-command signed return')
    first = next((q for q in prices if q <= TARGET), None)
    check(first == arm['threshold_first'] and min(prices) == arm['best'], 'first and best original grade')
    return dict(seed=arm['seed'], setup=arm['arm'], first=first, best=min(prices), signed_emissions=len(prices))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--rank256-cold', type=Path, help='directory containing the companion fixtures.tar.gz')
    args = ap.parse_args()
    before, wall = time.process_time(), time.monotonic()
    roots = [args.rank256_cold] if args.rank256_cold else [HERE.parent/'rank256-cold', HERE.parent]
    parent = next((p/'fixtures.tar.gz' for p in roots if (p/'fixtures.tar.gz').is_file()), None)
    check(parent is not None, 'supply --rank256-cold pointing at the companion benchmark')
    with tarfile.open(parent, 'r:gz') as archive:
        specs = json.load(archive.extractfile('records.json'))['inputs']
    ideals = [organizer(specs[f'512-{s}'], s) for s in (0,1)]
    raw = (HERE/'prefixes.json.gz').read_bytes()
    check(hashlib.sha256(raw).hexdigest() == FIXTURE, 'prefix fixture')
    result = [replay(arm, ideals[arm['seed']]) for arm in json.loads(gzip.decompress(raw))]
    check(len(result)==4 and len({(q['seed'],q['setup']) for q in result})==4, 'four comparisons')
    print(json.dumps(dict(results=result, cpu_seconds=time.process_time()-before, wall_seconds=time.monotonic()-wall),indent=2))


if __name__ == '__main__':
    main()
