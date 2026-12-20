"""Recheck a retained rank-320 Hooiwagen stage on the original organizer input."""
from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from sqlite3 import connect
from math import sqrt
import sys

HERE = Path(__file__).resolve().parent
DEFAULT_RECEIPT = '188e6268ec90f0d11f1fc997fa32be68fa98cb0c3818859046b99fd7e44af6f8'
PUBLIC_CAPTURE = '863d06fa9d9862951fcd78e6c9901ac294139b100e6e7aea01f042a2e0dfd392'


def replay(home, receipt_id):
    runner = home / 'benchmark-runs/2026-12-17/stock-free-hall'
    sys.path.insert(0, str(runner))
    from benchmark import Basis, digest, native_events, phase_grades, verified_frame, wire_bytes
    from verification import parse_vector

    def evidence(sha):
        raw = gzip.decompress((home/'evidence'/f'{sha}.gz').read_bytes())
        if digest(raw) != sha:
            raise ValueError(f'Evidence checksum mismatch: {sha}')
        return raw

    data = json.loads(evidence(receipt_id))
    hnf_sha = data['input_sha']
    wire = wire_bytes(home/'inputs'/f'{hnf_sha}.hnf.gz')
    basis = Basis.read(wire)
    if (basis.rank, basis.index, basis.seed, basis.sha) != (320,425,0,hnf_sha):
        raise ValueError('Different original organizer input')
    stage = data['stage']
    raw_trace = evidence(data['sources']['trace'])
    incoming = evidence(data['sources']['incoming.basis'])
    previous = evidence(data['sources']['incumbent.basis'])
    terminal = evidence(data['sources']['terminal.basis'])
    header = (' '.join(map(str,stage['parameters']))+'\n').encode()
    if (stage['status'],digest(header+incoming),digest(raw_trace),digest(terminal)) != (
         0,stage['input_sha256'],stage['trace_sha256'],stage['terminal_basis_sha256']):
        raise ValueError('Completed native stage does not match its archived files')
    verified_frame(incoming,basis,basis.rank)
    incumbent_rows = verified_frame(previous,basis,basis.rank)
    verified_frame(terminal,basis,basis.rank)
    events = native_events(raw_trace,basis,basis.rank)
    word = data['record']['word']
    if (len(events) != stage['events'] or data['record'] not in events
            or word not in incumbent_rows):
        raise ValueError('Signed witness differs from the native callback and retained basis')
    phase = data['independent_phase_replay']
    polynomial = parse_vector(wire.strip().splitlines()[-1].decode())[:-1]
    phased, = (w[i:]+w[:i] for turn,(q,i,w) in enumerate(phase_grades(word,polynomial,basis.index))
               if turn==phase['rotation'] and q==phase['q'])
    if phased != phase['word']:
        raise ValueError('Signed rotation does not match the archived word')
    q,t0 = basis.verify(phased,phase['q'])
    if t0 != phase['t0']:
        raise ValueError('Signed word does not match the original HNF coefficient')
    with connect((home/'entries.sqlite3').as_uri()+'?mode=ro',uri=True) as db:
        public = db.execute('''
            SELECT p.q,e.vector_file
              FROM organizer_postings p JOIN entries e ON e.id=p.matched_entry_id
             WHERE p.hall='Approx-SVP' AND p.snapshot_sha=? AND e.hnf_sha=?
        ''',(PUBLIC_CAPTURE,hnf_sha)).fetchall()
    published_q, vector = min(public,key=lambda row:int(row[0]))
    prior,_ = basis.verify(parse_vector((home/vector).read_text()),int(published_q))
    if prior != data['public_squared']:
        raise ValueError('Archived comparator differs from the pinned grade')
    return q,t0,prior,stage,len(events),100*(1-sqrt(q/prior))


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('--store',type=Path,default=HERE.parents[3])
    cli.add_argument('--receipt',default=DEFAULT_RECEIPT)
    args=cli.parse_args()
    q,t0,prior,stage,count,norm_gain=replay(args.store.resolve(),args.receipt)
    print(f'Exact squared norm {q:,}. First integral organizer coefficient {t0:+,}.')
    print(f'Published same-input squared norm {prior:,}. Euclidean length gain {norm_gain:.4f}%.')
    print(f'Width {stage["width"]}, {count} signed callbacks verified. '
          f'Recorded worker {stage["cpu"]:.2f} CPU seconds and {stage["wall"]:.2f} seconds elapsed.')


if __name__=='__main__':
    main()
