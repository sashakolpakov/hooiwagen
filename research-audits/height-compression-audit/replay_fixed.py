"""Administrative retry for python-flint's unsupported matrix // scalar operation."""
import json
import signal
import sys
from pathlib import Path

import replay
from flint import fmpz_mat

HERE=Path(__file__).resolve().parent

def active_coords(basis,action):
    coords,denominator=(basis.transpose()*basis).inv().numer_denom()
    numerator=coords*basis.transpose()*action*basis
    assert all(value%denominator==0 for value in numerator.entries())
    a=fmpz_mat(numerator.nrows(),numerator.ncols(),[value//denominator for value in numerator.entries()])
    assert basis*a==action*basis
    return a

def main():
    prior=replay.sha((HERE/'manifest.json').read_bytes())
    assert prior=='810f06a1cc8acc87329ad39c47d82b744ecb2bd6dfe36b20c76e9b40bbff301f'
    original=json.loads((HERE/'manifest.json').read_text())
    for name,want in original['source_sha256'].items():
        path=HERE/name
        if not path.exists(): path=replay.EXPERIMENTS/name
        assert replay.sha(path.read_bytes())==want
    manifest={'original_manifest':prior,'original_attempt':json.loads((HERE/'results.json').read_text()),
              'retry_sha256':replay.sha(Path(__file__).read_bytes()),
              'only_change':'Exact entrywise scalar quotient with explicit divisibility and basis identity.',
              'individual_retry_limit_seconds':60}
    target=HERE/'retry-manifest.json'
    if sys.argv[1:]==['--freeze']:
        with target.open('x') as out: json.dump(manifest,out,indent=2);out.write('\n')
        print(replay.sha(target.read_bytes()));return
    assert sys.argv[1:]==['--run'] and json.loads(target.read_text())==manifest
    result=HERE/'verified.json';assert not result.exists()
    replay.active_coords=active_coords
    def timed_out(signum,frame):
        raise TimeoutError('retry wall cap')
    signal.signal(signal.SIGALRM,timed_out);signal.alarm(60)
    try: data=replay.run()
    except Exception as exc:
        result.write_text(json.dumps({'status':'error','message':repr(exc)},indent=2)+'\n');raise
    signal.alarm(0);result.write_text(json.dumps(data,indent=2)+'\n')
    print('finished; see verified.json')

if __name__=='__main__': main()
