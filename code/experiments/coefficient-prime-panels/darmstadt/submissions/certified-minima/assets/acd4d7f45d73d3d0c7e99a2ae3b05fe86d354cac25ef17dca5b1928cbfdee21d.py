"""Stage one private certified-minima proof only when the native ball closed."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import sys


def stage(home,data):
    sys.path.insert(0,str(home))
    from certified_minima import export_certified_minima
    from registry import dump, entry_id
    from verification import Basis, digest, vector_text

    audit=json.loads((data/'independent-audit.json').read_bytes())
    if not audit['complete_closed_original_ball']:
        print('No certified-minima intake. The bounded worker did not complete the original ball.')
        return
    worker=json.loads((data/'worker.json').read_bytes())
    words=json.loads((data/'words.json').read_bytes())
    original=Basis.read((data/'original.hnf').read_bytes())
    n,idx,seed=original.rank,original.index,original.seed
    minimum=audit['squared_minimum']
    shell=sorted(audit['signed_first_shell'])
    assert (n,idx,seed)==(56,116,11) and original.sha==audit['hnf_sha256']
    assert audit['cap']==3998138 and worker['cap']==audit['cap']
    assert worker['nodes']==audit['native_completed_visits'] and worker['squared_minimum']==minimum
    assert len(shell)==audit['signed_first_shell_count']==worker['signed_shortest']
    assert sorted(json.loads((data/'words.json').read_bytes()))==words
    assert all(original.verify(w,minimum) for w in shell)
    output=data/'minima-intake'
    assets=output/'assets'
    assets.mkdir(parents=True,exist_ok=False)
    sources={}

    def preserve(name,wire=None):
        raw=(data/name).read_bytes() if wire is None else wire
        sha=digest(raw)
        relative='assets/'+sha+''.join(Path(name).suffixes)
        (output/relative).write_bytes(raw)
        sources[sha]=dict(path=relative,origin_path='community-small-2139/published-exact-56-116-11-final/'+name,
                          sha256=sha,payload_sha256=digest(gzip.decompress(raw) if raw.startswith(b'\x1f\x8b') else raw))
        return sha

    archive=dict(format='hooiwagen.archived-closed-ball.v1',complete=True,hnf_sha=original.sha,
          rank=n,index=idx,seed=seed,squared_minimum=minimum,signed_shortest=len(shell),cap=audit['cap'],
          archived_result=worker,words=words,grade_counts=worker['grade_counts'],signed_count=len(words))
    hnf=preserve('input.hnf.gz')
    receipt=preserve('archived-result.json',(dump(archive)+'\n').encode())
    evidence=[preserve(name) for name in (
        'basis.txt','paid-final.json','inputs.json','original.hnf','native-input.sha256',
        'terminal.exit','native-clock.txt','worker-clock.txt','worker.json','words.json',
        'independent-audit.json','expected.sha256','hash-checks.txt','kernel.stderr','native.exit','started.utc','ended.utc','worker.stderr',
        'count_panel.py','public_forms.py','closed_ball.cpp','capture-worker','run.sh','audit_final.py','stage_minima.py')]
    witness=shell[0]
    sig=digest(vector_text(witness).encode())
    record=dict(rank=n,index=idx,seed=seed,hnf_sha=original.sha,minimum_q=minimum,domain='full_original_hnf',
                proof_kind='archived_closed_ball',producer='Published Hooiwagen integral closed ball on the independently verified Hooiwagen full frame',
                witness_provenance='The released worker returned the complete final shell with both signs. Every final word was independently checked in original HNF coordinates and against the output digest. The preceding signed Hooiwagen return on the same fixture supplied the inclusive radius.',
                proof_scope='complete_signed_first_shell',proved_through_cap=audit['cap'],signed_shell_count=len(shell),
                signed_shell=shell,signed_shell_sha256=digest(dump(shell).encode()),witness=witness,
                witness_sha=sig,witness_entry_id=entry_id(original.sha,sig),witness_hnf_t0=original.verify(witness)[1],
                hnf_source=hnf,proof_sources=[dict(id=s,selector=[]) for s in [receipt,*evidence]])
    (output/'minima.jsonl').write_text(dump(record)+'\n')
    (output/'sources.json').write_text(json.dumps(sources,indent=2)+'\n')
    (output/'README.md').write_text(
        f'Original rank {n}, conductor {idx}, seed {seed}. The complete original ball through squared '
        f'norm {audit["cap"]:,} contains {len(words)} nonzero signed vectors. The minimum is '
        f'{minimum:,}, attained by {len(shell)} signed vectors. The preceding benchmark furnished the radius.\n')
    totals=export_certified_minima(home,manifest_dir=output,destination=data/'private-minima-check.sqlite3')
    assert totals==dict(inputs=1,certificates=1,complete_shells=1,shell_words=len(shell))
    (output/'SHA256SUMS').write_text(''.join(digest(f.read_bytes())+'  '+str(f.relative_to(output))+'\n'
        for f in sorted(output.rglob('*')) if f.is_file() and f.name!='SHA256SUMS'))
    print('private minima replay',totals,'minimum',minimum,'manifest',digest((output/'minima.jsonl').read_bytes()))


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('registry',type=Path)
    p.add_argument('data',type=Path)
    args=p.parse_args()
    stage(args.registry.resolve(),args.data.resolve())
