"""Read-only new-artifact check. Never imports a solver or checker."""
import ast, hashlib, json, re, time, traceback
from pathlib import Path
from urllib.parse import unquote
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'projective_tensor_verification.json'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text())
def experiment(name,count):
    base=ROOT/name; run=base/'run'; frozen=read(base/'freeze.json'); parses=0
    for name,h in frozen['files'].items():
        p=base/name; assert sha(p)==h, str(p)
        if p.suffix=='.py': ast.parse(p.read_text()); parses+=1
    inventories={}
    for name in ['initial_inventory.json','final_inventory.json']:
        inv=read(run/name)
        for rel,item in inv.items():
            p=run/rel; assert p.stat().st_size==item['bytes'] and sha(p)==item['sha256'],str(p)
        inventories[name]={'entries':len(inv),'bytes':sum(x['bytes'] for x in inv.values())}
    panel=read(base/'panel.json'); result=read(run/'results.json'); check=read(run/'independent_results.json')
    done=read(run/'completion.json'); outer=read(run/'outer_process.json')
    assert result['status']=='COMPLETE' and done['status']==check['status']=='PASS'
    assert len(panel['cases'])==len(result['cases'])==len(check['cases'])==count and not check['missing_cases']
    assert check['freeze_sha256']==outer['freeze_sha256']==sha(base/'freeze.json')
    assert check['panel_sha256']==result['panel_sha256']==sha(base/'panel.json')
    assert check['results_sha256']==sha(run/'results.json')
    assert check['initial_inventory_sha256']==sha(run/'initial_inventory.json')
    for stem in ['producer','checker']:
        process=read(run/(stem+'_process.json')); assert process==done[stem]
        assert process['exit_code']==0 and not process['timed_out'] and process['launch_or_wait_error'] is None
    assert outer['exit_code']==0 and not outer['timed_out'] and outer['launch_or_wait_error'] is None
    assert len(check['corruptions'])==3 and all(c['rejected'] for c in check['corruptions'])
    gram_checks=weight_checks=0
    for i,(inp,envelope,ind) in enumerate(zip(panel['cases'],result['cases'],check['cases'])):
        p=run/f'case_{i}.json'; assert read(p)==envelope and envelope['input']==inp
        assert ind['case_index']==i and ind['case_sha256']==sha(p)
        canonical=json.dumps(inp,sort_keys=True,separators=(',',':')).encode()
        assert envelope['result']['input_sha256']==hashlib.sha256(canonical).hexdigest()
        r=envelope['result']
        if 'G' in inp:
            G=inp['G']; v=r['incumbent']['word']; assert len(v)==len(G) and any(v)
            assert sum(int(G[a][b])*v[a]*v[b] for a in range(len(v)) for b in range(len(v)))==int(r['incumbent']['energy'])
            gram_checks+=1
        else:
            for q in r['queries']:
                assert min(sum(w*v for w,v in zip(q['weights'],leaf['valuations'])) for leaf in r['catalog'])==int(q['minimum'])
                weight_checks+=1
    return {'frozen_hashes':len(frozen['files']),'source_asts':parses,'inventories':inventories,
            'case_bindings':count,'direct_Gram_words':gram_checks,'saved_weight_queries':weight_checks,
            'outer_seconds':outer['seconds'],'freeze_sha256':sha(base/'freeze.json'),
            'results_sha256':sha(run/'results.json'),'independent_sha256':sha(run/'independent_results.json')}

DOCS='''README.md
USEFUL_TRICKS_LEDGER.md
SOCRATIC_DISCUSSION.md
HIGHER_PRECISION_POLYNOMIAL_NORM_JETS.md
HIGHER_PRECISION_NORM_JET_INDEPENDENT_AUDIT.md
ALL_PRECISION_TRACE_PRODUCT_VALUE_MODULES.md
GLOBAL_LOW_INDEX_NORM_JET_SATURATION.md
GLOBAL_LOW_INDEX_NORM_JET_SATURATION_AUDIT.md
HIGH_PRECISION_AND_GLOBAL_JET_CONTINUATION.md
PROJECTIVE_TRIE_PRODUCT_VALUE_DIVISORS.md
GLOBAL_BINARY_PRODUCT_VALUE_DIVISORS.md
BINARY_PRODUCT_DIVISOR_INDEPENDENT_AUDIT.md
BINARY_POLYNOMIAL_VALUE_DIVISOR_INDEPENDENT_AUDIT.md
RESIDUE_COVER_TENSOR_EFFICIENCY.md
UNIFORM_GAUSSIAN_BINARY_TENSOR_COVER.md
CONVEX_BINARY_PRODUCT_WEIGHT_ACQUISITION.md
CONVEX_BINARY_WEIGHT_INDEPENDENT_AUDIT.md
CONVEX_BINARY_PRODUCT_WEIGHT_INDEPENDENT_AUDIT.md
SPARSE_PROJECTIVE_TENSOR_CONTINUATION.md
joint-divisor-geometry-compiler/README.md
joint-divisor-geometry-compiler/INDEPENDENT_REVIEW.md
ramified-projective-value-catalog/README.md
ramified-projective-value-catalog/INDEPENDENT_REVIEW.md'''.splitlines()

def documents():
    names=DOCS+[str(p.relative_to(ROOT)) for p in sorted(ROOT.glob('BINARY_HOMOGENEOUS_*.md'))]
    hashes={}; links=0
    pattern=re.compile(r'\[[^\]\n]+\]\((<[^>]+>|[^\s)]+)(?:\s+"[^"\n]*")?\)')
    for name in names:
        path=ROOT/name; hashes[name]=sha(path); fenced=False
        for raw in path.read_text().splitlines():
            if raw.lstrip().startswith(('```','~~~')): fenced=not fenced; continue
            if fenced or raw.startswith(('    ','\t')): continue
            line=re.sub(r'`[^`]*`','',raw)
            for match in pattern.finditer(line):
                dest=match.group(1).strip('<>')
                if re.match(r'^[a-zA-Z][a-zA-Z0-9+.-]*://',dest) or dest.startswith('#'): continue
                dest=re.sub(r':\d+$','',unquote(dest.split('#',1)[0]))
                assert (path.parent/dest).exists(),(name,dest)
                links+=1
    return {'count':len(hashes),'local_links':links,'sha256_at_check':hashes}

def main():
    assert not OUT.exists(), 'This verifier already published a result.'
    started=time.perf_counter()
    try:
        result={'status':'PASS','experiments':{
            'joint-divisor-geometry-compiler':experiment('joint-divisor-geometry-compiler',4),
            'ramified-projective-value-catalog':experiment('ramified-projective-value-catalog',10)},
            'documents':documents(),
            'scope':'Read-only hashes, syntax, saved bindings, four original Gram energies, forty saved dot-product minima and local document links. No solver, checker, field arithmetic or oracle replay.'}
    except Exception:
        result={'status':'FAIL','traceback':traceback.format_exc()}
    result['seconds']=time.perf_counter()-started
    with OUT.open('x') as f: json.dump(result,f,indent=2,sort_keys=True); f.write('\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ('experiments','documents')},indent=2))
    return 0 if result['status']=='PASS' else 1

if __name__=='__main__': raise SystemExit(main())
