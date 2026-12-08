"""Copy immutable inputs and seal sources once, after static review only."""
import ast,hashlib,json,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent

def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    parent=HERE.parent
    paths={
        'old_input':'coupled-bellman-potentials/input.json',
        'old_case':'arithmetic-rounded-products/run/case_3.json',
        'old_panel':'arithmetic-rounded-products/panel.json',
        'old_case_independent':'arithmetic-rounded-products/run/independent_results.json',
        'old_incumbent':'coupled-bellman-potentials/run/preparation.json',
        'old_bellman_result':'coupled-bellman-potentials/run/results.json',
        'old_bellman_independent':'coupled-bellman-potentials/run/independent_results.json',
        'old_lower_result':'coupled-component-closure/run/results.json',
        'old_lower_independent':'coupled-component-closure/run/independent_results.json',
        'old_current_result':'coupled-implicit-closure/run/results.json',
        'old_current_independent':'coupled-implicit-closure/run/independent_results.json',
        'old_current_preparation':'coupled-implicit-closure/run/prepare.json',
        'old_current_process':'coupled-implicit-closure/run/process.json',
        'old_current_freeze_process':'coupled-implicit-closure/freeze_process.json'}
    loaded={key:json.loads((parent/path).read_text()) for key,path in paths.items()}
    old=loaded['old_input'];basis=loaded['old_case']['result']['preparation'];inc=loaded['old_incumbent']
    current=loaded['old_current_result']['checkpoint'];assert current['lower_bound']==34 and current['upper_bound']==45
    assert loaded['old_lower_result']['checkpoint']['global_lower_bound']==34
    assert inc['incumbent']==45 and basis['unimodular_verified']
    data=dict(input=old['input'],U=old['U'],saved_gram=[[int(x) for x in row] for row in basis['gram']],
        incumbent=inc['incumbent'],witness=inc['witness'],lower_bound=34,
        saved_lll_conditions=basis['lll_conditions'],source_paths=paths,
        source_hashes={key:hashlib.sha256((parent/path).read_bytes()).hexdigest() for key,path in paths.items()},
        inherited_costs={'preceding_stages':loaded['old_current_preparation']['inherited_stages'],
            'original_costs':loaded['old_current_preparation']['original_costs'],
            'full_cap_wrapper_seconds':loaded['old_current_process']['seconds'],
            'full_cap_seal_seconds':loaded['old_current_freeze_process']['seconds']})
    write(HERE/'input.json',data)
    names={p.name:p for p in HERE.iterdir() if p.suffix in ('.py','.gp')}
    names.update({'PROTOCOL.md':HERE/'PROTOCOL.md','SOURCE_PREFLIGHT.md':HERE/'SOURCE_PREFLIGHT.md','input.json':HERE/'input.json'})
    for path in paths.values():names['../'+path]=parent/path
    for directory in ('arithmetic-rounded-products','coupled-bellman-potentials','coupled-component-closure','coupled-implicit-closure'):
        names['../'+directory+'/freeze.json']=parent/directory/'freeze.json'
    for path in ('../public-line-cone/gp_exact_search.py','../marked-prefix-pruning/search.gp',
                 '../arithmetic-rounded-products/check_independent.py','../coupled-implicit-closure/EXACT_CLOSURE_READOUT_DESIGN.md'):
        names[path]=HERE/path
    assert (HERE/'check_independent.py').exists()
    for name,path in names.items():
        if name.endswith('.py'):ast.parse(path.read_text(),filename=name)
    write(HERE/'freeze.json',dict(hashes={name:hashlib.sha256(path.read_bytes()).hexdigest() for name,path in names.items()},
        hashing_and_copy_seconds=time.perf_counter()-started,
        review='Root and independent source review required before this one seal/run.'))
    write(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-started))
if __name__=='__main__':main()
