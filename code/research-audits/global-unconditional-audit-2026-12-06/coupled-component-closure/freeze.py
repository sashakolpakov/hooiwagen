"""Seal fresh sources and inherited records; no graph arithmetic."""
import ast,hashlib,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    names={p.name:p for p in HERE.glob('*.py')};names['PROPOSAL.md']=HERE/'PROPOSAL.md'
    inputs={'coupled-bellman-potentials':('freeze.json','input.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json'),
            'coupled-bellman-gap-cover':('freeze.json','freeze_process.json','run/result.json','run/process.json'),
            'coupled-sparse-anchor-closure':('freeze.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json'),
            'coupled-sparse-closure-batch':('freeze.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json','check_independent.py')}
    for directory,files in inputs.items():
        for name in files:names['../'+directory+'/'+name]=HERE.parent/directory/name
    assert (HERE/'check_independent.py').exists()
    for name,path in names.items():
        if name.endswith('.py'):ast.parse(path.read_text(),filename=name)
    write(HERE/'freeze.json',dict(hashes={name:hashlib.sha256(path.read_bytes()).hexdigest() for name,path in names.items()},
                                 hashing_seconds=time.perf_counter()-started))
    write(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-started))
if __name__=='__main__':main()
