"""Seal fixed source/descriptions and inherited proof inputs, without arithmetic."""
import ast,hashlib,time
from pathlib import Path
from record_io import write
HERE=Path(__file__).resolve().parent
def main():
    started=time.perf_counter();assert not (HERE/'freeze.json').exists() and not (HERE/'run').exists()
    names={p.name:p for p in HERE.iterdir() if p.suffix in ('.py','.cpp')}
    for name in ('PROTOCOL.md','DESIGN.md'):names[name]=HERE/name
    inputs={'coupled-bellman-potentials':('freeze.json','input.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json'),
            'coupled-bellman-gap-cover':('freeze.json','freeze_process.json','run/result.json','run/process.json'),
            'coupled-sparse-anchor-closure':('freeze.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json'),
            'coupled-sparse-closure-batch':('freeze.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json','check_independent.py'),
            'coupled-component-closure':('freeze.json','freeze_process.json','run/results.json','run/independent_results.json','run/process.json')}
    for directory,files in inputs.items():
        for name in files:names['../'+directory+'/'+name]=HERE.parent/directory/name
    for k in range(1,5):
        name='../coupled-bellman-potentials/run/pass_'+str(k)+'.u16';names[name]=HERE/name
    assert (HERE/'check_independent.py').exists() and (HERE/'replay.cpp').exists()
    for name,path in names.items():
        if name.endswith('.py'):ast.parse(path.read_text(),filename=name)
    write(HERE/'freeze.json',dict(hashes={name:hashlib.sha256(path.read_bytes()).hexdigest() for name,path in names.items()},
                                 hashing_seconds=time.perf_counter()-started))
    write(HERE/'freeze_process.json',dict(status='PASS',seconds=time.perf_counter()-started))
if __name__=='__main__':main()
