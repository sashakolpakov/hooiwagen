"""Seal descriptions/source without field, fixture or solver arithmetic."""
import ast
import time
from pathlib import Path
from record_io import sha,write


def main():
    started=time.perf_counter();here=Path(__file__).resolve().parent
    assert not (here/'run').exists() and not (here/'freeze.json').exists()
    assert (here/'check_independent.py').exists()
    names=sorted(p.name for p in here.glob('*.py'))+['panel.json','PROPOSAL.md']
    for name in names:
        if name.endswith('.py'):ast.parse((here/name).read_text(),filename=name)
    hashes={name:sha(here/name) for name in names}
    write(here/'freeze.json',dict(hashes=hashes,seal_seconds=time.perf_counter()-started,
                                 scope='eight fixed cases; aggregate 30 seconds; one run'))


if __name__=='__main__':main()
