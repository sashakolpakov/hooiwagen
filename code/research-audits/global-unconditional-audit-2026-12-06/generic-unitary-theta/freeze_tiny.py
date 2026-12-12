"""Parse independently generated PARI ideal bases. Never calls a lattice solver."""
from pathlib import Path
from hashlib import sha256
import json
import subprocess

HERE=Path(__file__).resolve().parent
result=subprocess.run(['gp','-fq',str(HERE/'freeze_tiny.gp')],text=True,capture_output=True,timeout=15)
assert result.returncode==0,(result.stdout,result.stderr)
assert not result.stderr,result.stderr
lines=iter(result.stdout.splitlines())
fixtures=[]
for line in lines:
    assert line.startswith('BEGIN '),line
    name=line[6:]
    n=int(next(lines));denominator=int(next(lines));index=int(next(lines))
    numerator=[json.loads(next(lines)) for _ in range(n)]
    assert next(lines)=='END'
    fixtures.append({'name':name,'basis_numerator':numerator,'basis_denominator':denominator,
                     'cap':2,'expected_index_for_postcheck':index,
                     'generation':'PARI ideal arithmetic only; physical coefficient basis; no reduction or SVP'})
assert len(fixtures)==3
output={'status':'FROZEN','generator_gp_sha256':sha256((HERE/'freeze_tiny.gp').read_bytes()).hexdigest(),
        'generator_python_sha256':sha256(Path(__file__).read_bytes()).hexdigest(),
        'fixtures':fixtures}
(HERE/'tiny_fixtures.json').write_text(json.dumps(output,indent=2)+'\n')
(HERE/'tiny_generation.out').write_text(result.stdout)
print(json.dumps({'status':'FROZEN','fixtures':[{'name':x['name'],'n':len(x['basis_numerator']),
                                            'denominator':x['basis_denominator'],
                                            'index':x['expected_index_for_postcheck']} for x in fixtures]},indent=2))
