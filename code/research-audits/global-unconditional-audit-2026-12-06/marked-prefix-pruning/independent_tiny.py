"""Complete tiny balls using rational inverse bounds, no search-module import."""
from fractions import Fraction as F
from functools import reduce
from hashlib import sha256
from itertools import product
from math import gcd,isqrt
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
NAMES=('ordinary-prefix-modulus','tiny-marked-11-4','tiny-marked-101-11')

def inverse(g):
    n=len(g)
    a=[[F(x) for x in row]+[F(i==j) for j in range(n)] for i,row in enumerate(g)]
    for j in range(n):
        k=next(k for k in range(j,n) if a[k][j])
        a[j],a[k]=a[k],a[j]
        pivot=a[j][j]
        a[j]=[x/pivot for x in a[j]]
        for i in range(n):
            if i!=j:
                scale=a[i][j]
                a[i]=[x-scale*y for x,y in zip(a[i],a[j])]
    return [row[n:] for row in a]

def energy(g,z):
    return sum(z[i]*g[i][j]*z[j] for i in range(len(g)) for j in range(len(g)))

def ball(g,cap):
    inv=inverse(g)
    bounds=[isqrt((cap*inv[i][i]).numerator//(cap*inv[i][i]).denominator)
            for i in range(len(g))]
    found=[]
    attempts=0
    for z in product(*(range(-b,b+1) for b in bounds)):
        attempts+=1
        q=energy(g,z)
        if q<=cap:
            found.append((list(z),q))
    return found,bounds,attempts

if __name__=='__main__':
    output=HERE/'independent_tiny_results.json'
    assert not output.exists()
    panel=json.loads((HERE/'panel.json').read_text())
    result=[]
    for name in NAMES:
        fixture=next(f for f in panel if f['name']==name)
        g=fixture['gram']
        cap=min(g[i][i] for i in range(len(g)))
        found,bounds,attempts=ball(g,cap)
        minimum=min(q for z,q in found if any(z))
        assert minimum==fixture['reference_minimum']
        result.append(dict(name=name,cap=cap,minimum=minimum,
                           complete_ball=found,coordinate_bounds=bounds,
                           box_points_checked=attempts))
    g=next(f['gram'] for f in panel if f['name']==NAMES[0])
    full,bounds,attempts=ball(g,11)
    suffix=sorted((z,q) for z,q in full if z[2]==1)
    assert suffix==[([-1,-1,1],9),([-1,0,1],7),([0,-1,1],7),([0,0,1],5)]
    linear=[g[i][2] for i in range(2)]
    generators=[2*g[i][i] for i in range(2)]
    generators += [g[i][i]+2*linear[i] for i in range(2)]
    generators += [2*g[0][1]]
    modulus=reduce(gcd,generators)
    global_grid=reduce(gcd,[g[i][i] for i in range(3)]+
                             [2*g[i][j] for i in range(3) for j in range(i)])
    assert modulus==2 and global_grid==1
    assert all((q-g[2][2])%modulus==0 for z,q in suffix)
    record=dict(status='PASS',cases=result,
                suffix=dict(cap=11,fixed_last_coordinate=1,complete_ball=suffix,
                            progression_modulus=modulus,global_grid=global_grid,
                            full_box_points_checked=attempts),
                imports_pruning_solver=False,
                panel_sha256=sha256((HERE/'panel.json').read_bytes()).hexdigest(),
                checker_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    output.write_text(json.dumps(record,indent=2,sort_keys=True)+'\n')
    print(json.dumps({'status':'PASS','minimum':[r['minimum'] for r in result],
                      'suffix_completions':len(suffix)}))
