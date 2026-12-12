"""Fixed seed20261210: twelve I+A^T A Grams, exhaustive original boxes.

Six cases each in dimensions2 and4; A has entries in [-2,2]. The inverse
Gram bounds every coordinate through a basis-column incumbent. The reference
uses no LLL or square completion. GP gets 100000 nodes and five seconds.
"""
from itertools import product
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from random import Random
from sympy import Matrix, eye
from gp_exact_search import solve

def main():
    rng=Random(20261210); records=[]
    for d in (2,4):
        for _ in range(6):
            a=Matrix(d,d,[rng.randrange(-2,3) for _ in range(d*d)])
            matrix=eye(d)+a.T*a
            g=[[int(matrix[i,j]) for j in range(d)] for i in range(d)]
            best=min(g[i][i] for i in range(d)); inv=matrix.inv()
            radii=[isqrt(int(best*inv[i,i])) for i in range(d)]
            visited=0
            for x in product(*(range(-c,c+1) for c in radii)):
                visited+=1
                if any(x):
                    best=min(best,sum(x[i]*g[i][j]*x[j] for i in range(d) for j in range(d)))
            report=solve(g,node_limit=100000,timeout=5)
            assert report['status']=='complete' and report['minimum']==best
            w=report['witness']
            assert any(w) and sum(w[i]*g[i][j]*w[j] for i in range(d) for j in range(d))==best
            records.append(dict(gram=g,reference_box_vectors=visited,minimum=best,
                                backend_nodes=report['enumeration_nodes'],result='PASS'))
    here=Path(__file__).resolve().parent
    print(json.dumps(dict(cases=len(records),all_checks='PASS',records=records,
         sha256={name:sha256((here/name).read_bytes()).hexdigest()
                 for name in ('gp_exact_search.py','check_gp_independent.py')}),indent=2))

if __name__=='__main__': main()
