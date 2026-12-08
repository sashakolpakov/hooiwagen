"""Post-hoc coupled-metric checks against the existing exact enumerator."""
import json,random
from orbit_cone import prepare,solve_prepared,identity,matmul,transpose,energy
from benchmark import shift
from exact_svp import enumerate_minimum

def main():
    rng=random.Random(20261207); checks=0
    for n,rank in [(2,1),(2,2),(4,1),(4,2)]:
        d=n*rank; action=shift(n,rank)
        for _ in range(2):
            W=tuple(tuple(rng.randrange(-1,2) for _ in range(d)) for _ in range(d))
            A=matmul(transpose(W),W); g=[list(row) for row in identity(d)]; P=identity(d)
            for k in range(n):
                T=matmul(transpose(P),matmul(A,P))
                g=[[g[i][j]+T[i][j] for j in range(d)] for i in range(d)]
                P=matmul(P,action)
            p=prepare(g,action,n,use_lll=False)
            minimum,shell,_=enumerate_minimum(p['reduced_gram'],p['initial_bound'],node_limit=100000)
            for mode in ['none','coordinate','lex']:
                result=solve_prepared(p,mode,node_limit=100000,time_limit=20)
                assert result['status']=='complete' and result['minimum']==minimum
                assert set(map(tuple,result['shell']))==set(shell)
                checks+=1
            for limit in [0,1,2,5]:
                result=solve_prepared(p,'lex',node_limit=limit,time_limit=20)
                assert any(result['witness']) and energy(p['gram'],result['witness'])==result['incumbent']
                checks+=1
    print(json.dumps({'fixtures':8,'independent_mode_and_budget_checks':checks,'all_passed':True}))

if __name__=='__main__':main()
