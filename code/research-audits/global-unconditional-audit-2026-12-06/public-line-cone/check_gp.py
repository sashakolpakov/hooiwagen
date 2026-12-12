import hashlib,json,sys
from pathlib import Path
from sympy import Matrix,eye
from solver import mul_matrix,integral
from gp_exact_search import solve,energy
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[2]/'experiments'))
from exact_svp import enumerate_minimum

def main():
    records=[];budget_checks=0
    for Q in [2,4,8,16]:
        for H in [[0,0],[1,0],[1,1],[2,3]]:
            A=mul_matrix(H);B=eye(2).row_join(Matrix.zeros(2,2)).col_join(A.row_join(Q*eye(2)))
            G=integral(B.T*B);bound=min(G[i][i] for i in range(4))
            true,shell,nodes=enumerate_minimum(G,bound,node_limit=200000)
            result=solve(G,node_limit=100000,timeout=20)
            assert result['status']=='complete' and result['minimum']==true and energy(G,result['witness'])==true
            for cap in [0,1,2]:
                short=solve(G,node_limit=cap,timeout=20)
                assert any(short['witness']) and energy(G,short['witness'])==short['incumbent']
                assert short['status']=='incomplete'
                budget_checks+=1
            records.append(dict(Q=Q,H=H,minimum=true,reference_nodes=nodes,gp_nodes=result['enumeration_nodes']))
    timed=solve(((2,0),(0,2)),timeout=.000001)
    assert timed['status']=='incomplete' and energy(((2,0),(0,2)),timed['witness'])==timed['incumbent']
    out=dict(cases=records,comparison='PASS',node_budget_checks=budget_checks,forced_time_stop='PASS',source_sha256={f:hashlib.sha256((HERE/f).read_bytes()).hexdigest() for f in ['V3_GP_PROTOCOL.md','gp_exact_search.py','check_gp.py']})
    (HERE/'gp_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(cases=len(records),comparison='PASS',node_budget_checks=budget_checks,forced_time_stop='PASS')))
if __name__=='__main__':main()
