"""Independent algebraic trace-ceiling audit of frozen row portfolios."""
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json

HERE=Path(__file__).resolve().parent

def multiply(a,b):
    n=len(a); out=[0]*n
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            k=i+j
            out[k%n] += x*y*(1 if k<n else -1)
    return out

def valuation(a,cap):
    result=0; n=len(a)
    while result<cap and sum(a)%2==0:
        b0=(a[0]-sum(a[1:]))//2
        b=[b0]
        for x in a[1:]: b.append(b[-1]+x)
        assert [b[0]+b[-1]]+[b[i]-b[i-1] for i in range(1,n)]==a
        a=b; result+=1
    return result

def check(case):
    rows=case['rows']; n=len(rows[0]['a'])
    q=int(case['name'].rsplit('q',1)[1]); cap=n*(q.bit_length()-1)
    h=case['public_H_centered']
    beta={}
    for row in rows:
        a,b=row['a'],row['b']
        norm=sum(x*x for x in a+b)
        assert norm==row['norm']
        hb=multiply(h,b)
        e=valuation([x+y for x,y in zip(a,hb)],cap)
        assert e==row['valuation']
        d=2**((2*e+n-1)//n)
        assert d==row['d']
        g=row['group']
        beta[g]=min(beta.get(g,F(norm,d)),F(norm,d))
    for i,row in enumerate(rows):
        for previous in rows[:i]:
            proportional=multiply(row['a'],previous['b'])==multiply(previous['a'],row['b'])
            assert proportional==(row['group']==previous['group'])
    total=F(0); candidates=[]
    for k,weight in enumerate(sorted(beta.values()),1):
        total+=weight
        candidates.append((F(2*(k-1),1)/total,k,total))
    ceiling,k,total=max(candidates)
    assert str(ceiling)==case['trace_only_ceiling']
    return {'name':case['name'],'rows':len(rows),'groups':len(beta),
            'independent_trace_ceiling':str(ceiling),'attaining_group_count':k,
            'sum_cheapest_beta':str(total),'incumbent':case['incumbent'],
            'portfolio_cannot_certify_incumbent':ceiling<=case['incumbent']-1,
            'all_row_norms_valuations_prices_and_groups_checked':True}

if __name__=='__main__':
    source=HERE/'results.json'; data=json.loads(source.read_text())
    out={'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),
         'scope':'Checks exact trace ceiling and row algebra; does not recheck primitivity or PSD weights.',
         'cases':[check(case) for case in data['cases']]}
    (HERE/'independent_trace_results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
