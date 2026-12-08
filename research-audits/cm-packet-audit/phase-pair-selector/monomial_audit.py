"""Post hoc exhaustive literal-phase comparison; no selection or root query is rerun."""
import json,time
from collections import Counter
from flint import fmpz_mat,nmod_poly
from phase import Local,combine,dot,nonzero
from replay import CASES,HERE,OUT,load,save

def check(case):
    name,n,_,_=case;st=time.monotonic();d=2*n
    red=load(OUT/(name+'.reduced.json.gz'));frozen=load(OUT/(name+'.selection.json.gz'))
    expected={(p,k):m for p,k,m,_ in frozen['ledger']['monomial']}
    actual=Counter();out={}
    for p in (3,11):
        C=Local(p,red['F'+str(p)],red['Q'],red['K'])
        ff=nmod_poly([1]+[0]*(n-1)+[1],p);_,factors=ff.factor()
        first=min([int(v) for v in f.coeffs()] for f,e in factors)
        work=frozen['work'][str(p)]
        num=2*work.get('quadratic_split',0)+work.get('quadratic_repeated',0)+work.get('linear',0)-work.get('zero_field_roots_excluded',0)+work.get('degenerate_monomial_trials',0)
        assert num==work['phase_roots_examined']
        z0=C.zero; tested=0;isotropic=0;zero=0;nontrivial_divisions=0
        J=fmpz_mat(red['K']);I=J**0;K=I
        for phase in range(2*n):
            s=C.shiftroots[phase];t=s.inverse()
            for i in range(d):
                for j in range(i+1,d):
                    tested+=1
                    x=combine(C.P[i],s,C.P[j]);y=combine(C.R[i],t,C.R[j])
                    if not dot(x,y).is_zero():continue
                    if not(nonzero(x) or nonzero(y)):
                        # Compare the literal vector after integer normalization.
                        v=[int(i==l)+int(K[l,j]) for l in range(d)]
                        if not any(v):zero+=1;continue
                        while all(a%p==0 for a in v):v=[a//p for a in v]
                        nontrivial_divisions+=1
                        x=C.project(C.P,v);y=C.project(C.R,v)
                        if not dot(x,y).is_zero():continue
                    actual[p,C.line(x,y)]+=1;isotropic+=1
            K=J*K
        out[str(p)]=dict(tested=tested,admitted=isotropic,literal_zero=zero,physically_normalized=nontrivial_divisions,
            nonzero_polynomial_and_fallback_root_count=num,historical_first_factor_equals_ascending_coefficient_lex=first==red['F'+str(p)])
    assert actual==expected
    return dict(id=name,seconds=time.monotonic()-st,per_prime=out,exact_monomial_label_multiplicities_match=True)

if __name__=='__main__':
    out=[check(c) for c in CASES]
    save(HERE/'monomial-audit.json',out)
    print(sum(v['tested'] for c in out for v in c['per_prime'].values()),'literal phases checked',flush=True)
