"""Independent arbitrary-slope tests of the integer global-line certificate."""
from fractions import Fraction
import json
from math import lcm
from pathlib import Path
import sys
from sympy import Matrix,eye
from sympy.matrices.normalforms import hermite_normal_form
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'global-orbit-cone'))
sys.path.insert(0,str(HERE.parent/'dyadic-single-row'))
from orbit_cone import integer_matrix,matrix_vector
from orbit_cone_v2 import solve
from check_half_prefix import direct_shell


def multiplication(v):
    a,b=v
    return Matrix([[a,-b],[b,a]])


def main():
    records=[];j=Matrix([[0,-1],[1,0]])
    candidates=[(0,0),(1,0),(0,1),(1,1),(Fraction(1,2),0),(Fraction(1,2),Fraction(1,2))]
    for q in (2,4,8):
        for h in ((1,0),(1,2),(3,2)):
            minimum,shell=direct_shell(h,q);full={x+y for x,y in shell}
            for rho in candidates:
                a=(multiplication(h)-multiplication(rho))/q;denominator=1
                for value in a: denominator=lcm(denominator,int(value.q))
                integral=Matrix.hstack(denominator*eye(2),denominator*a.T)
                assert all(v.q==1 for v in integral)
                w=hermite_normal_form(integral.applyfunc(int))
                p=denominator*w.inv().T
                assert all(v.q==1 for v in p)
                b=Matrix.vstack(p,multiplication(rho)*p)
                assert all(v.q==1 for v in b)
                gram=integer_matrix(b.T*b);action=integer_matrix(p.inv()*j*p)
                result=solve(gram,action,2,mode='lex',use_lll=False,node_limit=100000)
                assert result['status']=='complete'
                mu=result['minimum'];delta=int(Matrix(gram).det());lhs,rhs=mu**2*delta,q**4
                physical={matrix_vector(integer_matrix(b),v) for v in result['shell']}
                for v in physical:
                    x,y=v[:2],v[2:]
                    assert all(int(z)%q==0 for z in multiplication(h)*Matrix(x)-Matrix(y))
                    assert sum(z*z for z in v)==mu
                if lhs<=rhs:
                    assert mu==minimum and physical<=full
                if lhs<rhs: assert physical==full
                records.append(dict(Q=q,H=h,rho=[str(v) for v in rho],line_minimum=mu,
                                    determinant=delta,global_minimum=minimum,
                                    certificate_passed=lhs<=rhs,strict=lhs<rhs,
                                    line_shell_size=len(physical),global_shell_size=len(full)))
    equality=[x for x in records if x['certificate_passed'] and not x['strict']]
    assert any(x['line_shell_size']<x['global_shell_size'] for x in equality)
    result=dict(cases=len(records),passing=sum(x['certificate_passed'] for x in records),
                strict=sum(x['strict'] for x in records),equality=len(equality),
                all_checks_passed=True,records=records)
    (HERE/'line_certificate_checks.json').write_text(json.dumps(result,indent=2)+'\n')
    print({k:v for k,v in result.items() if k!='records'})

if __name__=='__main__': main()
