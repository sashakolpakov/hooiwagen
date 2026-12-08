"""Exact complex-parameter hypothesis fitting and full consensus."""
from fractions import Fraction as F
import random,time
import sympy as sp
from sympy.polys.numberfields import primitive_element
from dependencies import ar,ga,family_selector,normalized

X,Y,Z,T=sp.symbols('e1 e2 auxiliary slope')

def expr(value):return sp.Rational(value[0])+sp.I*sp.Rational(value[1])
def poly_data(value,variables):
    p=sp.Poly(value,*variables,extension=sp.I)
    return [dict(exponents=list(e),coefficient=[str(sp.re(c)),str(sp.im(c))]) for e,c in p.terms() if c]
def zero(value):
    value=sp.cancel(value)
    if value==0:return True
    return not any(sp.polys.numberfields.to_number_field(value).coeffs())

def sample_system(gb,counts):
    polynomials=[p.as_expr() for p in gb.polys]
    if any(p==1 for p in polynomials):return None,dict(kind='empty')
    if not polynomials:return (sp.Integer(0),sp.Integer(0)),dict(kind='all_parameters')
    if gb.is_zero_dimensional:
        counts['zero_dimensional_solves']+=1
        samples=sp.solve_poly_system(polynomials,X,Y,strict=True)
        for a,b in samples or []:
            if all(zero(p.subs({X:a,Y:b})) for p in polynomials):
                return (a,b),dict(kind='zero_dimensional',candidate_count=len(samples),samples=[[str(a),str(b)] for a,b in samples])
        return None,dict(kind='unsupported_no_exact_sample')
    attempts=[]
    for fixed,free in ((X,Y),(Y,X)):
        for value in range(3):
            counts['slices']+=1
            parts=[sp.Poly(p.subs(fixed,value),free,extension=sp.I) for p in polynomials]
            common=sp.Poly(0,free,extension=sp.I)
            for p in parts:common=sp.gcd(common,p)
            roots=[sp.Integer(0)] if common.is_zero else sp.solve(common.as_expr(),free)
            attempts.append(dict(fixed=str(fixed),value=value,gcd=poly_data(common.as_expr(),[free]),root_count=len(roots)))
            for root in roots:
                a,b=(sp.Integer(value),root) if fixed==X else (root,sp.Integer(value))
                if all(zero(p.subs({X:a,Y:b})) for p in polynomials):
                    return (a,b),dict(kind='positive_dimensional_slice',attempts=attempts)
    return None,dict(kind='unsupported_no_slice_sample',attempts=attempts)

def acquire_field(a,b,counts):
    counts['joint_field_calls']+=1
    f,coeffs,reps=primitive_element([sp.I,a,b],Z,ex=True)
    polynomial=sp.Poly(f,Z,domain=sp.QQ).monic()
    def rep(values):return sum(sp.Rational(v)*Z**(len(values)-1-j) for j,v in enumerate(values))
    ii,aa,bb=map(rep,reps)
    assert sp.rem(ii**2+1,polynomial.as_expr(),Z)==0
    counts['resultants']+=1
    resultant=sp.Poly(sp.resultant(polynomial.as_expr(),T*T-aa*T+bb,Z),T,domain=sp.QQ).monic()
    zeta=sp.sqrt(2)*(1+sp.I)/2;field=sp.QQ.algebraic_field(zeta)
    counts['field_factorizations']+=1
    unit,factors=sp.factor_list(resultant.as_expr(),T,extension=zeta)
    def field_vector(value):
        element=field.from_sympy(value)
        coefficients=[sp.Rational(v) for v in element.to_list()]
        coefficients=[sp.Integer(0)]*(4-len(coefficients))+coefficients
        return list(reversed(coefficients))
    roots=[];factor_data=[]
    for factor,multiplicity in factors:
        p=sp.Poly(factor,T,extension=zeta);factor_data.append(dict(polynomial=str(p.as_expr()),multiplicity=multiplicity,
            coefficients=[[str(v) for v in field_vector(c)] for c in p.all_coeffs()]))
        if p.degree()!=1:continue
        root=-p.nth(0)/p.nth(1);vector=field_vector(root)
        assert zero(root-sum(vector[j]*zeta**j for j in range(4)))
        if vector not in roots:roots.append(vector)
    return roots,dict(minimal_polynomial=[str(v) for v in polynomial.all_coeffs()],
        primitive_combination=list(map(str,coeffs)),representations={name:[str(v) for v in sp.Poly(p,Z).all_coeffs()]
                                            for name,p in [('i',ii),('e1',aa),('e2',bb)]},
        resultant=[str(v) for v in resultant.all_coeffs()],factorization=factor_data,
        factorization_unit=[str(v) for v in field_vector(unit)],
        roots_in_field=[[str(v) for v in row] for row in roots])

def solve(data,bank,closure,index,checkpoint=lambda phase,value:None):
    start=time.monotonic();relations=[[(F(a),F(b)) for a,b in row] for row in closure['gaussian_relations']]
    ann=ga.nullspace(relations,6);scales=list(map(sp.Rational,bank['multipliers']))
    patterns=[1,X,X*X-2*Y,Y,X*Y,Y*Y]
    equations=[sp.expand(sum(expr(row[j])*patterns[j]/scales[j] for j in range(6))) for row in ann]
    counts=dict(random_trials=0,compression_groebner_calls=0,consensus_groebner_calls=0,
                zero_dimensional_solves=0,slices=0,joint_field_calls=0,resultants=0,
                field_factorizations=0,line_intersections=0,infinity_gcd_calls=0)
    result=dict(annihilator=[[ga.data(v) for v in row] for row in ann],
                equations=[poly_data(e,[X,Y]) for e in equations],trials=[],
                readout_complete=False,nonzero_word_excluded=False,lines=[],counts=counts)
    if not ann:
        result.update(status='complete_nonzero_exclusion',readout_complete=True,nonzero_word_excluded=True,
                      reason='all six product coordinates vanish',seconds=time.monotonic()-start)
        return result
    rng=random.Random(2026120707+index);accepted=None
    for trial in range(8):
        weights=[[rng.randrange(64) for _ in equations] for _ in range(3)]
        compressed=[sp.expand(sum(c*f for c,f in zip(row,equations))) for row in weights]
        counts['random_trials']+=1;counts['compression_groebner_calls']+=1
        gb=sp.groebner(compressed,X,Y,extension=sp.I)
        record=dict(trial=trial,weights=weights,compressed=[poly_data(p,[X,Y]) for p in compressed],
                    groebner=[poly_data(p.as_expr(),[X,Y]) for p in gb.polys],consensus=[])
        consensus=True
        for j,f in enumerate(equations):
            counts['consensus_groebner_calls']+=1
            check=sp.groebner(compressed+[Z*f-1],Z,X,Y,extension=sp.I)
            passed=len(check.polys)==1 and check.polys[0].as_expr()==1
            record['consensus'].append(dict(equation_index=j,passed=passed,
                groebner=[poly_data(p.as_expr(),[Z,X,Y]) for p in check.polys]))
            if not passed:consensus=False;break
        record['full_consensus']=consensus;result['trials'].append(record)
        checkpoint('ransac_trial',result)
        if not consensus:continue
        sample,evidence=sample_system(gb,counts);record['sampling']=evidence
        if sample is None:
            if evidence['kind']=='empty':result['finite_family_empty']=True
            else:result['finite_family_decline']=evidence['kind']
            break
        a,b=sample
        assert all(zero(f.subs({X:a,Y:b})) for f in equations)
        record['sample']=[str(a),str(b)];accepted=(a,b,'finite')
        checkpoint('ransac_sample',result);break
    inf2=all(row[5]==ga.ZERO for row in ann)
    result['infinity_squared_accepted']=inf2
    inf_eq=[sp.expand(expr(row[2])/scales[2]+expr(row[4])*X/scales[4]+expr(row[5])*X*X/scales[5]) for row in ann]
    result['infinity_mixed_equations']=[poly_data(e,[X]) for e in inf_eq]
    if accepted is None and not inf2:
        common=sp.Poly(0,X,extension=sp.I)
        for f in inf_eq:common=sp.gcd(common,sp.Poly(f,X,extension=sp.I));counts['infinity_gcd_calls']+=1
        result['infinity_gcd']=poly_data(common.as_expr(),[X])
        roots=[sp.Integer(0)] if common.is_zero else sp.solve(common.as_expr(),X)
        if roots:
            alpha=roots[0];assert all(zero(f.subs(X,alpha)) for f in inf_eq)
            accepted=(alpha,sp.Integer(0),'infinity_mixed')
    case=data['normalized_input'];chart=sp.Matrix(data['chart']);transport=sp.Matrix(data['transport'])
    lines=[]
    if inf2:
        lines=[family_selector.intersection_line(None,case,chart,'infinity')]
        result['selected_chart']='infinity_squared'
    elif accepted is not None:
        a,b,kind=accepted
        result['selected_sample']=[str(a),str(b)]
        roots,field=acquire_field(a,b,counts);result['field_readout']=field;result['selected_chart']=kind
        lines=[family_selector.intersection_line(root,case,chart) for root in roots]
        if kind=='infinity_mixed':lines.append(family_selector.intersection_line(None,case,chart,'infinity'))
    else:
        result.update(status='declined_no_accepted_family',seconds=time.monotonic()-start);return result
    counts['line_intersections']=len(lines)
    result.update(status='complete_line_cover' if lines else 'complete_nonzero_exclusion',
        readout_complete=True,nonzero_word_excluded=not lines,normalized_lines=lines,
        lines=[normalized.transport_line(line,transport,data['original_input']) for line in lines],
        seconds=time.monotonic()-start)
    return result
