"""Bounded real SOS preprocessing followed by the archived finite selector."""
import importlib.util
from pathlib import Path
import time
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

SOURCE=Path(__file__).resolve().parent.parent/'slope-family-selector'/'solver.py'
spec=importlib.util.spec_from_file_location('archived_finite_selector',SOURCE)
old=importlib.util.module_from_spec(spec);spec.loader.exec_module(old)
a,b=old.a,old.b


def psd_terms(matrix):
    residual=matrix.copy();terms=[]
    for i in range(matrix.rows):
        pivot=residual[i,i]
        if pivot<0:return None
        if pivot==0:
            if any(residual[i,j]!=0 for j in range(matrix.cols)):return None
            continue
        vector=sp.zeros(matrix.rows,1);vector[i]=1
        for j in range(i+1,matrix.rows):vector[j]=residual[i,j]/pivot
        terms.append(dict(weight=str(pivot),coefficients=[str(v) for v in vector]))
        residual-=pivot*vector*vector.T
    assert residual==sp.zeros(matrix.rows)
    return terms


def sos_preprocess(equation):
    p=sp.Poly(equation,a,b,domain=sp.QQ)
    result=dict(original=old.poly_data(equation),attempts=[],status='unchanged')
    if p.total_degree()!=4 or p.coeff_monomial(a**4)==0:return [equation],result
    scale=p.coeff_monomial(a**4);e=sp.expand(equation/scale);p=sp.Poly(e,a,b)
    leading=sum(c*a**i*b**j for (i,j),c in p.terms() if i+j==4)
    if sp.expand(leading-(a*a+b*b)**2)!=0:return [equation],result
    u=p.coeff_monomial(a**3)/2;v=p.coeff_monomial(b**3)/2
    base=a*a+b*b+u*a+v*b
    if sp.Poly(sp.expand(e-base**2),a,b).total_degree()>2:return [equation],result
    q00=p.coeff_monomial(a*a)-u*u;q11=p.coeff_monomial(b*b)-v*v
    q01=(p.coeff_monomial(a*b)-2*u*v)/2
    candidates=[('first_diagonal',q00/2),('second_diagonal',q11/2)]
    discriminant=sp.factor((q00-q11)**2+4*q01*q01)
    root=sp.sqrt(discriminant)
    result.update(scale=str(scale),u=str(u),v=str(v),discriminant=str(discriminant),
                  rational_discriminant_square=bool(root.is_Rational))
    if root.is_Rational:candidates.append(('least_eigenvalue',(q00+q11-root)/4))
    seen=set()
    for source,w in candidates:
        if w in seen:continue
        seen.add(w);f=base+w;remainder=sp.Poly(sp.expand(e-f*f),a,b)
        attempt=dict(source=source,w=str(w),square=old.poly_data(f))
        if remainder.total_degree()>2:
            attempt['status']='nonquadratic';result['attempts'].append(attempt);continue
        c=lambda mon:remainder.coeff_monomial(mon)
        gram=sp.Matrix([[c(1),c(a)/2,c(b)/2],[c(a)/2,c(a*a),c(a*b)/2],
                        [c(b)/2,c(a*b)/2,c(b*b)]])
        terms=psd_terms(gram)
        attempt.update(residual_gram=old.matrix_data(gram),status='not_psd' if terms is None else 'accepted')
        result['attempts'].append(attempt)
        if terms is None:continue
        expressions=[f];reconstructed=f*f
        for term in terms:
            coeffs=list(map(sp.Rational,term['coefficients']))
            linear=coeffs[0]+coeffs[1]*a+coeffs[2]*b
            reconstructed+=sp.Rational(term['weight'])*linear*linear
            expressions.append(linear)
        assert sp.expand(e-reconstructed)==0
        attempt['terms']=terms
        result.update(status='real_zero_equivalent_sos',replacement=list(map(old.poly_data,expressions)))
        return expressions,result
    return [equation],result


def intersection_line(coeffs,case,chart,kind='finite'):
    j4=sp.zeros(4)
    for i in range(3):j4[i+1,i]=1
    j4[0,3]=-1
    if kind=='infinity':v=sp.Matrix.vstack(sp.eye(4),sp.zeros(4))
    else:v=sp.Matrix.vstack(old.multiplication(coeffs,j4),sp.eye(4))
    w=chart*v
    denominator=sp.ilcm(*[x.q for x in w])
    normal=hermite_normal_form(denominator*w.T)
    parameter=denominator*normal.inv().T
    basis=w*parameter
    assert all(x.q==1 for x in basis)
    child_action=parameter.inv()*j4*parameter
    assert all(x.q==1 for x in child_action)
    action=sp.Matrix(case['action']);gram=sp.Matrix(case['gram'])
    assert action*basis==basis*child_action
    return dict(kind=kind,slope=None if kind=='infinity' else list(map(str,coeffs)),
                field_basis=old.matrix_data(w),denominator=str(denominator),
                image_hnf=old.matrix_data(normal),parameter_basis=old.matrix_data(parameter),
                basis=old.matrix_data(basis),action=old.matrix_data(child_action),
                gram=old.matrix_data(basis.T*gram*basis))


def select(case,chart,small,multipliers,relation_rows):
    start=time.monotonic()
    counts=dict(combination_degree_attempts=0,combination_matrix_entries=0,
                membership_equations=0,real_samples=0,line_candidates=0,
                sos_candidate_attempts=0,sos_accepted=0,sos_declined=0)
    relations=sp.Matrix(relation_rows).T if relation_rows else sp.zeros(25,0)
    image=small*relations
    null=image.T.nullspace()
    annihilator=sp.Matrix.vstack(*(v.T for v in null)) if null else sp.zeros(0,small.rows)
    quotient=annihilator*small
    lag=[sp.prod((a-j)/sp.Rational(i-j) for j in range(5) if j!=i) for i in range(5)]
    weights=sp.Matrix([sp.expand(lag[i]*lag[j].subs(a,b)/multipliers[5*i+j]) for i in range(5) for j in range(5)])
    infinity=sp.Matrix([sp.Poly(lag[i],a).nth(4)/multipliers[5*i+j] if j==0 else 0 for i in range(5) for j in range(5)])
    originals=[sp.expand(x) for x in quotient*weights]
    counts['membership_equations']=len(originals)
    if image.rank()==small.rows:
        return dict(status='complete_nonzero_exclusion',relation_rank=small.rows,
                    annihilator=[],quotient=[],original_equations=[],
                    reason='full column span vanishes; P00 and P10 force z1=z2=0',
                    nonzero_word_excluded=True,family_found=True,lines=[],samples=[],
                    counts=counts,seconds=time.monotonic()-start)
    equations=[];sos=[]
    for equation in originals:
        transformed,record=sos_preprocess(equation);equations.extend(transformed);sos.append(record)
        counts['sos_candidate_attempts']+=len(record['attempts'])
        counts['sos_accepted']+=record['status']=='real_zero_equivalent_sos'
        counts['sos_declined']+=record['status']=='unchanged'
    gb=sp.groebner(equations,b,a,order='lex',domain=sp.QQ)
    generators=[p.as_expr() for p in gb.polys]
    result=dict(status='complete_family_search',relation_rank=image.rank(),
                annihilator=old.matrix_data(annihilator),quotient=old.matrix_data(quotient),
                original_equations=list(map(old.poly_data,originals)),sos_preprocessing=sos,
                equations=list(map(old.poly_data,equations)),groebner=list(map(old.poly_data,generators)))
    try:backwards=[old.combination(g,equations,counts) for g in generators]
    except ValueError as exc:
        result.update(status='incomplete',reason=str(exc),counts=counts,seconds=time.monotonic()-start)
        return result
    forwards=[]
    for equation in equations:
        quotients,remainder=gb.reduce(equation);assert remainder==0
        forwards.append(list(map(old.poly_data,quotients)))
    result.update(groebner_from_equations=backwards,equations_from_groebner=forwards)
    infinity_pass=all(x==0 for x in quotient*infinity)
    samples=[];lines=[];seen=set();finite='unsupported';reason=None
    if generators==[sp.Integer(1)]:finite='empty'
    else:
        univariate=[sp.Poly(g,a) for g in generators if not g.has(b) and g.has(a)]
        linear=[sp.Poly(g,b) for g in generators if sp.degree(g,b)==1 and not sp.Poly(g,b).nth(1).has(a)]
        if not gb.is_zero_dimensional or not univariate or not linear:
            result['status']='incomplete';reason='finite prototype requires triangular b-linear zero-dimensional output after verified real reduction'
        elif min(p.degree() for p in univariate)>4:
            result['status']='incomplete';reason='finite root degree exceeds four'
        else:
            finite='nonempty';pol=min(univariate,key=lambda p:p.degree());lin=linear[0]
            expr=-lin.nth(0)/lin.nth(1)
            # Eliminate b exactly before sampling. Do not filter algebraic
            # roots by a potentially inconclusive symbolic simplify test.
            for generator in generators:
                remainder=sp.Poly(sp.expand(generator.subs(b,expr)),a,domain=sp.QQ)
                pol=sp.gcd(pol,remainder)
            pol=pol.monic()
            result['sample_polynomial']=[str(x) for x in pol.all_coeffs()]
            result['sample_b_expression']=old.poly_data(expr)
            for root in pol.all_roots():
                other=sp.simplify(expr.subs(a,root))
                if root.is_real is None or other.is_real is None:
                    result['status']='incomplete';reason='exact sample reality undecided';continue
                if root.is_real is not True or other.is_real is not True:continue
                record=dict(a=old.real_record(root),b=old.real_record(other));samples.append(record)
                counts['real_samples']+=1
                ar=record['a']['real_field_coordinates'];br=record['b']['real_field_coordinates']
                if ar is None or br is None:record['nonzero_word_excluded']=True;continue
                record['nonzero_word_excluded']=False;ar=list(map(sp.Rational,ar));br=list(map(sp.Rational,br))
                for sign in (1,-1):
                    coeffs=[ar[0],sign*(ar[1]+br[1]),br[0],sign*(-ar[1]+br[1])]
                    counts['line_candidates']+=1;key=tuple(coeffs)
                    if key in seen:continue
                    seen.add(key);lines.append(intersection_line(coeffs,case,chart))
            if not samples and result['status']=='complete_family_search':finite='empty'
    if infinity_pass:lines.append(intersection_line(None,case,chart,'infinity'))
    result.update(reason=reason,finite=finite,infinity_pass=infinity_pass,
                  family_found=bool(samples) or infinity_pass,samples=samples,lines=lines,
                  nonzero_word_excluded=any(s['nonzero_word_excluded'] for s in samples),
                  counts=counts,seconds=time.monotonic()-start)
    return result
