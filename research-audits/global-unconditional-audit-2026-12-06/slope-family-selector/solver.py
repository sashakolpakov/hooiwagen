"""Finite exact family membership and line readout; no fixture references."""
import sys
import time
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
a,b,t = sp.symbols('a b t')


def poly_data(value):
    return [[int(e[0]),int(e[1]),str(c)]
            for e,c in sp.Poly(sp.expand(value),a,b,domain=sp.QQ).terms()]


def matrix_data(matrix):
    return [[str(v) for v in row] for row in matrix.tolist()]


def prepare(panel):
    started = time.monotonic()
    c = sp.Matrix([[sp.Rational(v) for v in col] for col in panel['columns']]).T
    _,selected = c.rref()
    basis = c[:,list(selected)]
    _,physical_rows = basis.T.rref()
    small = c[list(physical_rows),:]
    lag_a = [sp.prod((a-j)/sp.Rational(i-j) for j in range(5) if j!=i)
             for i in range(5)]
    lag_b = [f.subs(a,b) for f in lag_a]
    weights = sp.Matrix([sp.expand(lag_a[i]*lag_b[j]) for i,j in panel['grid']])
    infinity = sp.Matrix([sp.Poly(lag_a[i],a).nth(4) if j==0 else 0
                          for i,j in panel['grid']])
    info = dict(column_rank=len(selected), selected_columns=list(selected),
                physical_rows=list(physical_rows), coordinate_matrix=matrix_data(small),
                setup_seconds=time.monotonic()-started)
    return small,weights,infinity,info


def combination(target, equations, counters):
    """Exact bounded certificate search, charged even when a degree fails."""
    for degree in range(5):
        counters['combination_degree_attempts'] += 1
        mons = [a**i*b**j for i in range(degree+1) for j in range(degree+1-i)]
        columns = [sp.Poly(sp.expand(e*m),a,b) for e in equations for m in mons]
        target_poly = sp.Poly(target,a,b)
        exponents = sorted(set(target_poly.monoms()).union(*(set(p.monoms()) for p in columns)))
        mat = sp.Matrix([[p.coeff_monomial(e) for p in columns] for e in exponents])
        rhs = sp.Matrix([target_poly.coeff_monomial(e) for e in exponents])
        counters['combination_matrix_entries'] += mat.rows*mat.cols
        try:
            sol,params = mat.gauss_jordan_solve(rhs)
        except ValueError:
            continue
        sol = sol.subs({x:0 for x in params})
        multipliers = [sp.expand(sum(sol[i*len(mons)+j]*m for j,m in enumerate(mons)))
                       for i in range(len(equations))]
        assert sp.expand(sum(u*v for u,v in zip(multipliers,equations))-target)==0
        return dict(degree=degree,multipliers=list(map(poly_data,multipliers)))
    raise ValueError('bounded polynomial-combination certificate not found')


def real_record(value):
    value = sp.simplify(value)
    minimum = sp.Poly(sp.minimal_polynomial(value,t),t,domain=sp.QQ).monic()
    intervals = sp.polys.polytools.intervals(minimum,eps=sp.Rational(1,8))
    chosen = None
    for (lo,hi),multiplicity in intervals:
        if bool(sp.simplify(value-lo)>=0) and bool(sp.simplify(hi-value)>=0):
            chosen = [str(lo),str(hi)]
            break
    assert chosen is not None
    result = dict(minpoly=[str(c) for c in minimum.all_coeffs()], interval=chosen)
    try:
        coeffs = list(sp.to_number_field(value,sp.sqrt(2)).coeffs())
        coeffs = [sp.Integer(0)]*(2-len(coeffs))+coeffs
        result['real_field_coordinates'] = [str(coeffs[1]),str(coeffs[0])]
    except sp.polys.polyerrors.IsomorphismFailed:
        result['real_field_coordinates'] = None
    return result


def multiplication(coeffs,j4):
    result = sp.zeros(4)
    for k,v in enumerate(coeffs):
        result += v*(j4**k)
    return result


def line_from_slope(coeffs,panel):
    j4 = sp.Matrix(panel['action'])[:4,:4]
    m = multiplication(coeffs,j4)
    denominator = sp.ilcm(*[v.q for v in m])
    integer = denominator*m
    normal = hermite_normal_form(sp.Matrix.hstack(denominator*sp.eye(4),integer.T))
    lower = denominator*normal.inv().T
    basis = sp.Matrix.vstack(m*lower,lower)
    assert all(v.q==1 for v in basis)
    action = lower.inv()*j4*lower
    assert all(v.q==1 for v in action)
    g = sp.Matrix(panel['gram']); j=sp.Matrix(panel['action'])
    assert j*basis==basis*action
    return dict(kind='finite',slope=list(map(str,coeffs)),basis=matrix_data(basis),
                gram=matrix_data(basis.T*g*basis), action=matrix_data(action))


def solve_case(panel,case,prepared):
    started=time.monotonic()
    small,weights,infinity,_=prepared
    counts=dict(combination_degree_attempts=0,combination_matrix_entries=0,
                membership_equations=0,real_samples=0,line_candidates=0)
    input_rows=case['relation_rows']
    relations=sp.Matrix([[sp.Rational(v) for v in row] for row in input_rows]).T if input_rows else sp.zeros(25,0)
    image=small*relations
    null=image.T.nullspace()
    annihilator=sp.Matrix.vstack(*(v.T for v in null)) if null else sp.zeros(0,small.rows)
    quotient=annihilator*small
    equations=[sp.expand(v) for v in quotient*weights]
    counts['membership_equations']=len(equations)
    gb=sp.groebner(equations,b,a,order='lex',domain=sp.QQ)
    generators=[p.as_expr() for p in gb.polys]
    backwards=[combination(g,equations,counts) for g in generators]
    forwards=[]
    for e in equations:
        quotients,remainder=gb.reduce(e)
        assert remainder==0
        forwards.append(list(map(poly_data,quotients)))
    infinity_pass=all(v==0 for v in quotient*infinity)
    samples=[]; lines=[]; seen=set()
    status='complete_family_search'
    reason=None
    if generators==[sp.Integer(1)]:
        finite='empty'
    else:
        univariates=[sp.Poly(g,a) for g in generators if not g.has(b) and g.has(a)]
        linear=[sp.Poly(g,b) for g in generators if sp.degree(g,b)==1
                and not sp.Poly(g,b).nth(1).has(a)]
        if not gb.is_zero_dimensional or not univariates or not linear:
            finite='unsupported'; status='incomplete'
            reason='finite prototype requires triangular b-linear zero-dimensional output'
        else:
            univariate=min(univariates,key=lambda p:p.degree())
            if univariate.degree()>4:
                finite='unsupported'; status='incomplete'; reason='finite root degree exceeds four'
            else:
                finite='nonempty'
                linear=linear[0]
                expr_b=-linear.nth(0)/linear.nth(1)
                for root in univariate.all_roots():
                    other=sp.simplify(expr_b.subs(a,root))
                    if root.is_real is None or other.is_real is None:
                        status='incomplete'; reason='exact sample reality was not decided'
                        continue
                    if root.is_real is not True or other.is_real is not True:
                        continue
                    if any(sp.simplify(g.subs({a:root,b:other}))!=0 for g in generators):
                        continue
                    record=dict(a=real_record(root),b=real_record(other))
                    samples.append(record); counts['real_samples']+=1
                    ar=record['a']['real_field_coordinates']; br=record['b']['real_field_coordinates']
                    if ar is None or br is None:
                        record['nonzero_word_excluded']=True
                        continue
                    ar=list(map(sp.Rational,ar)); br=list(map(sp.Rational,br))
                    record['nonzero_word_excluded']=False
                    for sign in (1,-1):
                        coeffs=[ar[0],sign*(ar[1]+br[1]),br[0],sign*(-ar[1]+br[1])]
                        counts['line_candidates']+=1
                        key=tuple(coeffs)
                        if key in seen:
                            continue
                        seen.add(key); lines.append(line_from_slope(coeffs,panel))
                if not samples and status=='complete_family_search':
                    finite='empty'
    if infinity_pass:
        basis=sp.Matrix.vstack(sp.eye(4),sp.zeros(4))
        lines.append(dict(kind='infinity',basis=matrix_data(basis),
                          gram=matrix_data(basis.T*sp.Matrix(panel['gram'])*basis),
                          action=matrix_data(sp.Matrix(panel['action'])[:4,:4])))
    return dict(id=case['id'],status=status,reason=reason,
                relation_rank=image.rank(),annihilator=matrix_data(annihilator),
                quotient=matrix_data(quotient),equations=list(map(poly_data,equations)),
                groebner=list(map(poly_data,generators)),
                groebner_from_equations=backwards,equations_from_groebner=forwards,
                finite=finite,infinity_pass=infinity_pass,
                family_found=(bool(samples) or infinity_pass),samples=samples,lines=lines,
                counts=counts,seconds=time.monotonic()-started)


def solve(panel):
    started=time.monotonic()
    prepared=prepare(panel)
    results=[solve_case(panel,case,prepared) for case in panel['cases']]
    return dict(prepared=prepared[3],cases=results,solver_seconds=time.monotonic()-started,
                actual_profile_acquisition=False)
