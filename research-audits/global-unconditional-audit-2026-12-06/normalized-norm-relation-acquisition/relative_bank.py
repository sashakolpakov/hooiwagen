"""Three proved Gaussian coefficient columns, exact reduction, and gcd readout."""
from fractions import Fraction as F
from math import gcd,lcm
import time
import sympy as sp
import gaussian as ga
from dependencies import ar,absolute,family_selector


def relative_norm(x):
    return (x[0]*x[0]-x[2]*x[2]+2*x[1]*x[3],
            2*x[0]*x[2]-x[1]*x[1]+x[3]*x[3])


def linear_product(x,y):
    out={}
    for i,a in enumerate(x):
        for j,b in enumerate(y):
            value=ga.mul(a,b)
            if value==ga.ZERO:continue
            e=[0]*8;e[i]+=1;e[j]+=1;e=tuple(e)
            out[e]=ga.add(out.get(e,ga.ZERO),value)
    return {e:v for e,v in out.items() if v!=ga.ZERO}


def poly_sum(parts):
    out={}
    for scalar,polynomial in parts:
        for e,value in polynomial.items():out[e]=ga.add(out.get(e,ga.ZERO),ga.mul(scalar,value))
    return {e:v for e,v in out.items() if v!=ga.ZERO}


def coefficient_columns(chart_inverse):
    c=ar.frows(chart_inverse)
    a=[ga.z(c[0][i],c[2][i]) for i in range(8)]
    b=[ga.z(c[1][i],c[3][i]) for i in range(8)]
    x=[ga.z(c[4][i],c[6][i]) for i in range(8)]
    y=[ga.z(c[5][i],c[7][i]) for i in range(8)]
    raw=[poly_sum([(ga.ONE,linear_product(a,a)),(ga.neg(ga.I),linear_product(b,b))]),
         poly_sum([(ga.z(-2),linear_product(a,x)),(ga.z(0,2),linear_product(b,y))]),
         poly_sum([(ga.ONE,linear_product(x,x)),(ga.neg(ga.I),linear_product(y,y))])]
    monomials=list(ar.compositions(2,8));columns=[];multipliers=[]
    for polynomial in raw:
        d=lcm(*(v.denominator for value in polynomial.values() for v in value))
        integers=[int(v*d) for e in monomials for v in polynomial.get(e,ga.ZERO)]
        content=gcd(*integers);assert content>0
        multiplier=F(d,content);multipliers.append(multiplier)
        columns.append([ga.scale(polynomial.get(e,ga.ZERO),multiplier) for e in monomials])
    return monomials,columns,multipliers


def coefficient_kernel(inverse_hermitian,multipliers):
    h=inverse_hermitian;grid=[0,1,2]
    values=[[ga.ZERO]*3 for _ in range(3)]
    for i,a in enumerate(grid):
        for j,b in enumerate(grid):
            eta=ar.add(h[0][0],ar.neg(tuple(F(b)*v for v in h[1][0])))
            eta=ar.add(eta,ar.neg(tuple(F(a)*v for v in h[0][1])))
            eta=ar.add(eta,tuple(F(a*b)*v for v in h[1][1]))
            values[i][j]=relative_norm(eta)
    vandermonde=sp.Matrix([[1,a,a*a] for a in grid]);inverse=ar.frows(vandermonde.inv())
    kernel=[[ga.scale(ga.summation(ga.scale(values[a][b],inverse[i][a]*inverse[j][b])
                                  for a in range(3) for b in range(3)),multipliers[i]*multipliers[j])
             for j in range(3)] for i in range(3)]
    assert all(kernel[i][j]==ga.conj(kernel[j][i]) for i in range(3) for j in range(3))
    real=[[F(0)]*6 for _ in range(6)]
    for i in range(3):
        for j in range(3):
            a,b=kernel[i][j]
            real[i][j]=real[i+3][j+3]=a
            real[i][j+3]=b;real[i+3][j]=-b
    return values,inverse,kernel,real


def polynomial_pattern(alpha):
    # Monic Norm_(E/Q(i))(Z-alpha): sigma_5 negates odd coefficients.
    conjugate=(alpha[0],-alpha[1],alpha[2],-alpha[3])
    trace=ar.add(alpha,conjugate);constant=relative_norm(alpha)
    assert trace[1]==trace[3]==0
    return [constant,(-trace[0],-trace[2]),ga.ONE]


def gcd_readout(case,chart,relations,multipliers):
    counters=dict(gaussian_polynomial_division_steps=0,field_root_candidates=0,
                  norm_pattern_membership_tests=0,line_intersections=0)
    reduced,pivots=ga.rref(relations,3)
    value_annihilator=ga.nullspace(relations,3)
    raw=[[ga.scale(v,1/multipliers[j]) for j,v in enumerate(row)] for row in value_annihilator]
    result=dict(gaussian_relation_rank=len(pivots),relation_rref=[[ga.data(v) for v in row] for row in reduced],
                value_annihilator=[[ga.data(v) for v in row] for row in value_annihilator],
                raw_polynomial_annihilator=[[ga.data(v) for v in row] for row in raw],
                readout_complete=False,nonzero_word_excluded=False,lines=[],counts=counters)
    if not raw:
        result.update(status='complete_nonzero_exclusion',readout_complete=True,nonzero_word_excluded=True,
                      infinity_admissible=False,gcd=[])
        return result
    infinity=ga.span_contains(raw,[ga.ONE,ga.ZERO,ga.ZERO]);result['infinity_admissible']=infinity
    common=[];chains=[]
    for row in raw:
        prior=common;common=ga.poly_gcd(common,row,counters)
        chains.append(dict(left=[ga.data(v) for v in prior],right=[ga.data(v) for v in row],
                           gcd=[ga.data(v) for v in common]))
    result.update(gcd=[ga.data(v) for v in common],gcd_chain=chains)
    if len(common)==1:
        if len(raw)==1 and ga.trim(raw[0]) and len(ga.trim(raw[0]))==1:
            line=family_selector.intersection_line(None,case,chart,'infinity')
            counters['line_intersections']+=1
            result.update(status='complete_line_cover',readout_complete=True,lines=[line])
        else:result.update(status='unresolved_constant_gcd',reason='constant gcd does not cover finite-ratio candidates')
        return result
    roots,evidence=ga.field_quadratic_roots(common)
    result['root_acquisition']=evidence;result['root_candidates']=[]
    for alpha in roots:
        counters['field_root_candidates']+=1
        pattern=polynomial_pattern(alpha);counters['norm_pattern_membership_tests']+=1
        accepted=ga.span_contains(raw,pattern)
        result['root_candidates'].append(dict(alpha=list(map(str,alpha)),norm_pattern=[ga.data(v) for v in pattern],accepted=accepted))
        if accepted:
            result['lines'].append(family_selector.intersection_line(list(map(sp.Rational,alpha)),case,chart))
            counters['line_intersections']+=1
    assert not infinity
    result.update(status='complete_line_cover' if result['lines'] else 'complete_nonzero_exclusion',
                  readout_complete=True,nonzero_word_excluded=not result['lines'])
    return result


def solve(case,absolute_result):
    started=time.monotonic();chart=sp.Matrix(absolute_result['chart']);ci=sp.Matrix(absolute_result['chart_inverse'])
    h=[[[F(x) for x in value] for value in row] for row in absolute_result['inverse_hermitian']]
    monomials,columns,multipliers=coefficient_columns(ci)
    evaluations,vandermonde_inverse,kernel,real=coefficient_kernel(h,multipliers)
    coefficient_real=[]
    for j in range(3):
        coefficient_real.append([v for value in columns[j] for v in value])
    for j in range(3):
        coefficient_real.append([v for value in columns[j] for v in ga.mul(ga.I,value)])
    assert ar.smatrix(coefficient_real).rank()==6
    setup=time.monotonic()-started;llstart=time.monotonic();ll=ar.exact_lll(real);llseconds=time.monotonic()-llstart
    transform=sp.Matrix(ll['transform']);rg=ar.smatrix(real);reduced=ar.smatrix(ll['gram'])
    assert abs(transform.det())==1 and transform*rg*transform.T==reduced
    vectors=[];relations=[]
    for i,row in enumerate(ll['transform']):
        coeffs=[ga.z(row[j],row[j+3]) for j in range(3)]
        norm=F(reduced[i,i]);passed=norm*case['cap']**2<1
        physical=[ga.summation(ga.mul(coeffs[j],columns[j][k]) for j in range(3)) for k in range(len(monomials))]
        vectors.append(dict(index=i,gaussian_coefficients=[ga.data(v) for v in coeffs],
                            physical_coefficients=[ga.data(v) for v in physical],norm=str(norm),passed=passed))
        if passed:
            relations.append(coeffs);relations.append([ga.mul(ga.I,v) for v in coeffs])
    readout=gcd_readout(case,chart,relations,multipliers)
    floor=min(ll['pivots'])*case['cap']**2
    return dict(monomials=monomials,columns=[[ga.data(v) for v in col] for col in columns],
        multipliers=list(map(str,multipliers)),evaluation_grid=[0,1,2],
        evaluation_kernel=[[ga.data(v) for v in row] for row in evaluations],
        vandermonde_inverse=[[str(v) for v in row] for row in vandermonde_inverse],
        kernel=[[ga.data(v) for v in row] for row in kernel],realified_gram=ar.rows(rg),
        lll=dict(status=ll['status'],transform=ll['transform'],gram=ar.rows(reduced),
                 mu=[[str(v) for v in row] for row in ll['mu']],pivots=list(map(str,ll['pivots'])),
                 counts=ll['counts'],seconds=llseconds),vectors=vectors,
        gaussian_relations_with_i=[[ga.data(v) for v in row] for row in relations],readout=readout,
        bank_floor_times_cap_power=str(floor),no_combination_passes=(floor>=1),
        counts=dict(physical_coefficient_polynomials=3,relative_field_norm_calls=9,
                    coefficient_rank=6,lll_calls=1,passing_real_rows=sum(v['passed'] for v in vectors),
                    certified_gaussian_rows_with_i=len(relations)),
        setup_seconds=setup,seconds=time.monotonic()-started)
