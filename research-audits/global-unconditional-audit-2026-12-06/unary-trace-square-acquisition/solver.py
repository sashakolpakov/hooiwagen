"""Input-only unary trace-square coefficient acquisition and paired readout."""
from fractions import Fraction as F
import time
import exact as e
from field import Field
from lll import reduce
from search import search

def chart(g,j):
    n=g.nrows();assert n in (8,32) and g.ncols()==n and j.nrows()==n and j.ncols()==n
    assert e.integral(g) and e.integral(j) and g==g.transpose();e.gs(g)
    assert e.mpow(j,n)==-e.eye(n) and j.transpose()*g*j==g
    v=e.mat([[int(k==0)] for k in range(n)]);powers=[]
    for k in range(n):powers.append(e.col(v,0));v=j*v
    t=e.columns(powers[::2]+powers[1::2]);assert t.det()!=0
    return t

def values(field,tinv):
    n=tinv.nrows();d=field.d;points=[];vals=[]
    for i in range(n):
        points.append([i]);vals.append(field.value(*field.coefficients(e.col(tinv,i))))
        for j in range(i+1,n):
            points.append([i,j]);v=tuple(x+y for x,y in zip(e.col(tinv,i),e.col(tinv,j)))
            vals.append(field.value(*field.coefficients(v)))
    generators=[field.mul(a,z)+field.mul(b,z) for a,b in vals for z in field.basis]
    image=e.lattice(generators);v=e.mat(image['basis']);assert v.nrows()==v.ncols()==n
    constraints=[]
    for k in range(n):
        a,b=field.coefficients(e.col(v,k));constraints+=e.rows(e.hstack(field.matrix(a),field.matrix(b)))
    row_lattice=e.lattice(constraints);w=e.mat(row_lattice['integer_basis']);lam=row_lattice['denominator']*w.transpose().inv()
    assert e.integral(e.mat(constraints)*lam)
    return dict(point_schedule=points,point_count=len(points),value_sha256=e.digest(vals),
                module=image,constraint_sha256=e.digest(constraints),constraint_rows=len(constraints),
                constraint_row_lattice=row_lattice,dual_basis=e.rows(lam))

def acquire_child(beta,t,g,j,field):
    d=field.d
    if beta is None:m=e.mat([row[:d] for row in e.rows(t)])
    else:m=t*e.vstack(field.matrix(beta),e.eye(d))
    sat=e.saturation(m);b=e.mat(sat['basis']);p=e.mat(sat['parameter_basis'])
    action=p.inv()*field.matrix(field.w)*p;assert e.integral(action)
    assert e.mpow(j,2)*b==b*action and e.mpow(action,d)==-e.eye(d)
    gram=b.transpose()*g*b;e.gs(gram);bound=e.lower(gram)
    i=min(range(d),key=lambda k:(gram[k,k],k));word=[int(x) for x in e.col(b,i)];q=e.energy(g,word)
    return dict(slope=beta,kind='infinity' if beta is None else 'finite',rational_line=e.rows(m),
                saturation=sat,basis=e.rows(b),gram=e.rows(gram),action=e.rows(action),
                bound=bound,witness_column=i,word=word,energy=q)

def paired_map(first,second,j):
    b=e.mat(first['basis']);c=e.mat(second['basis']);target=j*b
    # Exact left inverse; the result is verified on all original coordinates.
    u=(c.transpose()*c).inv()*c.transpose()*target
    assert c*u==target and e.integral(u) and abs(e.frac(u.det()))==1
    assert u.transpose()*e.mat(second['gram'])*u==e.mat(first['gram'])
    return e.rows(u)

def roots(field,a,b):
    if a==field.zero:return dict(kind='axes',slopes=[None,field.zero],square_trace=[])
    c=field.div(b,a);delta=field.sub(field.mul(c,c),field.scale(field.w,4));trace=[]
    rr=field.square_roots(delta,trace)
    slopes=[field.scale(field.sub(z,c),F(1,2)) for z in rr]
    assert all(field.add(field.add(field.mul(z,z),field.mul(c,z)),field.w)==field.zero for z in slopes)
    assert len(slopes) in (0,2)  # w is not a square in this field.
    return dict(kind='quadratic',normalized_linear=c,discriminant=delta,square_trace=trace,slopes=slopes)

def solve(data,checkpoint=lambda _:None):
    started=time.monotonic();g=e.mat(data['gram']);j=e.mat(data['action']);cap=int(data['cap']);n=g.nrows()
    result=dict(original_input=data,status='UNKNOWN',phase='validate',candidates=[],children=[],work={})
    field=Field(n//2,result['work'])
    def save(phase):
        result['phase']=phase;result['elapsed_seconds']=time.monotonic()-started
        result['max_recorded_numeric_bits']=e.bits(result);checkpoint(e.encode(result))
    t=chart(g,j);ti=t.inv();bound=e.lower(g);i=min(range(n),key=lambda k:(g[k,k],k))
    result['incumbent']=dict(word=[int(k==i) for k in range(n)],energy=e.frac(g[i,i]))
    result['original_bound']=bound;result['lower']=bound['lower'];result['chart']=dict(matrix=e.rows(t),inverse=e.rows(ti))
    assert cap>=0
    def accept(word):
        q=e.energy(g,word);assert any(word) and q>0
        if q<result['incumbent']['energy']:result['incumbent']=dict(word=word,energy=q)
    def finish():
        best=result['incumbent']['energy'];assert result['lower']<=best
        if result['lower']==best:result['status']='EXACT';result['minimum']=best
        save('complete');return e.encode(result)
    h=field.recover(t.transpose()*g*t);result['hermitian']=h;save('chart')
    acquired=values(field,ti);result['value_acquisition']=acquired
    result['work'].update(value_points=acquired['point_count'],value_columns=acquired['module']['generator_count'],
                          coefficient_constraint_rows=acquired['constraint_rows'])
    v=e.mat(acquired['module']['basis']);lam=e.mat(acquired['dual_basis'])
    kernel=field.kernel(h);result['kernel']=kernel
    trace=lam.transpose()*field.gram(kernel['kernel'])*lam;assert trace==trace.transpose();e.gs(trace)
    result['trace_gram']=e.rows(trace);save('acquired')
    lll=reduce(e.rows(trace),20000,10);result['lll']=lll;u=e.mat(lll['transform'])
    assert abs(e.frac(u.det()))==1 and u*trace*u.transpose()==e.mat(lll['gram'])
    coefficients=lam*u.transpose();result['reduced_coefficients']=e.rows(coefficients);save('reduced')
    for k in range(n):
        a,b=field.coefficients(e.col(coefficients,k));assert (a,b)!=(field.zero,field.zero)
        images=[field.add(field.mul(a,tuple(e.col(v,z)[:field.d])),field.mul(b,tuple(e.col(v,z)[field.d:]))) for z in range(n)]
        image=field.ideal(images);assert e.integral(e.mat(image['basis']))
        kap=field.pairing((a,b),(a,b),kernel['kernel']);norm=field.real_norm(kap)
        score=norm*cap**(n//2)/image['norm']
        result['candidates'].append(dict(index=k,coefficients=[a,b],value_ideal=image,kappa=kap,norm_kappa=norm,
                                         trace_norm=kap[0],score=score,accepted=score<1))
        result['work']['candidate_rows']=k+1;save('candidates')
    passing=[r for r in result['candidates'] if r['accepted']];result['passing_rows']=[r['index'] for r in passing]
    if not passing:result['acquisition_status']='no_passing_row';return finish()
    result['selected_row']=passing[0]['index'];a,b=passing[0]['coefficients']
    for row in passing[1:]:
        c,d=row['coefficients']
        if field.sub(field.mul(a,d),field.mul(b,c))!=field.zero:
            result['acquisition_status']='independent_zero_rows';result['independent_rows']=[passing[0]['index'],row['index']]
            result['lower']=max(result['lower'],(cap//bound['energy_grid']+1)*bound['energy_grid']);return finish()
    readout=roots(field,a,b);result['readout']=readout;result['acquisition_status']='certified_cover'
    if not readout['slopes']:
        result['lower']=max(result['lower'],(cap//bound['energy_grid']+1)*bound['energy_grid']);return finish()
    for beta in readout['slopes']:
        ch=acquire_child(beta,t,g,j,field);result['children'].append(ch);accept(ch['word']);save('children')
    assert len(result['children'])==2
    result['paired_map']=paired_map(*result['children'],j)
    child_lower=min(ch['bound']['lower'] for ch in result['children'])
    cover_limit=(cap//bound['energy_grid']+1)*bound['energy_grid']
    result['lower']=max(result['lower'],min(cover_limit,child_lower));save('paired')
    if n==8 and result['lower']<result['incumbent']['energy']:
        first=result['children'][0];basis=e.mat(first['basis']);cg=e.mat(first['gram'])
        def improve(item):
            original=[int(x) for x in e.col(basis*e.mat([[x] for x in item['word']]),0)]
            accept(original);result['active_child_improvement']=dict(search=item,original_word=original);save('child_improvement')
        searched=search(cg,cap,5,100000,improve);result['child_search']=searched
        original=[int(x) for x in e.col(basis*e.mat([[x] for x in searched['word']]),0)];accept(original)
        result['lower']=max(result['lower'],min(cover_limit,searched['lower']))
    return finish()
