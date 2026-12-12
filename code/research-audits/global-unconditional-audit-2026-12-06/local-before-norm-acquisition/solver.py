"""Input-only local cubic coefficient acquisition. No fixture recognition."""
import time
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
import field as f
from lll import reduce

def value(x,y):return (f.mul(f.mul(x,x),y),f.mul(x,f.mul(y,y)))

def acquire_value_module():
    pi=f.sub(f.O,f.E[1]);points=((f.Z,f.O),(f.O,f.O),(f.O,f.Z),(pi,f.O))
    values=[value(x,y) for x,y in points]
    columns=[f.mul(a,t)+f.mul(b,t) for a,b in values for t in f.E]
    module=f.lattice(columns);v=f.sm(module['basis']);assert v.shape==(8,8)
    assert f.integral(v) and abs(v.det())>0
    # Coefficient integrality of every product c dot v, not trace duality.
    blocks=[]
    for col in range(8):
        a,b=f.coefficient(list(v[:,col]));blocks.append(f.matrix(a).row_join(f.matrix(b)))
    constraints=sp.Matrix.vstack(*blocks);assert f.integral(constraints)
    row_basis=hermite_normal_form(constraints.T.applyfunc(int))
    dual=row_basis.T.inv();assert dual.shape==(8,8)
    assert f.integral(constraints*dual)
    return dict(points=points,values=values,module=module,
                coefficient_constraints=f.fr(constraints),row_basis=f.fr(row_basis),dual_basis=f.fr(dual))

def child(beta,g,j):
    if beta is None:
        p=sp.eye(4);basis=p.col_join(sp.zeros(4));parameter=None
    else:
        multiplication=f.matrix(beta)
        rows=sp.eye(4).col_join(multiplication)
        parameter=f.lattice([list(rows[i,:]) for i in range(rows.rows)])
        w=f.sm(parameter['integer_basis']);d=parameter['denominator']
        p=d*w.T.inv();assert f.integral(p)
        basis=(multiplication*p).col_join(p)
    assert f.integral(basis) and basis.rank()==4
    action=p.inv()*f.matrix(f.E[1])*p;assert f.integral(action)
    assert j*basis==basis*action and action**4==-sp.eye(4)
    gram=basis.T*g*basis;f.positive(gram)
    bound=f.lower_grid(gram);i=min(range(4),key=lambda k:(gram[k,k],k))
    word=[int(x) for x in basis[:,i]];energy=f.F((sp.Matrix(word).T*g*sp.Matrix(word))[0])
    return dict(kind='infinity' if beta is None else 'finite',slope=beta,
                parameter_lattice=parameter,parameter_basis=f.fr(p),basis=f.fr(basis),
                gram=f.fr(gram),action=f.fr(action),bound=bound,witness_column=i,
                original_word=word,energy=energy)

def solve(data,checkpoint=lambda _:None):
    started=time.monotonic();g=f.sm(data['gram']);j=f.sm(data['action']);cap=int(data['cap'])
    assert cap>0
    result=dict(original_input=data,status='UNKNOWN',acquisition_status='not_started',phase='validate',
                candidates=[],children=[],work=dict(projective_points=0,value_image_columns=0,
                coefficient_integrality_rows=0,kernel_entries=0,permanent_terms=0,
                candidate_rows=0,ideal_acquisitions=0,child_acquisitions=0))
    def save(phase):
        result['phase']=phase;result['elapsed_seconds']=time.monotonic()-started
        result['max_recorded_numeric_bits']=f.bits(result);checkpoint(f.encode(result))
    h=f.recover_h(g,j)
    i=min(range(8),key=lambda k:(g[k,k],k));word=[int(k==i) for k in range(8)]
    result['incumbent']=dict(original_word=word,energy=f.F(g[i,i]))
    if h is None:
        result['reason']='unsupported marked coefficient chart';save('complete');return f.encode(result)
    result['hermitian']=h
    acquired=acquire_value_module();result['value_acquisition']=acquired
    result['work'].update(projective_points=4,value_image_columns=16,coefficient_integrality_rows=32)
    lam=f.sm(acquired['dual_basis']);v=f.sm(acquired['module']['basis'])
    kernel=f.cubic_kernel(h);result['kernel']=kernel
    cs=[f.coefficient(list(lam[:,i])) for i in range(8)]
    trace=sp.Matrix(8,8,lambda i,j:f.pairing(cs[i],cs[j],kernel)[0]);f.positive(trace)
    assert trace==trace.T
    result['trace_gram']=f.fr(trace);result['work'].update(kernel_entries=4,permanent_terms=24)
    save('acquired')
    reduced=reduce(f.fr(trace),20000);result['lll']=reduced
    u=f.sm(reduced['transform']);assert abs(u.det())==1 and u*trace*u.T==f.sm(reduced['gram'])
    coefficients=lam*u.T;result['reduced_coefficients']=f.fr(coefficients);save('reduced')
    for k in range(8):
        c=f.coefficient(list(coefficients[:,k]));assert c!=(f.Z,f.Z)
        content=f.ideal(c)
        images=[f.add(f.mul(c[0],tuple(f.F(x) for x in v[:4,col])),
                      f.mul(c[1],tuple(f.F(x) for x in v[4:,col]))) for col in range(8)]
        image=f.ideal(images);assert f.integral(f.sm(image['basis']))
        kap=f.pairing(c,c,kernel);norm=f.norm_real(kap);assert norm>0
        sc=norm*cap**6/content['norm'];sv=norm*cap**6/image['norm']
        result['candidates'].append(dict(index=k,coefficients=c,coefficient_ideal=content,
            value_ideal=image,kappa=kap,trace_norm=kap[0],norm_kappa=norm,
            score_coefficient=sc,score_value=sv,accepted=sv<1))
        result['work']['candidate_rows']+=1;result['work']['ideal_acquisitions']+=2
        save('candidates')
    passed=[x for x in result['candidates'] if x['accepted']]
    result['passing_rows']=[x['index'] for x in passed]
    if not passed:
        result['acquisition_status']='no_passing_row';save('complete');return f.encode(result)
    result['selected_row']=passed[0]['index'];c=passed[0]['coefficients']
    slopes=[None,f.Z]
    if c[0]!=f.Z and c[1]!=f.Z:
        beta=f.neg(f.div(c[1],c[0]))
        if beta not in slopes:slopes.append(beta)
    result['acquisition_status']='certified_cover'
    for beta in slopes:
        ch=child(beta,g,j);result['children'].append(ch);result['work']['child_acquisitions']+=1
        if ch['energy']<result['incumbent']['energy']:
            result['incumbent']=dict(original_word=ch['original_word'],energy=ch['energy'])
        save('children')
    best=result['incumbent']['energy']
    if best<=cap and all(ch['bound']['lower']>=best for ch in result['children']):
        result['status']='EXACT';result['minimum']=best
    save('complete');return f.encode(result)
