"""Coefficient-Frobenius carries with a separate span for every seen-mask."""
import itertools
import time
from arithmetic import Field,Span,digest,polynomial_bank,serialize_bank


class Budget(Exception):pass


def check_time(deadline):
    if time.perf_counter()>deadline:raise Budget('shared aggregate deadline')


def specialize(poly,active,R,F):
    keep=set(active);out={}
    for e,c in poly.items():
        if any(e[j] for j in range(R) if j not in keep):continue
        d=tuple(e[j] for j in active)
        out[d]=F.add(out.get(d,0),c)
    return {e:c for e,c in out.items() if c}


def transfer(polys,states,digit,j,F):
    w=len(states);blocks=[]
    for poly in polys:
        rows=[]
        for a in states:
            row=[]
            for b_index,b in enumerate(states):
                e=tuple(d+F.Q*y-x for d,x,y in zip(digit,a,b))
                c=poly.get(e,0)
                if c:row.append((b_index,F.pow(c,F.Q**j)))
            rows.append(row)
        blocks.append(rows)
    assert all(len(block)==w for block in blocks)
    return blocks


def multiply_tuple(value,blocks,w,F):
    out=[0]*len(value)
    for i,block in enumerate(blocks):
        offset=i*w*w
        for a in range(w):
            for middle,row in enumerate(block):
                x=value[offset+a*w+middle]
                if not x:continue
                for b,y in row:
                    at=offset+a*w+b
                    out[at]=F.add(out[at],F.mul(x,y))
    return out


def descend(rows,F,base,P):
    out=Span(base,P)
    for row in rows:
        for j in range(F.f):out.insert([F.coordinates[x][j] for x in row])
    return out


def stratum(active,bank,case,F,base,deadline,progress):
    R,k=case['R'],case['k'];P=len(bank);r=len(active)
    polys=[specialize(poly,active,R,F) for name,poly in bank]
    if r==0:
        row=[F.pow(poly.get((),0),(F.q-1)//(F.Q-1)) for poly in polys]
        assert all(x<F.Q for x in row)
        basis=descend([row],F,base,P)
        return dict(active=active,carry_bound=0,carry_width=1,labels=[],layers=[],
                    coefficient_rows=[row],row_basis=basis.basis(),annihilator=basis.annihilator(),
                    rank=len(basis.rows),origin_norm_row=row,wrap_path=None)
    C=k//(F.Q-1);states=list(itertools.product(range(C+1),repeat=r));w=len(states)
    labels=list(itertools.product(range(min(F.Q-1,k+C)+1),repeat=r))
    width=P*w*w;initial=[0]*width
    for i in range(P):
        for a in range(w):initial[i*w*w+a*w+a]=1
    current={0:Span(F,width)};current[0].insert(initial);layers=[]
    for j in range(F.f):
        progress.update(layer=j,current_layer_offers=0,current_layer_retained=0)
        check_time(deadline);following={}
        transfers=[transfer(polys,states,d,j,F) for d in labels]
        for mask,space in sorted(current.items()):
            for value in space.basis():
                for d,blocks in zip(labels,transfers):
                    seen=sum(1<<a for a,x in enumerate(d) if x<F.Q-1)
                    target=mask|seen
                    if target not in following:following[target]=Span(F,width)
                    following[target].insert(multiply_tuple(value,blocks,w,F))
                    progress['current_layer_offers'] += 1
                progress['current_layer_retained']=sum(len(s.rows) for s in following.values())
                check_time(deadline)
        layers.append(dict(layer=j,tuple_dimension=width,masks=[dict(mask=mask,offered=s.offered,
                      retained=len(s.rows)) for mask,s in sorted(following.items())]))
        current=following
        progress['completed_layers']=layers
    accepted=current.get((1<<r)-1);rows=[]
    if accepted:
        for value in accepted.basis():
            row=[]
            for i in range(P):
                x=0
                for a in range(w):x=F.add(x,value[i*w*w+a*w+a])
                row.append(x)
            rows.append(row)
    basis=descend(rows,F,base,P)
    wrap=None
    if active==[0]:
        exponent=(F.Q-1,)+(0,)*(R-1)
        col=next(i for i,(name,p) in enumerate(bank) if p=={exponent:1})
        carry=states.index((1,));values=[]
        for j in range(F.f):
            t=transfer(polys,states,(0,),j,F)
            values.append(dict(t[col][carry]).get(carry,0))
        assert values==[1]*F.f
        wrap=dict(column=col,input_digits=[F.Q-1]*F.f,output_digits=[0]*F.f,
                  carries=[1]*F.f,unreduced_exponent=F.q-1,canonical_exponent=0,
                  matrix_entries=values)
    return dict(active=active,carry_bound=C,carry_width=w,labels=[list(d) for d in labels],
                layers=layers,coefficient_rows=rows,row_basis=basis.basis(),
                annihilator=basis.annihilator(),rank=len(basis.rows),wrap_path=wrap)


def tensor(bank,case,F,base,deadline):
    if F.Q<=case['k']:return dict(eligible=False)
    P=len(bank);R=case['R'];k=case['k']
    exponents=sorted(e for e in itertools.product(range(k+1),repeat=R) if sum(e)<=k)
    span=Span(F,P);span.insert([1]*P);layers=[]
    for j in range(F.f):
        following=Span(F,P)
        for row in span.basis():
            for e in exponents:
                following.insert([F.mul(x,F.pow(poly.get(e,0),F.Q**j))
                                  for x,(name,poly) in zip(row,bank)])
        layers.append(dict(layer=j,offered=following.offered,retained=len(following.rows)))
        span=following;check_time(deadline)
    result=descend(span.basis(),F,base,P)
    return dict(eligible=True,layers=layers,coefficient_rows=span.basis(),
                row_basis=result.basis(),annihilator=result.annihilator(),rank=len(result.rows))


def annihilates(rows,c,Q):return all(sum(a*b for a,b in zip(row,c))%Q==0 for row in rows)


def solve(case,deadline,progress=None):
    if progress is None:progress={}
    progress.update(phase='field_setup',completed_strata=0)
    started=time.perf_counter();F=Field(case['Q'],case['f'],case['modulus'])
    base=Field(case['Q'],1,[0,1]);bank=polynomial_bank(case,F);P=len(bank);R=case['R']
    progress.update(extension_field=F.counts,base_field=base.counts,phase='strata')
    strata=[];result=Span(base,P)
    for mask in range(1<<R):
        active=[j for j in range(R) if (mask>>j)&1]
        progress.update(active=active,completed_layers=[])
        record=stratum(active,bank,case,F,base,deadline,progress);strata.append(record)
        for row in record['row_basis']:result.insert(row)
        progress['completed_strata']=len(strata)
    row_basis=result.basis();annihilator=result.annihilator()
    progress['phase']='tensor_cross_check'
    cross=tensor(bank,case,F,base,deadline)
    if cross['eligible']:assert cross['row_basis']==row_basis and cross['annihilator']==annihilator
    constant=next(i for i,(name,p) in enumerate(bank) if p=={(0,)*R:1})
    indicator=next(i for i,(name,p) in enumerate(bank) if p=={(F.Q-1,)+(0,)*(R-1):1})
    c=[0]*P;c[constant]=1;c[indicator]=F.Q-1
    torus=next(s for s in strata if s['active']==list(range(R)))
    zero_support=dict(coefficients=c,torus_annihilated=annihilates(torus['row_basis'],c,F.Q),
                      full_annihilated=annihilates(row_basis,c,F.Q),
                      origin_value=sum(x*y for x,y in zip(strata[0]['origin_norm_row'],c))%F.Q)
    assert zero_support==dict(coefficients=c,torus_annihilated=True,full_annihilated=False,origin_value=1)
    square=None
    if F.Q==2:
        ix=next(i for i,(name,p) in enumerate(bank) if p=={(1,)+(0,)*(R-1):1})
        ix2=next(i for i,(name,p) in enumerate(bank) if p=={(2,)+(0,)*(R-1):1})
        c=[0]*P;c[ix]=1;c[ix2]=1
        assert annihilates(row_basis,c,F.Q)
        square=dict(coefficients=c,annihilated=True)
    layers=[layer for s in strata for layer in s['layers']]
    offered=sum(row['offered'] for layer in layers for row in layer['masks'])
    retained=sum(row['retained'] for layer in layers for row in layer['masks'])
    progress['phase']='complete'
    return dict(status='PASS',input=case,
                field=dict(q=F.q,encoding='base Q, constant coefficient first',
                           multiplication=F.multiplication,sha256=digest(F.multiplication)),
                columns=serialize_bank(bank),strata=strata,row_basis=row_basis,
                annihilator=annihilator,rank=len(row_basis),tensor_cross_check=cross,
                controls=dict(wrap=next(s['wrap_path'] for s in strata if s['active']==[0]),
                              zero_support=zero_support,norm_square_identity=square),
                work=dict(tuple_offers=offered,matrices_offered=P*offered,
                          retained_tuple_dimensions=retained,masks_reached=sum(len(x['masks']) for x in layers),
                          extension_field=F.counts,base_field=base.counts,
                          maximum_carry_width=max(s['carry_width'] for s in strata)),
                seconds=time.perf_counter()-started)
