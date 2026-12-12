"""Exact SA scalar refutations: -1 = positive cylinders + f*multiplier."""
from fractions import Fraction as F

def add(out, other, scale=F(1)):
    for key,value in other.items():
        out[key]=out.get(key,F(0))+scale*value
        if not out[key]: del out[key]
    return out

def cylinder(*literals):
    ones=zeros=0
    for bit,value in literals:
        if value: ones|=1<<bit
        else: zeros|=1<<bit
    assert not ones&zeros
    return {('c',ones,zeros):F(1)}

def equation_literal(bit=None,value=1):
    if bit is None: return {('e',0):F(1)}
    if value: return {('e',1<<bit):F(1)}
    return {('e',0):F(1),('e',1<<bit):F(-1)}

def forced_product(bit,forced,proof,other_bit,other_value,sign):
    """Certificate for sign*(b_bit-forced)*literal(other_bit,other_value)."""
    wrong_value=1-forced
    if sign*(1-2*forced)>0:
        return cylinder((bit,wrong_value),(other_bit,other_value))
    return add(dict(proof),cylinder((bit,wrong_value),(other_bit,1-other_value)))

def unsigned(bits,target):
    target=F(target)
    if bits<1: raise ValueError('at least one magnitude bit is required')
    top=(1<<bits)-1
    if target.denominator==1 and 0<=target<=top:
        return dict(status='feasible',magnitude=int(target))
    if target<0 or target>top:
        cert={}
        if target<0: denominator,sign,value=-target,-1,1
        else: denominator,sign,value=target-top,1,0
        add(cert,equation_literal(),F(sign)/denominator)
        for bit in range(bits): add(cert,cylinder((bit,value)),F(1<<bit)/denominator)
        return dict(status='refuted',certificate=cert)
    prefix=[];residual=target
    for bit in reversed(range(bits)):
        weight=1<<bit
        def forcing(value):
            denominator=weight-residual if value==0 else residual-(weight-1)
            assert denominator>0
            cert={};wrong=1-value
            for lower in range(bit):
                add(cert,cylinder((lower,wrong),(bit,wrong)),F(1<<lower)/denominator)
            add(cert,equation_literal(bit,wrong),F(-1 if value==0 else 1)/denominator)
            for previous,fixed,proof in prefix:
                correction=forced_product(previous,fixed,proof,bit,wrong,1 if value==0 else -1)
                add(cert,correction,F(1<<previous)/denominator)
            return cert
        if weight-1<residual<weight:
            return dict(status='refuted',certificate=add(forcing(0),forcing(1)))
        fixed=0 if residual<weight else 1
        prefix.append((bit,fixed,forcing(fixed)))
        residual-=fixed*weight
    raise AssertionError('nonintegral target must encounter a radix gap')

def signed(bits,target):
    target=F(target)
    if target.denominator==1 and abs(target)<1<<bits:
        return dict(status='feasible',magnitude=abs(int(target)),sign=int(target<0))
    cert={};sign_mask=1<<bits
    for sign in (0,1):
        branch=unsigned(bits,target if sign==0 else -target)
        assert branch['status']=='refuted'
        for key,coefficient in branch['certificate'].items():
            if key[0]=='c':
                _,ones,zeros=key
                add(cert,{('c',ones|(sign_mask if sign else 0),zeros|(0 if sign else sign_mask)):coefficient})
            else:
                mask=key[1]
                if sign: add(cert,{('e',mask|sign_mask):-coefficient})
                else: add(cert,{('e',mask):coefficient,('e',mask|sign_mask):-coefficient})
    return dict(status='refuted',certificate=cert)

def serialize(cert):
    return [dict(row=list(key),coefficient=str(value)) for key,value in sorted(cert.items())]

def verify(bits,target,cert,signed_magnitude=False):
    """Check a flat polynomial identity, not the constructor's proof trace."""
    target=F(target);equation={0:-target}
    for bit in range(bits):
        equation[1<<bit]=F(1<<bit)
        if signed_magnitude: equation[(1<<bit)|(1<<bits)]=F(-(2<<bit))
    total={};degree=4 if signed_magnitude else 2
    for key,coefficient in cert.items():
        if key[0]=='e':
            mask=key[1]
            assert mask.bit_count()+(2 if signed_magnitude else 1)<=degree
            for term,value in equation.items(): add(total,{term|mask:coefficient*value})
        else:
            _,ones,zeros=key
            assert coefficient>=0 and not ones&zeros
            assert (ones|zeros).bit_count()<=degree
            subset=zeros
            while True:
                add(total,{ones|subset:coefficient*(-1)**subset.bit_count()})
                if not subset: break
                subset=(subset-1)&zeros
    assert total=={0:F(-1)},total
    return dict(rows=len(cert),degree_bound=degree,
                numerator_bits=max(abs(v.numerator).bit_length() for v in cert.values()),
                denominator_bits=max(v.denominator.bit_length() for v in cert.values()))
