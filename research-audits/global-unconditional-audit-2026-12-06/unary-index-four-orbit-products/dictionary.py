"""All original coordinate/metric offers; first-offer orbit representatives."""
from fractions import Fraction as F
import exact as e
from field import Field
from orbit import blocks,rotate,fmat,vec

def normalized(f,a):
    p=next(i for i,x in enumerate(a) if x!=f.zero);scale=a[p]
    return tuple(f.div(x,scale) for x in a),p,scale

def build(prepared,emit):
    counts={};f=Field(prepared['field_degree'],counts);h=fmat(prepared['hermitian']);ci=e.mat(prepared['chart']['inverse'])
    raw=[tuple(f.one if i==j else f.zero for i in range(4)) for j in range(4)]
    for k in range(prepared['n']):
        v=blocks(e.col(ci,k),f.d)
        raw.append(tuple(f.total(f.mul(h[i][j],f.conj(v[j])) for j in range(4)) for i in range(4)))
    assert len(raw)==36 and prepared['n']==32
    keys={};retained=[];offers=[]
    for index,a in enumerate(raw):
        normal,pivot,scale=normalized(f,a);orbit=[];current=normal
        for j in range(4):
            value,p,s=normalized(f,current);orbit.append(dict(rotation=j,coefficients=value,pivot=p,scale=s))
            current=rotate(f,current)
        key=min(tuple(tuple(z) for z in item['coefficients']) for item in orbit)
        witness=None
        if key in keys:
            representative=keys[key];base=retained[representative]['coefficients'];current=base
            for j in range(4):
                candidate,p,s=normalized(f,current)
                if candidate==normal:
                    scalar=f.div(normal[p],current[p]);assert tuple(f.mul(scalar,z) for z in current)==normal
                    witness=dict(rotation=j,normalized_scale=scalar,raw_scale=f.mul(scale,scalar));break
                current=rotate(f,current)
            assert witness is not None
        else:
            representative=len(retained);keys[key]=representative
            retained.append(dict(index=representative,offer_index=index,coefficients=normal,orbit_key=key))
        record=dict(index=index,kind='coordinate' if index<4 else 'metric',original_basis_index=None if index<4 else index-4,
                    raw_coefficients=a,normalized_coefficients=normal,pivot=pivot,normalizing_coefficient=scale,
                    orbit_candidates=orbit,orbit_key=key,representative=representative,
                    retained=retained[representative]['offer_index']==index,duplicate_witness=witness)
        offers.append(emit(record))
    return dict(offer_count=36,offers=offers,retained=retained,retained_count=len(retained),field_calls=counts)
