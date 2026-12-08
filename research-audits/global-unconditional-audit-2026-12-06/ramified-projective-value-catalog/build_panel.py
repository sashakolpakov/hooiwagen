"""Fixed source construction. Producer receives forms and weights only."""
from field import Field
def full_cover(F,b):
    forms=[]
    for code in range(2**b):
        r=F.from_digits([(code>>j)&1 for j in range(b)])
        forms.append((F.neg(r),F.one))
    for code in range(2**(b-1)):
        s=F.from_digits([0]+[(code>>j)&1 for j in range(b-1)])
        forms.append((F.one,F.neg(s)))
    return forms
def record(F,name,forms):
    t=len(forms); W=2**128
    queries=[[1]*t,[W]*t,[W+j+1 for j in range(t)],[1 if j<2 else W for j in range(t)]]
    return {'id':name,'n':F.n,'forms':[{'a':F.integers(a),'b':F.integers(b)} for a,b in forms],'queries':queries}
def build():
    cases=[]
    for n in(4,8):
        for b in(1,2,3):
            F=Field(n); cases.append(record(F,f'full-n{n}-depth{b}',full_cover(F,b)))
    F=Field(8); c=F.one[:]; c[1]=1; c[2]=2**1024
    lower=F.add(F.one,F.mul(F.pi,c)); transformed=[]
    for a,b in full_cover(F,3): transformed.append((F.add(a,F.mul(b,F.pi)),F.add(F.mul(a,c),F.mul(b,lower))))
    cases.append(record(F,'sheared-n8-depth3-height1024',transformed))
    F=Field(8); p2=F.power(F.pi,2); p3=F.power(F.pi,3)
    mixed=[(F.zero,F.one),(F.neg(F.pi),F.one),(F.neg(F.one),F.one),(F.neg(F.add(F.one,p2)),F.one),(F.one,F.neg(F.pi)),(F.one,F.neg(F.add(F.pi,p3)))]
    scaled=[]
    for j,(a,b) in enumerate(mixed):
        c=F.power(F.pi,j%3); scaled.append((F.mul(c,a),F.mul(c,b)))
    cases.append(record(F,'mixed-depth-and-content-n8',scaled))
    F=Field(8); i=F.zero[:]; i[4]=1
    forms=[(F.one,F.zero),(F.zero,F.one),(F.one,F.one),(F.one,F.neg(i)),(F.one,F.sub(F.one,i)),(F.add(F.one,i),F.one)]
    cases.append(record(F,'gaussian-six-lift-n8',forms))
    F=Field(4); roots=[F.zero,F.pi,F.one,F.add(F.one,F.power(F.pi,5))]
    cases.append(record(F,'missing-projective-class-n4',[(F.neg(r),F.one) for r in roots]))
    return {'cases':cases}
