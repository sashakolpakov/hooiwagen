"""Exact Gaussian image-module bases and primitive relative norm divisors."""
from math import lcm
from exact import *

def encode(value):
    if isinstance(value,F):return str(value)
    if isinstance(value,(list,tuple)):return [encode(v) for v in value]
    if isinstance(value,dict):return {k:encode(v) for k,v in value.items()}
    return value
def gaussian_xgcd(a,b,work):
    old,r=a,b;u,v=CO,CZ;s,t=CZ,CO;steps=[]
    while r!=CZ:
        work.charge('gaussian_euclidean_divisions');quot=cd(old,r)
        q=tuple(F((x+F(1,2)).numerator//(x+F(1,2)).denominator) for x in quot)
        rem=ca(old,cn(cm(q,r)));assert 2*cabs2(rem)<=cabs2(r)
        steps.append(dict(a=old,b=r,quotient=q,remainder=rem))
        old,r=r,rem;u,s=s,ca(u,cn(cm(q,s)));v,t=t,ca(v,cn(cm(q,t)))
        work.see([old,r,u,v,s,t])
    assert ca(cm(u,a),cm(v,b))==old
    return old,u,v,steps

def acquire(field,form,chart_inverse):
    work=field.work;n=field.n;m=field.m;d=chart_inverse.ncols()
    work.charge('image_ideals');generators=[]
    for j in range(d):
        x=tuple(frac(chart_inverse[i,j]) for i in range(n))
        y=tuple(frac(chart_inverse[n+i,j]) for i in range(n))
        generators.append(field.add(field.mul(form[0],x),field.mul(form[1],y)))
    denominator=lcm(*(x.denominator for col in generators for x in col))
    original=[[(denominator*generators[j][i],denominator*generators[j][i+m]) for j in range(d)] for i in range(m)]
    a=[[tuple(v) for v in row] for row in original];operations=[]
    for i in range(m):
        hit=next((j for j in range(i,d) if a[i][j]!=CZ),None)
        if hit is None:raise ValueError('image ideal is not full rank')
        if hit!=i:
            work.charge('gaussian_column_swaps')
            for row in a:row[i],row[hit]=row[hit],row[i]
            operations.append(dict(kind='swap',left=i,right=hit))
        for j in range(i+1,d):
            if a[i][j]==CZ:continue
            left,right=a[i][i],a[i][j]
            h,u,v,steps=gaussian_xgcd(left,right,work);s=cn(cd(right,h));t=cd(left,h)
            assert all(x.denominator==1 for c in (u,v,s,t) for x in c)
            assert ca(cm(u,t),cn(cm(v,s)))==CO
            work.charge('gaussian_column_combinations')
            for row in a:
                x,y=row[i],row[j];row[i]=ca(cm(u,x),cm(v,y));row[j]=ca(cm(s,x),cm(t,y))
                work.see([row[i],row[j]])
            operations.append(dict(kind='combine',row=i,left=i,right=j,coefficients=[u,v,s,t],euclidean_steps=steps))
    assert all(a[i][j]==CZ for i in range(m) for j in range(m,d))
    basis=[row[:m] for row in a]
    assert all(basis[i][j]==CZ for i in range(m) for j in range(i+1,m))
    determinant=CO
    for i in range(m):determinant=cm(determinant,basis[i][i])
    divisor=cscale(determinant,F(1,denominator**m))
    real=matrix([[basis[i][j][0] for j in range(m)]+[-basis[i][j][1] for j in range(m)] for i in range(m)]+
                [[basis[i][j][1] for j in range(m)]+[basis[i][j][0] for j in range(m)] for i in range(m)])
    value_matrix=matrix([[denominator*generators[j][i] for j in range(d)] for i in range(n)])
    inclusion=integer(real.inv()*value_matrix)
    work.charge('image_integer_hnfs');hnf=column_hnf(integer(value_matrix))
    index=abs(int(hnf.det()));assert index==abs(int(real.det()))
    assert cabs2(divisor)==F(index,denominator**n)
    return encode(dict(form=form,generators=generators,denominator=denominator,
                       gaussian_generators=original,operations=operations,gaussian_basis=basis,
                       real_basis=mrows(real),value_matrix=mrows(value_matrix),
                       inclusion=[[int(x) for x in row] for row in inclusion.tolist()],index=index,divisor=divisor,
                       divisor_norm_squared=cabs2(divisor)))
