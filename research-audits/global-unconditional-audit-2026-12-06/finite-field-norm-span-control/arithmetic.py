"""Tiny exact fields and span arithmetic; no evaluation of F_q^R domains."""
import hashlib
import itertools
import json


def digest(value):
    return hashlib.sha256(json.dumps(value, separators=(',', ':')).encode()).hexdigest()


class Field:
    def __init__(self, Q, f, modulus):
        assert Q in (2, 3) and 1 <= f <= 3
        assert len(modulus) == f + 1 and modulus[-1] == 1
        self.Q, self.f, self.q = Q, f, Q ** f
        self.modulus = list(modulus)
        self.counts = dict(add=0, negate=0, multiply=0, inverse=0, power=0,
                           table_entries=0, table_coefficient_products=0,
                           table_reduction_products=0)
        self.coordinates = [self.decode(x) for x in range(self.q)]
        self.addition = [[self.encode([(a+b) % Q for a,b in zip(x,y)])
                          for y in self.coordinates] for x in self.coordinates]
        self.negative = [self.encode([(-a) % Q for a in x]) for x in self.coordinates]
        self.multiplication = []
        for x in self.coordinates:
            row = []
            for y in self.coordinates:
                z = [0] * (2*f-1)
                for i,a in enumerate(x):
                    for j,b in enumerate(y):
                        z[i+j] = (z[i+j] + a*b) % Q
                        self.counts['table_coefficient_products'] += 1
                for j in range(2*f-2, f-1, -1):
                    for i in range(f):
                        z[j-f+i] = (z[j-f+i] - z[j]*modulus[i]) % Q
                        self.counts['table_reduction_products'] += 1
                row.append(self.encode(z[:f])); self.counts['table_entries'] += 1
            self.multiplication.append(row)

    def decode(self, x):
        out=[]
        for _ in range(self.f):
            out.append(x % self.Q); x //= self.Q
        assert x == 0
        return out

    def encode(self, x):
        return sum(a*self.Q**j for j,a in enumerate(x))

    def add(self, a, b):
        self.counts['add'] += 1
        return self.addition[a][b]

    def neg(self, a):
        self.counts['negate'] += 1
        return self.negative[a]

    def mul(self, a, b):
        self.counts['multiply'] += 1
        return self.multiplication[a][b]

    def pow(self, a, n):
        self.counts['power'] += 1
        result=1
        while n:
            if n & 1: result=self.mul(result,a)
            a=self.mul(a,a); n >>= 1
        return result

    def inv(self, a):
        assert a
        self.counts['inverse'] += 1
        z=self.pow(a,self.q-2)
        assert self.mul(a,z)==1
        return z


class Span:
    """Exact canonical RREF, including every zero/duplicate insertion attempt."""
    def __init__(self, field, width):
        self.field=field; self.width=width; self.rows={}; self.offered=0

    def insert(self, value):
        self.offered += 1
        v=list(value); assert len(v)==self.width
        F=self.field
        for p,row in sorted(self.rows.items()):
            if v[p]:
                c=F.neg(v[p])
                for j in range(p,self.width):
                    if row[j]: v[j]=F.add(v[j],F.mul(c,row[j]))
        p=next((j for j,a in enumerate(v) if a),None)
        if p is None:return False
        c=F.inv(v[p])
        for j in range(p,self.width):
            if v[j]:v[j]=F.mul(c,v[j])
        for row in self.rows.values():
            if row[p]:
                c=F.neg(row[p])
                for j in range(p,self.width):
                    if v[j]:row[j]=F.add(row[j],F.mul(c,v[j]))
        self.rows[p]=v
        return True

    def basis(self):return [row[:] for p,row in sorted(self.rows.items())]

    def annihilator(self):
        out=[];F=self.field
        for j in range(self.width):
            if j in self.rows:continue
            v=[0]*self.width;v[j]=1
            for p,row in self.rows.items():v[p]=F.neg(row[j])
            out.append(v)
        result=Span(F,self.width)
        for v in out:result.insert(v)
        return result.basis()


def poly_add(a,b,F):
    out=dict(a)
    for e,c in b.items():out[e]=F.add(out.get(e,0),c)
    return {e:c for e,c in out.items() if c}


def poly_mul(a,b,F):
    out={}
    for e,c in a.items():
        for d,v in b.items():
            k=tuple(x+y for x,y in zip(e,d))
            out[k]=F.add(out.get(k,0),F.mul(c,v))
    return {e:c for e,c in out.items() if c}


def poly_power(a,n,F,R):
    out={(0,)*R:1}
    for _ in range(n):out=poly_mul(out,a,F)
    return out


def polynomial_bank(case,F):
    R,k=case['R'],case['k'];zero=(0,)*R;one={zero:1}
    alpha=1 if F.f==1 else F.Q
    bank=[('zero',{})]
    exponents=sorted((e for e in itertools.product(range(k+1),repeat=R)
                      if sum(e)<=k),key=lambda e:(sum(e),e))
    for e in exponents:bank.append(('monomial:'+','.join(map(str,e)),{e:1}))
    x={(1,)+(0,)*(R-1):1}
    if R==1:
        linear=poly_add(x,{zero:alpha},F)
        for j in range(1,k+1):bank.append(('(X+alpha)^'+str(j),poly_power(linear,j,F,R)))
        bank.append(('X(X+alpha)',poly_mul(x,linear,F)))
    else:
        assert R==2 and k==2
        y={(0,1):1};a=poly_add(x,y,F);b=poly_add(x,{(0,1):alpha},F)
        bank.extend([('X+Y',a),('X+alpha Y',b),('(X+Y)^2',poly_mul(a,a,F)),
                     ('(X+alpha Y)^2',poly_mul(b,b,F)),('(X+Y)(X+alpha Y)',poly_mul(a,b,F)),
                     ('X+1',poly_add(x,one,F)),('Y+1',poly_add(y,one,F))])
    return bank


def serialize_bank(bank):
    return [dict(label=name,terms=[dict(exponents=list(e),coefficient=c)
                                  for e,c in sorted(poly.items())]) for name,poly in bank]
