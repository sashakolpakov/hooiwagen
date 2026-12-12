"""Exact zeta-basis arithmetic for X^n+1; no import-time experiment."""
from fractions import Fraction as Q
class Field:
    def __init__(self,n):
        assert n>=2 and n&(n-1)==0
        self.n=n; self.zero=[Q(0)]*n; self.one=[Q(1)]+[Q(0)]*(n-1)
        self.pi=[Q(1),Q(-1)]+[Q(0)]*(n-2)
        self.work={'multiplications':0,'coefficient_products':0,'pi_divisions':0,'inverse_pivots':0,'inverse_updates':0}
    def vector(self,a):
        assert len(a)==self.n
        return [Q(x) for x in a]
    def add(self,a,b): return [x+y for x,y in zip(a,b)]
    def neg(self,a): return [-x for x in a]
    def sub(self,a,b): return [x-y for x,y in zip(a,b)]
    def mul(self,a,b):
        self.work['multiplications']+=1; self.work['coefficient_products']+=self.n*self.n
        out=self.zero[:]
        for j,x in enumerate(a):
            for k,y in enumerate(b):
                if j+k<self.n: out[j+k]+=x*y
                else: out[j+k-self.n]-=x*y
        return out
    def power(self,a,k):
        out=self.one[:]
        while k:
            if k&1: out=self.mul(out,a)
            k//=2
            if k: a=self.mul(a,a)
        return out
    def residue(self,a):
        assert all(x.denominator%2 for x in a)
        return sum(x.numerator for x in a)%2
    def divide_pi(self,a):
        assert self.residue(a)==0
        self.work['pi_divisions']+=1
        out=[Q(a[0])-sum(a,Q(0))/2]
        for x in a[1:]: out.append(out[-1]+x)
        assert all(x.denominator%2 for x in out)
        assert self.mul(self.pi,out)==a
        return out
    def valuation(self,a):
        if not any(a): return None
        k=0
        while self.residue(a)==0: a=self.divide_pi(a); k+=1
        return k
    def inverse_unit(self,a):
        assert self.residue(a)==1
        columns=[]
        for j in range(self.n):
            e=self.zero[:]; e[j]=Q(1); columns.append(self.mul(a,e))
        matrix=[[columns[j][i] for j in range(self.n)]+[self.one[i]] for i in range(self.n)]
        pivots=[]
        for j in range(self.n):
            p=next(i for i in range(j,self.n) if matrix[i][j])
            matrix[j],matrix[p]=matrix[p],matrix[j]
            v=matrix[j][j]; pivots.append({'column':j,'row':p,'pivot':str(v)})
            self.work['inverse_pivots']+=1
            matrix[j]=[x/v for x in matrix[j]]
            for i in range(self.n):
                if i!=j:
                    c=matrix[i][j]
                    matrix[i]=[x-c*y for x,y in zip(matrix[i],matrix[j])]
                    self.work['inverse_updates']+=self.n+1
        out=[row[-1] for row in matrix]
        assert self.mul(a,out)==self.one and all(x.denominator%2 for x in out)
        return out,pivots
    def from_digits(self,digits):
        out=self.zero[:]; p=self.one[:]
        for digit in digits:
            assert digit in(0,1)
            if digit: out=self.add(out,p)
            p=self.mul(p,self.pi)
        return out
    def encode(self,a): return [str(x) for x in a]
    def integers(self,a):
        assert all(x.denominator==1 for x in a)
        return [int(x) for x in a]
