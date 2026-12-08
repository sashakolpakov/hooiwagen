"""Local Hermitian coordinates and deterministic field-phase proposal."""
from flint import fmpz_mat, fmpz_mod_poly_ctx, fq_default_ctx, nmod_mat

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]
def nonzero(x):
    return not (x[0].is_zero() and x[1].is_zero())
def combine(x,s,y):
    return (x[0]+s*y[0],x[1]+s*y[1])

class Local:
    def __init__(self,p,fac,Q,K):
        self.p=p
        self.k=len(fac)-1
        self.d=len(Q)
        self.n=self.d//2
        pc=self.pc=fmpz_mod_poly_ctx(p)
        F=self.F=fq_default_ctx(modulus=pc(fac),var='v')
        self.zero=F.zero()
        self.one=F.one()
        r=F.gen()
        self.shifts={self.number(r**j):j for j in range(2*self.n)}
        assert len(self.shifts)==2*self.n
        self.shiftroots=[r**j for j in range(2*self.n)]
        # H(b_i,b_j)_+ has coefficients <b_i,J^l b_j>, linear in first argument.
        M=nmod_mat(Q,p)
        K=nmod_mat(K,p)
        layers=[]
        for j in range(self.n):
            layers.append([[int(e) for e in row] for row in M.tolist()])
            M=M*K
        d=self.d
        h=self.h=[[F(pc([a[i][j] for a in layers])) for j in range(d)] for i in range(d)]
        a,b=next((i,j) for i in range(d) for j in range(d) if not h[i][j].is_zero())
        i2,j2,den=next((i,j,den) for i in range(d) for j in range(d)
                       if not (den:=h[a][b]*h[i][j]-h[a][j]*h[i][b]).is_zero())
        self.P=[((h[i][b]*h[i2][j2]-h[i][j2]*h[i2][b])/den,
                 (h[a][b]*h[i][j2]-h[a][j2]*h[i][b])/den) for i in range(d)]
        self.R=[(h[a][j],h[i2][j]) for j in range(d)]
        assert all(dot(x,y)==h[i][j] for i,x in enumerate(self.P) for j,y in enumerate(self.R))
        for xs,mul in [(self.P,r),(self.R,r.inverse())]:
            for j in range(d):
                assert self.project(xs,[int(K[i,j]) for i in range(d)])==(mul*xs[j][0],mul*xs[j][1])

    def project(self,coords,vec):
        a=b=self.zero
        for i,v in enumerate(vec):
            c=int(v)%self.p
            if c:
                a+=coords[i][0]*c
                b+=coords[i][1]*c
        return (a,b)

    def number(self,x):
        return sum(int(a)*self.p**i for i,a in enumerate(x.to_list()))
    def elem(self,num):
        z=[]
        for _ in range(self.k):
            num,v=divmod(num,self.p);z.append(v)
        assert num==0
        return self.F(self.pc(z))
    def line(self,plus,minus):
        # [1,t] -> t, infinity -> -1. Pure negative gives kernel (-v_1,v_0).
        if not nonzero(plus):
            assert nonzero(minus)
            plus=(-minus[1],minus[0])
        return -1 if plus[0].is_zero() else self.number(plus[1]/plus[0])
    def eqs(self,key):
        l=(self.zero,self.one) if key==-1 else (self.one,self.elem(key))
        col=[]
        for x,y in zip(self.P,self.R):
            values=[]
            for z in (x[0]*l[1]-x[1]*l[0],dot(l,y)):
                a=[int(v) for v in z.to_list()]
                values+=a+[0]*(self.k-len(a))
            col.append(values)
        return [list(row) for row in zip(*col)]
    def roots(self,i,j,c,work):
        a=self.h[j][i]; b=self.h[i][i]+c*self.h[j][j]; d=c*self.h[i][j]
        if a.is_zero():
            if b.is_zero():
                if not d.is_zero():
                    work['constant_nonzero']+=1;return []
                work['identically_zero']+=1
                if c==1:
                    work['degenerate_monomial_trials']+=2*self.n
                    return self.shiftroots
                work['degenerate_other_norm_skipped']+=1
                return []
            work['linear']+=1
            r=-d/b
            if r.is_zero():
                work['zero_field_roots_excluded']+=1;return []
            return [r]
        discr=b*b-4*a*d
        if not discr.is_square():
            work['quadratic_nonsquare']+=1;return []
        sq=discr.sqrt()
        work['quadratic_repeated' if sq.is_zero() else 'quadratic_split']+=1
        ans=[(-b+sq)/(2*a)]
        if not sq.is_zero():ans.append((-b-sq)/(2*a))
        work['zero_field_roots_excluded']+=sum(r.is_zero() for r in ans)
        return sorted([r for r in ans if not r.is_zero()],key=self.number)

def add(menu,p,key,origin):
    lab=(p,key)
    if lab not in menu:menu[lab]=[0,origin]
    menu[lab][0]+=1

def build(data,menus,counts,update=None):
    Q,K=data['Q'],data['K']
    d=len(Q);n=d//2
    loc={p:Local(p,data['F'+str(p)],Q,K) for p in (3,11)}
    iden=fmpz_mat([[int(i==j) for j in range(d)] for i in range(d)])
    J=fmpz_mat(K);powers=[iden]
    for j in range(1,2*n):powers.append(powers[-1]*J)
    assert powers[n]==-iden
    for i in range(d):
        for p,C in loc.items():
            w=counts[str(p)];x,y=C.P[i],C.R[i]
            assert nonzero(x) or nonzero(y)
            key=C.line(x,y);event=[i+1,Q[i][i]]
            w['single_probes']+=1;add(menus['first_raw'],p,key,event)
            if dot(x,y).is_zero():
                add(menus['admitted'],p,key,event)
            else:w['single_membership_reject']+=1
            if nonzero(x):add(menus['both_raw'],p,C.line(x,y),event+['plus'])
            if nonzero(y):add(menus['both_raw'],p,C.line((C.zero,C.zero),y),event+['minus'])
    for i in range(d):
        if update:update(i)
        for j in range(i+1,d):
            for p,C in loc.items():
                w=counts[str(p)];w['pairs']+=1
                for c in range(1,p):
                    w['norm_trials']+=1
                    for s in C.roots(i,j,c,w):
                        w['phase_roots_examined']+=1
                        m=C.number(s)
                        x=combine(C.P[i],s,C.P[j]);y=combine(C.R[i],c/s,C.R[j])
                        assert dot(x,y).is_zero()
                        ev=[i+1,j+1,c,m]
                        if c==1 and m in C.shifts:w['monomial_phases']+=1
                        if not(nonzero(x) or nonzero(y)):
                            w['both_zero']+=1
                            if c!=1 or m not in C.shifts:continue
                            v=[int(i==k)+int(powers[C.shifts[m]][k,j]) for k in range(d)]
                            if not any(v):w['literal_zero_words']+=1;continue
                            level=0
                            while all(a%p==0 for a in v):
                                v=[a//p for a in v];level+=1
                            assert level>=1
                            w['physical_normalizations']+=1
                            x=C.project(C.P,v);y=C.project(C.R,v)
                            assert nonzero(x) or nonzero(y)
                            if not dot(x,y).is_zero():
                                w['normalized_anisotropic']+=1;continue
                            ev.extend(['divisions',level]);w['normalized_isotropic']+=1
                        if not nonzero(x):w['minus_only']+=1
                        elif not nonzero(y):w['plus_only']+=1
                        key=C.line(x,y)
                        add(menus['pair'],p,key,ev)
                        if c==1 and m in C.shifts:add(menus['monomial'],p,key,ev)
    return loc
