"""Exact Gram-only tree preparation, followed by an independent low-energy audit."""
from collections import Counter
from dataclasses import dataclass, field
from math import isqrt

import sympy as sp


def pair_energy(matrix, left, right):
    return sum(int(matrix[i,j])*left[i]*right[j]
               for i in range(len(left)) for j in range(len(right)))


@dataclass
class Cell:
    energy: int
    count: int
    example: tuple
    choices: list = field(default_factory=list)


class Node:
    def __init__(self, gram, inverse, tree, cap, stats, prime_check=None):
        self.prime_check=prime_check
        self.stats=stats
        if isinstance(tree,int):
            self.left=self.right=None
            self.sites=[tree]
        else:
            self.left=Node(gram,inverse,tree[0],cap,stats,prime_check)
            self.right=Node(gram,inverse,tree[1],cap,stats,prime_check)
            self.sites=self.left.sites+self.right.sites
        outside=[i for i in range(gram.rows) if i not in self.sites]
        self.root=not outside
        cross=gram.extract(outside,self.sites)
        pivots=cross.T.rref()[1]
        self.reading=cross.extract(pivots,range(cross.cols))
        self.rows=[tuple(int(v) for v in self.reading.row(i))
                   for i in range(self.reading.rows)]
        shape=self.reading*inverse.extract(self.sites,self.sites)*self.reading.T
        precision=shape.inv() if shape.rows else sp.zeros(0)
        den=1
        for v in precision:
            den=sp.ilcm(den,v.q)
        self.price_matrix=[[int(den*precision[i,j]) for j in range(precision.cols)]
                           for i in range(precision.rows)]
        self.scaled_cap=int(den)*cap
        self.cap=cap
        if self.rows:
            columns=self.reading.rref()[1]
            expansion=(cross.extract(range(cross.rows),columns) *
                       self.reading.extract(range(self.reading.rows),columns).inv())
            bonus=expansion.T*gram.extract(outside,outside).inv()*expansion
        else:
            bonus=sp.zeros(0)
        self.bonus_den=1
        for v in bonus:
            self.bonus_den=int(sp.ilcm(self.bonus_den,v.q))
        self.bonus_matrix=[[int(self.bonus_den*bonus[i,j]) for j in range(bonus.cols)]
                           for i in range(bonus.rows)]
        self.cells={}
        if self.left is None:
            i=self.sites[0]
            bound=cap*inverse[i,i]
            radius=isqrt(int(bound.p)//int(bound.q))
            # At interaction zero, signs ±1 and zero exhaust the minima per flag.
            if not self.rows and (not prime_check or not prime_check[1][i] % prime_check[0]):
                radius=min(radius,1)
            for value in range(-radius,radius+1):
                self.add((value,),gram[i,i]*value*value,1,value)
        else:
            coupling=tuple(tuple(int(gram[i,j]) for j in self.right.sites)
                           for i in self.left.sites)
            # Compute the interface of a full word from its child representatives.
            # Their optimal physical lifts can vary, but both interface and cross cost agree.
            for lkey,left in self.left.cells.items():
                for rkey,right in self.right.cells.items():
                    stats["child state pairs"]+=1
                    word=left.example+right.example
                    cross_energy=sum(a*sum(t*b for t,b in zip(row,right.example))
                                     for a,row in zip(left.example,coupling))
                    energy=left.energy+right.energy+2*cross_energy
                    self.add(word,energy,left.count*right.count,(lkey,rkey))
        stats["max states per node"]=max(stats["max states per node"],len(self.cells))
        stats["max interface rank"]=max(stats["max interface rank"],len(self.rows))
        stats["nodes"]+=1

    def key(self,word):
        reading=tuple(sum(c*v for c,v in zip(row,word)) for row in self.rows)
        if self.prime_check and not self.root:
            return reading,any(word),self.residue(word)
        return reading,any(word)

    def residue(self,word):
        modulus,row=self.prime_check
        return sum(row[i]*z for i,z in zip(self.sites,word)) % modulus

    def add(self,word,energy,mass,choice):
        if self.prime_check and self.root and self.residue(word):
            return
        key=self.key(word)
        value=key[0]
        charge=sum(row[i]*value[i]*value[j] for j,row in enumerate(self.price_matrix)
                   for i in range(len(value)))
        if charge>self.scaled_cap:
            return
        bonus=sum(row[i]*value[i]*value[j] for j,row in enumerate(self.bonus_matrix)
                  for i in range(len(value)))
        if self.bonus_den*(energy-self.cap)>bonus:
            return
        old=self.cells.get(key)
        if old is None or energy<old.energy:
            self.cells[key]=Cell(int(energy),mass,word,[(choice,mass)])
        elif energy==old.energy:
            old.count+=mass
            old.choices.append((choice,mass))

    def unrank(self,key,rank):
        assert 0<=rank<self.cells[key].count
        for choice,mass in self.cells[key].choices:
            if rank>=mass:
                rank-=mass
                continue
            if self.left is None:
                return (choice,)
            lk,rk=choice
            li,ri=divmod(rank,self.right.cells[rk].count)
            return self.left.unrank(lk,li)+self.right.unrank(rk,ri)
        raise AssertionError("rank not in any minimizing transition")

    def rank(self,word):
        key=self.key(word)
        cell=self.cells[key]
        if self.left is None:
            choice=word[0]
            local_rank=0
        else:
            split=len(self.left.sites)
            lw,rw=word[:split],word[split:]
            choice=(self.left.key(lw),self.right.key(rw))
            local_rank=(self.left.rank(lw)*self.right.cells[choice[1]].count+
                        self.right.rank(rw))
        offset=0
        for c,mass in cell.choices:
            if c==choice:
                return offset+local_rank
            offset+=mass
        raise ValueError("word does not attain its interface minimum")


def balanced_tree(items):
    if len(items)==1:
        return items[0]
    half=len(items)//2
    return balanced_tree(items[:half]),balanced_tree(items[half:])


def small_ball(dimension,budget,prefix=()):
    if dimension==0:
        yield prefix
        return
    for x in range(-isqrt(budget),isqrt(budget)+1):
        yield from small_ball(dimension-1,budget-x*x,prefix+(x,))


def run():
    n=8
    m=n//2
    mult=(1<<88)+17
    # ceil(cot(3*pi/(4m)))=2 for this m=4.
    a=4*mult+mult//7
    J=sp.zeros(n)
    for i in range(n-1):
        J[i+1,i]=1
    J[0,n-1]=-1
    base=a*sp.eye(n)
    for k in range(1,m):
        base+=mult*(J**k+(J**k).T)
    shear=sp.eye(n)+J+J**2
    gram=shear.T*base*shear
    assert gram==J.T*gram*J and abs(shear.det())==1
    cap=min(gram.diagonal())
    tree=balanced_tree([(i,i+m) for i in range(m)])
    stats=Counter()
    root=Node(gram,gram.inv(),tree,int(cap),stats)
    key=((),True)
    out=root.cells[key]
    words=set()
    for rank in range(out.count):
        local=root.unrank(key,rank)
        assert root.rank(local)==rank
        word=[0]*n
        for i,v in zip(root.sites,local):
            word[i]=v
        assert pair_energy(gram,word,word)==out.energy
        words.add(tuple(word))
    assert len(words)==out.count
    # Independent check only after the phase-indexed preparation has been determined.
    inv_shear=shear.inv()
    audit=set()
    checked=0
    for w in small_ball(n,int(out.energy)//mult):
        if not any(w):
            continue
        checked+=1
        val=pair_energy(base,w,w)
        assert val>=out.energy
        if val==out.energy:
            audit.add(tuple(int(x) for x in inv_shear*sp.Matrix(w)))
    assert words==audit and out.energy<cap
    print(f"rank-one n={n}, {mult.bit_length()}-bit multiplier {mult}, cap {cap}")
    print(f"minimum {out.energy}; uniform support {out.count}; sample {min(words)}")
    print("tree",dict(stats),"independent vectors through Gram lower bound",checked)


def prime_conductor_run():
    # L consists of Gaussian pairs (x,y) with (x+y)(omega)=0 modulo p.
    p=2**255-19
    omega=pow(2,(p-1)//4,p)
    assert sp.isprime(p) and omega*omega%p==p-1
    h=(1,omega,1,omega)
    gram=sp.Matrix([[3,0,1,0],[0,3,0,1],[1,0,3,0],[0,1,0,3]])
    entry=(1,1,-1,-1)
    cap=pair_energy(gram,entry,entry)
    assert sum(w*z for w,z in zip(h,entry))%p==0 and cap==8
    stats=Counter()
    root=Node(gram,gram.inv(),((0,1),(2,3)),cap,stats,(p,h))
    key=((),True)
    out=root.cells[key]
    got=set()
    for rank in range(out.count):
        word=root.unrank(key,rank)
        assert root.rank(word)==rank and pair_energy(gram,word,word)==out.energy
        got.add(word)
    # The proper-block interaction determines its entire integral word in this example.
    nodes=[root.left,root.right]
    while nodes:
        node=nodes.pop()
        assert node.reading.rank()==len(node.sites)
        if node.left:
            nodes.extend((node.left,node.right))
    original={w:pair_energy(gram,w,w) for w in small_ball(4,cap//2)
              if any(w) and sum(z*t for z,t in zip(w,h))%p==0}
    assert out.energy==min(original.values())==4
    assert got=={w for w,e in original.items() if e==out.energy}
    print(f"Gaussian rank two, {p.bit_length()}-bit conductor, cap={cap}, minimum={out.energy}, states={out.count}")
    print("conductor tree",dict(stats),"independent physical audit",sorted(got))


if __name__=="__main__":
    run()
    prime_conductor_run()
