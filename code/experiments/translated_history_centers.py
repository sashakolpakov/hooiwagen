"""Affine constraints and certified pair extraction from unexpanded prefix histories."""
from collections import Counter
from argparse import ArgumentParser
from dataclasses import dataclass
from fractions import Fraction as F

from flint import fmpq_mat, fmpz_mat

from folded_anchor_windows import energy, evaluate, native_basis
from native_full_lane_join import lll_basis, matmul, transpose
from translated_prefix_shell import Shell, ball, dot, physical


def add(a,b):
    return tuple(x+y for x,y in zip(a,b))


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


@dataclass
class Moments:
    count: int
    total: tuple
    energy_sum: int
    rows: list
    ancestors: dict
    diamonds: int

    def shifted(self, offset):
        new_total = tuple(x+self.count*d for x,d in zip(self.total,offset))
        new_energy = self.energy_sum+2*dot(self.total,offset)+self.count*energy(offset)
        return new_total,new_energy


def shift_row(row, offset):
    # The row is (1,D,q(D)), with its homogenizing coordinate retained in row spans.
    scale, *word, q = row
    return [scale]+[a+scale*b for a,b in zip(word,offset)]+[q+2*dot(word,offset)+scale*energy(offset)]


def row_basis(rows):
    # Integer HNF spans the rational row space and avoids denominator growth.
    return [[int(z) for z in row] for row in fmpz_mat(rows).hnf().tolist() if any(row)]


def compile_histories(shell):
    n=shell.n
    zero=(0,)*n
    data={(0,()):Moments(1,zero,0,[[1,*zero,0]],{},0)}
    work=Counter()
    for level in range(1,n+1):
        for key,state in shell.layers[level].items():
            total,energy_sum=zero,0
            rows,ancestors=[],{}
            max_diamonds=0
            for edge in state.edges:
                previous=(level-1,edge.source[:-1])
                parent=data[previous]
                offset=physical(tuple(-s for s in edge.shift),shell.basis)
                subtotal,subenergy=parent.shifted(offset)
                total=add(total,subtotal)
                energy_sum+=subenergy
                rows.extend(shift_row(row,offset) for row in parent.rows)
                for anc,mult in [*parent.ancestors.items(),(previous,1)]:
                    ancestors[anc]=min(2,ancestors.get(anc,0)+mult)
                    work['ancestor updates']+=1
                max_diamonds=max(max_diamonds,parent.diamonds)
                work['edges']+=1
            for anc,mult in ancestors.items():
                if mult==2:
                    max_diamonds=max(max_diamonds,1+data[anc].diamonds)
            work['moment rows before reduction']+=len(rows)
            basis=row_basis(rows)
            work['moment rows after reduction']+=len(basis)
            data[level,key]=Moments(state.size,total,energy_sum,basis,ancestors,max_diamonds)
    return data,work


def singleton_fiber(shell, level, key, moments):
    x=physical(key+(0,)*(shell.n-level),shell.basis)
    vectors=shell.basis[level:]
    equations=[]
    for row in moments.rows:
        d,q=row[1:-1],row[-1]
        equations.append([2*dot(d,v) for v in vectors]+[-q-2*dot(d,x)])
    rref, rank=fmpq_mat(equations).rref()
    rows=[[F(str(u)) for u in row] for row in rref.tolist()]
    if any(not any(row[:-1]) and row[-1] for row in rows):
        return 'inconsistent',None
    kind='affordable'
    if rank<len(vectors):
        inverse=fmpq_mat(matmul(vectors,transpose(vectors))).inv()
        z0=inverse*fmpq_mat([[-dot(v,x)] for v in vectors])
        if rank:
            nonzero=[row for row in rows if any(row[:-1])]
            constraints=fmpq_mat([[str(v) for v in row[:-1]] for row in nonzero])
            rhs=fmpq_mat([[str(row[-1])] for row in nonzero])
            normal=inverse*constraints.transpose()
            z0+=normal*(constraints*normal).inv()*(rhs-constraints*z0)
        z=[F(str(z0[i,0])) for i in range(len(vectors))]
        least=energy(physical(key+tuple(z),shell.basis))
        if least>shell.cap:
            return 'outside',None
        if least<shell.cap:
            return 'free',None
        kind='cap center'
    else:
        z=[row[-1] for row in rows if any(row[:-1])]
    if any(v.denominator!=1 for v in z):
        return 'fractional',None
    word=physical(key+tuple(map(int,z)),shell.basis)
    return (kind if any(word) and energy(word)<=shell.cap else 'outside'),word


def select_offset(shell, data, level, key, target, exclude=None):
    """Minimize conditional expected squared distance by choosing one history."""
    n=shell.n
    offset=(0,)*n
    index=0
    decisions=0
    while level:
        state=shell.layers[level][key]
        trials=[]
        for edge in state.edges:
            previous=edge.source[:-1]
            parent=data[level-1,previous]
            delta=physical(tuple(-z for z in edge.shift),shell.basis)
            moved=add(offset,delta)
            total,squares=parent.shifted(moved)
            count=parent.count
            numerator=squares-2*dot(total,target)+count*energy(target)
            next_exclude=None
            if exclude is not None:
                blocked_index,blocked_point=exclude
                if edge.rank_start<=blocked_index<edge.rank_start+count:
                    count-=1
                    numerator-=energy(sub(blocked_point,target))
                    next_exclude=(blocked_index-edge.rank_start,blocked_point)
            decisions+=1
            if count:
                trials.append((F(numerator,count),edge.rank_start,previous,moved,next_exclude))
        _,start,key,offset,exclude=min(trials,key=lambda t:(t[0],t[1]))
        index+=start
        level-=1
    return index,offset,decisions


def initial_state(shell,returned,data,checker):
    # Choose a completed layer without referring to the independent sphere.
    level=min(v[1] for v in returned)
    best=min(v[0] for v in returned if v[1]==level)
    records=[v for v in returned if v[:2]==(best,level)]
    index_start=0
    prepared=set()
    for _,_,key,word in records:
        for i in range(data[level,key].count):
            j=i
            state=shell.layers[level][key]
            original=word
            for depth in range(level,0,-1):
                edge=next(e for e in state.edges if e.rank_start<=j<e.rank_start+e.size)
                j-=edge.rank_start
                original=sub(original,physical(edge.shift,shell.basis))
                state=shell.layers[depth-1][edge.source[:-1]]
            assert j==0 and checker(original) and energy(original)==best
            coeffs=tuple(dot(original,col) for col in shell.basis_inverse_columns)
            assert all(z.denominator==1 for z in coeffs)
            coeffs=tuple(map(int,coeffs))
            rank=index_start
            for depth in range(1,level+1):
                rep,edge=shell.forward[depth][coeffs[:depth]]
                coeffs=add(coeffs,edge.shift)
                rank+=edge.rank_start
            assert rep==key and physical(coeffs,shell.basis)==word and rank==index_start+i
            prepared.add(original)
        index_start+=data[level,key].count
    assert len(prepared)==index_start
    return level,best,len(records),prepared


def audit(shell,name,checker):
    data,work=compile_histories(shell)
    pairs=[]
    candidates=Counter()
    returned=[]
    max_serial=0
    for (level,key),m in data.items():
        if not 0<level<shell.n:
            continue
        max_serial=max(max_serial,m.diamonds)
        if m.count<2:
            continue
        kind,word=singleton_fiber(shell,level,key,m)
        candidates[kind]+=1
        if kind in ('affordable','cap center'):
            assert checker(word)
            returned.append((energy(word),level,key,word))
        pair_mean=F(2*(m.count*m.energy_sum-energy(m.total)),m.count*(m.count-1))
        pairs.append((pair_mean,level,key))
    mean,level,key=min(pairs)
    m=data[level,key]
    center=tuple(F(v,m.count) for v in m.total)
    i,d,n1=select_offset(shell,data,level,key,center)
    j,e,n2=select_offset(shell,data,level,key,d,(i,d))
    hit=sub(d,e)
    assert i!=j and any(hit) and checker(hit) and energy(hit)<=mean
    prepared=initial_state(shell,returned,data,checker) if returned else None
    # This audit happens after every proper-prefix choice above.
    full,nodes=ball(matmul(shell.basis,transpose(shell.basis)),(0,)*shell.n,F(shell.cap))
    words=[physical(z,shell.basis) for z in full if any(z)]
    true=min(map(energy,words))
    winners={w for w in words if energy(w)==true}
    assert len(winners)==shell.count and shell.minimum==true
    peak=max(((m.diamonds,k,m.count) for k,m in data.items() if k[0]<shell.n),
             key=lambda x:x[0])
    print(name,'cap, verified minimum, full count, sphere nodes',shell.cap,true,len(winners),nodes)
    print('proper-prefix moment tests',dict(sorted(candidates.items())),'affordable output energies',
          dict(sorted(Counter(t[0] for t in returned).items())))
    print('chosen pair mean, prefix level, number of paths, energy, inspected outgoing edges',
          mean,level,data[level,key].count,energy(hit),n1+n2)
    if returned:
        first=min(t[1] for t in returned)
        print('first proper decoded layer, candidates and comparators through that layer',first,
              sum(w['candidates'] for w in shell.work[:first]),sum(w['comparators'] for w in shell.work[:first]))
        layer,value,num_records,source=prepared
        print('selected pre-audit source layer, energy, records, distinct original words, first-shell mass',
              layer,value,num_records,len(source),F(len(source&winners),len(source)))
    print('proper-prefix serial diamonds',max_serial,'first maximum record',peak,
          'maximum full graph diamonds',max(v.diamonds for v in data.values()))
    if max_serial>=4:
        lev,record=peak[1]
        status,word=singleton_fiber(shell,lev,record,data[lev,record])
        print('four-diamond record exact affine radius decision',status,
              (energy(word),word) if word is not None else None)
    print('graph construction candidate / comparison / history edges / input and reduced span rows / ancestor updates',
          sum(s['candidates'] for s in shell.work),sum(s['comparators'] for s in shell.work),
          work['edges'],work['moment rows before reduction'],work['moment rows after reduction'],
          work['ancestor updates'])
    return returned, max_serial


def native(n,p,omega):
    seed=native_basis(n,p,omega)
    rows=matmul(transpose(lll_basis(matmul(seed,transpose(seed)))),seed)
    return audit(Shell(rows,min(map(energy,rows)),False),'native '+str((n,p,omega)),
                 lambda x:evaluate(x,omega,p)==0)


def parity_fiber(n):
    # For each class mod n/4 require its four physical coordinates congruent mod 2.
    rows=[]
    for j in range(n//4):
        rows.append([int(i%(n//4)==j) for i in range(n)])
        for k in range(1,4):
            rows.append([2*int(i==j+k*(n//4)) for i in range(n)])
    return audit(Shell(rows,min(map(energy,rows)),False),'four equal parities degree '+str(n),
                 lambda x:all((x[i]-x[i%(n//4)])%2==0 for i in range(n)))


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--native16',action='store_true',help='also check the larger original basis')
    options=parser.parse_args()
    native(8,3217,279)
    native(8,113,35)
    if options.native16:
        native(16,1153,194)
    for dimension in (8,16):
        returned,num=parity_fiber(dimension)
        assert returned and num==4
