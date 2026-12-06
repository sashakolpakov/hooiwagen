"""Signed-overlap decision from graded paths and actual orders of path differences."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import chain
from math import gcd, lcm

from flint import fmpq_mat, fmpz_mat

from folded_anchor_windows import energy, evaluate, integer_rows
from native_failed_response import ball
from native_full_lane_join import matmul, transpose
from rectangular_prefix_overflow import rectangular_frame, first_window


def positive_definite(a):
    # Sylvester's criterion, with exact rational determinants.
    return all(fmpq_mat([[a[i,j] for j in range(k)] for i in range(k)]).det()>0
               for k in range(1,a.nrows()+1))


def frame_bounds(basis,image):
    n=len(basis)
    frame=fmpq_mat(basis).inv()*fmpq_mat(image)
    gram=frame*frame.transpose()
    ident=fmpq_mat([[int(i==j) for j in range(n)] for i in range(n)])
    if gram==ident:
        return F(1),F(1),0
    trace=sum(F(str(gram[i,i])) for i in range(n))
    mesh=2**16
    while not positive_definite(mesh*gram-ident):
        mesh*=2
    tests=1
    def end(upper):
        nonlocal tests
        low,high=0,int(mesh*trace)+1
        while high-low>1:
            mid=(low+high)//2
            tests+=1
            matrix=mid*ident-mesh*gram if upper else mesh*gram-mid*ident
            passed=positive_definite(matrix)
            if passed==upper:
                high=mid
            else:
                low=mid
        return F(high if upper else low,mesh)
    lower,upper=end(False),end(True)
    assert lower>0 and upper>=lower
    return lower,upper,tests


def common_integer_matrix(matrix):
    den=lcm(*(int(v.denominator) for v in matrix.entries()))
    rows=[[int(den*v) for v in row] for row in matrix.tolist()]
    return den,rows


class Physical:
    def __init__(self,basis,image):
        inverse=fmpq_mat(image).inv()
        self.den,self.check=common_integer_matrix(inverse)
        self.scale,self.lift=common_integer_matrix(inverse*fmpq_mat(basis))
        self.memo={}
        self.actual_orders=Counter()

    def probe(self,values,multiple):
        # No table of quotient elements. Each individual order comes from
        # the denominators of this array in the actual integral lattice basis.
        if not any(values):
            return None
        nz=tuple((i,z) for i,z in enumerate(values) if z)
        if nz not in self.memo:
            coords=[sum(z*self.check[i][j] for i,z in nz) for j in range(len(values))]
            order=self.den//gcd(self.den,*coords)
            self.memo[nz]=order
            self.actual_orders[order]+=1
        order=self.memo[nz]
        if order>1 and not multiple:
            return None
        num=[order*sum(z*self.lift[i][j] for i,z in nz) for j in range(len(values))]
        assert all(v%self.scale==0 for v in num)
        return tuple(v//self.scale for v in num),order


def symbol_graph(windows):
    out=defaultdict(list)
    for w in windows:
        out[w[:-1]].append((w[0],w[1:]))
    origins=sorted(set(out)|{w[1:] for w in windows})
    return origins,out


def bits(value):
    while value:
        bit=value&-value
        yield bit.bit_length()-1
        value-=bit


class GradeGraph:
    def __init__(self,n,origin,transitions,budget):
        self.n=n
        self.nodes=[(0,origin,0)]
        self.preds=[[]]
        self.levels=[[0]]
        self.count=[1]
        self.ref=[()]
        self.once=[0]
        self.twice=[0]
        self.serial=[0]
        self.prev=[None]
        self.terminal=[]
        self.edges=0
        for i in range(n):
            lookup={}
            for u in self.levels[-1]:
                _,state,grade=self.nodes[u]
                for digit,nxt in transitions[state]:
                    total=grade+digit*digit
                    if total>budget:
                        continue
                    key=(i+1,nxt,total)
                    if key not in lookup:
                        v=len(self.nodes)
                        lookup[key]=v
                        self.nodes.append(key)
                        self.preds.append([])
                        self.ref.append(self.ref[u]+(digit,))
                    v=lookup[key]
                    self.preds[v].append((u,digit))
                    self.edges+=1
            self.levels.append(list(lookup.values()))
            for v in self.levels[-1]:
                one=two=count=0
                best=(-1,None)
                for u,digit in self.preds[v]:
                    reaching=self.once[u]|(1<<u)
                    two|=self.twice[u]|(one&reaching)
                    one|=reaching
                    count+=self.count[u]
                    if self.serial[u]>best[0]:
                        best=(self.serial[u],('extend',u))
                for source in bits(two):
                    if self.serial[source]+1>best[0]:
                        best=(self.serial[source]+1,('diamond',source))
                self.once.append(one)
                self.twice.append(two)
                self.serial.append(best[0])
                self.prev.append(best[1])
                self.count.append(count)
        neg=tuple(-x for x in origin)
        self.terminal=[v for v in self.levels[-1] if self.nodes[v][1]==neg]

    def paths(self,a,v):
        if v==a:
            yield ()
            return
        for u,digit in self.preds[v]:
            if u==a or self.once[u]>>a&1:
                for pref in self.paths(a,u):
                    yield pref+(digit,)

    def serial_differences(self,v):
        # Serial disjoint-time diamonds with exact fixed energy on each arm.
        chain=[]
        cur=v
        while cur:
            kind,u=self.prev[cur]
            if kind=='diamond':
                chain.append((u,cur))
            cur=u
        assert len(chain)==self.serial[v]
        result=[]
        for u,t in chain:
            arms=self.paths(u,t)
            left,right=next(arms),next(arms)
            assert len(left)==len(right) and energy(left)==energy(right)
            delta=tuple(a-b for a,b in zip(left,right))
            initial,final=self.nodes[u][0],self.nodes[t][0]
            word=(0,)*initial+delta+(0,)*(self.n-final)
            result.append(word)
        assert sum(map(energy,result))<=4*self.nodes[v][2]
        return result

    def reference_differences(self,v,stats):
        # Extra paid polynomial probes: two prefixes of a reachable vertex
        # use the same suffix to this signed terminal and have the same grade.
        for t in bits(self.once[v]|(1<<v)):
            if not self.preds[t]:
                continue
            reference=self.ref[t]
            for u,digit in self.preds[t][1:]:
                other=self.ref[u]+(digit,)
                assert energy(other)==energy(reference)
                delta=tuple(a-b for a,b in zip(other,reference))
                stats['additional merging-arm probes']+=1
                yield delta+(0,)*(self.n-len(delta))


def decide(n,windows,lower,upper,bound,path_budget,physical,stats):
    budget=int(upper*bound)
    origins,trans=symbol_graph(windows)
    cells=[]
    found=None
    for origin in origins:
        graph=GradeGraph(n,origin,trans,budget)
        stats['graded DAG vertices']+=len(graph.nodes)
        stats['graded DAG edges']+=graph.edges
        for v in graph.terminal:
            size=graph.count[v]
            stats['signed paths counted']+=size
            stats['max serial diamonds']=max(stats['max serial diamonds'],graph.serial[v])
            cells.append((graph,v,size))
            if found is None:
                serial=[physical.probe(d,True) for d in graph.serial_differences(v)]
                stats['serial arm probes']+=len(serial)
                if serial:
                    assert all(serial)
                    reciprocal=sum(F(1,t*t) for _,t in serial)
                    limit=4*graph.nodes[v][2]/(lower*reciprocal)
                    short=min(serial,key=lambda pair:energy(pair[0]))
                    assert energy(short[0])<=limit
                    if limit<=bound:
                        stats['frame-order certificates']+=1
                    if energy(short[0])<=bound:
                        found=('serial arms',*short)
            if found is None:
                for d in graph.reference_differences(v,stats):
                    result=physical.probe(d,True)
                    if result and energy(result[0])<=bound:
                        found=('reference arms',*result)
                        break
    if found is not None:
        return found,True
    complete=True
    for graph,v,size in cells:
        if size>path_budget:
            complete=False
            stats['over path budget cells']+=1
            continue
        listed=0
        for array in graph.paths(0,v):
            listed+=1
            stats['listed individual paths']+=1
            result=physical.probe(array,False)
            if result and energy(result[0])<=bound:
                return ('walk',*result),True
        assert listed==size
    return None,complete


def fixture(n):
    if n in (8,16):
        p,w=(3217,279) if n==8 else (1153,194)
        cap,basis,image=rectangular_frame(n,p,w)
        return cap,basis,image,lambda x:evaluate(x,w,p)==0,(n,p,w)
    # A homogeneous dyadic-ring ideal: four equally spaced coefficients per
    # block are congruent modulo 2. Its index is 2^(3n/4), exponent two.
    assert n>=4 and not n&(n-1)
    rows=[]
    for j in range(n//4):
        rows.append([int(i%(n//4)==j) for i in range(n)])
        for k in range(1,4):
            rows.append([2*int(i==j+k*(n//4)) for i in range(n)])
    basis=integer_rows(fmpz_mat(rows).hnf())
    return min(map(energy,basis)),basis,basis,lambda x:all(
        (x[i]-x[i%(n//4)])%2==0 for i in range(n)),('four equal parities',n)


def order_two_control(n):
    """All readouts agree mod two, then multiply physically by 1+X+X²+X³."""
    assert n>=8 and not n&(n-1)
    raw=[[1]*n]+[[2*int(j==i) for j in range(n)] for i in range(1,n)]
    image=integer_rows(fmpz_mat(raw).hnf())
    multiplier=[[sum((1 if i+k<n else -1) for k in range(4) if (i+k)%n==j)
                 for j in range(n)] for i in range(n)]
    basis=matmul(image,multiplier)
    cap=min(energy(row) for row in integer_rows(fmpz_mat(basis).lll()))
    # Verify once on generators that x/2 is integral of even coordinate sum.
    # Therefore every nonzero physical vector has squared length at least 8.
    assert all(all(v%2==0 for v in row) and sum(row)%4==0 for row in basis)
    widths,work,windows=first_window(basis,image,cap,1)
    origins,trans=symbol_graph(windows)
    stats=Counter()
    physical=Physical(basis,image)
    found=None
    for origin in origins:
        # A witness found in a smaller language is still an original vector.
        # The lower bound here comes from the verified parity constraints.
        graph=GradeGraph(n,origin,trans,1)
        stats['graded DAG vertices']+=len(graph.nodes)
        stats['graded DAG edges']+=graph.edges
        stats['signed paths counted']+=sum(graph.count[v] for v in graph.terminal)
        for end in graph.terminal:
            serial=graph.serial_differences(end)
            stats['serial arm probes']+=len(serial)
            for d in chain(serial,graph.reference_differences(end,stats)):
                z=physical.probe(d,True)
                if z and z[1]>1 and energy(z[0])<=8:
                    found=(d,*z)
                    break
            if found:
                break
        if found:
            break
    assert found and energy(found[1])==8 and found[2]==2
    print('order-two same-parity input',n,'image index',abs(int(fmpz_mat(image).det())),
          'LLL cap',cap,'widths',widths,'prefix costs',dict(work),'windows',windows)
    print('grade-one probes',dict(stats),'actual residue orders',dict(physical.actual_orders),
          'difference nonzeros',[(i,v) for i,v in enumerate(found[0]) if v],
          'native multiple energy',energy(found[1]),'independent physical parity lower bound',8)


def run(n,limit,path_budget):
    cap,basis,image,check,label=fixture(n)
    low,high,tests=frame_bounds(basis,image)
    widths,prefix,windows=first_window(basis,image,cap,limit)
    physical=Physical(basis,image)
    print(label,'cap',cap,'first widths',widths,'prefix costs',dict(prefix),'windows',len(windows),
          'frame lower/upper/ratio exact',low,high,high/low,'PSD tests',tests,
          'full image index',abs(int(fmpz_mat(image).det())),flush=True)
    verified=None
    outcomes={}
    total_work=Counter()
    peak_diamonds=0
    for b in range(1,cap+1):
        stats=Counter()
        before=len(physical.memo)
        result,complete=decide(n,windows,low,high,b,path_budget,physical,stats)
        status=result[0] if result else ('NO' if complete else 'unknown')
        total_work.update({k:v for k,v in stats.items() if k!='max serial diamonds'})
        peak_diamonds=max(peak_diamonds,stats['max serial diamonds'])
        outcomes[b]=status
        if result:
            _,word,order=result
            assert check(word) and 0<energy(word)<=b
            verified=word
        print('B',b,'grade cap',int(high*b),'decision',status,
              (energy(verified),order) if result else '', 'uncached order tests',len(physical.memo)-before,
              dict(stats),flush=True)
        if result:
            break
    print('actual order histogram',dict(sorted(physical.actual_orders.items())))
    print('all decision costs',dict(total_work),'maximum serial diamonds',peak_diamonds)
    if n in (8,16):
        best=energy(verified) if verified else cap
        identity=[[int(i==j) for i in range(n)] for j in range(n)]
        reference,nodes=ball(identity,(0,)*n,F(best))
        feasible=[x for x in reference if any(x) and check(x)]
        true=min(map(energy,feasible))
        frame=fmpq_mat(basis).inv()*fmpq_mat(image)
        grades=Counter(energy([int(s) for s in (fmpq_mat([x])*frame).tolist()[0]])
                       for x in feasible if energy(x)==true)
        print('independent entire physical sphere minimum / nodes',true,nodes,'reading grades',dict(grades))
    else:
        # A nonzero even word costs >=4. An odd block contains four odd sites.
        # 2e0 actually belongs, so this audit needs no ambient enumeration.
        true=4
        print('independent parity-block minimum',true)
    assert all((b<true) for b,v in outcomes.items() if v=='NO')
    if verified:
        assert energy(verified)>=true
    complete_min=(verified is not None and all(outcomes.get(b)=='NO' for b in range(1,energy(verified))))
    print('full optimum established by this overlap run',complete_min,flush=True)
    if complete_min:
        orbit=[verified]
        for _ in range(1,2*n):
            orbit.append((-orbit[-1][-1],)+orbit[-1][:-1])
        inverse={word:j for j,word in enumerate(orbit)}
        assert len(inverse)==2*n and all(inverse[x]==j and check(x) and energy(x)==true
                                         for j,x in enumerate(orbit))
        print('reversibly indexed signed minimum orbit',len(orbit))


if __name__=='__main__':
    options=ArgumentParser(description=__doc__)
    options.add_argument('--degree',type=int,default=8)
    options.add_argument('--limit',type=int,default=3)
    options.add_argument('--path-budget',type=int,default=5000,
                         help='maximum complete paths listed in one origin/grade cell')
    options.add_argument('--order-two-control',action='store_true',
                         help='test a large-index input with a winning nontrivial residue order')
    args=options.parse_args()
    if args.order_two_control:
        order_two_control(args.degree)
    else:
        run(args.degree,args.limit,args.path_budget)
