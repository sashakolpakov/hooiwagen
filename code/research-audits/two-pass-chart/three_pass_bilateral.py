"""Exact binary replay of the three-pass bilateral sparse-support obstruction.

Each schedule updates the target basis column by adding the source basis column.
Forward updates on coordinates run in reverse order, inverse updates chronologically.
Input t is at the interface after the first pass. We measure support on both
ends, so the relevant product is (S1 t, S3^-1 S2^-1 t). Python standard library.
"""
from fractions import Fraction
from math import comb
from random import Random


def act(word, schedule, inverse):
    for i,j in (schedule if inverse else reversed(schedule)):
        word ^= ((word >> i) & 1) << j
    return word


def even_wrap_prefix(word, order):
    running = 0
    result = 0
    for i in order:
        running ^= (word >> i) & 1
        result |= running << i
    return result ^ (running << order[0])


def middle_value(word,d):
    rot = (word >> 1) | ((word & 1) << (d-1))
    return word ^ rot ^ ((word & 1) << (d-2))


def cycle(order):
    return [(u,order[(i+1)%len(order)]) for i,u in enumerate(order)]


def middle(d):
    return [(i,(i-1) % d) for i in range(d)]


def prefix_counts(d):
    chart = [[0]*(d+1) for _ in range(d+1)]
    for t in range(1<<d):
        w = t.bit_count()
        # Ordinary (before terminal correction) prefix sums.
        x=t
        for k in range(1,d):
            x ^= (t << k) & ((1<<d)-1)
        chart[w][x.bit_count()] += 1
    checks=0
    for w,row in enumerate(chart):
        lower=(w+1)//2
        upper=w//2
        for K in range(d+1):
            count=sum(row[:K+1])
            assert count <= comb(d,upper)*comb(K,lower)
            if K <= d//4 and count:
                assert w <= 2*K or w==0
                p=Fraction(count,comb(d,w))
                assert p <= 2**w*Fraction(2*K,d)**lower
            checks+=1
    return checks


def inspect(d,seed):
    rng=Random(seed)
    order1=list(range(d)); order3=list(range(d))
    rng.shuffle(order1); rng.shuffle(order3)
    # Reversal in the first pass makes its FORWARD action an accumulator.
    s1=cycle(order1)[::-1]
    s2=middle(d)
    s3=cycle(order3)
    e1=[]; e3=[]
    for i in range(d):
        t=1<<i
        left=act(t,s1,False)
        c=act(t,s2,True)
        right=act(c,s3,True)
        assert c==middle_value(t,d)
        assert left==even_wrap_prefix(t,order1)
        assert right==even_wrap_prefix(c,order3)
        assert act(act(act(right,s3,False),s2,False),s1,False)==left
        e1.append(left);e3.append(right)
    # Gray traversal. The direct formulas are also checked on all small words.
    left=right=0; histogram=[0]*(d+1); allones=(1<<d)-1
    for k in range(1,1<<d):
        i=(k&-k).bit_length()-1
        left ^= e1[i]; right ^= e3[i]
        t=k^(k>>1)
        if d <= 12:
            assert left==act(t,s1,False) and right==act(act(t,s2,True),s3,True)
            c=middle_value(t,d)
            if t!=allones:
                deriv=t^((t>>1)|((t&1)<<(d-1)))
                assert (c.bit_count()+1)//2 >= deriv.bit_count()//2
        histogram[max(left.bit_count(),right.bit_count())] += 1
    best=next(k for k,h in enumerate(histogram) if h)
    assert sum(histogram)==(1<<d)-1
    print(f"D={d:2} seed={seed} number={sum(histogram):7} min-max-weight={best} ties={histogram[best]}")
    return best


def integral_step(vec,sched,inverse=False,transpose=False):
    out=list(vec)
    for target,source,sign in (sched if inverse != transpose else reversed(sched)):
        if transpose:
            target,source=source,target
        out[source]+=(-sign if inverse else sign)*out[target]
    return out


def integer_dual_control(d,seed):
    rng=Random(seed)
    order1=list(range(d)); order3=list(range(d))
    rng.shuffle(order1); rng.shuffle(order3)
    def signed(pairs):
        return [(i,j,rng.choice((-1,1))) for i,j in pairs]
    s1=signed(cycle(order1)[::-1])
    s2=signed(middle(d))
    s3=signed(cycle(order3))
    written=[]; native=[]
    for i in range(d):
        e=[int(j==i) for j in range(d)]
        # A=S1, C=S2^-1, B=S3^-1
        c=integral_step(e,s2,inverse=True,transpose=True)
        u=integral_step(c,s1,inverse=True,transpose=True)
        w=integral_step(e,s3,transpose=True)
        # Independent comparison on the actual product, S^T u = w.
        p=u
        for sched in (s1,s2,s3):
            p=integral_step(p,sched,transpose=True)
        assert p==w
        # Exact unimodular maps taking BOTH sets back to the standard basis.
        assert integral_step(w,s3,inverse=True,transpose=True)==e
        assert integral_step(integral_step(u,s1,transpose=True),s2,transpose=True)==e
        native.append(sum(map(abs,u))); written.append(sum(map(abs,w)))
    assert max(native)<=9 and max(written)<=3
    print(f"Signed integer dual D={d} seed={seed}: all {d} independent pairs matched,"
          f" max native/written one-norm {max(native)}/{max(written)}")


def main():
    print("Prefix-count upper bounds:",sum(prefix_counts(d) for d in (4,8,12,16)))
    for d in (8,12,16,20):
        inspect(d,62026+d)
    integer_dual_control(96, 62317)
    # 18 sqrt(2)*(1/32)^(3/2)=9/64 for the union in the proof.
    ratio=Fraction(9,64)
    assert 2*ratio/(1-ratio)==Fraction(18,55)<1
    print("Asymptotic failure bound at K <= D^(1/3)/32: 18/55")

if __name__=="__main__":
    main()
