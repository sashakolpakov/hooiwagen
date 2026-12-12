"""Price a long suffix from a measured, noncyclotomic prefix-carry polynomial."""
from collections import Counter
from math import comb
from sympy import Matrix, Rational, symbols


def range_moments(n, degree):
    """Power sums on the integers from zero through n-1."""
    sums = []
    for j in range(degree+1):
        previous = sum(comb(j+1, i)*sums[i] for i in range(j))
        sums.append((n**(j+1)-previous)//(j+1))
    return sums


def binary_moments(weights, degree):
    result = [1]+[0]*degree
    for w in weights:
        result = [a+sum(comb(j,i)*w**(j-i)*result[i] for i in range(j+1))
                  for j,a in enumerate(result)]
    return result


def find_carry(runs, suffix_weights, cap):
    """Only the root runs and unconditional suffix moments enter this fit."""
    order = 2*(cap+1)
    measured = [0]*(order+1)
    for lo,hi,count in runs:
        left, right = range_moments(lo,order), range_moments(hi,order)
        for j in range(order+1):
            measured[j] += count*(right[j]-left[j])
    suffix = binary_moments(suffix_weights,order)
    prefix = []
    for j,value in enumerate(measured):
        value -= sum(comb(j,i)*prefix[i]*suffix[j-i] for i in range(j))
        mass, rem = divmod(value, suffix[0])
        assert not rem
        prefix.append(mass)
    rank = Matrix(cap+2,cap+2,lambda i,j: prefix[i+j]).rank()
    assert rank <= cap+1
    coeff = list(Matrix(rank,rank,lambda i,j: prefix[i+j]).inv() *
                 Matrix([-prefix[i+rank] for i in range(rank)])) + [1]
    assert sum(coeff[i]*coeff[j]*prefix[i+j] for i in range(rank+1) for j in range(rank+1)) == 0
    from sympy import Poly
    x = symbols('x')
    roots = sorted(map(int,Poly.from_list(coeff[::-1],x).all_roots()))
    masses = Matrix(rank,rank,lambda i,j: roots[j]**i).inv()*Matrix(prefix[:rank])
    assert all(Rational(c).q == 1 for c in masses)
    return {a:int(c) for a,c in zip(roots,masses)}


def power_mod(matrix, exponent, prime):
    answer=Matrix.eye(matrix.rows)
    while exponent:
        if exponent % 2:
            answer=(answer*matrix) % prime
        matrix=(matrix*matrix) % prime
        exponent//=2
    return answer


def suffix_count(t, runs, prefix, prime):
    # Recurrence for inverse(L) plus its cumulative sum. Index in the root
    # runs is the quotient score; this fixture's least prefix carry is zero.
    assert min(prefix)==0
    d=max(prefix)
    inv=pow(prefix[0],-1,prime)
    trans=Matrix.zeros(d+1)
    for j in range(d):
        trans[0,j]=(-prefix.get(j+1,0)*inv) % prime
        trans[d,j]=trans[0,j]
    for j in range(1,d):
        trans[j,j-1]=1
    trans[d,d]=1
    start=Matrix([inv]+[0]*(d-1)+[inv])
    def partial(k):
        if k<0:
            return 0
        return int((power_mod(trans,k,prime)*start)[d] % prime)
    return sum(count*(partial(t-lo)-partial(t-hi)) for lo,hi,count in runs) % prime


def run():
    q, bits = 3,45
    length=1<<bits
    # An input-computable root difference: (1-X^3) times the binary chain
    # product is 1-X^(3*length). Include all remaining actual binary factors.
    events=Counter({0:1, q*length:-1})
    for w in [1]*8+[q*7,q*13]:
        shifted=Counter({s+w:v for s,v in events.items()})
        events.update(shifted)
    runs=[]
    level=0
    prior=0
    for s,v in sorted(events.items()):
        if s % q or not v:
            continue
        u=s//q
        if level and u>prior:
            runs.append((prior,u,level))
        prior=u
        level+=v
    assert not level
    suffix_weights=[1<<j for j in range(bits)] + [7,13]
    fitted=find_carry(runs,suffix_weights,3)
    assert fitted == {0:1,1:56,2:28}
    prime=(1<<61)-1
    tests={0,1,3,7,13,17,length//2,length-1,length,length+19,length+20,length+50}
    for t in tests:
        expected=sum(0<=t-a<length for a in (0,7,13,20))
        assert suffix_count(t,runs,fitted,prime)==expected
    print(f"{len(runs)} root runs; learned prefix carries {fitted}; {len(tests)} suffix counts checked over a 2^{bits}-long interval")


if __name__=='__main__':
    run()
