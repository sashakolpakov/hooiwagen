"""Acquire norm-two or norm-four vectors from scrambled Gram/action pairs.

Run python3 experiments/hidden_quaternary_acquisition.py with python-flint and
PARI/GP installed. Public recovery uses classical marked-form isometry search
and exact low-dimensional leaf enumeration. The graph slopes are used only to
make test inputs and independently verify the results afterward.
"""

from ast import literal_eval
from random import Random
from subprocess import run

from flint import fmpq_mat, fmpz_mat as Mat

from four_frame_graph_classes import convolution, first_root, patterns, valuation


def rows(a):
    return [[int(x) for x in row] for row in a.tolist()]


def integer(a):
    m = Mat(rows(a))
    assert fmpq_mat(m) == a
    return m


def gp_literal(a):
    return '[' + ';'.join(','.join(map(str, row)) for row in rows(a)) + ']'


def pari(inputs, program, timeout=180):
    text = 'default(parisizemax,1800000000);setrand(1);\n' + ''.join(
        f'{name}={gp_literal(matrix)};\n' for name, matrix in inputs.items()) + program
    out = run(['gp','-q','-f'], input=text, text=True, capture_output=True, timeout=timeout)
    if out.returncode or any('***' in line and 'Warning:' not in line for line in out.stderr.splitlines()):
        raise RuntimeError(out.stderr[-1200:])
    return [line for line in out.stdout.splitlines() if line]


def identity(n):
    return Mat([[int(i == j) for j in range(n)] for i in range(n)])


def graph(n, slope, modulus=4):
    # Unscaled physical coordinates (x,y). Divide the physical basis by 2 for modulus 4.
    rotations, f = [], list(slope)
    for _ in range(n):
        rotations.append(f)
        f = [-f[-1]] + f[:-1]
    b, j = Mat(2*n,2*n), Mat(2*n,2*n)
    for k in range(n):
        b[k,k], b[n+k,n+k] = 1, modulus
        for i, v in enumerate(rotations[k]):
            b[n+i,k] = v
        for lane in (0,n):
            j[lane+(k+1)%n,lane+k] = 1 if k+1<n else -1
    scale = 4 if modulus == 4 else 1
    return integer((b.transpose()*b)/scale), j


def scrambled(g, j, seed):
    n, rng = g.nrows(), Random(seed)
    p = rows(identity(n))
    for _ in range(3):
        order = rng.sample(range(n), n)
        for i, a in enumerate(order):
            b, sign = order[(i+1)%n], rng.choice((-1,1))
            p[a] = [x+sign*y for x,y in zip(p[a],p[b])]
    change = Mat(p)
    return change.transpose()*g*change, change.inv(integer=True)*j*change


def make_slope(n, bits):
    g = [0]*n
    for i, c in enumerate((1,1,-1,2)):
        g[i*n//4] = c
    a = list(bits) + [0] + list(reversed(bits[1:]))
    factors = [2*x for x in a]
    factors[0] += 1
    return convolution(g, factors)


def marked_isometries(g, j):
    d = g.nrows()
    ident, jin = identity(d), j.inv(integer=True)
    # A true sign flip exchanges these positive forms. The exact checks in
    # candidates() discard any extra isometries produced by a scalar marker.
    even = 19*ident + j**2 + jin**2
    odd = 2*(j+jin) + j**3 + jin**3
    plus, minus = g*(even+odd), g*(even-odd)
    out = pari({'P':plus,'M':minus}, """
p=qflllgram(P);m=qflllgram(M);a=p~*P*p;b=m~*M*m;
u=qfauto(b);print(u[1]);T=qfisom(a,b,,u[2]);if(!T,error("no marked isometry"));
put(z)=print(vector(matsize(z)[1],i,Vec(z[i,])));
put(m*T*p^-1);for(i=1,#u[2],put(m*u[2][i]*m^-1));
""")
    order = int(out[0])
    base, *gens = [Mat(literal_eval(line)) for line in out[1:]]
    assert base.transpose()*minus*base == plus
    return order, base, gens


def kernel(a):
    h, trans = a.transpose().hnf(transform=True)
    basis = [row for row, image in zip(rows(trans), rows(h)) if not any(image)]
    return Mat(basis).transpose()


def fixed_child(g, j, inv):
    basis = kernel(inv - identity(g.nrows()))
    k = basis.transpose()
    action = integer((k*basis).inv()*k*(j**2)*basis)
    return k*g*basis, action, basis


def candidates(g, j, stats):
    n = g.nrows()
    one = identity(n)
    size, base, generators = marked_isometries(g,j)
    stats['marked_groups'].append(size)
    seen, queue = {tuple(base.entries())}, [base]
    while queue:
        t = queue.pop()
        if t*j == -j*t and t*t == one and t.transpose()*g*t == g:
            stats['involutions'] += 1
            yield t
        for h in generators:
            new = h*t
            key = tuple(new.entries())
            if key not in seen:
                seen.add(key)
                queue.append(new)
    assert len(seen) == size


def short_witness(g, cap):
    ans = pari({'G':g}, f"""
p=qflllgram(G);a=p~*G*p;s=qfminim(a,{cap},,2)[3];
z=[];v={cap}+1;for(i=1,matsize(s)[2],w=s[,i];u=w~*a*w;if(u<v,v=u;z=Vec(p*w)));
print(z);
""")
    values = literal_eval(ans[0])
    if values:
        vec = Mat([[x] for x in values])
        assert 0 < int((vec.transpose()*g*vec)[0,0]) <= cap
        return vec
    return None


def acquire(g, j, degree, stats):
    if degree == 4:
        stats['leaves'] += 1
        return short_witness(g,4)
    for inv in candidates(g,j,stats):
        subg, subj, basis = fixed_child(g,j,inv)
        answer = acquire(subg,subj,degree//2,stats)
        if answer is not None:
            return basis*answer
    return None


def public_solve(g,j):
    degree = g.nrows()//2
    stats = {'marked_groups':[], 'involutions':0, 'leaves':0}
    assert g.det()==1 and all(int(g[i,i])%2==0 for i in range(g.nrows()))
    upper = acquire(g,j,degree,stats)
    assert upper is not None
    root = short_witness(g,2)
    winner = upper if root is None else root
    energy = int((winner.transpose()*g*winner)[0,0])
    assert energy in (2,4)
    return energy, int((upper.transpose()*g*upper)[0,0]), stats


def pure_formula(f,m,offset=0,next_flip=False):
    # Verify the colon-ideal presentation directly by intersecting two column lattices.
    n = len(f)
    e = n//m
    if n % m:
        raise ValueError('block degree must divide graph degree')
    if not 0 <= offset < e:
        raise ValueError('coset offset must be smaller than its block spacing')
    # The physical streams are u(X^e) and X^offset v(X^e).
    inverse_shift = [0]*n
    if offset:
        inverse_shift[n-offset] = -1
    else:
        inverse_shift[0] = 1
    normalized_slope = convolution(f,inverse_shift)
    slices = [normalized_slope[j::e] for j in range(e)]
    # Unknown actual pure numerator (u,v), auxiliary z_j for all quaternary checks.
    check = Mat(n,2*m+n)
    for j, part in enumerate(slices):
        cols = list(cyclic(part))
        for k in range(m):
            for i,v in enumerate(cols[k]):
                check[j*m+i,k] = v
            if j==0:
                check[k,m+k] = -1
            check[j*m+k,2*m+j*m+k] = 4
    raw = kernel(check)
    expected = Mat(rows(raw)[:2*m])
    # Original graph basis in unscaled integer physical coordinates.
    original = Mat(2*n,2*n)
    for j,z in enumerate(cyclic(f)):
        original[j,j] = 1
        original[n+j,n+j] = 4
        for i,v in enumerate(z):
            original[n+i,j] = v
    keep = [j*e for j in range(m)] + [n+offset+j*e for j in range(m)]
    drop = [i for i in range(2*n) if i not in keep]
    data = rows(original)
    generators = original*kernel(Mat([data[i] for i in drop]))
    actual = Mat([rows(generators)[i] for i in keep])
    assert actual.transpose().hnf()==expected.transpose().hnf()
    # Every higher binary slice vanishes for the chosen (rotated) fixtures.
    assert all(v%2==0 for part in slices[1:] for v in part)
    # The image of u -> (f_l u mod 4) for l>0 is controlled by the least
    # binary valuation, as the ideals above two form a chain.
    restrictions = [m-valuation([v//2 for v in part]) for part in slices[1:]]
    expected_index = 4**m * 2**max(restrictions,default=0)
    assert abs(int(expected.det())) == expected_index
    normalized = fmpq_mat(expected)/2
    length_four_axis = Mat([[int(i==m)*2] for i in range(2*m)])
    integer(normalized.inv()*length_four_axis)
    if next_flip:
        signs = Mat([[(-1)**(i%m) if i==j else 0 for j in range(2*m)]
                     for i in range(2*m)])
        inv = integer(normalized.inv()*signs*normalized)
        gram = normalized.transpose()*normalized
        assert inv*inv==identity(2*m) and inv.transpose()*gram*inv==gram
    return abs(int(expected.det()))


def cyclic(f):
    v = list(f)
    for _ in f:
        yield v
        v = [-v[-1]] + v[:-1]


def structural_controls():
    # A valid weight-seven binary base of degree eight, independent of the
    # weight-three seed in the blind fixtures. The higher quaternary digits
    # occupy several distinct exponent cosets.
    base = (0,1,1,1,1,3,1,3)
    n, d, offset = 32, 8, 1
    g = [base[j//(n//d)] if j%(n//d)==0 else 0 for j in range(n)]
    g = list(cyclic(g))[offset]
    rng = Random(304)
    tested = 0
    for _ in range(12):
        bits = [rng.randrange(2) for _ in range(n//2)]
        a = bits + [0] + list(reversed(bits[1:]))
        lift = [2*v for v in a]
        lift[0] += 1
        f = convolution(g,lift)
        assert sum(v*v for v in f)%8==7
        assert convolution(f,[f[0]]+[-x for x in reversed(f[1:])])==[3]+[0]*(n-1)
        assert all(j%(n//d)==offset for j in range(n) if f[j]%2)
        if any(v and j%(n//d)!=offset for j,v in enumerate(f)):
            tested += 1
        for m in (8,16):
            pure_formula(f,m,offset,next_flip=m>d)
    assert tested==12
    print("n=32: 12 Type II lifts with weight-seven binary base on exponent coset 1 mod 4; "
          "24 exact original-chart intersections and indices, 12 intermediate sign flips")
    mixed = [1,0,2,1,2,-1,2,2,1,0,2,-1,1,-1,0,2]
    assert sum(v*v for v in mixed)%8==7
    assert convolution(mixed,[mixed[0]]+[-x for x in reversed(mixed[1:])])==[3]+[0]*15
    sigma = [(-1)**i*v for i,v in enumerate(mixed)]
    # Test the image of the generator (1,f)/2 under both signs on lane two.
    assert all(any((v-sign*w)%4 for v,w in zip(mixed,sigma)) for sign in (-1,1))
    print("Mixed-parity Type II control: both standard sign-flip candidates fail membership")


def main():
    fixtures = [(8,(0,1,0,0)), (16,(0,0,0,0,0,0,0,1))]
    for n,bits in fixtures:
        f = make_slope(n,bits)
        g,j = scrambled(*graph(n,f),n)
        mu, fixed, stats = public_solve(g,j)
        independent = 2 if first_root(f,list(patterns(n))) else 4
        assert mu==independent
        print(f"n={n}: blind fixed-chain witness {fixed}, true minimum {mu}; "
              f"marked group orders {stats['marked_groups']}, {stats['involutions']} "
              f"certified involutions tried, {stats['leaves']} final sublattices")
        print(f"  pure numerator indices "+
              str({m:pure_formula(f,m,next_flip=m>4) for m in (4,8) if m<n}))
        assert any(f[j]%4!=0 for j in range(1,n,2))
    structural_controls()


if __name__=='__main__':
    main()
