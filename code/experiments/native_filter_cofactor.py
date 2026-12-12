"""Exact arithmetic for NATIVE_FILTER_COFACTOR.md. Uses standard Python."""
from fractions import Fraction as Q


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def root_squared(f):
    """a^2 product (Y-alpha_i^2), from even and odd polynomial parts."""
    even, odd = f[::2], f[1::2]
    g, h = mul(even, even), [0] + mul(odd, odd)
    return [(-1)**(len(f)-1) * ((g[i] if i < len(g) else 0) -
                                 (h[i] if i < len(h) else 0)) for i in range(len(f))]


def cyclic_resultant(f, n):
    assert n > 0 and n & (n-1) == 0
    for _ in range(n.bit_length()-1):
        f = root_squared(f)
    return abs(sum(a*(-1)**i for i, a in enumerate(f)))


def det(a):
    """Absolute determinant by fraction-free elimination with row pivoting."""
    a = [row.copy() for row in a]
    den = 1
    for j in range(len(a)-1):
        pivot = next((i for i in range(j, len(a)) if a[i][j]), None)
        if pivot is None:
            return 0
        a[j], a[pivot] = a[pivot], a[j]
        for i in range(j+1, len(a)):
            for h in range(j+1, len(a)):
                v = a[i][h]*a[j][j] - a[i][j]*a[j][h]
                assert v % den == 0
                a[i][h] = v//den
        den = a[j][j]
    return abs(a[-1][-1])


def multiplication_det(f, n):
    rows = [[0]*n for _ in range(n)]
    for j in range(n):
        for i, a in enumerate(f):
            q, k = divmod(i+j,n)
            rows[k][j] += (-1)**q * a
    return det(rows)


def reciprocal_resultant(f):
    k = len(f)-1
    return det([[0]*i + g + [0]*(k-1-i) for g in (f, f[::-1]) for i in range(k)])


def filter_checks():
    # The cubic has one real root >1 and a complex conjugate pair of smaller
    # modulus (their squared modulus is its reciprocal).
    lo, hi = Q(1324717957244,10**12), Q(1324717957245,10**12)
    assert lo**3-lo-1 < 0 < hi**3-hi-1
    cases = [
        ('cubic', [-1,-1,0,1], hi),
        # Complex conjugate roots of squared modulus c/a, hence M=max(|a|,|c|).
        ('outside quadratic', [5,4,3], 5),
        ('inside quadratic', [3,4,5], 5),
        ('mixed quartic', mul([1,-3,5], [5,-4,1]), 25),
    ]
    for name, f, measure_upper in cases:
        k = len(f)-1
        rr = reciprocal_resultant(f)
        assert rr > 0
        for n in (8,16,32,64,128):
            norm = cyclic_resultant(f,n)
            if n <= 32:
                assert norm == multiplication_det(f,n)
            # n >= 2k; using the upper endpoint proves the full real bound.
            assert norm >= rr * measure_upper**(n-2*k) * Q(n-1,n)**(k*(k-1))
        print(f'{name}: |Res(F,F*)|={rr}, |Res(F,X^32+1)|={cyclic_resultant(f,32)}')


def damping_check():
    # Represent a complex number by its two rational Cartesian coordinates.
    a = [(Q(3,10),Q(2,5)), (Q(3,10),Q(-2,5)), (Q(2),Q(1)), (Q(2),Q(-1))]
    sq = [x*x+y*y for x,y in a]
    z = [(x/max(1,b),y/max(1,b)) for (x,y),b in zip(a,sq)]
    runs = 0
    for n in (2,4,8,16,64):
        t = 1-Q(2,n)
        damped_square = 1
        for i,(x,y) in enumerate(z):
            u = x*x+y*y
            assert (1-u)/(1-t*u) <= 1-u**(n//2)
            for j,(v,w) in enumerate(z):
                re, abs_sq = x*v+y*w, u*(v*v+w*w)
                raw, damped = 1-2*re+abs_sq, 1-2*t*re+t*t*abs_sq
                original = (1-2*(a[i][0]*a[j][0]+a[i][1]*a[j][1])+sq[i]*sq[j])
                assert original/(max(1,sq[i])*max(1,sq[j])) <= raw
                assert raw <= Q(n,n-1)**2 * damped
                damped_square *= damped
                runs += 1
        assert damped_square <= 1
    print(f'reflection and damping: {runs} pairwise, 5 full products')


def log_checks():
    # log(x)=2 sum z^(2j+1)/(2j+1), z=(x-1)/(x+1).
    lower_theta = Q(13247,10000)
    assert lower_theta**3-lower_theta-1 < 0
    z = (lower_theta-1)/(lower_theta+1)
    assert 2*(z+z**3/3) > Q(2809,10000)
    z = Q(1,3)
    upper_log2 = 2*(sum(z**(2*j+1)/(2*j+1) for j in range(4)) + z**9/(9*(1-z*z)))
    assert upper_log2 < Q(694,1000)
    rate = Q(3,4)*Q(2809,10000) - Q(1,64) - Q(694,4000)
    assert 512*(rate-Q(1,50)) > Q(694,1000)
    print('logarithmic constant: n/50 certified starting at n=512')


def native_check():
    n = 512
    p = 277 * 2**120 + 1
    assert 2**(n//4) <= p < 2**(1+n//4)
    # At every prime q|p the order of 3 has 2-part exactly 2^120.
    # Hence q >= 1+2^120 > sqrt(p), proving primality with multiplicities.
    assert pow(3,(p-1)//2,p) == p-1 and (1+2**120)**2 > p
    w = pow(3,(p-1)//(2*n),p)
    assert pow(w,n,p) == p-1

    # Nearest nonnegative quadratic reciprocal lift and a separate content case.
    linear = [-w,1]
    reciprocal = [1,-((w+pow(w,-1,p)) % p),1]
    composite = mul(linear, [1,0,1])
    for name,f in [('linear',linear),('reciprocal',reciprocal),
                   ('composite',composite),('content',[p])]:
        assert sum(c*pow(w,i,p) for i,c in enumerate(f)) % p == 0
        norm = cyclic_resultant(f,n)
        assert norm % p == 0
        if name == 'linear':
            assert norm == w**n+1
        elif name == 'reciprocal':
            assert norm % (p*p) == 0
        elif name == 'composite':
            assert norm == (w**n+1)*cyclic_resultant([1,0,1],n)
        else:
            assert norm == p**n
        h = norm//p
        # e^(n/50) < 4^ceil(n/50); this entirely rational check is stronger.
        assert h > 4**((n+49)//50)
        print(f'n=512 {name}: actual cofactor has {h.bit_length()} bits')


if __name__ == '__main__':
    filter_checks()
    damping_check()
    log_checks()
    native_check()
