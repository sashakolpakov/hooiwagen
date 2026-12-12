"""Input-derived exact single half-norm kernel; no symmetric tensor allocation."""
from math import factorial
from flint import fmpq as Q, fmpq_mat as Mat


def eye(n):
    return Mat([[int(i == j) for j in range(n)] for i in range(n)])


def mpow(a, exponent):
    out = eye(a.nrows())
    while exponent:
        if exponent & 1:
            out = out * a
        a = a * a
        exponent //= 2
    return out


def scalar_action(n):
    return Mat([[int(i == j+1) - int(i == 0 and j == n-1)
                 for j in range(n)] for i in range(n)])


def mul(a, b):
    n = len(a)
    c = [Q(0) for _ in range(n)]
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            c[(i+j) % n] += ai*bj if i+j < n else -ai*bj
    return c


def conjugate(a):
    return [a[0]] + [-a[-i] for i in range(1, len(a))]


def multiplication(a):
    n = len(a)
    return Mat([[a[i-j] if i >= j else -a[n+i-j]
                 for j in range(n)] for i in range(n)])


def pfaffian(matrix):
    n = matrix.nrows()
    assert n % 2 == 0 and matrix == -matrix.transpose()
    a = [[matrix[i,j] for j in range(n)] for i in range(n)]
    out = Q(1)
    for k in range(0, n, 2):
        p = next((j for j in range(k+1, n) if a[k][j]), None)
        if p is None:
            return Q(0)
        if p != k+1:
            a[p], a[k+1] = a[k+1], a[p]
            for row in a:
                row[p], row[k+1] = row[k+1], row[p]
            out = -out
        pivot = a[k][k+1]
        out *= pivot
        for i in range(k+2, n):
            for j in range(i+1, n):
                a[i][j] += (a[k+1][i]*a[k][j] - a[k][i]*a[k+1][j])/pivot
                a[j][i] = -a[i][j]
    return out


def real_norm(a):
    n = len(a)
    assert a == conjugate(a)
    m = n//2
    return (-1)**(m*(m+1)//2) * pfaffian(multiplication(a)*mpow(scalar_action(n),m))


def hermitian(g, action, u, v, n):
    left = u.transpose()*g
    out = []
    for _ in range(n):
        out.append((left*v)[0,0])
        v = action*v
    return out


def interpolate(values):
    """Forward Newton differences on consecutive integer nodes."""
    degree = len(values)-1
    out, basis, row = [Q(0)]*(degree+1), [Q(1)], list(values)
    for k in range(degree+1):
        for j, coefficient in enumerate(basis):
            out[j] += row[0]*coefficient
        row = [row[j+1]-row[j] for j in range(len(row)-1)]
        if k < degree:
            nxt = [Q(0)]*(len(basis)+1)
            for j, coefficient in enumerate(basis):
                nxt[j] -= coefficient*k/Q(k+1)
                nxt[j+1] += coefficient/Q(k+1)
            basis = nxt
    return out


def validate(fixture):
    n = fixture['n']
    g, j = Mat(fixture['gram']), Mat(fixture['action'])
    d = g.nrows()
    assert n >= 2 and n & (n-1) == 0 and d % n == 0
    assert g.ncols() == j.nrows() == j.ncols() == d
    assert all(g[a,b].q == j[a,b].q == 1 for a in range(d) for b in range(d))
    assert g == g.transpose() and j.transpose()*g*j == g
    assert mpow(j,n) == -eye(d)
    work = [[g[a,b] for b in range(d)] for a in range(d)]
    for k in range(d):
        pivot = work[k][k]
        assert pivot > 0
        for a in range(k+1,d):
            for b in range(a,d):
                work[a][b] -= work[a][k]*work[k][b]/pivot
                work[b][a] = work[a][b]
    return g,j


def kernel(g,j,u,v,n,lam):
    lam = Q(lam)
    assert lam > 0
    rank = g.nrows()//n
    huv, hvu = hermitian(g,j,u,v,n), hermitian(g,j,v,u,n)
    huu, hvv = hermitian(g,j,u,u,n), hermitian(g,j,v,v,n)
    assert huv == conjugate(hvu)
    linear = [n*(a+b)/lam for a,b in zip(huv,hvu)]
    quadratic = [a/(lam*lam) for a in mul(huu,hvv)]
    values = []
    for z in range(n+1):
        f = [linear[k]*z + quadratic[k]*z*z for k in range(n)]
        f[0] += n*n*rank
        values.append(real_norm(f))
    coefficients = interpolate(values)
    answer = sum((factorial(k)*a for k,a in enumerate(coefficients)), Q(0))/factorial(n)
    all_numbers = linear+quadratic+values+coefficients+[answer]
    return dict(value=str(answer), coefficients=list(map(str,coefficients)),
                evaluation_values=list(map(str,values)), linear=list(map(str,linear)),
                quadratic=list(map(str,quadratic)),
                maximum_stored_bits=max(max(abs(int(a.p)).bit_length(),int(a.q).bit_length())
                                        for a in all_numbers))
