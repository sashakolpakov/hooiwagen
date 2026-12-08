"""Deterministic marked inputs; construction is charged to the one panel run."""
from flint import fmpq_mat as Mat
from backend import eye, scalar_action


def integers(a):
    assert all(a[i,j].q == 1 for i in range(a.nrows()) for j in range(a.ncols()))
    return [[int(a[i,j].p) for j in range(a.ncols())] for i in range(a.nrows())]


def build():
    result = []
    for n,r in [(2,1),(2,3),(4,1),(4,2),(8,2),(16,2),(32,2)]:
        d, j0 = n*r, scalar_action(n)
        j = Mat([[j0[a%n,b%n] if a//n == b//n else 0
                  for b in range(d)] for a in range(d)])
        l = eye(d)
        for block in range(r-1):
            for a in range(n):
                for b in range(n):
                    l[block*n+a,(block+1)*n+b] = j0[a,b]
        g = l.transpose()*l+j+j.transpose()
        for a in range(d):
            g[a,a] += 4+2*(a//n)
        u = Mat([[(a%3)-1] for a in range(d)])
        v = Mat([[int(a%4 == 0)-int(a%4 == 2)] for a in range(d)])
        change = eye(d)
        for b in range(1,d):
            coefficient = 2**40+3 if (n,r,b) == (4,2,3) else 1+(b%3)
            for a in range(d):
                change[a,b] += coefficient*change[a,b-1]
        inverse = change.inv()
        assert change.det() == 1
        group = f'n{n}-r{r}'
        for label,transport in [('base',eye(d)),('transported',change)]:
            inv = eye(d) if label == 'base' else inverse
            result.append(dict(name=group+'-'+label,group=group,n=n,rank=r,
                gram=integers(transport.transpose()*g*transport),
                action=integers(inv*j*transport),
                u=[a[0] for a in integers(inv*u)],
                v=[a[0] for a in integers(inv*v)],transport=integers(transport)))
    return result
