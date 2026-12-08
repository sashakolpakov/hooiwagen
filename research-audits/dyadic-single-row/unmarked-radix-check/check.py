"""Frozen n=r=2 Gaussian radix control. Exact integer arithmetic in batches."""
from itertools import product
from math import gcd, isqrt
import numpy as np

T, N, X, guard = 128, 2**30, 2, 32
I = np.eye(4, dtype=np.int64)
A = np.diag([1, 1, 0, 0])
B = I-A
C = I[[2, 3, 0, 1]]
J = I[[1, 0, 3, 2]] * np.array([-1, 1, -1, 1])[:, None]
D = C @ J @ (A-B)
forms = [A, B, C, D]
assert all(np.array_equal(M.T,M) and np.array_equal(J.T@M@J,M) for M in forms)
P = 2*T**3*I + sum(T**i*M for i,M in enumerate(forms))
G = N*I+P
pnorm = abs(P).sum(axis=1).max()
assert min(np.diag(P) - (abs(P).sum(axis=1)-np.diag(P))) > 0
assert pnorm*guard < N and max(np.diag(G)) < 2*N
V = np.array([x for x in product(range(-5,6),repeat=4)
              if 0 < sum(u*u for u in x) <= guard],dtype=np.int64)
GV = V@G
cost = np.sum(GV*V,axis=1)
best = cost.min()
assert best == N+2*T**3+1 and best//N==1 and np.sum(cost==best)==4
assert max(np.diag(G)) < 2*N  # all words of old grade >=2 are costlier

pairs = 0
for i in range(0,len(V),32):
    rows = V[i:i+32]
    a,b = np.where(GV[i:i+32] @ V.T == 0)
    for M in forms:
        assert np.all(np.sum((rows[a]@M) * V[b],axis=1)==0)
    # The only universal partners of x in this Gaussian example are Q·i x.
    for j,x in enumerate(rows):
        primitive = x // gcd(*map(int,x))
        assert np.count_nonzero(a==j)==2*isqrt(guard//int(primitive@primitive))
    pairs += len(a)

# Independently enumerate ordinary unmarked comparisons. Scale by 2;
# 2S contains 4Z^4. Store its residues in (Z/4)^4.
bit = list(product(range(2),repeat=4))
mod4 = list(product(range(4),repeat=4))
twice = lambda x: tuple((2*u)%4 for u in x)
base = frozenset(twice(x) for x in bit)
cuts = [frozenset(twice(x) for x in bit if sum(u*v for u,v in zip(x,h))%2==0)
        for h in bit if any(h)]
models = set([base]+cuts)
for H in [base]+cuts:
    for g in mod4:
        if g not in H and twice(g) in H:
            models.add(H | {tuple((u+v)%4 for u,v in zip(z,g)) for z in H})
assert len(models)==241

# This separate test uses only actual G-pairings and residue membership.
# Each model contains 4e_i. Through their largest cost, list every possible
# orthogonal decomposition v=y+z into two nonzero vectors of the same model.
cap = 16*max(np.diag(G))
U = V[cost <= cap]
assert cap<17*N  # exhaustive since G >= N I
gram = (U@G) @ U.T
index = {tuple(x):i for i,x in enumerate(U)}
res = [tuple(map(int,x%4)) for x in U]
splits = [[] for _ in U]
a,b = np.where(np.triu(gram==0,1))
for j,k in zip(a,b):
    i=index.get(tuple(U[j]+U[k]))
    if i is not None:
        splits[i].append((j,k))
connected=0
for model in models:
    inside=[r in model for r in res]
    atomic=[i for i,ok in enumerate(inside)
            if ok and not any(inside[j] and inside[k] for j,k in splits[i])]
    # By induction on cost these irreducible words span all four 4e_i.
    assert all(inside[index[tuple(v)]] for v in 4*I)
    remaining=set(atomic[1:])
    todo=atomic[:1]
    while remaining and todo:
        u=todo.pop()
        adj=[v for v in remaining if gram[u,v]!=0]
        remaining.difference_update(adj)
        todo.extend(adj)
    assert not remaining, "distinct nonorthogonality components in this model"
    connected+=1
print("n=2, rank=2, X=2, radix=128, N=2^30, guard=32")
print("source mu=1, 8 signed words; target mu", int(best), "signed words",int(np.sum(cost==best)))
print("nonzero guard words",len(V),"ordered pairs",len(V)**2,"orthogonal",pairs)
print("scaled physical cap",int(cap),"universal cap pool",len(U))
print("unmarked comparisons",len(models),"certified via connected irreducibles",connected)
