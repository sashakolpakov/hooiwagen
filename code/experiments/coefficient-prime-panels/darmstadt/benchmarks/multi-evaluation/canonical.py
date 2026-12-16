"""Upper-triangular row HNF of a prime-field evaluation kernel."""
import math

def evaluation_hnf(n, factor, p):
    k=len(factor)-1
    assert 0<k<=n and factor[-1]==1
    # Tail i represents -X^(i-(n-k)) mod factor in increasing powers.
    # Decreasing i divides by the unit X in the polynomial quotient.
    suffix=[p-1]+[0]*(k-1)
    inverse=pow(factor[0],-1,p)
    rows=[None]*(n-k)
    for i in range(n-k-1,-1,-1):
        c=(-suffix[0]*inverse)%p
        suffix=[((suffix[j+1] if j+1<k else 0)+c*factor[j+1])%p for j in range(k)]
        rows[i]=[0]*i+[1]+[0]*(n-k-i-1)+suffix
    rows+=[[p*int(j==i) for j in range(n)] for i in range(n-k,n)]
    assert math.prod(row[i] for i,row in enumerate(rows))==p**k
    return rows
