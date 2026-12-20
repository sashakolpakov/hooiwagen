"""Exact orbit arithmetic with a bounded pair readout on wide coordinates."""
from math import isqrt

import numpy as np


def grade(row):
    return sum(x*x for x in row)


def phase(word, polynomial, order):
    n=len(word)
    current=list(word)
    orbit=[]
    coefficients=polynomial[:-1]
    limit=isqrt((2**63-1)//(5*n))
    widest=0
    for _ in range(order):
        orbit.append(current)
        widest=max(widest,max(map(abs,current)))
        tail=current[-1]
        current=[x-tail*a for x,a in zip([0,*current[:-1]],coefficients)]
    if current!=word:
        raise ValueError('Organizer polynomial did not close the cycle')
    if widest<limit:
        a=np.array(orbit,dtype=np.int64)
        g=a@a.T
        diagonal=g.diagonal()
        i=int(diagonal.argmin())
        best,grade_best,recipe=a[i],int(diagonal[i]),['rotate',i]
        for sign in (-1,1):
            q=diagonal[:,None]+diagonal+2*sign*g
            q[q<=0]=2**63-1
            j,k=np.unravel_index(q.argmin(),q.shape)
            if q[j,k]<grade_best:
                best,grade_best,recipe=a[j]+sign*a[k],int(q[j,k]),['two rotations',int(j),sign,int(k)]
        return best.tolist(),recipe

    scores=[grade(row) for row in orbit]
    shortest=sorted(range(order),key=scores.__getitem__)[:32]
    i=shortest[0]
    best,grade_best,recipe=orbit[i],scores[i],['rotate',i]
    for i in sorted(shortest):
        for j in sorted(shortest):
            for sign in (-1,1):
                word=[x+sign*y for x,y in zip(orbit[i],orbit[j])]
                q=grade(word)
                if 0<q<grade_best:
                    best,grade_best,recipe=word,q,['two rotations',i,sign,j]
    return best,recipe
