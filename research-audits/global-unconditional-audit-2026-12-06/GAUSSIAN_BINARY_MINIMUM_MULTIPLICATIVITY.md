# Minimum multiplicativity for a binary Gaussian factor

Let O=Z[i]. Let A be a positive Hermitian form on O^2 and L any positive
Gaussian Hermitian lattice. For squared minima,

    mu(A tensor_O L)=mu(A) mu(L).                        (1)

This is a statement about minimum values and the existence of one shortest
simple tensor. It does not say that every shortest tensor is decomposable,
so the stronger standard terminology "E-type" is not asserted.

## Conventions and proof

Use conjugate-linear-first Hermitian forms. Write a tensor as
v=e1 tensor x1+e2 tensor x2. Define B_ij=<x_j,x_i>_L, the conjugate of
the usual pair Gram. Then B is positive semidefinite and

    q(v)=Tr(A B).

If x1,x2 are independent over Q(i), B is positive definite and its
Gaussian lattice minimum is at least mu(L): conjugating the two integral
coefficients identifies its represented values with norms of combinations
of x1,x2. The underlying real four-dimensional lattice has covolume detB.
The sharp Hermite inequality gamma4=sqrt2 therefore gives

    mu(B)^2<=2 detB,    mu(A)^2<=2 detA.

For completeness, the binary Gaussian bound has an elementary proof.
Choose a shortest vector v. It is primitive over O: a common nonunit
Gaussian divisor would give a shorter integral vector. Extend v to an
O-basis (v,w), and subtract the nearest Gaussian multiple of v from w.
For the resulting Gram [[a,b],[conjugate(b),c]], a=mu, c>=a, and
|b|^2<=a^2/2. Hence det>=a^2/2. Equality is attained by
[[2,1+i],[1-i,2]]: its represented energies are positive even integers,
and its coordinate vectors have energy two. Thus no classification of
four-dimensional lattices is required for the bound used here.

Trace AM--GM now yields

    q(v)>=2 sqrt(detA detB)
         >=sqrt(2 detA) mu(B)>=mu(A) mu(L).

If x1,x2 are dependent, their saturated Gaussian line in L is free of
rank one because O is a PID. Write x1=a w,x2=b w with a,b in O and
w in L. Then q(v)=q_A(a,b)q_L(w)>=mu(A)mu(L). A tensor of separately
shortest vectors attains equality and proves (1). The rank-two inequalities
are not necessarily strict, which explains the terminology restriction.

The four-dimensional Hermite bound is the same standard sharp inequality
used by the repository's [quartic Hermitian formulation](../../QUARTIC_HERMITIAN_TRACE.md).
Its existing [ordinary E-type applications](../../UNIMODULAR_GUARDED_SQRT_SVP.md)
concern tensor products over Z; they do not automatically prove this
balanced tensor statement over Z[i]. The root and critical peer derived
the direct argument above independently. A targeted repository search
found no earlier statement of this particular balanced minimum identity.

## Exact Gaussian-row reduction and readout

Let T be an integral G-isometry with T^2=-I, and h=a+bi act as aI+bT.
The graph y=h x+Qz, with energy q_G(x)+q_G(y), has binary factor

    A_(h,Q)=[[1+|h|^2, Q conjugate(h)], [Q h,Q^2]],
    det A_(h,Q)=Q^2.

Thus its exact minimum is mu(A_(h,Q))*mu(L). The binary minimum and
one binary witness have polynomial written-bit acquisition in fixed real
dimension four; the dedicated Gaussian reduction implementation is a
separate practical primitive. A binary witness (a1,a2) and a shortest
base word w give x=a1*w and y=(h*a1+Q*a2)*w.

Reverse search readout also has polynomial cost even if a supplied shortest
graph word is not a simple tensor. Recover z=(y-hx)/Q and form
N=O*x+O*z inside L. It has real rank at most four. Applying (1) to N
gives q(x,z)>=mu(A)*mu(N)>=mu(A)*mu(L). Equality forces mu(N)=mu(L).
Integer image/HNF arithmetic followed by exact SVP in this at-most-four-
dimensional inherited lattice returns a base shortest word. No claim
that every shortest graph word splits as a simple tensor is needed.

This is a reduction for Gaussian scalar rows with arbitrary base rank and
invariant metric. It does not compute the unrestricted base minimum and
does not cover a general cyclotomic scalar row. No experiment is reported
in this theorem note.

## A quartic counterexample to extending the identity

The analogous identity over larger dyadic subfields fails even for free
modules and integral metrics. In K4=Q(zeta8), set

    alpha=3+sqrt2,   beta=3-sqrt2.

Each unary coefficient lattice (R4,alpha) and (R4,beta) has squared
minimum three. Coefficient monomials attain three. Every other nonzero
integer coefficient vector has q0>=2 and weighted energy at least
2(3-sqrt2)>3. Both metrics are integral: their Gram matrices are
3I plus or minus the symmetric negacyclic nearest-neighbor matrix.

Their balanced tensor is (R4,alpha*beta)=(R4,7), whose minimum is seven,
strictly less than 3*3. If the first factor must be binary, take
A=alpha I2 and L=(R4,beta); then mu(A)=mu(L)=3 while mu(A tensor L)=7.
Scalar extension to a larger dyadic field is an orthogonal sum of these
quartic coefficient blocks, so the same minima persist in every larger
dyadic conductor.

The Gaussian proof relies on its single complex place; averaging different
embedding weights does not preserve multiplication of their minima. This
counterexample concerns the proposed **input-lattice minimum identity**.
It is not an objection to compact high-degree tensor certificates, Gram
corrections, or arithmetic compatibility rules on the original variables.
