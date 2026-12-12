# Exact search from rounded dual pairings

Let \(L\) have integer dimension \(D\), rational positive definite Gram matrix
\(G\) in a lattice basis, and squared norm \(q\). Write \(\mu(L)\) for
its least nonzero squared norm. Two ways to obtain the dual vectors in
the following search are proved below.

* For a full coefficient module of fixed ring rank \(r\), an alternating
  sequence of projections and duals has one lattice per conductor degree.
  It computes the required short frames from the input and returns an exact
  shortest vector in total deterministic time \(n^{O_r(1+\Gamma)}\operatorname{poly}(S)\).
  The intrinsic parameter \(\Gamma\) is the largest product of two adjacent
  squared frame radii, defined below.
* For a rank-one module with any invariant integral metric, write
  \(P=\mu(L)\mu(L^*)\). For every fixed rational \(1<c<\sqrt e\), there
  is a bounded-error quasipolynomial exact SVP algorithm for all
  \(P\le c^2\). It takes just the Gram matrix and the scalar action.

Here \(S\) counts input bits, including numerical parameters and any
supplied lattice data. The single-prime example at the end shows why
even the first edge can require \(\Gamma=\Omega(n)\).

## Recovering every point in a ball

Let \(a_1,\ldots,a_N\in\mathbb Z^D\) be covectors of rational rank
\(D\). In lattice coordinates their physical dual vectors are
\(v_i=G^{-1}a_i\). Certify a positive rational \(T^2\) with
\(q(v_i)=a_i^TG^{-1}a_i\le T^2\) for all \(i\). Fix rational vectors
\(s,c_0\) and a squared radius \(B\ge0\). We seek points
\(x\in s+L\) with \(q(x-c_0)\le B\).

Start a tree at the predictor \(h=c_0\). At each node round each
\(a_i^T(h-s)\) to a nearest integer with a fixed tie rule. Solve for
\(x-s\) using a preselected nonsingular minor of the row matrix. Check
every rounded pairing, lattice membership, the radius and any required
coset or nonzero condition. At each depth less than
\(k=\lfloor4BT^2\rfloor\), visit the \(2N\) predictors
\[
                  h\pm v_i/(2T^2).
\]

Fix a feasible \(x\). If any rounded integer differs from \(a_i^T(x-s)\),
the discrepancy before rounding satisfies
\(\lvert\langle x-h,v_i\rangle\rvert\ge1/2\), including at a tie.
Choose that row and the sign of the discrepancy. The resulting child has
\[
 q(x-h')=q(x-h)-\frac{|\langle x-h,v_i\rangle|}{T^2}
                  +\frac{q(v_i)}{4T^4}
           \le q(x-h)-\frac1{4T^2}.
\]
More than \(k\) such corrections would give a negative squared norm.
Hence along one of the explored paths every rounded integer agrees by
depth \(k\). At that node the minor recovers \(x\) exactly. Completeness
holds pointwise, so taking the least verified energy over the whole tree
gives a certified optimum within the ball. Repeated outputs may be
deduplicated. A work cap reached before completion leaves the optimum
uncertified.

There are at most \(2(2N)^k\) nodes. A predictor is the initial center
plus a sum of the original rational steps with integer multiplicities at
most \(k\) in absolute value. A single denominator clears all input
steps, so numerator bit lengths grow by \(O(\log(k+2)+\log(N+1))\)
beyond a polynomial in the input. Each node costs polynomial bit work.
In particular the complexity depends on distance to the requested
center even when a representative of the affine coset is very long.

For ordinary SVP with these probes, double the squared radius from
\(1/T^2\) until a nonzero point occurs. Every nonzero lattice vector
has a nonzero integer pairing, so \(\mu(L)T^2\ge1\). The first
successful radius is at most \(2\mu(L)\). Minimizing over that completed
tree gives exact SVP in \((2N)^{O(1+\mu(L)T^2)}\operatorname{poly}(S)\).

## Constructing the probes down the conductor tower

Use the standard coefficient metric on a full integral submodule
\(A_0\subseteq R_n^r\), where \(R_n=\mathbb Z[X]/(X^n+1)\) and
\(n\) is a power of two. There is a polynomial-time coefficient
reduction for the general input. The following frame condition is
tested on the resulting instance. [Coefficient reduction](COEFFICIENT_REDUCTION.md)

Let \(A_{i+1}=(\operatorname{proj}_{\rm even} A_i)^*\). The
even coefficients in every row form the coefficient space for the
field of half the degree. Its Euclidean norm is the restriction of
the parent coefficient norm. Stop at degree one, at level
\(s=\log_2 n\). For \(1\le i\le s\), let \(\tau_i\) be the smallest
squared radius containing \(r\) elements of \(A_i\) independent over
its field. At the root put \(\tau_0=\mu(A_0)\). Set
\[
                   \Gamma=\max_{0\le i<s}\tau_i\tau_{i+1}.
\]
None of these radii need be supplied.

At degree one, find independent short vectors greedily outside their
current rational span. In lattice coordinates use a basis of integral
linear forms cutting out that span. For each form try its two signs
with value at least one, subject to the ellipsoid bound. After clearing
positive denominators, an integral quadratic inequality \(Q\le b\)
can be written as \(Q<b+1\) with integral \(b\). The ellipsoid gives
a coordinate bound of polynomial encoding length via its inverse Gram.
Bounded integer quadratic feasibility and witness recovery in dimension
\(r\) therefore have polynomial bit cost at fixed \(r\). At each trial
threshold this procedure decides if the short vectors span. Binary
search on the cleared integer energy between zero and the largest basis
energy finds \(\tau_s\) and a frame attaining it.
[Hildebrand and Köppe, Theorem 1.1](https://arxiv.org/abs/1006.4661)

Work back up. The even embedding of \(A_{i+1}\) pairs integrally with
every element of \(A_i\) by definition of the projection. The child
frame vectors stay independent over the parent field upon scalar
extension, as their coordinate determinant stays nonzero. Their scalar
orbits in the parent give \(r n_i\) dual probes, where \(n_i=n/2^i\).
They span the full rational coefficient space and the scalar preserves
their lengths. Set \(T^2=\tau_{i+1}\). Every nonzero point of \(A_i\)
has squared norm at least \(1/T^2\), by one nonzero integer pairing.

Starting at \(1/T^2\), double the squared radius until the tree
outputs a field-spanning set. At the root just require a nonzero
point. The final radius lies between \(\tau_i\) and \(2\tau_i\).
Complete that tree, sort the verified vectors by energy, and
greedily retain vectors increasing the field rank. The last retained
energy is exactly \(\tau_i\), since every vector up to that threshold
was enumerated. Rational rank of the scalar orbits tests field
independence. At the root retain the least nonzero energy and its
witness. The search depth is at most \(\lfloor8\tau_i\tau_{i+1}\rfloor\)
at this level. Each child frame is computed once.

For bit control, a coordinate minor on kept set \(U\) with disjoint
shortened set \(Z\) is
\(\{x_U:x\in A,\ x_Z=0\}\). Coordinates outside \(U\cup Z\) are
omitted. Duality swaps shortened and omitted coordinates and takes
\(A\) to \(A^*\). Indeed, the dual of a projection is the corresponding
shortening of the dual. An integral functional on a shortening
extends to the whole lattice since the shortening is a saturated
sublattice. These two facts give the asserted duality for every
minor. Consequently each \(A_i\) can be computed directly as one
coordinate minor of \(A_0\) or \(A_0^*\) using an integer kernel and
a Hermite normal form. If \(d=[R_n^r:A_0]\), a minor of \(A_0\) lies
between \(d\mathbb Z^j\) and \(\mathbb Z^j\). A minor of \(A_0^*\)
lies between \(\mathbb Z^j\) and \(d^{-1}\mathbb Z^j\). Thus all
canonical basis descriptions have polynomial bit length in the original
input. The energies and all thresholds used above have polynomial bit
length. For example, the basis entries of each minor have a common
denominator dividing \(d\), and \(d\) times the coordinate basis spans
at every level. Thus the number of doublings per level is polynomial
in \(S\).

Summing the tree work over the \(\log_2 n\) levels gives total
deterministic time \(n^{O_r(1+\Gamma)}\operatorname{poly}(S)\) for
\(n\ge2\). There is also a decision procedure for the cost condition.
Given \(K>0\), once the optimal child frame is known, run the parent
tree just at \(K/\tau_{i+1}\). On success it returns an optimal parent
frame, or at the root a minimum. On failure the completed tree proves
\(\tau_i\tau_{i+1}>K\) at this edge. Thus the procedure decides
\(\Gamma\le K\) in \(n^{O_r(1+K)}\operatorname{poly}(S)\) and returns
a global minimum when the condition holds. Taking \(K=O(\log^* n)\)
gives the iterated-logarithm exponent. Degree one itself uses the
fixed-dimensional optimizer. For bounded affine search use its
requested ball at the root, incurring depth \(\lfloor4B\tau_1\rfloor\);
the internal frame costs are the same.

## Obtaining a rank-one probe from the input metric

For an integral invariant rank-one input, put \(g=(\det G)^{1/n}\).
A nonzero vector of \(L^*\) and its first \(n-1\) scalar rotations span
the whole rational space since \(X^n+1\) is irreducible. It suffices
to find one such vector.

Run the rank-one binary-form solver up to \(\lfloor c g\rfloor\),
minimizing within that threshold. If it succeeds, its minimum is
global. Also apply that solver to the integral Gram matrix
\(G'=\operatorname{adj}(G)\) and action \(J^{-T}\). This is the
covector lattice with squared lengths scaled by \(\det G\). Its squared
normalized determinant is \(\det G/g\), so the scaled dual threshold
is \(\lfloor c\det G/g\rfloor\). Both thresholds are computable by
integer power comparisons. [Binary-form solver and error bounds](BINARY_FORM_DESCENT.md)

The two determinant ratios are \(\mu(L)/g\) and \(g\mu(L^*)\). Their
product is \(P\). If \(P\le c^2\), at least one ratio is at most
\(c\). In the dual case divide the returned minimum by \(\det G\)
to obtain \(T^2=\mu(L^*)\). The orbit of the minimizing covector is
an explicit frame. The radius-doubling search above then uses
\(n^{O(1+P)}\operatorname{poly}(S)\) further bit operations.
For a worst-case cap under the promise, directly use squared radius
\(c^2/T^2\) and require the dual vector and its computed norm to
verify. This contains a shortest vector whenever the returned dual
minimum is correct. Amplify the two determinant solvers to a fixed
total error bound. Under the product promise the total cost is
quasipolynomial. More generally, when the dual determinant search
succeeds with its true optimum, the radius-doubling bound applies at
that price for any \(P\).

For example the even-sum coefficient lattice \((1-X)R_n\) has index
two, squared minimum two and squared dual minimum one for \(n\ge8\).
Its direct ratio \(2/2^{2/n}\) exceeds \(\sqrt e\). Taking \(c=3/2\)
gives \(P=2<c^2\) and the dual search supplies a probe.

## What happens on the single-prime input

Let \(I=(p,X-\omega)\), where \(p\) splits completely and \(\omega\)
has order \(2n\). Its even projection is the full child ring. Given
arbitrary even coefficients, a single odd coefficient can cancel
their evaluation modulo \(p\). Hence the first child is
\(R_{n/2}\), with least squared norm one. At primal threshold \(B\)
the root search has \(BT^2\ge B\), and for ordinary SVP
\(\Gamma\ge\mu(I)\).

There is also a lower bound for *every* nonzero dual probe in the
original metric. Under the normalized coefficient trace the ring is
self-dual, so \(I^*=\bar I^{-1}\) has ideal norm \(1/p\). Each nonzero
\(v\in I^*\) has \(|N(v)|\ge1/p\), and the arithmetic-geometric mean
inequality gives \(q(v)\ge p^{-2/n}\). Thus \(BT^2\ge Bp^{-2/n}\)
even for a probe chosen using the entire input. In the family
\(p=2^{n/4+O(1)}\) the factor \(p^{-2/n}\) is bounded below by a
positive constant. For almost all of these split primes the true
minimum exceeds \(n/64\). This prevents a uniform polylogarithmic
bound on the parameter of this search. [Single-prime family](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

The Lean file checks the signed energy decrease and its finite-depth
consequence. The Python replay exercises the signed search in rational
arithmetic against an independent bounded lattice enumeration. Starting
with the degree-four lattices themselves, it constructs the frames for
the even-sum lattice and the ideal \((2+X)R_4\) of index 17. It finds
all 24 roots in the first case and certifies squared minimum five in
the second.
[Lean statements](../formalization/PairingSearch.lean) · [Exact replay](../code/experiments/pairing_search.py)

A separate rank-one construction searches for both vectors through
their integral field product. Its complexity includes word discovery
and the remaining ideal allocations. [Joint recovery](CROSS_PAIR_RECOVERY.md)
