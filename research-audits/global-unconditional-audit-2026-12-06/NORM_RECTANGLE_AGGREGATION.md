# Acquiring a coupled absolute-norm lower bound

This prices a variable-conductor arithmetic relaxation. It does not solve
norm realization or graph lifting. It can accompany the acquired
[Hermitian norm kernels](ALL_RANK_HERMITIAN_TENSOR_KERNEL.md).

Let R=Z[zeta], zeta^n=-1, n>=2 dyadic, m=n/2. For the scalar graph
y=Hx+Qk, x,y,k in R, Q>=1, put

    A=Norm_K(x)=Norm_F(x conjugate(x)),
    B=Norm_K(y),   M=nQ for even Q, and M=Q for odd Q,
    c=Norm_K(H) modM.

These are nonnegative integers, zero exactly on a zero track. The
field-norm determinant and AM--GM in the coefficient metric give

    B=cA modM,    q(x)+q(y)>=A^(1/m)+B^(1/m).             (1)

For even Q the modulus nQ follows from an exact coefficient argument.
Let F(t)=Norm_K(v+tw)=sum_j a_j t^j. Its derivative is the trace of
adj(M_(v+tw)) M_w. The adjugate is an integral multiplication polynomial,
since it is an integer-characteristic-polynomial expression in M_(v+tw).
The trace of multiplication by any element of R is n times its constant
coefficient. Hence n divides j*a_j coefficientwise. Because n is dyadic
and Q is even, (j-1)v2(Q)>=v2(j) for every j>=1. Therefore nQ divides
Q^j a_j, proving Norm_K(v+Qw)=Norm_K(v) mod nQ. Apply v=Hx.
This includes the simpler modulo2 derivative proof of the 2Q modulus.
Graph membership and both zero-axis formulas continue to use Q, not M.

The exponent is 1/m. The scalar c is computed by an exact multiplication
determinant in polynomial bit time. These are absolute K-norms, not
arbitrary F-norms of sums of Hermitian squares at higher ring rank.

For x=0,y!=0 the exact axis minimum is Q^2. For y=0,x!=0 compute
J={x in R: Hx in QR}=(Q):H by integer linear algebra. Its index N(J)
gives q(x)>=N(J)^(1/m). This is a lower bound, not SVP for J. If H is
invertible modulo Q, J=QR and the second axis minimum is also Q^2.

## Rectangle counts

For component energy caps a,b>=0 set U=floor(a^m), V=floor(b^m).
With F(L,s,t,M)=sum_(j=0)^(L-1) floor((sj+t)/M), the number of
0<=A<=U,0<=B<=V satisfying B=cA modM is

    F(U+1,-c,V,M)+F(U+1,c,0,M)+U+1.                     (2)

Subtract floor(V/M)+floor(U/(M/gcd(c,M)))+1 for A,B>0. This includes
nonunit c and c=0. The [Euclidean recurrence](TWO_ENERGY_CONGRUENCE_AGGREGATION.md)
prices both sums in polynomial written bits. Four cumulative counts give
a subrectangle count; bisection names a pair without scanning residues.

## Exact concave-cost selection

The minimum Phi of A^(1/m)+B^(1/m) over positive integer pairs with
B=cA modM is computable in polynomial bit time in m, logM and the
written c. Reduce c modulo M. Subtracting M from a coordinate greater
than M preserves feasibility and decreases cost. Thus it suffices to
take the integer hull of the four-inequality polygon

    1<=A<=M,    1<=cA+Mz<=M.                            (3)

The cost is concave on this polygon, so its minimum is attained at an
integer-hull vertex. Degenerate point/segment hulls cause no exception.
This is a named norm pair, not a physical word.

Harvey's Theorem 6.12, printed pp.2295--2296 (PDF pp.11--12), computes
the planar integer hull in O(s log Amax) arithmetic steps for s input
inequalities, with the same output-size bound. The continued-fraction
subroutine is Theorem 6.11 on p.2295.
[Primary paper](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Harvey.pdf).
Here s=4 and the polygon vertices have O(logM)-bit coordinates. Primitive
edge coefficients are differences and two-by-two determinants of such
coordinates. Euclidean transformations/convergents have polynomial bit
size. Hence this application has polynomial **bit** cost, with O(logM)
vertices; the arithmetic-step count is not itself a unit-cost bit claim.

A positive radical is specified by X^m-A and its positive root. A sum
has algebraic degree at most m^2; comparing two sums can require degree
m^4. Exact root isolation and sign comparison remain polynomial in m
and written heights, including exact equality. Consequently ceil(Phi)
is an acquired integer-energy lower bound for the mixed branch. This
does not optimize ceil(A^(1/m))+ceil(B^(1/m)), which destroys concavity.
Both zero axes must be included for a full graph lower bound.

## Polynomially many dyadic norm strata

Every nonzero integral x satisfies

    Norm_K(x)=2^k u,   u odd,   u=1 mod2n.               (4)

Indeed 2 is totally ramified with prime-ideal norm 2. For an odd prime p,
the residue degree is f=ord_(2n)(p), and each prime ideal above p has norm
p^f=1 mod2n. Multiplying prime-ideal norms in (x) proves (4). No such
factorization is needed by the algorithm. This is a claim about absolute
K-norms; it is not a claim about arbitrary Hermitian F-norms.

At a rational energy cap E>=1, set U=floor(E^m) and ell=floor(log2 U).
For each 0<=k,l<=ell impose

    A=2^k mod(2n*2^k),    B=2^l mod(2n*2^l),
    B=cA modM.                                          (5)

These congruences define an empty set or a computable affine rank-two
integer lattice. A particular solution and basis follow from extended
gcd/HNF/SNF arithmetic. Intersect its affine parameterization with
1<=A,B<=U, compute the four-inequality polygon's integer hull, and
evaluate the concave cost at its vertices. One must use this cap box:
subtracting M need not preserve (5). All coefficient and vertex bit
lengths are polynomial in n, logQ and the cap size. There are only
(ell+1)^2=O(n^2 log(1+E)^2) strata. This decides exactly whether the
strengthened norm-only relaxation has a pair with real-root cost <=E.
It does not enumerate numerical energy allocations or norm values.

A threshold-independent finite bound is also acquired. The pair
(A,B)=(Q^n,Q^n) satisfies the congruence and (4), and corresponds to
the actual graph word x=y=Q, k=1-H. Its energy is 2Q^2. Therefore the
relaxation optimum is <=2Q^2. Taking E0=2Q^2 and U0=E0^m covers every
minimizer and needs only O(n^2 log(1+Q)^2) valuation pairs. The hull
sizes depend polynomially on the *written* transformed coefficients.
There is no threshold-dependent outer numerical loop.

## Strength and the remaining arithmetic acquisition

If c=1 modM, A=B=1 survives both the basic and refined norm relaxations,
so their mixed lower bound is exactly 2. More generally, odd Norm_K(H)
and M dividing 2n force c=1 by (4). These are scoped preflights, not
limitations on richer shared arithmetic certificates.

For H=1+4i,Q=16, the stronger M=nQ matters. Here
Norm_K(H)=17^(n/2)=1+M/2 modM: the dyadic valuation of 17^(n/2)-1 is
4+log2(n/2)=log2(M)-1. Thus A=B=1 does NOT pass this strengthened
congruence. Nevertheless A=B=2 passes it and the k=l=1 strata, with
cost 2*2^(1/m)<=4. The Gaussian minimum-18 control and its dyadic
extensions therefore still defeat the norm-only relaxation. No benchmark
of this theorem-forced weak case is needed. Using only modulus Q would
instead leave A=B=1 and the weaker bound 2.

A supplied full tuple s=x conjugate(x), t=y conjugate(y),
w=y conjugate(x), s!=0, retains st=w conjugate(w) and determines
rho=w/s. Exact ideal preimages compute

    J_rho={a in R: rho*a in R, (rho-H)*a in QR}.

This avoids dividing by zero when rho=0 or rho=H. Realization still asks
for a in J_rho with a conjugate(a)=s. Existing
[norm-allocation machinery](../../TENSOR_NORM_ALLOCATION.md) prices supplied
profiles under its allocation-width hypotheses. Neither those hypotheses
nor a quasipolynomial bound on the acquired covariance types follows from
the scalar norm aggregate. Generic coordinate bounds are exponential in n.

This is a new use of established integer-hull acquisition, not a new hull
algorithm. No implementation or timing claim is made for the hull procedure.
Root and practical peer independently checked its reduction, radical
normalization and strata. It is an exact input-derived arithmetic lower
bound; unrestricted exact-SVP coverage remains unresolved.

## Extension to every marked module rank and metric

The basic hull operation needs no principal or free integral chart. Let
L=Z^d carry an integral positive Gram G and integral isometry J with
J^n=-I, d=rn, and consider

    x,y,z in L,   y=H(J)x+Qz,
    energy=q_G(x)+q_G(y),   H in Z[X]/(X^n+1).

The two tracks have the same given metric and are orthogonal in this
energy. Let P(x)=Norm_F h(x,x), and let delta be the positive square
root of the product of the first n Smith invariants of G. The
[Pfaffian divisor theorem](ALL_RANK_PFAFFIAN_NORM_AUDIT.md) proves
coefficientwise integrality of Z=P/delta and, for nonzero integral x,

    Z(x)>=1,    q_G(x)>=(delta Z(x))^(1/m).

It also proves the guaranteed translation modulus

    M=Q*n/gcd(n,delta) for even Q;   M=Q for odd Q,
    Z(x+Qz)=Z(x) modM.                                  (6)

Hermitian scalar linearity gives h(H(J)x,H(J)x)=H conjugate(H)h(x,x).
Taking real-field norms and dividing by the same delta gives exactly
Z(H(J)x)=Norm_K(H)Z(x). Thus A=Z(x), B=Z(y), on the mixed branch, obey

    B=cA modM,   c=Norm_K(H) modM,
    energy>=(delta A)^(1/m)+(delta B)^(1/m).              (7)

The integer hull of (3), with this M,c, acquires the minimum of (7) in
polynomial bit time. It equals delta^(1/m) times Phi, with the same
minimizing pair. Exact comparisons can use radicands delta A,delta B.
For component caps a,b the rectangle bounds are floor(a^m/delta) and
floor(b^m/delta), so the same floor sums still apply.

The axes require separate floors. If x=0,y!=0, then y=Qz and energy is
at least Q^2 delta^(1/m). For y=0 acquire the full-rank sublattice

    L0={x in L: H(J)x in QL}.

It contains QL and is J-stable. An integer kernel/HNF or SNF computation
returns a basis C. Transport to G0=C^T G C and J0=C^-1 J C. These are
integral marked matrices with J0^n=-I. Compute their own Pfaffian divisor
delta0 from the first n Smith invariants of G0. The second axis has floor
delta0^(1/m). All matrix, kernel, transport, and Smith computations have
polynomial bit cost; they are not shortest-vector calls. No exact axis
minimum is asserted for a general metric.

The resulting acquired graph lower bound, rounded upward once to the
integral energy grid, is

    min { Q^2 delta^(1/m), delta0^(1/m), delta^(1/m) Phi }.

This uses marked integral matrices directly, so it applies to nonfree
module classes and all supplied invariant metrics. The principal absolute-
norm valuation strata (4)--(5) MUST NOT be imposed on general Z values:
Z is a normalized norm of a Hermitian sum, not generally Norm_K of an
integral field element. Further arithmetic constraints need their own
proof. A named norm pair may still have no jointly represented graph lift;
this is not an unrestricted exact graph-SVP algorithm. No experiment or
empirical performance claim accompanies this extension.
