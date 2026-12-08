# Integral positive-semidefinite capture under the primitive promise

For every promised primitive-coset input, an acquired affine lattice of
ordinary integral symmetric matrices has an exact positive-semidefinite
trace slice: every matrix in the slice is already a primitive original
vector square in the requested coset. Only linear parity conditions are
needed in addition to positivity and the energy cap. The numerical cap
can be arbitrary and written in binary, and the module need not be free.

This prices the formulation and readout, not acquisition of an integral
point in the slice. No QP primitive decoder or unrestricted minimum
algorithm is inferred.

The author, root, Socratic peer and as-of auditor completed full saved
reviews of the working proof and final repository copy through (6):
all PASS. The mathematical body is frozen. No
mathematical program, experiment, verifier, build or replay was run.

## 1. A general trace gap for integral positive-semidefinite matrices

Let G be a positive real Gram on Z^D, and let

    mu=min {x^T G x:0!=x in Z^D}.

For every nonzero symmetric integral F>=0, either

    F=xx^T for a primitive x in Z^D,

or

    Tr(GF)>=2mu.                                         (1)

Here primitive means primitive over Z, with no module-principality claim.
The factor two is attained by F=2xx^T for any minimum x.

We first record the uniform Hermite bound used in the proof:

    gamma_s<=s/2 for every s>=3.                          (2)

For a self-contained derivation, normalize a lattice of rank s to have
minimum length one. For any center z, let v_1,...,v_k be its points at
distance at most 1/sqrt(2), and put f(v)=1-2||v-z||^2 there, zero
elsewhere. Pairwise separation and the centroid identity give

    k(k-1)/2 <= sum_(i<j)||v_i-v_j||^2
              <= k sum_i ||v_i-z||^2.

Consequently sum_i f(v_i)<=1. Integrating over a fundamental domain
gives the classical Blichfeldt bound

    covol(L)>=pi^(s/2)/(2^(s/2) Gamma(s/2+2)),
    gamma_s<=(2/pi) Gamma(s/2+2)^(2/s).

This is the standard packing argument of Blichfeldt, not a new bound;
see *The minimum value of quadratic forms, and the closest packing of
spheres*, Math. Ann. 101 (1929), 605--608,
https://doi.org/10.1007/BF01454863 .

To obtain (2), it is enough to prove
Gamma(s/2+2)<=(pi s/4)^(s/2). At s=3 its square is equivalent to
225<=27pi^2; at s=4 it says 6<=pi^2. Both follow from pi>3.
The right-side ratio on replacing s by s+2 is

    [pi(s+2)/4](1+2/s)^(s/2)>=pi(s+2)/2>=(s+4)/2,

by Bernoulli's inequality. The last number is the corresponding Gamma
ratio. This proves both parity sequences from the two base cases.

Now let s=rank F. Choose an integer basis Y of the saturated lattice
im_Q(F) intersect Z^D. Saturation gives an integral left inverse Z to Y.
Therefore

    F=Y C Y^T,    C=Z F Z^T integral positive definite,
    H=Y^T G Y,    det C>=1.                              (3)

If s>=3, the arithmetic-geometric mean of the eigenvalues of
H^(1/2) C H^(1/2), followed by the Hermite bound, gives

    Tr(GF)=Tr(HC)>=s(det H det C)^(1/s)
             >=(s/gamma_s) min_(0!=u in Z^s) u^T H u
             >=2mu.

For s=2, reduce C by a unimodular change of coordinates to
[[a,b],[b,c]] with 0<a<=c and |2b|<=a. Then

    C=(a-|b|)e_1 e_1^T+(c-|b|)e_2 e_2^T+|b|vv^T,
    v=e_1+sign(b)e_2.

If b=0 omit the last term. The first two coefficients are positive
integers. After transporting back through Y, at least two nonzero
integral vector squares occur, so the trace is at least 2mu.
For s=1, (3) reads F=kxx^T with primitive x and positive integer k.
Either k=1, or its trace is again at least 2mu. This proves (1).

## 2. Exact primitive-coset formulation with only linear congruences

Take the ORIGINAL marked input in [PRIMITIVE_COSET.md](../../PRIMITIVE_COSET.md): L=Z^D,
D=rn, n>=2 dyadic, J^n=-I, J^T GJ=G, Pi=I-J, and a nonzero
class a in L/Pi L. The numerical bound B is written in binary.
Assume the positive-only promise

    Q(y)>B for every nonzero y in Pi L.                   (4)

The quarter-turn i=J^(n/2) satisfies (1-i)L subset Pi L and
Q((1-i)x)=2Q(x). Thus every nonzero original word has

    Q(x)>B/2.                                           (5)

Acquire a mod-two matrix A for the quotient map
L -> L/Pi L=F_2^r by Smith/Hermite normal forms. Consider the
explicit affine set of integral symmetric matrices

    F>=0,    Tr(GF)<=B,
    A diag(F)=a mod2.                                   (6)

The last condition is LINEAR in the integer entries of F. It forces
F nonzero. Equations (1) and (5) show that every F in (6) is exactly
xx^T for a primitive original x with Q(x)<=B. In characteristic two,
diag(xx^T)=x modulo two, so its quotient class is Ax=a. Conversely
every desired x supplies a matrix in (6). Signs have the same class.

Hence (6) is an exact capture formulation on every promised input,
with no rank, Veronese or field-profile equation required. It applies
to nonfree modules and arbitrary numerical B. It uses the primitive
promise, not a claimed energy gap within the desired coset.

An acquired F is decoded in polynomial written time: compute its
rational rank and a primitive integer generator x of its image, test
F=xx^T, then test the ORIGINAL coset and Q(x)<=B. Either sign works.
On unpromised inputs an arbitrary candidate can be rejected by these
bounded exact tests; no false positive need be accepted.

## 3. Height, symmetry and the remaining acquisition step

The affine matrix lattice in (6) has D(D+1)/2 coordinates and at most
r parity equations. Its presentation is acquired in polynomial time.
For F>=0 and Tr(GF)<=B, the matrix inequality

    0<=F<=B G^(-1)

and its two-by-two minors give
|F_ij|<=B sqrt((G^(-1))_ii (G^(-1))_jj). Consequently every candidate
in the trace cap has polynomial written height in the original input
and log B. Exact PSD, trace, congruence and rank tests have fixed
polynomial written-bit costs.

The action F -> J F J^T preserves (6), including its specified parity
class. Its nth power is the IDENTITY, however, not minus identity.
This does not automatically make the ordinary square lattice an input
to the small-ring-rank dyadic list decoder. A continuous PSD relaxation
also does not enforce integrality of F.

The uniformly acquired object here is the affine matrix lattice and
the positive cone/trace slice, not an integral point of that slice.
Producing one such point with QP total cost would implement the original
primitive decoder, and hence the reviewed
[half-layer minimum reduction](PRIMITIVE_HALF_LAYER_MINIMUM_REDUCTION.md).
No such acquisition algorithm follows from the trace-gap lemma alone.
Ordinary tensor approximation, RANSAC or PSD conditioning would need a
proved integral-point capture/proposal theorem for this actual slice.
This is a specific positive filter simplification, not a new SVP oracle
assumed to be priced or a supplied-span restatement.

The earlier [Hermitian covariance audit](../dyadic-single-row/COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md)
uses tensors balanced over the number field and retains an ideal-class
lifting problem. Here the full ordinary integer symmetric matrix is
retained; its saturated rational image has an integral coefficient Gram
as in (3). Thus the ordinary rank-one conclusion includes a global
integer factor. It does not assert the same conclusion for the earlier
field-balanced covariance lattice. The
[ordinary orbit-span readout](PRIMITIVE_ORBIT_SPAN_AND_TENSOR_SEPARATOR.md)
is a separate operation for a supplied span; neither operation acquires
its required tensor data.

All four full final-copy reviews through (6), links and final scope: PASS.
The mathematical body is frozen; no further mathematical edits are planned.
