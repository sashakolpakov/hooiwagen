# Gaussian affine PSD capture under the original primitive promise

Analytical audit, 8 December 2026. The author, root, proof auditor and
results auditor completed full saved reviews through (10), Sections 1--5:
all PASS. The mathematical body is frozen. No mathematical program, experiment,
verifier, build, import or replay was run. No previously frozen source
or publication checkout is changed.

The Gaussian-invariant projection of ordinary symmetric integral tensors
has an exact integral Hermitian presentation and retains the ORIGINAL
primitive residue. Every nonzero positive-semidefinite point of this
image below twice the original minimum is the covariance of a
Gaussian-primitive original word. Consequently its affine PSD trace
slice captures exactly the desired words under the original primitive
promise, without the narrower band used for signed nuclear capture.

The image has (rn/2)^2 integer coordinates, the same count as the
cross-parity quotient. Its presentation, residue map, tests and supplied
point readout have polynomial written-bit cost, including arbitrary caps
written in binary. An integral point in the slice is NOT acquired here.
No QP supplier, implementation benchmark or global minimum algorithm is
claimed.

## 1. The exact Gaussian image and its primitive residue

Use the ORIGINAL marked input of
[the primitive-coset contract](../../PRIMITIVE_COSET.md). Thus L=Z^D,
D=rn, n>=2 is dyadic, q(x)=x^t Gx for an integral positive Gram G, and multiplication
by zeta_(2n) is the integral marking J, with J^n=-Id and J^t GJ=G.
The R=Z[zeta_(2n)]-module need not be free. Put

    Pi=Id-J,  I=J^(n/2),  O=Z[i],  m=D/2,
    Q(F)=(F+I F I^t)/2.                                    (1)

Here I denotes the ORIGINAL action of i, so I^2=-Id and I^t GI=G.
The map Q is a rational projector on ordinary symmetric tensors. It is
positive on PSD tensors and preserves their trace energy:

    Tr(GQ(F))=Tr(GF),
    Q(xx^t)=(xx^t+(Ix)(Ix)^t)/2.                            (2)

In particular Tr(GQ(xx^t))=q(x). The factor one-half is retained;
Q(F) need not itself be an ordinary integral matrix.

The torsion-free O-module L is free because O is a PID. For the proof,
choose an O-basis u_1,...,u_m and use the ordinary basis (u_i,Iu_i).
Then I=[[0,-Id],[Id,0]]. For an ordinary symmetric integral matrix
F=[[A,B],[B^t,C]], direct multiplication gives

    Q(F)=(1/2)[[X,Y],[-Y,X]],
    X=A+C integral symmetric, Y=B-B^t integral skew-symmetric,
    M=X-iY integral Hermitian over O.                       (3)

We use the convention q(z)=z^* H z for the Gaussian coordinate Gram H,
where star means complex conjugate transpose. This convention concerns
the Gaussian coordinate calculation; it does not change the ORIGINAL
ordinary quadratic form. For a complex matrix V write
Real(V)=[[Re V,-Im V],[Im V,Re V]]. The ordinary Gram is Real(H),
Q(F)=Real(M)/2, and

    Q(F)>=0 iff M>=0,
    Tr(GQ(F))=tr(HM).                                     (4)

Both traces in (4) are real. If x has Gaussian coordinates z=a+ib,
then Q(xx^t) corresponds to M=zz^*. There is no extra trace factor.

Conversely EVERY integral Hermitian M=X-iY occurs in (3): take C=0,
A=X, and any integral B with B-B^t=Y. Thus (3) describes the exact
image lattice Lambda_G=Q(Sym_D(Z)), not a maximal overmodule or the
integer span of some coarser list of numerical correlations. It has
m(m+1)/2+m(m-1)/2=m^2 integer coordinates.

Let A_res be the acquired mod-two quotient map
L -> L/Pi L=F_2^r. The ordinary tensor residue is
A_res diag(F). Since i is congruent to one modulo Pi, [Iu_i]=[u_i],
and therefore

    delta(Q(F))=sum_i (A_ii+C_ii)[u_i]
              =sum_i X_ii [u_i].                          (5)

In particular every integral tensor in ker Q has zero residue, so delta
is well defined on the exact image. The argument is basis independent:
diag(UFU^t)=U diag(F) modulo two for every integral U. For an original
word, delta(Q(xx^t))=[x]. In Gaussian coordinates this also follows from
|a_i+ib_i|^2=a_i+b_i modulo two.

The image and residue can be acquired WITHOUT computing an O-basis of
the large module. Apply the integer map 2Q to the standard generators
of Sym_D(Z), compute its exact image by integer HNF, and divide the
resulting generators by two. Carry A_res diag(F) for each generator
through the same operations. Kernel vanishing proves consistency; it
also permits exact membership and residue tests on the image. All these
are ordinary integer/rational linear-algebra operations with polynomial
written height. Gaussian coordinates are needed only for the following
proof, not for this acquisition algorithm.

## 2. A trace gap of two in every Gaussian rank

Let H be ANY positive complex Hermitian Gram on O^m and put
mu=min_(0!=z in O^m) z^*Hz. For every nonzero integral Hermitian
M>=0, either

    M=vv^* with v primitive over O,

or

    tr(HM)>=2mu.                                         (6)

Primitivity here is over Z[i]; it implies ordinary Z-primitivity.
The factor two is attained by M=2vv^* when v is a minimum vector.

For the proof saturate the Gaussian image of M. Since O is a PID,
there is an integral basis matrix U for
im_(Q(i))(M) intersect O^m, with an integral left inverse V. Hence

    M=U C U^*,  C=V M V^*,  H_S=U^*HU,
    C integral positive Hermitian of rank k, det C in Z_(>0).

The ordinary real Gram of H_S has determinant (det H_S)^2. AM--GM
on the k positive eigenvalues and the ordinary Hermite inequality give

    tr(HM)>=k(det H_S det C)^(1/k)
            >=[k/gamma_(2k)](det C)^(1/k) mu(S),
    mu(S)>=mu.                                           (7)

This is the Gaussian determinant normalization already recorded in
[the higher-rank Gaussian audit](GAUSSIAN_HIGHER_RANK_MULTIPLICATIVITY.md).
The classical sharp values gamma_4=sqrt(2), gamma_8=2 are due to the
low-dimensional Hermite theory; see
[Watson's verification through dimension eight](https://doi.org/10.1017/S030500410004041X).
The self-contained Blichfeldt packing argument in
[ordinary integral PSD capture](PRIMITIVE_INTEGRAL_PSD_CAPTURE.md)
gives gamma_(2k)<=(2/pi_math)((k+1)!)^(1/k).

For k>=5 this last bound is at most k/2. Indeed
(k+1)!<=(pi_math k/4)^k starts at k=5, since
720<(15/4)^5 and pi_math>3. The ratio of the successive right sides
is at least (pi_math/2)(k+1)>=k+2 by Bernoulli's inequality.
For k=4 use gamma_8=2. Consequently (7) is at least 2mu for all
k>=4, without any further condition on det C.

For k=2 and det C>=2, gamma_4=sqrt(2) gives the same conclusion.
For k=3 and det C>=2, Blichfeldt gives

    [3/gamma_6] 2^(1/3)
       >=3pi_math/(2*12^(1/3))>2.

The last inequality follows, for example, from pi_math>31/10 and
(93/10)^3>4^3*12. Thus only det C=1 at k=2 or 3 remains.

No classification of unimodular Gaussian lattices is needed. For
k<=3, the ordinary Hermite constants satisfy gamma_(2k)<2:
gamma_2=2/sqrt(3), gamma_4=sqrt(2), and the displayed Blichfeldt
bound gives gamma_6<2. Apply this to C, whose real determinant is one.
It supplies a nonzero Gaussian integral vector of C-norm less than two.
That norm is a positive integer, hence exactly one. Its integral
orthogonal projection splits O^k into this unit line and an integral
orthogonal complement. The complement again has determinant one.
Repeating proves that C is integrally congruent to the identity.
Thus M is a sum of k nonzero original integral vector covariances,
and tr(HM)>=k mu. This proves (6) when k=2 or 3.

Finally, k=1 gives M=c vv^* for a primitive Gaussian v and a positive
integer c. If c=1 this is the exceptional form in (6); otherwise its
trace is at least 2mu. The proof is complete for all m and all H.

## 3. Exact capture in the specified original primitive class

Fix a NONZERO class a in L/Pi L and an integer B>=1 written in binary.
Assume only the original primitive promise

    mu(Pi L)>B.                                          (8)

Since (1-i)L is contained in Pi L and q((1-i)x)=2q(x), (8) gives
mu(L)>B/2. Consider the explicit affine image slice

    Z in Lambda_G,  delta(Z)=a,
    Z>=0,  Tr(GZ)<=B.                                    (9)

The nonzero residue forces Z nonzero. In Gaussian coordinates, (6)
and (8) show that every point of (9) is Q(xx^t) for a
Gaussian-primitive ORIGINAL x in L, with [x]=a and q(x)<=B.
Conversely every original x in that class through B supplies a point
of (9). Such an x must itself be Gaussian-primitive: a nonunit
Gaussian scalar factor would multiply a nonzero original energy by
an integer at least two, contradicting q(x)<=B<2mu(L).
Consequently the slice captures the complete requested word set,
modulo its four Gaussian unit phases.

There is no narrower 3/2 or 4/3 band in this theorem. The PSD image
retains the factor-two gap; the smaller gaps for indefinite nuclear
tensors concern different slices. The statement applies to projective
R-modules as well as free ones, because restriction to O is free and
all operational membership conditions remain in the ORIGINAL lattice.

Also Tr(GZ) is an integer for EVERY Z in Lambda_G, by (2) and the
integrality of G and its ordinary tensor preimage. Thus replacing the
trace cap in (9) by B+1/8 gives exactly the same slice. This is only
an exact rounding observation; PSD and image membership still have to
be enforced.

## 4. Bounded readout on every proposal and polynomial written heights

The acquisition in Section 1 supplies a basis of Lambda_G and its
affine residue map. A proposed rational Z can be tested for symmetry,
exact image membership, prescribed residue, PSD and the trace cap by
polynomial exact rational/integer algebra. Rank, PSD and trace tests
do not require general nuclear-norm comparison.

For factor readout, reject unless the ordinary rational rank is two.
Acquire S=im_Q(Z) intersect L by ordinary saturation/HNF and compute
its ORIGINAL restricted Gram. Its ordinary dimension is two, so exact
SVP has polynomial written-bit cost, including arbitrary binary B.
Let x be a returned shortest nonzero original vector. Check exactly

    Z=Q(xx^t),  [x]=a,  q(x)<=B.                          (10)

Accept only after these original checks. This bounded procedure is
sound on ALL proposals, including unpromised or malformed inputs; no
high-dimensional lattice solver is invoked on a rejected proposal.

For every point promised by (9), Section 3 gives an O-primitive
factor v. Its saturated ordinary image is exactly Ov, and
q(cv)=|c|^2 q(v) for c in O. Hence the shortest vectors of S are
precisely v,-v,iv,-iv. Readout therefore succeeds, returns an exact
factor, and can list all four original factors. All four have the same
primitive residue because i is congruent to one modulo Pi. This
argument avoids a large Gaussian module-basis computation in readout.

Candidate bits are bounded explicitly. For Z>=0 with Tr(GZ)<=B,

    0<=Z<=B G^(-1),
    |Z_ij|<=B sqrt((G^(-1))_ii (G^(-1))_jj).

All entries of Lambda_G have denominator dividing two in the original
basis. The inverse-Gram bounds therefore give polynomial written
height in the original input and log B. HNF, saturation, two-dimensional
reduction and the final original-coordinate output have polynomial
height and an absolute polynomial exponent. Arbitrary proposal lengths
are charged as written input, and a supplier can be truncated at this
explicit polynomial-bit bound without losing any point in (9).

## 5. Prior scope and the remaining integer-point operation

[Ordinary PSD capture](PRIMITIVE_INTEGRAL_PSD_CAPTURE.md) already proves
the factor-two trace gap and exact primitive affine capture before this
projection. The
[Gaussian tensor and correlation audit](GAUSSIAN_TENSOR_AND_CORRELATION_AUDIT.md)
already makes integral Gaussian two-by-two PSD optimization exact and
distinguishes full physical coordinates from coarse correlation spans.
The earlier
[quartic Hermitian trace formulation](../../QUARTIC_HERMITIAN_TRACE.md)
also retains all physical slots and derives exact minimum readout from
integral PSD tensors. The present composition extends the Gaussian
trace-gap argument to every Gaussian rank and transports the original
primitive affine residue through the exact image (1)--(5). It is not a
new general principle that a PSD integer formulation can encode SVP.

For n>=4 the image has the SAME m^2 integer-coordinate count as the
[cross-parity quotient](CROSS_PARITY_TENSOR_QUOTIENT.md)
(2F-TFT^t)/4, T=sqrt(2). The Gaussian projector
retains the within-complex-space PSD information and the original trace;
it does not repair a selected cross-parity tensor while holding that
tensor fixed. Coordinate count alone gives no comparison of practical
solver performance. No benchmark or implementation is asserted.

A uniformly bounded-cost positive-only proposal that hits (9) with
inverse-QP probability on every promised positive input would give the
primitive decoder by the readout above. All attempted and rejected
calls, candidate construction, precision and truncation must be charged.
The complete affine lattice and cone description does not supply that
proposal. Continuous PSD optimization, the rank-one conclusion, and
the polynomial readout do not acquire an integral point of a growing
m^2-dimensional slice. Neither emptiness certification nor a new
uniform hit-mass theorem is proved here. The global unconditional QP
minimum objective remains open.

All four full final-copy reviews through (10), Sections 1--5: PASS.
The mathematical body is frozen. Publication release is separate;
no earlier frozen mathematical body is changed.
