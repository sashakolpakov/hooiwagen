# Cross-parity tensor quotient and exact-minimum readout scope

Analytical audit, 8 December 2026. The author, root, Socratic peer and
results auditor completed full saved reviews of the working proof and
final repository copy through (11), Sections 1--5: all PASS. The
mathematical body is frozen after those reviews. No mathematical
program, experiment, verifier, build, import or replay was run.
No previously frozen mathematical body is changed.

An explicit rational quotient of ordinary integral symmetric tensors
retains the original primitive residue. Under the strengthened primitive
energy band, every supplied point within its nuclear cap has an acquired
original support of ordinary dimension at most ten. Exact support
readout has polynomial written cost, even for a binary numerical cap.

This does not acquire a useful quotient point. A free binary example
also shows that EVERY exact quotient-nuclear minimizer can miss the
original minimum on both its full field line and its original orthogonal
complement. No integral positive-semidefinite lift preserving that
quotient meets the original trace cap. The example does not constrain
the fractional projected image or a separate gluing operation.

## 1. An acquired quotient retaining primitive parity

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta, and let L
be an integral positive projective R-lattice of ring rank r. Retain its
ordinary lattice, Gram G, and primitive residue map L -> L/pi L.
Write H for its Hermitian form, linear in the first variable, and
q(x)=av_K H(x,x) for original ordinary squared energy. For an ordinary
symmetric tensor Z, use

    N_G(Z)=Tr |G^(1/2) Z G^(1/2)|

for its nuclear norm, the sum of the absolute real eigenvalues.
Throughout the cap/readout statements, B>=1 is an integer written in
binary, and the requested primitive class a in L/pi L is NONZERO.
Write T for multiplication by sqrt(2)=zeta_8+zeta_8^(-1). Thus T is
integral, G-selfadjoint, and T^2=2 Id. On ordinary symmetric tensors set

    P(F)=(2F-T F T^t)/4.                                    (1)

This is a rational projector. It keeps the cross blocks between the two
real eigenspaces of T and kills their diagonal blocks. It is not an
ordinary integral tensor projector; its denominator four is retained.

Put O=Z[sqrt(2)]. This ring is norm-Euclidean: rounding the two rational
coefficients leaves |a|,|b|<=1/2 and |a^2-2b^2|<=1/2. In particular
it is a PID. Standard fixed-degree ideal/module arithmetic therefore
acquires an O-basis u_1,...,u_m of L, where m=rn/2, at polynomial
written-bit cost. Use the ordinary basis (u_i,T u_i). Then

    T=[[0,2Id],[Id,0]].

For the bit bound one may first use fixed-degree pseudo-HNF with variable
module rank, then principalize its coefficient ideals over this fixed
norm-Euclidean ring. Balancing by the fixed unit 1+sqrt(2) keeps each
Euclidean remainder's conjugates comparable; its norm decreases by at
least a factor two, so this step has polynomial written height and cost.
The polynomial pseudo-HNF theorem is
[Biasse--Fieker--Hofmann, Theorem 34](https://arxiv.org/pdf/1612.09428).
No growing-degree principal-ideal oracle occurs.

For an arbitrary symmetric integral tensor
F=[[A,B],[B^t,C]], put X=A-2C and Y=B-B^t. Direct multiplication gives

    P(F)=[[X/2,Y/2],[-Y/2,-X/4]],
    X integral symmetric, Y integral skew-symmetric.          (2)

Conversely every such pair X,Y occurs: take C=0, A=X and an integral
B with B-B^t=Y. Thus (2) is an exact acquired presentation of the image
lattice, not an overmodule.

Since T L subset pi L, the primitive residue of the diagonal of F is
the residue of sum_i A_ii u_i. Because A=X+2C, it is also the residue
of sum_i X_ii u_i. Consequently the map

    delta(P(F))=sum_i X_ii [u_i] in L/pi L                  (3)

is well defined. In particular every tensor in the kernel of P has zero
primitive diagonal residue. This statement is invariant under the chosen
ordinary basis: diagonal reduction modulo two is the natural Frobenius
map on symmetric tensors. The original affine parity condition therefore
descends exactly to the quotient (2).

The actual quotient algorithm can avoid O-basis acquisition altogether:
apply the INTEGER map 4P to the ordinary symmetric-matrix generators,
compute its image by integer HNF, and divide the resulting presentation
by four. Carry the original diagonal residue of each generator along
this map; kernel vanishing above proves that the resulting residue map
is well defined. A supplied tensor's rational image and ordinary
saturation acquire S. First test exact image and requested affine-residue
membership by ordinary integer linear algebra. Reject support dimension
above ten BEFORE any SVP/CVP call; otherwise run the original
fixed-dimensional SVP/CVP and verify every returned original word,
residue when requested, and energy cap. These steps have polynomial cost
on ALL proposals, including malformed or unpromised inputs, and require
no exact comparison of a general nuclear norm. Under the promised
nuclear cap, the rank bound below prevents rejection at the dimension
test. The O-basis
and splitting below are needed for the proof of completeness, not for
these operational steps or their polynomial written-bit cost.

## 2. The all-channel aggregate and a discrete unit balance

For an original word x, let h=H(x,x), let N=n/2, and split the N real
embeddings into the two parities of a real Galois generator. Let S_+
and S_- be the sums of h on these two classes. The existing full mixed-tag
averaging identity says that the average squared mixed-tensor energy over
all odd generator powers is

    A_x=4 S_+ S_-/N^2 <= q(x)^2.

The two T-eigenspace components of x have ordinary squared energies
S_+/N and S_-/N. Hence the off-diagonal rank-two matrix (1) has

    N_G(P(xx^t))=2 sqrt(S_+ S_-)/N=sqrt(A_x),              (4)

as in the [ordinary nuclear capture theorem](PRIMITIVE_NUCLEAR_NORM_CAPTURE.md).
Thus the common aggregate is one rational tensor quotient,
not a selection of independent points in mixed ideals.

Let epsilon=1+sqrt(2), an R-unit congruent to one modulo pi. Its two real
absolute values are epsilon and epsilon^(-1). For an integer j,

    q(epsilon^j x)
      =[S_+ epsilon^(2j)+S_- epsilon^(-2j)]/N.

Choose j nearest the real balancing exponent. The residual logarithmic
imbalance has absolute value at most log(epsilon), so

    min_j q(epsilon^j x)
       <=cosh(log epsilon) sqrt(A_x)=sqrt(2) sqrt(A_x).     (5)

Every odd channel sends epsilon to 1-sqrt(2)=-epsilon^(-1).
Thus all its products x rho(x) change by the SAME sign (-1)^j, and
P((epsilon^j x)(epsilon^j x)^t)=(-1)^j P(xx^t). The primitive class
is unchanged. Equation (5) is an existence/readout inequality; a supplied
original support can instead be optimized by exact fixed-dimensional
SVP/CVP. In particular A_x<=B^2 alone only gives sqrt(2) B, not B.

## 3. Integral Hermitian coefficients and a Hermite rank bound

Let Z=P(F) be nonzero in the exact image (2), and let S=L intersect
im_Q(Z). The identity T Z=-Z T^t makes the rational support T-stable.
It is therefore an O-space. The saturated O-module S is free, say of
rank k, and its ordinary rank is 2k. Since O is a PID, S has an
O-linear splitting in L. Using that splitting to restrict F proves that
Z in an O-basis of S still has precisely the image presentation (2).
No new fractional coefficient lattice is inserted here.

In that O-basis let

    M=X-sqrt(2)Y,   theta(sqrt(2))=-sqrt(2).

Then M=theta(M)^t is an integral Hermitian matrix over the REAL quadratic
field, with its nontrivial field involution. It is nonsingular on S, so
det M is a nonzero rational integer. Diagonalizing T by the coordinate
map (a,b) -> (a+sqrt(2)b,a-sqrt(2)b), write the restricted ordinary
metric as diag(H_+,H_-). Both matrices are positive definite. For its
ordinary Gram Q and the quotient nuclear norm, the exact identities are

    det Q=8^k det(H_+) det(H_-),
    N_G(Z)=2 ||H_+^(1/2) M H_-^(1/2)||_*.

Singular-value AM--GM and the ordinary Hermite inequality therefore give

    N_G(Z) >= (k/sqrt(2)) det(Q)^(1/(2k)) |det M|^(1/k)
           >= [k/(sqrt(2) gamma_(2k))] mu(S).              (6)

Here mu(S) uses the ORIGINAL restricted metric. All supports, intersections,
O-bases and Gram matrices are acquired by exact fixed-degree/integer
linear algebra with polynomial written height.

There is an explicit absolute cutoff. The Blichfeldt bound proved in the
[integral-PSD note](PRIMITIVE_INTEGRAL_PSD_CAPTURE.md) is

    gamma_(2k) <= (2/pi_math) ((k+1)!)^(1/k).

For k>=6, (k+1)! < (pi_math k/(3sqrt(2)))^k. The base is
7!=5040<8 pi_math^6, using pi_math>3. The ratio of successive right
sides is at least (2pi_math/(3sqrt(2)))(k+1)>k+2, by Bernoulli.
Consequently the coefficient in (6) is STRICTLY greater than 3/2 for
every k>=6. Under the strong original band mu(L)>2B/3 and the weak
quotient cap N_G(Z)<=B+1/8, integrality gives B+1/8<3mu(L)/2.
Thus

    k<=5,  dim_Q S<=10.                                    (7)

For k>=3 the same induction with denominator 2sqrt(2), starting at
k=3, gives a coefficient in (6) at least one. For k=2 use the standard
sharp four-dimensional Hermite bound gamma_4=sqrt(2). Hence k>=2
implies mu(S)<=N_G(Z). Exact SVP on its dimension-at-most-ten original
lattice then gives a NONZERO original word through B, since its energy
is integral. This need not be the specified primitive class. That class
does occur in S modulo pi L when delta(Z)=a, and its affine intersection
is acquired and optimized at the same fixed-dimensional cost, but the
bound on mu(S) alone does not bound that affine-class minimum.

## 4. The remaining primitive rank-one case

When k=1, choose an O-basis vector v of S. The scalar coefficient M is
an integer ell!=0, so

    Z=ell P(vv^t).

The nonzero affine residue forces ell odd; equation (3) then gives
[v]=delta(Z). Equation (5), with the factor |ell| removed, gives

    min_j q(epsilon^j v) <= sqrt(2) N_G(Z)/|ell|.           (8)

If |ell|>=3, this gives a same-residue original word through B under
the stated cap, and exact two-dimensional affine CVP acquires it.
Thus only ell=+1 or -1 can yield a low-nuclear quotient point whose
original support has no through-B word. Its ordinary support is still
two-dimensional and its precise original affine minimum is polynomially
acquired, but it may lie between the quotient nuclear bound and its
sqrt(2) enlargement. Section 5 gives an actual positive same-class
example of this failure. No hit-mass argument discards this case.

The proposed quotient therefore has an explicit actual integral image,
an exact inherited primitive residue, bounded candidate height and a
constant-dimensional readout for every point under the strong cap.
The height bound follows directly from
|Z_ij|<=(B+1/8)sqrt((G^(-1))_ii (G^(-1))_jj), as in the existing
nuclear note; the fixed denominator four is already in (2).
It does NOT yet give an integer-point proposal algorithm, nor prove
that every admitted quotient point passes the original cap. Uniform
acquisition must retain common-source compatibility and either hit a
passing support or exclude the primitive rank-one false-cap cases.
The [supplied-matrix fixed-field repair](MIXED_TAG_FIXED_FIELD_REPAIR.md)
is a separate exact operation.

## 5. Every exact quotient minimizer can miss the original cap

This control uses n=4, R=Z[zeta_8], s=sqrt(2), and the free original
module L=R^2. Put zeta=zeta_8 and

    C=1-zeta+zeta^2+zeta^3,
    H=[[17,8C],[8bar(C),9+4Cbar(C)]].

The form is linear in its first variable. It is integral and positive,
as witnessed by its exact ordinary completed-square expression

    q(a,b)=q_0(4a+2bar(C)b)+q_0(a)+9q_0(b).                (9)

Here q_0 is the squared integral power-basis coefficient norm. If b=0,
the minimum is seventeen, attained precisely by signed first-axis
monomials. If q_0(b)>=2, (9) is at least eighteen. If q_0(b)=1,
multiplication of bar(C) by that signed monomial has four odd
power-basis coefficients. Every coefficient of 4a+2bar(C)b is then
congruent to two modulo four, so its q_0 is at least sixteen; the
total energy is at least twenty-five. Thus the complete NONZERO
original ball through B=17 consists of the signed first-axis monomials,
and mu(L)=17.

For a nonzero word of pi L, both coordinates have even coefficient
sum. If b is nonzero then q_0(b)>=2, giving q>=18. If b=0 then
q_0(a)>=2, giving q>=34. Therefore mu(pi L)>=18>B.
The requested primitive class a_0=(1,0) is positive through B, and
mu(L)>2B/3. All parts of the strengthened promise hold.

Now take v=(1,b_0), where b_0=-zeta^2-zeta^3. Direct multiplication
gives bar(C)b_0=-2, b_0 bar(b_0)=2+s, and Cbar(C)=4-2s. Hence

    H(v,v)=19+9s,  q(v)=19,
    N_G(P(vv^t))=sqrt(19^2-2*9^2)=sqrt(199)<17.            (10)

The vector v has class a_0 because b_0 has even coefficient sum.
Its first coordinate is one, so its saturated O-line is O v.
Thus Z_0=P(vv^t) is an actual ell=1 point in the requested quotient
slice. It is the image of a genuine original word, although that word
lies above the cap.

Consider now an EXACT minimum Z_* of N_G over the entire affine
quotient slice delta(Z)=a_0 in the image (2). Such a minimum exists:
the image is a rational lattice of fixed denominator four, a_0 is
nonzero, and a bounded nuclear ball contains finitely many points.
The supplied Z_0 proves

    0<N_G(Z_*)<=sqrt(199)<17.                              (11)

This already forces the saturated support of EVERY minimizer to have
O-rank one. Indeed k>=2 would give N_G(Z_*)>=mu(S)>=mu(L)=17 by
Section 3. Write Z_*=ell P(ww^t) with an O-basis w of that support.
The residue is nonzero, so ell is odd and [w]=a_0. Equation (8) and
mu(L)=17 show that |ell|>=3 would imply
N_G(Z_*)>=17|ell|/sqrt(2)>17. Thus ell=+1 or -1.

If the full K-line K w contained ANY nonzero original word through
seventeen, that word would be a first-axis monomial. Hence K w would
be the first axis and w=(z,0) for some nonzero z in R. But then

    N_G(Z_*)=17sqrt(N_(K/Q)(z))>=17,

since the field norm of a nonzero algebraic integer in this CM field
is a positive integer. This contradicts (11). Therefore EVERY exact
quotient minimizer has a full K-line missing the original cap. Here
E=Q(zeta_8)=K, so enlarging the ordinary support to the entire
fixed-field line still does not recover an original minimum.

The ORIGINAL orthogonal complement of that K-line also misses the
cap, for every minimizer. If it contained a NONZERO cap-seventeen word, it
would contain a first-axis monomial, so w=(a,b) would satisfy

    H(w,e_1)=17a+8bar(C)b=0.

Reduction modulo pi forces a=0 there, because 17 is odd and 8 lies
in pi R. But [w]=a_0=(1,0), a contradiction. Thus neither
L intersect K w nor L intersect (K w)^perp contains a nonzero
original word through the cap. This is a statement about the two
original intersections, not about the orthogonal projected image,
its fractional metric, or a subsequently acquired gluing operation.

There is also no integral positive-semidefinite lift at the original
trace cap that preserves a selected optimal quotient. If F>=0 were
symmetric integral with P(F)=Z_* and Tr(GF)<=17, the published
[integral-PSD capture theorem](PRIMITIVE_INTEGRAL_PSD_CAPTURE.md),
applied with mu(L)=17, would force
F=xx^t for a nonzero original word through seventeen. All such words
are first-axis monomials, and their quotient nuclear norm is seventeen,
contradicting (11). This rules out every integral diagonal/kernel
correction that keeps Z_* fixed and seeks that PSD trace cap.

No exact value of the quotient minimum has been computed or assumed.
The control refutes automatic original-minimum capture by EXACT
quotient minimization, even in the requested positive primitive class.
It does not prove an acquisition lower bound, or rule out constraints
used before choosing a quotient, changing the quotient, or a useful
proposal mechanism. The original input itself is explicitly easy.

Prior inputs are the [ordinary nuclear capture theorem](PRIMITIVE_NUCLEAR_NORM_CAPTURE.md),
the [integral-PSD capture theorem](PRIMITIVE_INTEGRAL_PSD_CAPTURE.md), and
the [full mixed-tag readout and averaging identity](MIXED_GALOIS_FULL_TAG_READOUT.md).
The averaging and ordinary Hermite bounds are credited to those existing
proofs. The new statements concern the exact quotient image, parity,
small original support and the scope of exact quotient minimization.
No quotient-point supplier or unrestricted minimum algorithm is acquired.

The companion [Gaussian affine PSD projection](GAUSSIAN_AFFINE_PSD_CAPTURE.md)
uses the same number of integer image coordinates while preserving
original trace energy. Under the original primitive promise, its exact
affine PSD slice captures genuine word covariances and admits polynomial
original readout. This changes the projection rather than lifting a
selected cross-parity point; an integral point of the Gaussian slice
still has to be acquired.
