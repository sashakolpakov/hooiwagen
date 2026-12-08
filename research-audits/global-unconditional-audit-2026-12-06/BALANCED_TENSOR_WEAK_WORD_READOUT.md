# Ordinary tensor readout and the balanced-tensor loss

This note checks a proposed approximation-amplification step: obtain a
short vector in a balanced tensor power over a dyadic cyclotomic ring,
then recover a weak original vector from its factor supports. Small
tensor norm and even rank one over the field do not suffice. The
failure below occurs on a free rank-two source and has a linear gap in
the field degree. It does not apply to an acquired tensor known to be
a power or moment of one original lattice word.

The root, proof auditor, Socratic peer, and as-of results auditor have
completed full saved-text reviews of all sections through (32), with no
remaining mathematical correction. These include the all-SIVP-row and
useful projective-line refusals, the local power-integrality and
holomorphic Gram lemmas, and the positive supplied-relation decoder.
Only mathematical reasoning and source reading were used; no
mathematical program, experiment, or historical verifier was run.
This cycle's mathematical text is now frozen.

## Low-energy ordinary integral tensors have a priced support readout

Let A,B be positive integral ordinary lattices and let nonzero
T belong to A tensor_Z B, with q_tensor(T)<=E. Let rho be its rational
matrix rank. Saturate its two rational supports in A,B, obtaining
rank-rho integral lattices S,U. Integral splittings show that
T belongs to S tensor_Z U. In their integral bases its coefficient
matrix C is nonsingular and integral. Singular-value AM--GM gives

    q_tensor(T)>=rho (det G_S det G_U det(C)^2)^(1/rho).

Every determinant on the right is a positive integer. Consequently

    rho<=E,
    det G_S, det G_U <= (E/rho)^rho,
    mu(S), mu(U) <= rho (E/rho)=E.                        (A)

Rational support computation, saturation and integer normal forms
acquire both supports in polynomial written-bit cost. Exact SVP in
dimension at most floor(E), using LLL and bounded enumeration, then
returns original vectors in BOTH supports of energy at most E at
cost 2^{O(E^2)} poly(written bits). Thus polylogarithmic numerical E
gives a quasipolynomial readout. The operation can be iterated on
explicit higher ordinary tensor products; it preserves the energy
cap E, not its kth root. Explicit tensor dimensions and input lengths
must still be charged.

This is the elementary integral determinant/Hermite argument, rather
than a new tensor-purity theorem. It does not acquire a low-energy
tensor. The stronger special pure-shell operations used in
[guarded tensor SVP](../../UNIMODULAR_GUARDED_SQRT_SVP.md) have their
own hypotheses.

## A free rank-two source with a norm-one balanced tensor

Let K=Q(zeta_(2n)), with n dyadic, R=O_K, and

    q_0(x)=Tr_(K/Q)(x conjugate(x))/n.

Use the existing ideal-class minimum theorem: for all sufficiently
large dyadic n there are polynomial-bit fractional ideals I with

    I conjugate(I)=R,       mu(I,q_0)>=c n,                 (1)

for an absolute c>0. Conjugation is an isometry, so the same lower
bound holds for conjugate(I). This invokes an existing source-class
theorem, not a new construction or an efficient sampler for a
specified difficult class. [Ideal-class minimum theorem](../../IDEAL_CLASS_MINIMUM.md)
also gives mu(I)<=n and polynomial-height presentations; the stronger
[local-data gap](../../THETA_LOCAL_DATA_GAP.md) supplies such inputs
while preserving additional local comparisons.

Put

    L=I direct-sum conjugate(I),
    q_L(x,y)=q_0(x)+q_0(y).                                (2)

This is an integral unimodular marked lattice of ring rank two. Indeed
the Hermitian values on each lane lie in I conjugate(I)=R, and the
normalized-trace dual of I is conjugate(I)^(-1)=I. As an R-module L
is free: its Steinitz determinant is I conjugate(I)=R, and the standard
Dedekind-module identity gives I direct-sum conjugate(I) isomorphic
to R^2. Freeness here does not claim a short orthogonal R-basis.

The ordinary minimum is

    mu(L)=mu(I)>=c n.                                      (3)

Give L tensor_R L its inherited embeddingwise Hermitian tensor metric,
followed by normalized trace. Its four orthogonal summands are

    I^2,       I conjugate(I),
    conjugate(I) I,       conjugate(I)^2.                   (4)

For invertible ideals the multiplication map I tensor_R conjugate(I)
to I conjugate(I)=R is an isomorphism. It is an isometry for this
tensor metric: at every embedding the unary metric weights are one,
and products of scalar coordinates have their usual absolute-square
norm. Consequently the element corresponding to 1 in either mixed
summand is an actual integral tensor T with

    q_tensor(T)=1.                                        (5)

Given written ideal bases, T itself has polynomial-bit acquisition:
their pairwise products generate I conjugate(I)=R as an additive
module. Integer normal forms express 1 as an integer combination of
these products; take the same combination of elementary tensors.
This does not require finding a generator of I.

Over K this T has tensor rank one. Its left and right saturated
factor-support lattices are precisely the corresponding copies
of I and conjugate(I). Both have minimum at least c n. Thus even a
supplied norm-one, field-rank-one balanced tensor need not yield any
o(n)-energy word in its original factor supports. In this example no
such original word exists anywhere in L.

The distinction is arithmetic. The inverse image of 1 under ideal
multiplication is an integral tensor, expressible as a finite sum of
products. It need not be a single a tensor b with a in I and b in
conjugate(I). Such a factorization of this T would give ab=1, forcing
(a)=I and (b)=conjugate(I): the two integral cofactor ideals have
product R. A nonprincipal I therefore excludes it. In particular,
field purity cannot replace factorization by original integral vectors.

## The determinant estimate and its genuine dimension loss

Let M,N be projective R-lattices with positive invariant metrics, and
let nonzero T belong to M tensor_R N. Suppose its matrix rank over K
is rho. Let S and U be its saturated left and right support lattices,
each of ring rank rho, with inherited metrics. Define

    Delta(S)=(det G_S)^(1/(n rho)),
    Delta(U)=(det G_U)^(1/(n rho)),                         (6)

where G_S,G_U are ordinary rational Gram matrices in integral bases.
These are squared covolume scales, not covolumes or length scales.
Then

    q_tensor(T)>=rho Delta(S) Delta(U).                    (7)

To prove this without assuming either support is free, choose
pseudobases with determinant ideals a,b and field Hermitian matrices
A,B. Saturation over a Dedekind domain gives module retractions onto
S,U; applying both to T shows T belongs to S tensor_R U. If C is its
nonsingular rho-by-rho coefficient matrix, then

    (det C)(a b)^(-1) is an integral ideal.

At each complex embedding, singular-value AM--GM bounds the tensor
norm from below by

    rho (det A det B |det C|^2)^(1/rho).

AM--GM over embeddings, together with the integral cofactor norm
being at least one, proves (7). The determinant formula used here is

    det G_S=|Norm_(K/Q)(det A)| Norm(a)^2,

and likewise for U. There is no extra discriminant factor: normalized
trace in the dyadic power basis has determinant of absolute value one.

Writing gamma_d for the ordinary Hermite constant, one obtains

    min(mu(S),mu(U))
       <=gamma_(n rho) sqrt(q_tensor(T)/rho)
       <=n sqrt(rho q_tensor(T)).                         (8)

The last inequality uses the elementary bound gamma_d<=d. This is a
minimum-existence bound, not a newly priced exact support-SVP routine.
In (1)--(5), rho=1, Delta(S)=Delta(U)=1 and q_tensor(T)=1, while both
support minima have order n. Thus the linear n loss in this general
route cannot be replaced uniformly by o(n).

## The canonical ordinary lift charges exactly the field degree

There is a positive bridge from a balanced tensor to an ordinary one.
For integral marked lattices M,N over R define

    j(x tensor_R y)=sum_(a=0)^(n-1)
                      J_M^a x tensor_Z J_N^(-a) y.        (B)

Moving one J from the first factor to the second just reindexes this
sum. The wrap signs cancel because both nth powers are -I. Thus j is
well defined and integral. If pi is the natural balanced quotient,

    pi j(T)=n T,       q_Z(j(T))=n q_R(T).                 (C)

For the norm identity, expand the two ordinary trace pairings. The
sum over powers of J selects matching field embeddings by finite
Fourier orthogonality; the two normalized traces contribute 1/n^2,
and the double orbit sum leaves n times the normalized trace of the
product Hermitian pairing. Bilinearity gives (C) for every tensor,
not only elementary ones. Distinct embeddings have ratio a nontrivial
nth root of unity in the orbit sums.

An additive preimage of a written balanced T is obtained by integer
normal form; applying (B) is polynomial in n and the written tensor
data. Applying (A) to j(T) of energy n q_R(T) gives original factor
words at that cap. The displayed exact support-search bound becomes
2^{O(n^2 q_R(T)^2)} poly(written bits), which is not a quasipolynomial
guarantee even for constant balanced energy. For the tensor (5),
j(T) has ordinary rank n and energy n, while the original factor
minima have order n. Thus the bridge's linear energy loss is real;
the minimum-existence inequality (8) does not remove its search cost.

## Relation to a constant-profile-six source

If desired, add one orthogonal lane with a known norm-six profile:

    L_6=(R,6q_0) orthogonal-sum (I,q_0)
                       orthogonal-sum (conjugate(I),q_0). (9)

For sufficiently large n, L_6 is a free integral marked rank-three
input of minimum six, attained in the first lane with constant
Hermitian value six. The tensor in (5) still exists, and its factor
supports still miss every original word of energy o(n).

This qualification matters: (9) is an easy orthogonally decomposable
input. The established decomposition procedure exposes the useful
lane. It is not an indecomposable norm-six benchmark counterexample
and does not refute a tensor method that first decomposes, selects a
different tensor, or otherwise uses the original Gram. It only shows
why an arbitrary admissible short tensor cannot be assumed to carry
the desired original minimum merely because a constant-profile
minimum also exists.

## Prior mechanisms and the constructive requirement

The class cancellation itself is familiar. The section “The tensor on
canonical high-minimum ideals” in
[near-determinant dual frames](../dyadic-single-row/NEAR_DETERMINANT_DUAL_FRAMES.md)
already identifies the integral identity tensor on a unitary ideal;
recovering it only returns its original metric. The
[Hermitian covariance audit](../dyadic-single-row/HERMITIAN_COVARIANCE_AUDIT.md)
already distinguishes a field line, local integral factors and an
actual global lattice-word factor, and records a sharp order-n
relaxation gap. The
[binary Gaussian tensor theorem](GAUSSIAN_BINARY_MINIMUM_MULTIPLICATIVITY.md)
has a genuine minimum-and-readout identity over Z[i], followed by a
quartic counterexample to extending multiplicativity to arbitrary
cyclotomic metrics. This note isolates the particular free-rank-two
factor-support test for approximation amplification; it is not a new
ideal-class theorem or a general tensor lower bound.

A positive tensor route must retain or acquire additional information
that survives this cancellation. One sufficient form is consistency
with a power or moment of the SAME original word, together with the
actual original integral module. For a supplied real-field symmetric
rank-one square moment, taking its field square root and testing
original membership is already priced in the covariance audit. The
[original-frame power readout](ORIGINAL_FRAME_POWER_READOUT.md) likewise
prices represented common-pivot power data and exact physical tests.
Those operations can reject a false lift; they do not require treating
every short element of a tensor lattice as a genuine word feature.

For an actual power T=f tensor ... tensor f of degree k, the desired
energy extraction is valid. If h_sigma is the original squared
Hermitian length of f at an embedding, then

    q_tensor(T)=average_sigma h_sigma^k >= q_L(f)^k.        (10)

Thus a verified original-word power with tensor energy at most
(11 n r_k)^2 6^k gives q_L(f)<=6(11 n r_k)^(2/k).
For k of order log log n and r_k<=c_0^k for any fixed c_0 this bound
is n^(o(1)); the binary tensor benchmark has c_0=2.
The constant-profile-six source gives a tensor upper bound 6^k, but
does not ensure that a short-vector routine returns a power of an
original word. Equation (10) states precisely the consistency
condition under which the proposed amplification would work.

For an explicitly written tensor the consistency test is constructive.
In a fixed K-coordinate chart, try each nonzero diagonal entry
D=T_(j,...,j), factor X^k-D over K, and for each field root t set
f_i=T_(j,...,j,i)/t^(k-1). Verify the full tensor equality T=f^(tensor k)
and original lattice membership and energy. Every nonzero actual
power has such a diagonal pivot. If all diagonal entries vanish,
a nonzero T is not a pure power. The numerical degree k and the
explicit tensor's written size are charged; field factorization and
all these tests have polynomial cost in them and the written input.
This does not promise equally cheap verification of an arbitrary
unexpanded circuit encoding.

The unresolved acquisition step in the proposed amplification is to
obtain such compatible information at the promised cost. Nothing here
rules out input-dependent tensor corrections, same-word sparse
tensor banks, implicit contractions, or a different original-word
decoder. Large tensor support by itself is not the issue proved here.

## Fixed-cap profile normalization with invariant tensor powers

The following gives a stronger, fully priced target for power capture.
Fix a positive integer B and the original ring rank r. Supply a totally
positive Hermitian profile h in R intersect K^+ with average(h)<=B.
Keep the actual original module L and its Hermitian form H. Define

    Gamma_k=(L tensor_R ... tensor_R L)^(S_k),
    M_k=rank_R Gamma_k=binomial(r+k-1,k),                  (11)

using the invariant submodule with its inherited tensor metric, now
normalized by h^k. This is NOT a symmetric quotient with a Bombieri
metric. The integral orbit-sum convention already appears over Z in
[the tensor certificate route](../../TENSOR_CERTIFICATE_ROUTE.md).
Here the tensor is balanced over R, and profile normalization changes
the objective to a high moment of the embeddingwise profile ratio.

In a K-basis e_1,...,e_r, let E_alpha be the sum of all distinct
ordered tensors with multiplicities alpha, |alpha|=k. If H_ij is the
Hermitian matrix in that chart, its field Gram is

    <E_alpha,E_beta>_(k,h)
      = h^(-k) (k!/alpha!)
        [z^beta] product_i (sum_j H_ij z_j)^(alpha_i).     (12)

In particular H=I and h=1 give diagonal entries k!/alpha!.
There is no division of the module by these multinomial coefficients.
Multiplication by the single R-scalar zeta is an integral isometry on
Gamma_k with nth power -I. Acting simultaneously by J on every tensor
leg would instead give the scalar zeta^k and is not the marking used.

Full input-only acquisition does not require a principal module chart.
The D=nr original integer basis vectors generate L over R, giving a
surjection R^D to L. Since L is projective, this surjection has an
R-linear section. Its kth tensor power commutes with permutations;
restriction to invariants proves the surjection

    Gamma_R^k(R^D) -> Gamma_k.                            (13)

No averaging by 1/k! is involved. Enumerating all source multiplicity
orbit sums, evaluating their images and adjoining n scalar rotations
before HNF would acquire the full lattice in D^{O(k)} poly(n,k,beta).
The existing [divided-power supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md)
does better: maintain all layers C_d, 0<=d<=k, initially C_0=R and
C_d=0 for d>0. For each original generator v_i update simultaneously

    C_d(new)=sum_(j=0)^d C_(d-j)(old) gamma_j(v_i),
    E_alpha E_beta=product_i binomial(alpha_i+beta_i,alpha_i)
                                      E_(alpha+beta).

HNF compression retains exact module indices after every update.
These are precisely the images of the source orbit-sum generators
from (13), so the final C_k is Gamma_k. Their total feature dimension
is H_k=binomial(r+k,k); every ordinary module rank is at most n H_k.
The existing acquisition bound is

    poly(D,n,k,H_k,beta),                                (14)

with a fixed polynomial exponent on original written-bit length beta.
Formula (12) uses coefficient-counting dynamic programming in the
small r-variable space, without an r^k ordered expansion. Numerical k
and every generator/output size remain charged. Products have bit
growth polynomial in k and the written input, and integer normal
forms have the same fixed-bit interpretation.

There is an optional sharper arithmetic bank. Let V_k be the R-span
of all ACTUAL powers gamma_k(x), x in L. Applying that same prior
note to Phi(x)=gamma_k(x) gives, whenever k<=2n,

    V_k=S+pi^(k-s_2(k)) Gamma_k,       pi=1-zeta,          (14a)

where s_2(k) counts binary ones and S is the span of the acquired
lower-simplex q-ordering evaluations on a dyadic basis selected from
actual original generators. There are H_k such evaluations. All odd
residue fields have size greater than k in this range, so no odd-prime
correction or factorization is needed. V_k has the same field rank
M_k and inherits the same metric. One may apply the later routine to
V_k instead of Gamma_k; it contains every original power, though its
other elements still need not be powers. Formula (14a) is not used
when k>2n; Gamma_k remains available without that restriction.

The normalized metric H/h is generally RATIONAL even when H is
integral. Clear a positive integer denominator of the acquired Gram
before applying the published marked approximation routine, and undo
that scalar afterwards. This changes neither its approximation ratio
nor the marking. The denominator's bit length is polynomial in k and
the written input; no numerical-denominator enumeration is used.

If an original word f has H(f,f)=h, then f^(tensor k) belongs to
Gamma_k and has normalized tensor energy one. The published
approximation guarantee, on a successful source call, supplies some
nonzero T in Gamma_k with normalized energy at most

    A_k^2,       A_k=11 n M_k.                            (15)

It does not assert that T is an actual original-word power. This is
the additional condition tested next, not a consequence of (15).

Choose the first positive integer k satisfying the exact integer test

    B^k n (11 n binomial(r+k-1,k))^2 < (B+1)^k.           (16)

For fixed B,r this search stops at k=O_(B,r)(log(2n)). Indeed M_k
grows polynomially in k of degree r-1, whereas the right-to-left
exponential ratio is (1+1/B)^k; its logarithm eventually exceeds
3 log n+2(r-1)log(k+r)+O_r(1). Increasing the constant handles all
remaining small n. Thus M_k is polylogarithmic in n. Formula (14),
the published routine at this auxiliary ring rank, and exact output
checks have quasipolynomial dimension cost and a fixed polynomial
exponent on beta. The explicitly parameterized published source cost
is the one used for polylogarithmic ring rank in
[short module-generator acquisition](SHORT_MODULE_GENERATOR_ACQUISITION.md).
No such conclusion is asserted merely by letting the original r or
the numerical cap B grow.

Test a proposed T for an actual power in the E_alpha coordinates.
For each nonzero diagonal entry D=T_(k e_j), factor X^k-D over K.
For each field root t set f_j=t and, for i!=j,

    f_i=T_((k-1)e_j+e_i)/t^(k-1).

Check every coordinate T_alpha=f^alpha, original lattice membership,
and normalized tensor energy at most A_k^2. This uses M_k coordinates,
not an r^k expansion. All field-root candidates and failed tests are
charged. A nonzero actual power has a usable diagonal, so the test
loses no such proposal.

For a passing original word f, positivity at every embedding and
the definition of the tensor metric give

    average_sigma (H(f,f)_sigma/h_sigma)^k <= A_k^2.

Each term is at most n A_k^2. Multiplication by the positive h_sigma
and averaging therefore prove

    q_L(f) <= average(h) (n A_k^2)^(1/k)
           <= B (n A_k^2)^(1/k) < B+1.                  (17)

The original Gram is integral, so q_L(f)<=B. This is a sound original
word through the cap. If the source is already known to have minimum
at least B, it is an exact minimum. In particular B=6 gives the
norm-six readout discussed here.

At fixed numerical B, the existing
[profile catalogue](../../CORRELATION_ROUTE.md) and the
[Hermitian profile cover](../../HERMITIAN_PROFILE_ISOTROPIC_COVER.md)
already supply a polynomial-size list covering the possible positive
profiles through B. Applying this construction to that list preserves
its priced coverage; it adds no new profile-existence theorem.
For each represented profile there is a norm-one pure power in Gamma_k.
The approximation routine may nevertheless return a tensor with no
original-word power root. Such an output, or a failed
source call, is UNRESOLVED, not a certificate that the cap is empty.

The uniform missing condition remains successful power capture, or a
separately proved complete exclusion procedure, at the required total
cost. The acquired lattice, its small auxiliary rank, the metric
normalization and the positive readout do not establish that condition.

## The single approximate-shortest-output rule refuses the six benchmark

Take the existing free, even unimodular rank-two norm-six family whose
ENTIRE minimum shell has constant Hermitian profile six. Its source
and hidden-chart guarantees are proved in
[the norm-six neighbor construction](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md).
The following uses this theorem, without acquiring or executing a
sample of that family. Put

    M=k+1,       N=nM,       A=11N,
    P_k=product_(j=0)^k binomial(k,j),
    a_k=P_k^(1/M)<=2^k.

In any free R-basis of the source, the determinant of the field Gram
in (12) is

    det H_(Gamma,h)=P_k (det H)^(kM/2) h^(-kM).

This follows by diagonalizing the positive binary form: the symmetric
weights have product (det H)^(kM/2), while the orbit-sum basis supplies
P_k. Original unimodularity gives Norm_(K/Q)(det H)=1. Therefore the
ordinary squared covolume scale is exactly

    Delta(Gamma_(k,h))=a_k/GM(h)^k,                       (18)

where GM(h)=Norm_(K/Q)(h)^(1/n). For the optional actual-power span,
the inclusion in (14a) gives

    [Gamma_k:V_k]<=2^((k-s_2(k))M),
    Delta(V_(k,h))<=2^(2k/n) Delta(Gamma_(k,h))            (19)

when k<=2n. The weaker upper exponent k is sufficient below.

Suppose that the rule takes ONE vector satisfying the approximate
shortest-vector guarantee E<=A^2 mu(bank), then applies the power,
membership and E<=A^2 tests from (15)--(17). If it accepted a power
f^(tensor k), (17) would make f an original minimum. On this family
H(f,f)=6, hence

    E=6^k average(h^(-k))>=1,
    GM(h)^k>=6^k/A^2.                                   (20)

The first inequality is Jensen and average(h)<=6. The second is
AM--GM applied to E together with the acceptance bound E<=A^2.
Minkowski's bound mu(bank)<=N Delta(bank), (18)--(20), and the
valid approximation guarantee instead give, for Gamma_k,

    E<=A^4 N 3^(-k)
      <(M/n)(49/108)^k<1.                               (21)

Here (16) at B=6 says n A^2<(7/6)^k. For V_k the same proof gives

    E<(M/n) ((49/108) 2^(2/n))^k<1                       (22)

whenever n>=4 and k<=2n. Indeed the bracket is at most
49 sqrt(2)/108<2/3, and (k+1)(2/3)^k<=4/3 for k>=1.
This contradicts (20). The Gamma_k inequality holds without the
degree restriction; its bracket is smaller still.

Thus EVERY profile h in the fixed-cap catalogue refuses on a valid
approximate-shortest output of this specified rule, including when
the full arithmetic module V_k is used within its stated range.
Repeating the same valid approximation guarantee cannot create a
passing power. An erroneous source output is not a coverage argument;
any accidentally recovered original word is still checked exactly.

This does not invalidate the acquired banks or conditional power
readout. It shows that taking an arbitrary approximately shortest
element of these banks is the wrong capture rule on this benchmark:
the surrounding tensor lattice has determinant scale far below that
of the desired pure powers. The argument (18)--(22) by itself concerns
the first output. The next sections extend this refusal to every
individual row satisfying the published successive-determinant
guarantee. Combinations of those rows, proper subspaces acquired by
other means, exploration of higher tensor shells, changed banks or
metrics, and separately priced same-word contractions remain outside
the refusal. It is not a lower bound for tensor algorithms or for
exact SVP.

## A binomial denominator bound controls every canonical slope

Retain the free integral unimodular binary source, but first use its
unnormalized metric h=1. In an R-basis its Hermitian matrix H and H^{-1}
both have entries in R. Indeed the normalized-trace power basis of R is
self-dual, and the ordinary Gram determinant is Norm(det H)=1. In the
orbit-sum basis, (12) can be written

    G_Gamma=D_k rho_k(H),
    D_k=diag_(0<=j<=k) binomial(k,j),
    rho_k(H) in GL_(k+1)(R).                            (23)

Here rho_k is the integral representation induced on invariant tensors;
its inverse is rho_k(H^{-1}). Transposing the matrix convention does not
change the following denominator conclusion. Put

    c_k=lcm_(0<=j<=k) binomial(k,j).

Then c_k G_Gamma^{-1} has entries in R. Equivalently, c_k times the
ordinary dual metric on Gamma_k^# is integral. Every nonzero sublattice
of that scaled dual consequently has a positive integer Gram
determinant.

The useful bound is exponential in k, rather than factorial:

    c_k divides lcm(1,...,k+1)/(k+1),
    c_k <= 4^k/(k+1).                                  (24)

For the divisibility, fix a prime p and put a=v_p(k+1),
b=floor(log_p(k+1)). In Legendre's formula for the p-valuation of
binomial(k,j), the terms at levels at most a vanish: k has residue
p^s-1 modulo p^s, so adding j and k-j has no carry at that level.
There are at most b-a remaining terms, each zero or one. This is the
p-valuation of lcm(1,...,k+1)/(k+1).
For completeness, L(N)=lcm(1,...,N) satisfies

    L(N) divides binomial(N,floor(N/2)) L(ceil(N/2)).

Any prime power newly appearing between ceil(N/2) and N contributes a
carry to that binomial coefficient, and a prime's lcm exponent increases
by at most one across this interval. Induction gives L(N)<=4^{N-1}:
use binomial(2m,m)<=2^{2m} for even N, and the two equal central
coefficients to obtain binomial(2m+1,m)<=2^{2m} for odd N. This proves
(24), with all scalar bit lengths O(k).

Write nd_max for the largest length-normalized determinant in the
ordinary canonical filtration. The dual of its final orthogonal
quotient is a sublattice of Gamma_k^#. The integral determinant bound
above gives

    nd_max(Gamma_k)^2 <= c_k.                           (25)

The canonical terms and quotients are K-linear because the filtration
is preserved by the single scalar-zeta isometry. Replacing the metric
by h^{-k} multiplies the squared determinant scale of every such
K-linear subspace or quotient by GM(h)^{-k}. Thus

    nd_max(Gamma_(k,h))^2 <= c_k/GM(h)^k,
    nd_max(V_(k,h))^2
        <= 2^{2w/n} c_k/GM(h)^k,
    w=k-s_2(k),              k<=2n for V.                (26)

For the second inequality use pi^w Gamma_k subset V_k subset Gamma_k.
The largest canonical slope of an overlattice is no larger than that
of a full sublattice. Multiplication by pi^w changes the squared
determinant scale of each K-linear quotient by Norm(pi)^{2w/n}=2^{2w/n}.
Equivalently, apply the dual determinant argument to
V_k^# subset conjugate(pi)^{-w} Gamma_k^#.
The comparison of a full sublattice and its overlattice is already used
in [exact-grade relative sections](../../EXACT_GRADE_RELATIVE_SECTIONS.md).
The binomial denominator bound is the additional ingredient here.

## All valid SIVP rows refuse, and the cutoff-one prefix is full

The published [Theorem B(b)](../../PUBLISHED_BOUNDARY.md) bounds EVERY
output row T_j by

    q(T_j) <= A^2 nd_j(bank)^2,
    A=11n(k+1).                                        (27)

This is its actual successive-determinant guarantee, not an inference
from the weaker first-minimum approximation statement. Keep k from
(16) at B=6 and the same norm-six family. If a row passed the power,
original membership and E<=A^2 tests, (20) would hold. Equations
(24), (26), (27) would instead give

    E <= A^4 c_k/6^k
       < (49/54)^k/[n^2(k+1)] < 1                       (28)

for Gamma_k. For V_k the right side gains at most
2^{2w/n}<=16 when k<=2n. It remains strictly less than one for
n>=4 and k>=1. This contradicts E>=1. Thus scanning or repeating all
valid B(b) rows does not rescue that capture rule on ANY profile branch.

There is also a direct statement about the canonical cutoff operation.
On the true profile h=6, (24), (26) give, for both banks in their
respective ranges,

    nd_max(bank)^2
       <= (2 sqrt(2)/3)^k/(k+1) < 1,        n>=4.       (29)

The canonical prefix through squared energy one is therefore the
ENTIRE bank. Dually, the least squared canonical slope of bank^# is
greater than one. Since its first minimum is at least that slope,
there is no nonzero dual vector of ordinary squared norm below one
to furnish a strict Cauchy--Schwarz linear gate on the whole unit ball.
This is a statement about that fixed metric and the ordinary dual-norm
gate. It does not exclude other value ideals, nonlinear constraints,
conditioned regions, changed features, or changed metrics.

The inequalities exclude individual source rows and a specified cutoff
prefix. Short rows can have combinations lying on the power variety.
No claim here says that all proper spans of source rows miss the target,
or that the complete canonical filtration has no proper terms below
the cutoff. What fails is the proposed automatic capture from those
row guarantees or from the cutoff at the desired power's energy.

## Projective powers do not rescue individual rows on this benchmark

The following strengthens the row statement by dropping the demand that
the row itself have a kth root. In the explicit graph presentation of
the [six benchmark](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md#construction-and-shortest-shell),

    L_6={(x,y) in R^2: y=f x mod 6R},
    H((x,y),(x,y))=(x bar(x)+y bar(y))/6,
    f bar(f)=-1 mod 6R.

Its entire minimum shell is the signed scalar rotations of the two
words v_1=(6,0), v_2=(0,6). Since f is a unit modulo 6, the saturated
intersection with either coordinate K-line is precisely R v_i. The
quotient by this rank-one summand is torsion-free over the Dedekind
ring R, hence projective; the inclusion splits. Invariant tensors of
that split module therefore give

    Gamma_k L_6 intersect K v_i^k = R v_i^k.

The same intersection holds for V_k: it is contained in Gamma_k and
contains the actual power v_i^k. Consequently any tensor row whose
projective power line could decode a minimum has the form

    T=lambda v_i^k,          lambda in R, lambda!=0.

AM--GM and the nonzero integral norm of lambda imply

    E=6^k average(|lambda|^2 h^{-k})
      >= 6^k GM(|lambda|^2)/GM(h)^k
      >= 6^k/GM(h)^k.                                  (30)

But (26)--(27) bound every valid Gamma output row by
A^2 c_k/GM(h)^k. The profile factor cancels, and (16), (24) give

    A^2 c_k/6^k < (7/9)^k/[n(k+1)] < 1.                (31)

For V_k multiply this ratio by 2^{2w/n}<=16. The chosen k is at least
two, and for n>=4, k>=2 the resulting upper bound is at most

    16 (7/9)^2/[4(2+1)] = 196/243 < 1.

Thus even a relaxed projective-purity test, followed by an exact unary
line decoder, cannot recover a useful minimum line from an individual
valid B(b) row. No normalized-energy acceptance cutoff is needed for
this conclusion. It uses the primitive saturated minimum lines of this
specific benchmark; it is not asserted for every source having minimum
six. Combinations of rows and independently acquired proper subspaces
remain outside its scope.

## Actual field powers are integral; the fixed holomorphic Gram is unique

For any projective R-module L and k>=1, if a vector x in K tensor_R L
satisfies x^k in Gamma_R^k L, then x already belongs to L. Localize at
each prime of R and choose a free basis of L there. Every diagonal
tensor coordinate is x_i^k; its integral valuation forces each x_i to
be integral. Intersecting these local modules proves the assertion.
This does not turn an arbitrary field-rank-one tensor lambda x^k into
an actual K-rational power. Root existence and exact equality still
have to be tested, and explicit original-coordinate verification
remains part of the processor.

There is also no Gram-choice freedom on the SAME holomorphic bank if
the single-zeta marking and the whole power diagonal are preserved.
Every real quadratic form invariant under that marking is an
embeddingwise Hermitian form Q_sigma on the holomorphic coordinates
(z^alpha)_(|alpha|=k). Suppose its value on every original word power
equals average(H(z,z)^k/h^k). Equality on the full original integer
lattice is a real-polynomial identity. In the real Minkowski space,
the variables z_sigma in C^r at distinct conjugate pairs are independent.
Within each pair the monomials z^alpha conjugate(z)^beta are linearly
independent. They uniquely determine every coefficient of Q_sigma.
The only such Gram is therefore the inherited one in (12).

This remains true when k>=n: the marking is the single scalar zeta,
not diagonal multiplication by zeta^k on all legs. Real or mixed
holomorphic/antiholomorphic feature banks, changes of the diagonal
objective, and identities required only on a conditioned subset are
not covered. The separate
[spherical MAXDET audit](SPHERICAL_MAXDET_GRAM_CORRECTION.md)
examines one larger real-feature correction family.

## A supplied binary relation has a polynomial profile-six readout

Here is the positive endpoint that a different acquisition rule can
target. Supply a nonzero homogeneous P in K[X,Y] of degree d whose
zero set contains some original word of constant Hermitian profile
six. Factoring P over K gives at most d projective K-lines, including
the possible coordinate-axis roots. A proper K-linear subspace of
Gamma_k containing a target power supplies such a polynomial with
d=k by taking any nonzero annihilator. It is not necessary to acquire
a pure tensor row first.

For each line, compute its saturated intersection with the original
lattice and write it as a fractional ideal I with metric
q(x)=average(alpha x bar(x)), alpha totally positive. Original marked
integrality implies that A_0=alpha I bar(I) is an integral R-ideal.
The known [unary allocation procedure](UNARY_PROFILE_ALLOCATION_BOUND.md)
specializes to

    T=(6) A_0^{-1},
    J integral,          J bar(J)=T.                   (32)

Reject if T is not integral. Otherwise it divides (6), because A_0
is integral. The unique dyadic prime is fixed by conjugation, so its
exponent in J is forced to be half its exponent in T; an odd exponent
rejects. For dyadic n>=4, 3 has exactly two conjugate primes in R,
each of residue degree n/2: the order of 3 modulo 2n is n/2 and its
cyclic subgroup omits -1. Each has exponent at most one in T. There
are therefore at most TWO allocations J in (32).

For each allocation set B_0=JI and w=6/alpha. They satisfy

    B_0 bar(B_0)=Rw,          w totally positive.

[Lenstra--Silverberg, Theorem 1.3, PDF page 2](https://arxiv.org/pdf/1706.07373)
is a deterministic polynomial-time algorithm for this precise
norm-compatible prescribed-generator problem: it decides and, when
possible, constructs v with B_0=Rv and v bar(v)=w. Such v belongs to
I, because J is integral, and has original Hermitian profile six.
Every profile-six word determines one of these allocations and thus
is covered by a successful realization branch. One representative is
enough to return a word; this statement does not require enumerating
all generators.

All field factorizations, line saturations, ideal operations and
realization calls have polynomial cost in n, d, the original written
input, and the supplied polynomial's written size, with a fixed bit
exponent. The only residue factors needed are those over the fixed
rational primes 2 and 3, obtainable in deterministic polynomial time;
no general integer-factorization oracle is hidden here. This is a
composition of the existing allocation method with binary relation
readout, not a new prescribed-generator theorem.

For d=polylog(n) and a quasipolynomially acquired relation of controlled
written size, its readout is affordable. The outstanding condition is
an input-derived relation or proper subspace covering a minimum, with
its full acquisition cost charged. The all-row refusal does not
prevent such a relation from coming from combinations, sparse
same-word tensors, another metric or a correctly priced contraction.
