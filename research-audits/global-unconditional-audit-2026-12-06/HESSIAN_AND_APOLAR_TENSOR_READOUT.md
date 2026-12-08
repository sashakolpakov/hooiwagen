# Hessian and apolar readout of acquired binary tensors

A binary tensor row can contain useful original directions without being
a power and without having those directions as its linear factors.
Classical Hessian and apolar constructions give two exact, input-derived
ways to extract such directions. They use the coefficients of the actual
acquired row, rather than a universal equation of the Veronese variety.

There is an all-valid-output guarantee on a hidden orthogonal binary
cube: at a specified logarithmic tensor degree, the first approximately
shortest row always yields a hidden axis through its minimal apolar
generator. This is a constructive repair of arbitrary row mixtures on
an already solvable family. It does not establish coverage on arbitrary
free unimodular norm-six inputs. Their arithmetic coefficient
denominators invalidate the support estimate used in this proof.

The Socratic peer, proof auditor and as-of auditor independently checked
the apolar derivation before this note was saved. The author, root,
proof auditor and as-of auditor have completed full saved-text reviews
of all sections, including the elementary gcd proof, graph/Hankel
additions and mixed-bank composition in Section 7: PASS, with no
outstanding corrections. This is analytic work only; no mathematical
program, source routine, experiment or historical replay was executed.

## 1. Tensor coordinates and polynomial conventions

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, and let V have dimension two
over K. Fix any written K-basis e_1,e_2. Write E_j, 0<=j<=k, for the
sum of distinct ordinary tensors with j copies of e_2 and k-j copies
of e_1. In the invariant tensor space a row has the form

    T = sum_(j=0)^k a_j E_j.

Use its polynomial on the dual space

    F_T(X,Y) = sum_(j=0)^k binomial(k,j) a_j X^(k-j)Y^j.       (1)

The binomial factors in (1) are essential. In particular, for
v=u e_1+v_2 e_2,

    F_(v^k)(X,Y) = (uX+v_2Y)^k.

If e_1,e_2 are orthonormal, the inherited Hermitian Gram in the E_j
basis is diagonal with entries binomial(k,j). This is the invariant
orbit-sum lattice, not the rational symmetric quotient with reciprocal
binomial weights. The original lattice and its tensor module are
acquired by the existing
[divided-power construction](BALANCED_TENSOR_WEAK_WORD_READOUT.md).

A change of field basis changes F_T by an invertible linear substitution.
All directions below are transported back to the written original
space. A linear factor alpha X+beta Y of a polynomial on V* has
coefficient direction K(alpha e_1+beta e_2) in V. This must not be
confused with the kernel direction of an apolar differential factor,
which is defined in Section 3.

## 2. A Hessian recovers two power directions from their mixture

For k>=3 compute the ordinary binary Hessian

    Hess(F) = F_XX F_YY - F_XY^2.                            (2)

Suppose an actual row satisfies

    T = lambda u^k + mu v^k,

where u,v are K-independent and lambda mu!=0. Put
ell_u=u_1 X+u_2 Y and ell_v=v_1 X+v_2 Y. Direct differentiation gives

    Hess(F_T)
      = lambda mu k^2(k-1)^2 det[u v]^2
        ell_u^(k-2) ell_v^(k-2).                            (3)

Thus the nonzero Hessian has exactly the two distinct K-linear factors
ell_u and ell_v. Their coefficient directions recover Ku and Kv.
Neither the decomposition nor the two directions need be supplied.
Under a basis change the Hessian changes by the corresponding variable
substitution and a nonzero determinant-square factor, so this recovery
works in an arbitrary written field chart.

On any other row, simply compute (2), skip a zero Hessian, and retain
all its K-linear factors. There are at most 2k-4, counted with
multiplicity. Each is a candidate direction, not an assertion of
shortness. A pure-power row can instead be recognized and read by the
existing exact power test. At k=2 the Hessian in (3) is constant, so
the two-direction claim is restricted to k>=3.

Here is a valid short-frame example where this correction matters.
On L=(R^2,6I), use the true profile six, so the tensor metric is the
one from I. In the hidden orbit-sum basis set

    b_0 = E_0+E_k,             b_k = E_0+2E_k,
    b_j = E_j+E_0+E_k          (0<j<k).                      (4)

These rows are an integral basis. The two endpoint rows have squared
norms 2 and 5, and each interior row has squared norm
binomial(k,j)+2 <= 3 binomial(k,j). Order the endpoint rows first and
the others by their binomial weights; their scalar rotations satisfy
the published successive-short-vector bound, since its length factor
exceeds sqrt(5) in ordinary dimension n(k+1)>=8. Every polynomial
F_(b_j) has both endpoint coefficients nonzero. Consequently none is
divisible by X or Y, although those coefficient directions are exactly
the original minimum directions. Factoring the unchanged rows misses
both; the Hessian of b_0 recovers both by (3).

This is an allowed-output example, not a claim about the distribution
of the published source. It complements the
[cyclic full-support example](SPARSE_SIVP_FRAME_COVERAGE_LIMIT.md),
whose geometric-series combination also repairs an unchanged-frame
failure.

## 3. Minimal apolar generators retain repeated-node information

Let D=K[xi,eta] act by xi=partial_X and eta=partial_Y, and put

    Ann(F) = {g in D : g(partial_X,partial_Y)F=0}.

For g=sum_(j=0)^d c_j xi^(d-j)eta^j, equation (1) gives

    g(partial)F_T
      = k!/(k-d)! sum_(i=0)^(k-d) binomial(k-d,i)
          (sum_(j=0)^d c_j a_(i+j)) X^(k-d-i)Y^i.            (5)

Therefore Ann(F)_d is the kernel of the written Hankel, or
catalecticant, matrix (a_(i+j)) with 0<=i<=k-d and 0<=j<=d.
It is acquired by exact field linear algebra.

For a nonzero characteristic-zero binary form of degree k, its apolar
ideal is a complete intersection

    Ann(F)=(g_1,g_2),       deg(g_1)+deg(g_2)=k+2.

This is the classical binary apolar description underlying Sylvester's
algorithm. In particular, if the first nonzero degree is d and
2d<=k+1, its kernel is one-dimensional, generated by g_1. For every
degree b<k+2-d, all annihilators in that degree are multiples of g_1.
One finds d by successive catalecticant kernels, without guessing a
recurrence or its nodes. [Sylvester's algorithm and field of
definition](https://reznick.web.illinois.edu/hdfv3.pdf) ·
[Binary apolar generators and algorithms](https://agates.mimuw.edu.pl/images/notes_and_reports/Oneto_Tensor_Decompositions_and_classical_algebraic_geometry.pdf)

The particular uniqueness and divisibility assertion has a short
elementary proof. Let g be a minimum-degree nonzero annihilator of
degree d, and Q any annihilator of degree b with d+b<=k+1. Put
a=gcd(g,Q), of degree c. If c<d, then F'=a(partial)F is nonzero by
minimality. The coprime operators u=g/a and v=Q/a annihilate F'.
Writing p=deg u and q=deg v, their multiples span all binary
operators of degree p+q-1: the spaces u D_(q-1) and v D_(p-1)
have dimensions q and p, with zero intersection by coprimality.
Their sum therefore has the full dimension p+q. But

    p+q-1=d+b-2c-1 <= k-c=deg F'.

All derivatives of that order cannot vanish on a nonzero
characteristic-zero homogeneous form. This contradiction proves
c=d, hence g divides Q. Taking b=d proves uniqueness up to scalar
when 2d<=k+1. It also proves all the divisibility used in Section 4
without needing the full complete-intersection theorem.

For this rule scan only through floor((k+1)/2); if no nonzero kernel
has appeared, report no apolar candidate from the rule. Otherwise
factor its unique minimal generator over K. A factor alpha xi+beta eta
defines the candidate primal direction

    ker(alpha,beta) = K(beta e_1-alpha e_2).                 (6)

This is the kernel of a differential covector, not its coefficient
direction. Indeed g(partial)ell_v^k is a nonzero scalar times
g(v_1,v_2)ell_v^(k-d). Equations (3) and (6) are different direction
conventions and are used accordingly.

Repeated factors must not be discarded as failed pure-power tests.
If g_1 splits as a product of distinct linear factors of multiplicities
m_1,...,m_t, its homogeneous differential kernel consists of sums of
the jet spaces

    ell_(v_i)^(k-m_i+1) Sym^(m_i-1)(V),                    (7)

where v_i is obtained from (6). Each summand has dimension m_i and
is killed by the corresponding repeated differential factor; the
sum is direct when k>=sum m_i-1, by homogeneous Hermite interpolation.
Its total dimension is sum m_i, equal to the kernel dimension of
the nonzero degree-sum(m_i) differential operator. This proves (7).
Thus the factor directions can be recovered even when the tensor has
nontrivial jets and no decomposition into the same number of powers.

On arbitrary rows the procedure may find no low-degree kernel, or a
generator with no K-linear factor. It then supplies no such direction.
It does not construct extension-field factors and silently treat them
as original K-lines. The repository's
[finite Hankel rigidity theorem](../../FINITE_HANKEL_RIGIDITY.md)
already acquires and analyzes recurrences for Galois sequences. Here
the sequence is the actual binomial-normalized binary tensor
coefficient sequence; its integrality and metric are used below.

## 4. Every valid first row repairs a hidden orthogonal cube

Suppose L=R e_1+R e_2 with H(e_i,e_j)=6 delta_ij, in an arbitrary
input presentation. Use the true profile h=6 and the inherited metric
on Gamma_k. The hidden axes are not input data. Set

    ell = ceil(log_2(2n)),       k=16 ell,
    s=k/4-1,                    A=11 n(k+1).                (8)

**Claim.** From every nonzero T in Gamma_k satisfying q(T)<=A^2,
the minimal apolar procedure recovers at least one hidden axis.
In particular it works for every valid approximately shortest first
row returned by the published source on this bank.

In the hidden integral basis the coefficients a_j of T belong to R.
For nonzero a in R, AM--GM applied to its nonzero integer norm gives
average |a|^2>=1. Hence

    q(T)=sum_j binomial(k,j) average |a_j|^2

forces a_j=0 whenever binomial(k,j)>A^2. The minimum of Gamma_k is
exactly one: this lower bound applies to every nonzero row, and the
two endpoint powers attain one. Thus the source guarantee indeed
implies the displayed bound for its first row.

The binomial coefficients are increasing through the middle. Since
k/4 is integral,

    binomial(k,k/4) >= 4^(k/4) = 2^(k/2) >= (2n)^8 > A^2.   (9)

For the last inequality use ell<=n for n>=4, so
A^2<=121 n^2(17n)^2=34969 n^4, whereas
(2n)^8=256 n^8>=65536 n^4. Thus F_T is supported only in
the two end bands 0<=j<=s and k-s<=j<=k.

The differential polynomial

    Q_0=(xi eta)^(s+1),          deg Q_0=2s+2=k/2           (10)

annihilates both bands. Let g_1 be a minimum-degree apolar generator.
Its degree d is at most k/2; the other generator has degree
k+2-d>k/2. Consequently Q_0 is a multiple of g_1. Since g_1 is
nonconstant, it has a linear factor xi or eta, and no other possible
factor. Formula (6) recovers e_2 or e_1 respectively. This proves
the claim, including rows with arbitrarily dense written coordinates
in the input chart.

Saturating the recovered line in L gives the corresponding free
rank-one cube scaled by six. The profile-six line routine below
returns an original minimum. There is no requirement to identify
the source row as a power, to select a proper subset of its basis,
or to enumerate its coefficient guesses. Exact field linear algebra
and factorization acquire the recurrence from the one row itself.

## 5. Why the same coefficient proof does not cover the norm-six graph

Use the free unimodular graph from the
[norm-six construction](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md),
in its physical coefficient coordinates:

    Lambda={(u,v) in R^2 : v=f u mod 6R},
    H((u,v),(u,v))=(u bar(u)+v bar(v))/6,
    f bar(f)=-1 mod 6R.

Its two constant-profile-six axes are g_1=(6,0), g_2=(0,6).
They are orthonormal after dividing H by h=6. However,
Lambda has coefficients in (1/6)R on these axes, not in R.
The coefficients a_j of Gamma_k therefore lie in 6^(-k)R.
In fact each coefficient projection has this full ideal image:
at primes over six the local graph vector (1,f) has both entries
units, and away from six the graph constraint disappears. The same
local witnesses show that the ideal generated by this coefficient
on actual word powers is also 6^(-k)R. This statement concerns each
individual coefficient image, not the simultaneous joint image.

The available one-coordinate lower bound is consequently only

    a_j!=0  =>  average |a_j|^2 >= 6^(-2k).

The analogue of (9) would have to require

    binomial(k,j)>A^2 6^(2k).                              (11)

No binomial coefficient meets (11), since binomial(k,j)<=2^k.
Thus this particular integrality-plus-weight proof forces no missing
middle coefficients, at any positive k. This does not prove that
the actual rows have large apolar rank, that a different covariant
fails, or that joint arithmetic cannot supply useful cancellations.
The simultaneous constraints, rather than their separate coefficient
ideals, would have to do additional work in such an extension.

There is also an exact joint-congruence identity. In the free graph
basis a=(1,f), b=(0,6), let c_j in R be the invariant tensor
coefficients, and let a_i be the coefficients in the minimum-axis
basis used above. Put z_i=6^k a_i. Substitution in (1) gives

    z_i=sum_(j=0)^i binomial(i,j) f^(i-j) 6^j c_j.           (12)

For H_d(z)=(z_(i+j))_(0<=i,j<d), with 2d-2<=k, let P_f have
entries binomial(i,j)f^(i-j) on and below the diagonal (zero above),
and let D_6 have
diagonal entries 1,6,...,6^(d-1). Vandermonde's binomial identity
gives

    H_d(z)=P_f D_6 H_d(c) D_6 P_f^T,
    det H_d(z)=6^(d(d-1)) det H_d(c).                       (13)

Thus a nonzero leading Hankel determinant is divisible by the
displayed power of six in R. Equation (12), including every
coefficient, is an exact module-membership condition in this graph
chart; merely keeping the determinant consequences is weaker.

The cap and these leading determinant divisibilities alone do not
force a determinant to vanish. For a fixed d with 2d-2<=k, take the
relaxed coefficient array

    a_(d-1)=6^(d-1-k),       a_i=0 for i!=d-1.              (14)

Every entry belongs to its correct one-coordinate ideal 6^(-k)R.
Its matrix H_d(z) is anti-diagonal with nonzero entry
6^(d-1), so its determinant is exactly
(-1)^(d(d-1)/2) 6^(d(d-1)). Every other leading Hankel determinant
is zero: a smaller one has zero first row, and a larger one has a
zero row. Nonetheless its normalized tensor energy is

    binomial(k,d-1) 6^(-2(k-d+1)) <= 3^(-k),                (15)

using 2d-2<=k and binomial(k,d-1)<=2^k. This meets the cap A^2.
It is not asserted to belong to Gamma_k: the full coefficient
congruences (12) can reject it. The example only separates the
whole joint image from coefficient ideals plus leading Hankel
divisibility, even when all those determinant conditions are kept.
It is not a counterexample to every use of the acquired graph
module or to apolar optimization with its full arithmetic.

At the even degree in (8), take d=k/2+1. Then F_T is a nonzero
multiple of X^(k/2)Y^(k/2); its apolar ideal is
(xi^(k/2+1),eta^(k/2+1)). The scan through k/2 finds no kernel.
Thus these relaxed tests do not force the particular low-degree
recurrence used above. The omitted joint condition is real: here
c_(k/2)=1 and c_(k/2+1)=-(k/2+1)f/6 in (12), and the latter is
nonintegral at the dyadic prime because k/2+1 is odd and f is a
local unit. This is a rejected relaxed profile, not an actual
short tensor in Gamma_k or a failure of every covariant readout.

For comparison, if a hidden orthogonal frame E is contained in L
with index T_0, its annihilator ideal C satisfies N(C)<=T_0 and
L is contained in C^(-1)E. The same bound for a nonzero degree-k
coefficient becomes T_0^(-2k/n). Asymptotically the end-band proof
with cutoff k/4 can work when

    T_0^(2/n)<exp(H(1/4)),
    H(t)=-t log(t)-(1-t)log(1-t).

This is approximately 1.755, strictly below the already proved
binary range T_0^(2/n)<2 in
[semistable frame splitting](../../SEMISTABLE_FRAME_SPLITTING.md).
No enlarged tractable commensurability range is claimed here.

## 6. Original-line realization and full cost

The covariant computations give literal K-lines in the original
binary space. Every output must be saturated in the original
lattice and tested in its original metric. For a supplied candidate
line write that intersection as Iw, with fractional R-ideal I and
Hermitian weight alpha=H(w,w). Original marked integrality gives
the integral value ideal A_0=alpha I bar(I).

For constant Hermitian profile six, reject unless

    T_0=(6) A_0^(-1)

is integral. Since A_0 is integral, T_0 then divides (6). To realize
a word, enumerate integral J with J bar(J)=T_0. At the unique
dyadic prime the exponent is forced by conjugation. At three there
are exactly two conjugate primes, each of residue degree n/2 and
with exponent at most one in T_0. There are at most two allocations.
For each, the ideal B_0=JI satisfies

    B_0 bar(B_0)=(6/alpha)R.

The deterministic polynomial prescribed-generator algorithm of
[Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)
decides this norm-compatible instance and returns a generator when
one exists. It belongs to I, and its original word has profile six.
This is exactly the existing
[polynomial profile-six line readout](BALANCED_TENSOR_WEAK_WORD_READOUT.md#a-supplied-binary-relation-has-a-polynomial-profile-six-readout).
Only the fixed rational primes two and three need be decomposed.
No general integer-factorization oracle or unary SVP oracle is used.

For an explicit row of degree k, Hessian construction, all
catalecticant kernels, and number-field factorization have cost
polynomial in n,k and the original and row written bit lengths,
with a fixed bit exponent. Factorials and binomial coefficients
have O(k log(k+1)) bits. Field basis changes and the coefficients
of the written row are charged; no hidden axis coordinates are
needed by the algorithms. The Hessian supplies at most 2k-4
candidate lines and the minimal apolar generator at most k+1.
Applying both rules to a written list pays for every row and every
candidate, including rejected candidates and non-splitting factors.

At (8), the invariant module has K-rank k+1=O(log n). Its exact
divided-power acquisition and the published approximate-shortest
source have quasipolynomial cost in n and a fixed polynomial
dependence on original written bits, as already charged in the
balanced tensor audit. The postprocessing is polynomial in the
source's written output. The cube theorem is therefore an
all-valid-first-row quasipolynomial algorithm on that promised
family. Without the promise, retained words are still checked,
but failure of these finite rules is not a negative norm-six
decision.

These are compositions of classical binary Hessian/apolar methods
with acquired tensor rows and the existing line decoder. The
orthogonal cube already has norm-one and frame-recovery algorithms.
The contribution is a concrete, covariant dense-combination
readout and its exact arithmetic boundary, not a new general
binary-form algorithm, a new solved lattice family, or an
unconditional quasipolynomial exact-SVP theorem.

## 7. Mixed banks can expose directions without containing powers

Let U be any written finite-dimensional K-space and acquire a tensor

    W in Sym^ell(V) tensor_K U,

where Sym is the symmetric QUOTIENT and ell>=1 is numerical. Its
flattening U* -> Sym^ell(V) has an explicitly computed image P.
The ordinary coefficient columns are already binary polynomials.
If a column is sum_j b_j X^(ell-j)Y^j, feed a_j=b_j/binomial(ell,j)
to the Hankel matrices in (5). This conversion is necessary when
using a quotient-Sym supplier such as the
[Frobenius binary frame](../../FROBENIUS_BINARY_FRAME.md).
The image and a basis of its columns are obtained by field linear
algebra on the actual acquired tensor; no selected original word is
used to form them.

Suppose P is contained in jet spaces at distinct K-directions v_i,
with positive multiplicities m_i and total multiplicity s satisfying

    P subset sum_i ell_(v_i)^(ell-m_i+1) Sym^(m_i-1)(V),
    s=sum_i m_i <= (ell+1)/2.                              (16)

A site is active if the projection of P onto its jet summand is
nonzero. The decomposition into these summands is unique in this
range, by the interpolation argument for (7). No basis for these
unknown jet spaces is supplied to the algorithm.

For each nonzero acquired basis column F, compute its least-degree
apolar generator g_F as in Section 3. To prove coverage, let l_i be
a nonzero differential covector with kernel Kv_i. Then

    Q_0=product_i l_i^(m_i)

annihilates every column. The least degree d of g_F is at most s,
and d+s<=2s<=ell+1. The elementary gcd lemma therefore gives
g_F dividing Q_0. In particular its factors split over K and have
no sites outside the specified jet family.

Conversely its factors include every site active in F. Indeed the
kernel description (7) for g_F lies in the corresponding sub-jet
spaces of (16), with multiplicities no larger than m_i. Uniqueness
of the larger jet decomposition prevents a nonzero component at an
omitted site. Scanning a basis of P therefore recovers EVERY site
active anywhere in P. It is unnecessary for any pure power v_i^ell
to belong to P. If a column uses a lower jet order at a site, its
generator correctly records that lower order; support coverage is
all that is needed for original-line readout.

This algorithm does not require the unknown s or the sites as input.
It scans degrees only through floor((ell+1)/2), as before. For a
tensor not satisfying (16), it simply retains the K-linear factors
it actually finds and checks their original lines. It makes no
coverage claim on a failed or non-splitting branch.

For an explicit example put ell=7 and

    P=span_K{
       X^7+X^6Y+XY^6+Y^7,
       2X^7+3X^6Y+7XY^6+5Y^7 }.

The two axes each have jet multiplicity two, so s=4=(ell+1)/2.
Both columns have minimum apolar generator xi^2 eta^2. One may
check this directly: after dividing coefficients by binomial(7,j),
the degree-three Hankel matrix has four independent rows, grouped
into two nonsingular two-by-two endpoint blocks; the degree-four
operator xi^2 eta^2 annihilates both columns. The recovered kernel
directions are exactly the two axes.

Nevertheless P contains no nonzero pure seventh power. A power
(aX+bY)^7 with ab!=0 has nonzero middle coefficients, which every
element of P lacks. For an axis power, a combination lambda F_1+mu F_2
must have both mixed coefficients zero, giving

    lambda+3mu=0,       lambda+7mu=0.

These force lambda=mu=0. Thus requiring v^7 in P would return no
direction on this example, whereas the apolar jet readout returns
both. The example is a tensor-image statement, not a claim that a
particular norm-six source returns this image.

The flattening has at most ell+1 independent columns. Applying
the recurrence and factorization rule to each supplies at most
O((ell+1)^2) candidate lines, including false branches. Its total
cost is polynomial in n, ell, dim U and the written coefficients
of W and the original input, with a fixed bit exponent. The cost
of acquiring W or expanding an implicit description is charged
separately. The profile-six realization from Section 6 then checks
each line at polynomial cost. Logarithmic or polylogarithmic ell
and a quasipolynomially acquired explicit mixed tensor remain
affordable.

The earlier Frobenius frame argument reads axes from an acquired
image containing their pure powers. The present classical apolar
composition enlarges that readout to the jet condition (16), even
when the image contains no power. It does not enlarge that
supplier's proved radius or commensurability range, and supplies
no assertion that arbitrary norm-six inputs acquire a suitable
image. Mixed-Galois source constructions retain their own scope;
the local holomorphic full-span calculation does not decide their
coverage.
