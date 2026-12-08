# Signed-square nuclear capture and a narrower positive-only minimum reduction

The author, root, Socratic peer and as-of auditor completed full saved
reviews of the working proof and final repository copy through (11),
including weak norm evaluation, the marked example and relative links:
all PASS. The mathematical body is frozen.
No mathematical program, experiment, verifier, build or replay was run.
Frozen repository sources are unchanged.

The ordinary integral PSD trace-gap theorem extends to a centrally
symmetric nuclear-norm body, with sharp gap sqrt(3) instead of two.
A narrower outer threshold grid makes this smaller gap sufficient for
the unrestricted minimum reduction. The resulting required operation
is a POSITIVE-ONLY integer-point proposal in an explicitly acquired
affine matrix lattice. It need not certify emptiness. Its QP acquisition
is not proved here.

## 1. A sharp signed-square gap for every positive Gram

Let G be a positive real D-by-D Gram, and let

    mu=min_(0!=x in Z^D) x^T G x.

For a real symmetric matrix F define

    N_G(F)=Tr |G^(1/2) F G^(1/2)|.                         (1)

Here absolute value means that each eigenvalue is replaced by its
absolute value. For every nonzero symmetric INTEGRAL F, either

    F=epsilon xx^T,  epsilon in {1,-1}, x primitive in Z^D,

or

    N_G(F)>=sqrt(3) mu.                                   (2)

If rank F is at least three, or is one without the displayed primitive
form, the lower bound strengthens to 2mu. For a signed vector square,
N_G(epsilon xx^T)=x^T G x. In particular the shortest nonzero integral
symmetric matrix for (1) has norm mu and is a signed minimum-vector
square. This equality does not supply a shortest-matrix algorithm.

To prove (2), let Y be an integer basis of
im_Q(F) intersect Z^D. Its columns form a saturated submodule, so Y has
an integral left inverse Z. Symmetry and im(F)=im(Y) give

    F=Y C Y^T,  C=Z F Z^T,
    H=Y^T G Y,  C integral symmetric nonsingular.           (3)

Thus |det C|>=1. Put A=G^(1/2)Y. Since A^T A=H, the nonzero
eigenvalues of A C A^T are those of H^(1/2) C H^(1/2): this follows
by writing A=Q H^(1/2) with Q^T Q=1. If s=rank F, the product of
the s nonzero singular values is det H |det C|. Therefore

    N_G(F)>=s(det H |det C|)^(1/s)
            >=(s/gamma_s) min_(0!=u in Z^s) u^T H u
            >=(s/gamma_s) mu.                             (4)

For s>=3 use the self-contained Blichfeldt argument proving
gamma_s<=s/2 in
[the integral PSD capture theorem](PRIMITIVE_INTEGRAL_PSD_CAPTURE.md).
For s=2, gamma_2=2/sqrt(3). For completeness, a Gauss-reduced binary
Gram [[a,b],[b,c]] has a equal to its minimum, c>=a and |b|<=a/2;
its determinant is at least 3a^2/4. The hexagonal Gram attains equality.
For s=1, (3) is F=kxx^T with primitive x and nonzero integer k.
If |k|>=2 its norm is at least 2mu; otherwise it is the displayed form.

Sharpness occurs already with

    G=[[2,1],[1,2]],  F=diag(1,-1).

Here mu=2 and GF has eigenvalues sqrt(3),-sqrt(3), so
N_G(F)=2sqrt(3)=sqrt(3)mu. The exact factor sqrt(3) cannot be
replaced by two for unrestricted symmetric integral matrices.

## 2. An acquired symmetric affine matrix formulation

Use the ORIGINAL marked input of
[the primitive-coset contract](../../PRIMITIVE_COSET.md): an integral positive
R=Z[zeta_(2n)]-lattice L=Z^D of fixed ring rank r, D=rn,
n>=2 a power of two, marking J with J^n=-1 and J^T GJ=G, and
Pi=1-J. Freeness is not assumed. Smith/Hermite normal forms acquire
a matrix A over F_2 for L/Pi L=F_2^r. Fix a nonzero class a and
an integer cap B>=1.

The strengthened positive promise used below is

    min_(0!=y in Pi L) Q(y)>B,
    mu(L)>2B/3,
    some x in L has Ax=a and Q(x)<=B.                      (5)

Consider the acquired affine lattice of symmetric integral matrices

    A diag(F)=a mod 2,   N_G(F)<=B+1/8.                    (6)

Every point of (6) on a promised input is epsilon xx^T with primitive
x, Ax=a and Q(x)<=B. Indeed F is nonzero, and integrality of mu and B
gives 3mu/2-B>=1/2. Hence

    B+1/8<3mu/2<sqrt(3)mu.

Apply (2), then use diag(epsilon xx^T)=x modulo two and the fact that
Q(x) is an integer. Conversely every target x supplies xx^T of nuclear
norm at most B. The first condition of (5) is not needed for this
matrix capture implication; it is retained to match the primitive
interface and the half-layer proof below.

The nuclear ball and the specified affine lattice are both centrally
symmetric: changing F to -F does not change its modulo-two diagonal.
The body is convex. An explicit real semidefinite description of its
gauge is

    N_G(F)=min {Tr(G(P+Q)): F=P-Q, P>=0, Q>=0}.

This is a continuous description, not an integral-point algorithm.
In particular neither (2) nor convexity licenses sampling uniformly
from the integral points of (6).

## 3. The exact weak supplier and bounded readout

A sufficient supplier is the following operation, with uniform runtime
on EVERY input, promised or not. On inputs satisfying (5), it returns
with probability at least 2/3 an integral symmetric F satisfying (6).
It may fail or return anything on other inputs. No emptiness certificate
is required. More weakly, a QP-cost proposal rule that puts probability
at least exp(-polylog D) on such a point on every promised positive
input suffices after QP repetition. The probability bound and all
proposal, precision, truncation and rejected-output costs must be part
of that claimed operation.

Readout is bounded exact integer/rational algebra. Test symmetry and
integrality, compute rank and a primitive generator x of a rank-one
rational image, test F=xx^T or F=-xx^T, and check ORIGINAL Ax=a and
Q(x)<=B. Reject everything else. Thus no false positive is accepted,
even on unpromised inputs. In particular readout need not decide an
exact comparison of a general algebraic sum of singular values. The
nuclear promise is used in completeness, while accepted signed-square
outputs have exactly computable integral energy.

Candidate heights do not hide a large original-bit exponent. If
N_G(F)<=b, the operator norm of G^(1/2)FG^(1/2) is at most b, so

    |F_ij|<=b sqrt((G^-1)_ii (G^-1)_jj).                   (7)

The affine lattice has D(D+1)/2 coordinates, at most r parity equations,
and a polynomial written presentation. Taking b=B+1/8 in (7) gives
polynomial candidate bit length in the original input and log B.
The supplier must also have bounded handling of outputs outside this
height range. Approximate continuous norm evaluation does not by
itself acquire an integral point.

Weak evaluation of the norm is nevertheless polynomial written-bit
arithmetic. For rational G and F, the rational matrix GF is similar
to G^(1/2) F G^(1/2), so its characteristic polynomial has only real
roots. Compute that polynomial and isolate its real roots, retaining
multiplicities, to absolute intervals whose multiplicity-weighted
total width is at most a requested delta>0. Applying absolute value
to those intervals and summing computes N_G(F) within delta. Standard
rational univariate real-root isolation has polynomial cost in D,
the matrix input bits and log(1/delta). There is no required exact
equality test between radical sums. This prices a weak norm oracle,
not an integer-point proposal or sampler.

The original primitive promise alone only implies mu>B/2. The smaller
gap sqrt(3) in (2) is therefore insufficient to justify replacing its
cap-B PSD slice by the nuclear body. The additional band in (5) is
provided by the following OUTER reduction, rather than inferred from
that original promise.

This distinction occurs within the intended marked family. For any
dyadic n>=2 take the free R^2 with coefficient Gram
G=2[[2,1],[1,2]] tensor I_n, ordered by the two coefficient tracks.
Every nonzero occupied coefficient slot costs at least four, so
mu=4. Membership in Pi L means even coefficient sum in each track.
With only one occupied slot both entries would be even, costing at
least sixteen; two occupied slots cost at least eight, attained by
1-zeta in one track. Thus min(Pi L)=8. At B=7, the matrix with
entries 1,-1 on the two diagonals of ONE matching coefficient slot
and zero elsewhere has nuclear norm 4sqrt(3)<7 and residue (1,1).
It is indefinite and not a signed square. The vector with entries
(1,-1) in that same slot is a genuine target of energy four and the
same residue. Thus even on a promised positive marked input, the
original primitive promise does not exclude this nonsquare.

## 4. A 3/2 grid reaches the strengthened promise

Let mu be the positive minimum of the retained original input, and let
U>=mu be the integer energy of a known nonzero word. Starting at one,
use the increasing integer grid

    1, 2, then B_next=floor(3B/2),

truncating the next value to U and stopping when U occurs. Omit two
if U=1. Repeated end values are omitted. For B>=2 the untruncated
next value is greater than B and at least 4B/3, so the grid contains
O(1+log U) entries. Let B_* be its first value at least mu. If
mu is one or two then B_*=mu. Otherwise the preceding value is
strictly below mu, and truncation can only reduce the next value.
Consequently, in every case,

    mu<=B_*<3mu/2.                                       (8)

Use exactly the first n/2 layers in
[the half-layer minimum reduction](PRIMITIVE_HALF_LAYER_MINIMUM_REDUCTION.md).
For i=zeta^(n/2), pi^(n/2)R=(1-i)R, and multiplying by 1-i
scales energy by two. Thus L_j=pi^j L obeys
mu(L_(n/2))=2mu. For any integer threshold

    mu<=B<3mu/2,

choose the largest j<n/2 for which L_j has a nonzero word through B.
Then L_(j+1) has none. With the acquired balanced generator a_jR=pi^jR
and Q_j(x)=q(a_j x), this gives a nonzero class satisfying

    min_(0!=y in Pi L) Q_j(y)>B,
    mu(Q_j)=mu(L_j)>=mu>2B/3.

At least one call for this j and class is therefore promised positive
for (5). All other calls still have charged uniform runtime.
Test(B) tries every j<n/2 and every nonzero residue class, repeating
the weak supplier and checking each output as in Section 3. Map each
accepted x to a_j x in the retained original lattice.

For B<mu no accepted word is possible. For mu<=B<3mu/2 at least one
call is promised positive. Run Test along the grid until the first
verified word w. On the event that Test(B_*) succeeds, the retained
upper energy satisfies

    mu<=U1=q(w)<=B_*<3mu/2.                               (9)

No test is required to certify the last inequality from w. It is part
of the success-event proof. If the first promised test fails and a
later unpromised test accepts, the word is genuine but optimization
correctness is charged to that earlier failure.

On event (9), binary search in [0,U1] uses only thresholds below
3mu/2. Maintain a verified word at the upper endpoint h and ell<mu.
At B=floor((ell+h)/2), a verified answer lowers h to its exact energy;
failure raises ell to B. Conditional on success of every positive
Test block, these updates terminate at h=ell+1=mu. Empty thresholds
cannot give false positives, and no correct empty-instance behavior
is assumed of an individual supplier call.

## 5. All-call cost, error and original-word recovery

Let L0=ceil(log_2 U). The grid uses at most 2+3L0 blocks, and
bisection at most L0 more, so T0=3+4L0 is a safe total bound.
Repeat each underlying constant-success supplier R0 times with
3^(-R0)<=epsilon/T0, using fresh randomness. Each positive Test block
contains a promised positive call and fails with probability at most
3^(-R0). The same conditional bound applies to adaptive bisection.
A union bound gives success probability at least 1-epsilon, with at
most

    (n/2)(2^r-1) T0 R0                                   (10)

calls, including all rejected and unpromised calls. If the primitive
operation is specified by a smaller QP positive mass rather than
constant success, charge its amplification inside each call first.

Prepend the already-proved
[marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md).
It preserves the first shell by a stored integral injection and
produces O(D^8)-bit marked input of rank at most r. Take U from a
nonzero compressed basis word. The short-layer maps, forms and binary
thresholds have polynomial-in-D bit length. The final shortest word
is mapped back through the stored injection and checked in the
ORIGINAL Gram. Intermediate words need not be in its protected first
shell; only the final shortest one must be, and is.

Thus a uniform QP supplier in the total compressed input size would
give the unrestricted fixed-rank marked minimum and a shortest
original word at cost

    exp((log(2D))^O_r(1))+poly(original written bits).      (11)

The polynomial exponent on original bits is fixed. This outer proof
works for nonfree projective inputs and arbitrary binary numerical
minimum. It does not lower B to a constant or acquire the proposed
nuclear-ball point supplier. Compared with the existing PSD capture,
the proved improvement is a symmetric convex norm body and removal
of positivity from the candidate matrix, together with a compatible
narrower positive-only outer interface. Both retain an unproved
integer-point acquisition step.

All four full final-copy reviews through (11), links and scope: PASS.
The mathematical body is frozen; no further mathematical edits are planned.
