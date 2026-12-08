# Exact two-energy arithmetic aggregation in polynomial bit time

This is an input-derived arithmetic lower bound for an integer graph.
It combines two global squared energies rather than enumerating physical
vectors, energy levels, quotient labels, or residue values. Its numerical
modulus may be exponentially large. The resulting relaxation need not be
exact for the original graph.

## Acquire the strongest scalar two-energy congruence

Let y=Mx+Qk, with integral x in Z^a, y,k in Z^b, M integral and Q>=1.
Write S=||x||^2, T=||y||^2 and D=M^T M. Choose h=D_11. The exact identity

    T-hS = x^T(D-hI)x +2Q k^T Mx +Q^2 ||k||^2             (1)

has polynomially acquired integer coefficients. Let m be the positive
gcd of

    D_ii-h;  2D_ij (i<j);  2Q M_ij;  Q^2.                (2)

Then every physical word satisfies

    S,T >=0,   S+T>0,   T = hS mod m.                     (3)

The nonzero condition is exactly S+T>0. Formula (2) is the largest
possible modulus for *any* scalar congruence of this form: evaluating
(1) on coordinate unit vectors and their pairwise sums recovers its
diagonal and cross coefficients. Any valid alternative h' obeys
h'=D_11 modulo its modulus, and that modulus divides every entry in
(2). Thus neither h nor m requires a hidden selection oracle.

For negacyclic multiplication, the diagonal entries of D all equal
the coefficient norm h=||H||^2. With even Q, 2gcd(Q, all off-diagonal
entries of D) is a convenient valid divisor of (2). The full content
formula can be strictly stronger when M has nontrivial coefficient gcd.
All this costs ordinary matrix multiplication and integer gcd work,
polynomial in the written graph size.

## Optimize (3) without a numerical modulus loop

Reduce h to 0<=h<m. Let C(N) count S,T>=0 with S+T<=N and T=hS modm,
including the origin. For each S, put T=hS+mz and count its allowed
integer z. This gives the exact formula

    C(N)=sum_(S=0)^N [ floor((N-(h+1)S)/m)
                       +floor(hS/m)+1 ].                (4)

Although the first floor can be negative, each bracket is the
nonnegative number of allowed T at that S. In particular C(0)=1 and
C(N)-1 counts the nonzero level pairs below the threshold.

For F(L,a,b,m)=sum_(j=0)^(L-1) floor((aj+b)/m), remove the quotient
parts a=q m+a0, b=r m+b0 with 0<=a0,b0<m. Set F(0,a,b,m)=0;
the following recurrence is for L>=1:

    F(L,a,b,m)=q L(L-1)/2+r L+F(L,a0,b0,m).

If a0=0 the remainder is zero. Otherwise put
Y=floor((a0(L-1)+b0)/m). Counting the points under the same line by
their second coordinate gives

    F(L,a0,b0,m)=(L-1)Y-F(Y,m,m-b0-1,a0).               (5)

The modulus follows the Euclidean algorithm, so (5) needs O(log m)
arithmetic steps, including signed slopes/offsets after normalization.
All integers have bit lengths polynomial in log(L+1), log m and the
written a,b. Formula (4) is two such floor sums plus N+1.
This reuses the repository's exact Euclidean floor-sum construction,
previously used for [weighted baseline moments](LARGE_PRIME_THETA_AGGREGATION_AUDIT.md),
for a different quantity: exact emptiness of the declared energy-level
relaxation, not merely a moment of a larger distribution.

The first N with C(N)>1 is the exact minimum L(h,m) of (3).
It lies between 1 and m because (0,m) is feasible. Binary search makes
O(log m) calls to (4), for polynomial total bit cost. At the first N,
all nonzero pairs have S+T=N. Solve

    (h+1)S=N modm,   0<=S<=N,   T=N-S                   (6)

using an extended gcd. The least nonnegative representative S suffices:
if it exceeds N no representative fits; at the first N existence is
already certified. This returns one *level pair*, not necessarily a
physical vector.

Consequently L(h,m) is a rigorously acquired global lower bound for
the graph minimum. Any independently supplied physical vector of that
energy proves the minimum exactly. A threshold refutation consists of
the coefficient identity (1), its gcd divisibility check, and the short
Euclidean recurrence transcript proving C(B)=1. Verification is
polynomial in written bits. This is an exact arithmetic certificate;
no claim is made that it automatically compiles into a small plain SOS
identity or a low-degree Boolean SA proof.

## Scope and a strict arithmetic control

For H=1+2i and Q=8 in the Gaussian ring, h=5 and m=16. Formula (4)
gives no positive level pair through 5 and the pair (S,T)=(1,5) at 6.
The physical word x=1,y=1+2i proves minimum 6. The ordinary energy gcd
and separate Smith floors give only 2 on this input. This is a finite
arithmetic aggregation control, not a new hardness or universal-coverage
claim. It extends by an orthogonal coefficient splitting to every dyadic
degree containing the same Gaussian multiplier, still an easy family.

For H=1+4i,Q=16, the acquired congruence accepts S=T=2 at energy 4,
although this pair need not lift to the graph. Extra correlation and
global line-divisibility constraints are not captured by (3).
Generic graph inputs may have m=1 or m=2, leaving only the familiar
energy grid. Thus removing the numerical modulus from this exact
aggregate does not remove the need for stronger jointly compatible
arithmetic information on unrestricted inputs.

The [frozen finite controls](product-and-floor-controls/README.md) compare
13,200 instances of (4) with literal level-pair counts. At m=2^256 the
three analytically specified h=m-1,0,5 cases return minima m,1,6 using
774,773,1033 recursive floor-sum calls respectively. No numerical-m
scan is used. These validate the exact aggregate, not the lifting of a
level pair to a physical word. The written modulus has 257 bits.
