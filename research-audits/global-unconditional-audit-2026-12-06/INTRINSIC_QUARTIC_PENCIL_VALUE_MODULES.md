# Complete quartic tensor acquisition for the intrinsic unary pencil

This operation applies to an arbitrary integral unary module over a
dyadic cyclotomic field, with its original root-of-unity invariant
metric. It acquires the COMPLETE value module of the symmetric square
of the intrinsic quadratic pencil. It does not assert that coefficient
reduction or tensor powers find a passing relation. No experiment or
historical artifact was executed or changed.

The existing [equivariant descent](EQUIVARIANT_UNARY_POLYNOMIAL_DESCENT.md)
supplies the pencil and paired-line readout. The
[q-ordering theorem](Q_ORDERING_JOINT_E_VALUE_MODULES.md) already acquires
this fixed-degree value module by five projective points locally. The
new specialization below gives three actual calibration words and a
single global module sum, without factorization or a precision loop.

## Input-derived coordinates and coefficient module

Let E=Q(zeta) be the specified dyadic cyclotomic field of degree n>=4,
F=Q(w), w=zeta^2, and [E:F]=2. Thus F contains Q(i). The integral
module L is given by its original Z-basis, Gram G, and action J of
zeta, with J^T G J=G. No principal-ideal or extension-ideal presentation
is assumed.

An orbit of any nonzero original word identifies QL with E. In that
chart L is a fractional O_E-ideal. Among the ORIGINAL basis words,
choose v whose chart coordinate has minimum valuation at the unique
dyadic E-prime. This is a finite deterministic comparison: valuation
is obtained by the known local ideal arithmetic, or the 2-adic valuation
of the field norm. Only the prime 2 is involved. The choice has input
polynomial height and entails no short-vector search.

The selected v generates L at that local prime. Consequently v,Jv
are a basis of L over the lower local ring A=(O_F)_(pi), where
pi=1-w. They are globally ACTUAL words. Write

    z=v*(x+zeta*y),       x,y in F.

The global source in these coordinates need not be O_F^2. Acquire its
O_F pseudo-basis L=I_1*b_1 direct_sum I_2*b_2 using the existing
dyadic maximal-order/pseudo-HNF interface. Keep its exact rational map
to the original lattice.

Define the intrinsic forms and quartic bank

    S=x^2+w*y^2,       P=x*y,
    Phi=(S^2,S*P,P^2).

Let C be the ideal-weighted coefficient-row module of this bank on
the acquired pseudo-basis. Explicitly, expand the three components at
b_1 X+b_2 Y into the FIVE monomials X^(4-j)Y^j. If r_j in F^3 is
the resulting row, then

    C=sum_(j=0)^4 I_1^(4-j)*I_2^j*r_j.             (1)

An ideal-HNF acquires C; its definition is independent of local
principal generators. Localization is the ordinary coefficient-row
module on any local O_F-basis of L. It is allowed to be fractional.
Its rank is three because the coordinate polynomial bank is independent.

### An alternative compact supplier using original generators

No pseudo-basis need be supplied by an implementation. Write the n
original Z-basis words in the selected F-coordinates as
v_j=(a_j,b_j). Their O_F-span is exactly L. Compute its degree-four
divided-power coefficient module by maintaining modules

    M_d subset F^(d+1),       0<=d<=4,

starting with M_0=O_F and M_d=0 for d>0. In the divided-power basis
E_(d,i)=e_1^[d-i]*e_2^[i], the vector gamma_k(v_j) has entries
a_j^(k-i)*b_j^i. The product law is

    E_(d,i)*E_(k,j)
      =binomial(d+k-i-j,d-i)*binomial(i+j,i)
          *E_(d+k,i+j).

On processing one source generator, replace all modules simultaneously
using their OLD values:

    M_d(new)=sum_(k=0)^d M_(d-k)(old)*gamma_k(v_j).  (1a)

Compress each sum by ordinary Z-HNF after clearing its known rational
denominators. Every intermediate module is O_F-stable: multiplication
by the fixed gamma_k(v_j) is O_F-linear. An O_F-basis of the field in
M_0 and an ordinary Z-basis of each existing module suffice; no ideal
factorization or extra multiplicative closure is implicit. Intermediate
modules may be rank deficient and must not be artificially saturated.
Their Z-ranks are at most (d+1)[F:Q].

Apply the three quartic coefficient functionals to the final M_4.
The resulting module is EXACTLY C in (1). To see this, pairing a
product of divided powers with Phi gives the corresponding coefficient
of Phi(sum_j T_j v_j). Conversely, after localizing, each local basis
word is an O_F-linear combination of the v_j. The divided-power sum
and product identities express the full local divided-power basis in
(1a). Thus the propagated module and the ideal-weighted module agree
at every prime. This is coefficient acquisition, not a claim that all
its rows are values at individual words.

There are five fixed degree levels, O(n) source steps, and module
dimensions at most 5[F:Q]. A common denominator for source coordinates
is raised only to degree four; fixed binomial multipliers and HNF
compression have polynomial input-bit cost. This gives a compact
original-word implementation of C without expanding all degree-four
monomials in n variables or assuming an acquired pseudo-basis.

## Exact dyadic value module from three actual words

At the dyadic prime the selected coordinates have source A^2. The
coefficient rows of Phi in x,y are

    (1,0,0), (0,1,0), (2w,0,1), (0,w,0), (w^2,0,0),

so C_pi=A^3. Reduction modulo pi has w=1 and residue field F_2.
Therefore every actual value satisfies

    S*P=(x+y)*x*y=0 modulo pi.

The three points (1,0), (1,1), (1,pi) give rows

    (1,0,0),
    ((1+w)^2, 1+w, 1),
    ((1+w*pi^2)^2, pi*(1+w*pi^2), pi^2).

Their determinant is

    -pi*w*(1-w*pi),                                 (2)

which has valuation exactly one. The containing module
A direct_sum pi*A direct_sum A has index valuation one as well.
Thus the COMPLETE local value module, at every precision, is

    V_pi=A direct_sum pi*A direct_sum A.             (3)

The three source points are the actual original words

    v,       v+Jv,       v+Jv-J^3v.                 (4)

There is no supplied local word or lift: pi*Jv=Jv-J^3v. In particular,
SP/pi is integral locally. This is a new tensor normalization of a
pencil whose local quadratic value module for (S,P) was already A^2.
It is not obtained merely by raising an individually selected row to
a power. The ray SP alone has only the axis-pair zero set; arbitrary
quartic mixtures are retained below. Indeed S=0 with y!=0 would make
-w=(x/y)^2 a square in F. Since i belongs to F, that would also make
w a square, contrary to [E:F]=2. If y=0, S=0 forces x=0. The local
integrality of SP/pi is not asserted globally without checking the
actual global dual (6).

## Complete global module, with no bad-prime factorization

Let V be the O_F-span of all Phi(z), z in the ACTUAL source L, and let
S_actual be the O_F-span of the three rows in (4). At every odd prime
of O_F the residue size is at least five, since F contains Q(i).
It exceeds the polynomial degree four, so q-ordering gives

    V_Q=C_Q                         (Q odd).

Local source words can be approximated by global words modulo arbitrary
prime powers; polynomial continuity therefore identifies these local
value modules with the localizations of global V. At the dyadic prime,
(2)-(3) give S_actual,pi=V_pi and pi*C_pi subset V_pi. Since pi is a
unit at all odd primes, localization now proves the exact formula

    V=S_actual+pi*C.                               (5)

All inclusions in (5) refer to the actual global module. The coefficient
generators pi*C need not individually be values of single words.
The formula uses their proven membership and one ideal-HNF sum.
Nonfree ideals and all global source conditions remain in (1).

The full coefficient lattice is the BILINEAR module dual

    Lambda={c in F^3 : c dot V subset O_F}.          (6)

For any supplied c, its exact value ideal is J_c=c dot V. For
f_c=c_0*S^2+c_1*S*P+c_2*P^2, ordinary F-polynomial source CRT proves
that the full Gaussian norm-value divisor of Norm_(F/Q(i))(f_c) is
the ideal norm Norm_(F/Q(i))(J_c). This is before-outer-norm joint
arithmetic; it does not assert saturation of arbitrary sums of outer
norms. Dualization is performed after the exact coefficient transport,
without replacing the bilinear dual by a Hermitian dual.

The field charts, dyadic valuation comparisons, either coefficient
supplier, three original-word evaluations and final module sums have
polynomial bit cost in the explicit field and input heights. Numerical
exponents here are fixed at four. No sampled determinant, large-prime
factorization, or original-height precision enumeration is required.
The generic five-node projective construction and an original-coordinate
Newton simplex remain independent exact alternatives; they are not
silently supplied by (5).

## Compact norm acquisition, powers and finite readout

Write c=(a,b,c_2). The actual binary monomial coefficient vector is

    (a, b, 2*w*a+c_2, b*w, a*w^2).                 (7)

Recover the lower-field Hermitian metric H from the original G in the
same coordinates. Its normalized trace is the original energy. With
eta=H^(-T), the five-monomial degree-four Fock Gram has entry
per(eta[I_i,J_j])/4!, where the two index lists encode the monomials.
These are at most 25 permanents of size four. Contract (7) to obtain
the exact positive local squared norm kappa_c, retaining every field
embedding through exact field arithmetic.

If m=[F:Q(i)], the exact sufficient test through cap B is

    Norm_(F+/Q)(kappa_c)*B^(4*m)/Norm_(F/Q)(J_c)<1.  (8)

It forces f_c=0 on every nonzero original through-cap word. Exact
same-variable powers remain available: f_c^s has at most 4s+1 local
monomials, obtained by ordinary binary convolution, and its value ideal
is exactly J_c^s. General power kernels or direct binary contractions
therefore apply with numerical s and output bits charged. The special
two-invariant QUADRATIC recurrence is not claimed for these quartics.

For an accepted nonzero f_c, put

    G_c(r)=a*r^2+b*r+c_2,       f_c=P^2 G_c(S/P).

Acquire all F-roots of G_c. Each r gives beta^2-r*beta+w=0; retain
its complete set of F-roots. They occur in pairs beta,w/beta because
w is not a square in F. The axis pair is also present exactly when
a=0. Including that pair there are at most TWO J-orbits of F-lines.
Intersect each line with the original integer lattice by full rational
saturation. J is an integral isometry between the paired children, so
one child per pair suffices, with the usual original-height refresh.
The actual degree-two G_c and quadratic solves give a completely priced
readout; no degree-4s root factorization is needed after a power passes.

Lattice reduction of (6), fixed-support convex search, or a prescribed
candidate menu can be attached to this complete arithmetic supplier.
The rank-three O_F-module still has Z-rank 3[F:Q]; treating three field
coefficients as three integer variables would be incorrect. No uniform
passing mixture, degree bound, or favorable geometric margin is proved.
Those are the remaining capture obligations for arbitrary unary inputs.

The parent and independent proof auditor completed full-text reviews,
including the original-generator divided-power supplier, minimum-valuation
chart, exact three-row determinant, global module sum, norm divisor,
metric normalization and paired-line readout. The independent review
also checked fractional-source and rank-deficient intermediate-module
handling. No numerical experiment or frozen artifact was run or changed.
