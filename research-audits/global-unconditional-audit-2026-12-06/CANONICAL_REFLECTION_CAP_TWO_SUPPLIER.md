# Canonical reflections: the complete original cap-two and reflective slices

For every actual projective canonical rank-four binary source, the
complete original nonzero ball through ordinary energy two is acquired
in polynomial time after canonical-source acquisition. Only constant
Hermitian profile two can occur there. More generally, the entire
reflective slice with profile h dividing (2) is acquired through cap B
in 2^O((1+B^2)log^2(2n)) times a fixed polynomial in the written bits.
The higher-cap unrestricted ball is not covered by this slice theorem.

The author, root, Socratic peer and results auditor completed full saved
working-proof and final repository-copy reviews through (11), all PASS.
The mathematical body is frozen. No mathematical
program, experiment, verifier, build, import or replay was run.

## 1. Actual projective source and the reflection coefficient

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, pi=1-zeta, and
i=zeta^(n/2). Let L be the ORIGINAL integral selfdual projective
Hermitian R-module of rank two, with H linear in its first argument
and q_L(x)=av_K H(x,x). Assume the first canonical piece of
Gamma_R^4 L has R-rank four. Let C=A F be its actual dual annihilator
line, with any nonzero rational quartic representative F, and put

    T=Jac(F,Hess(F))/36.

The [dual-annihilator theorem](QUARTIC_RANK_FOUR_DUAL_ANNIHILATOR.md) gives I_cl(F)!=0, J_cl(F)!=0 and a
squarefree quartic. Its [sextic T](QUARTIC_SEXTIC_DISCRIMINANT_TAGS.md) is nonzero and has six distinct
geometric projective zeros. No coefficient ideal is assumed principal.

For any nonzero x in L with q_L(x)<=2, the [trace-two profile theorem](TRACE_TWO_PROFILE_RIGIDITY.md)
gives, with t_j=zeta^j+zeta^(-j),

    h=H(x,x) in {1,2,2+epsilon t_j :
                    epsilon in {1,-1}, 1<=j<n/2}.

Every profile in this list satisfies

    2/h in R.                                           (1)

For the nonconstant profiles, h=(1+epsilon zeta^j)
(1+epsilon zeta^(-j)). Each factor has only dyadic prime support.
Writing j=2^s b with b odd gives

    v_pi(1+epsilon zeta^j)=2^s,
    v_pi(h)=2^(s+1)<=n/2<=v_pi(2)=n.

Indeed zeta^j has order 2n/2^s, and the corresponding primitive
two-power cyclotomic polynomial takes value two at one. The plus
case has the same valuation since v_2(j+n)=v_2(j). Thus h divides
(2), proving (1); the constant profiles are immediate.

Consequently the Hermitian reflection

    r_x(v)=v-[2H(v,x)/h]x                               (2)

preserves L. It is R-linear, involutory and unitary: its eigenvalues
are -1 on Kx and +1 on x^perp. The inclusion r_x L subset L follows
from integrality of H and (1), and the involution gives equality.
This uses no freeness or determinant-line generator.

## 2. Canonical uniqueness forces a sextic zero over K

The map g=i r_x is an original integral unitary automorphism with
det_K(g)=1. Canonical uniqueness makes its action on Gamma_R^4 L
preserve the first canonical piece, hence its dual line C_K.
Thus F composed with g=lambda F for a nonzero lambda in K.
The SL_2 invariance and coefficient degrees of I_cl,J_cl give

    lambda^2=lambda^3=1,    hence lambda=1.              (3)

Both invariants are nonzero by the actual canonical rank-four theorem.
Their determinant weights cause no issue: g has determinant one in
every rational chart. An integral unitary determinant orientation is
not used, and preservation of the rational line does not principalize C.

Choose a K-basis (x,e) with 0!=e in x^perp. In this basis
g=diag(-i,i). Equation (3) therefore makes the odd-index coefficients
of F vanish:

    F(X,Y)=a X^4+b X^2Y^2+c Y^4.

Its raw Hessian also has only even exponents in each variable.
Each term of the Jacobian of these two quartics is consequently
divisible by XY. Since x is the first coordinate direction,

    T(x)=0.                                             (4)

This rational-basis argument proves the projective extension directly.
It agrees with the earlier axis-fixing argument for original integral
unitaries, but requires neither an orthonormal field frame nor an
extension of the original lattice.

## 3. A quarter-turn excludes every profile dividing 1-i

There is a stronger exclusion, with no energy assumption. Suppose a
nonzero original x has profile h and (1-i)/h lies in R. Then

    s_x(v)=v-[(1-i)H(v,x)/h]x

is an original integral unitary automorphism, with eigenvalues i,1 on
Kx and x^perp. Its inverse is integral too, since (1+i)/h is a unit
multiple of (1-i)/h. Put eta=zeta^(n/4), so eta^2=i. The integral
unitary g=eta^(-1)s_x has determinant one and eigenvalues eta,eta^-1.
Canonical uniqueness and the same invariant argument (3) make F fixed.
In the rational orthogonal basis, the degree-four monomial indexed by
j has weight eta^(4-2j). This is one only for j=2. Consequently
F would be a nonzero multiple of X^2Y^2, contradicting squarefreeness.
We have proved

    no nonzero x in L has (1-i)/H(x,x) in R.             (5)

This includes profile one and every nonconstant trace-two profile:
their dyadic valuations in Section1 are at most n/2=v_pi(1-i).
Thus throughout this actual canonical branch

    q_L(x)<=2 and x!=0  ==>  H(x,x)=2,
    mu(L)>=2.                                           (6)

The normalizing eighth root eta exists already in K for n>=4. Neither
an integral determinant orientation nor a principal source module has
been used in this exclusion.

## 4. Complete prescribed-profile readout on six original lines

Factor the acquired binary sextic T over K and retain every K-rational
projective zero, including a possible point at infinity. There are
at most six. For each line ell acquire exactly

    L_ell=L intersect ell

with its inherited integral Hermitian metric. This is a projective
rank-one R-module, obtained by original-coordinate kernels and integer
normal forms. The proof of (4) used only 2/h in R after constructing
the reflection. Hence every original word whose profile divides (2)
lies on one of these lines, at ANY ordinary energy.

Fix a supplied totally positive integral h with 2/h in R. In an exact
fractional-ideal chart write L_ell=(J,alpha), with alpha totally
positive and H(a,a)=alpha a bar(a). Integrality makes

    P=(alpha)J bar(J) subset R.

For a prospective a in J, its integral cofactor ideal B_a=(a)J^(-1)
must satisfy

    B_a bar(B_a)=T_h,    T_h=(h)P^(-1).                 (7)

First require T_h integral. Because P is integral and (h) divides (2),
T_h can then have only the unique dyadic prime as support. Compute its
norm, require that norm to be 2^e, and verify the literal ideal equality
T_h=(pi)^e. No odd-prime factorization is needed. Conjugation fixes this
prime, so (7) has the UNIQUE possible integral cofactor

    e even,    B_a=(pi)^(e/2).                           (8)

Odd e rejects. In the even case J B_a has product with its conjugate
equal to (h/alpha)R. [Lenstra--Silverberg's prescribed-generator theorem](https://arxiv.org/abs/1706.07373)
therefore decides whether it has a generator a_0 satisfying
a_0 bar(a_0)=h/alpha, and supplies one if so. Every solution is exactly
epsilon a_0 for epsilon in mu(R)={+/-zeta^j:0<=j<n}. Indeed any two
solutions have the same ideal by (8); their ratio is an R-unit with
absolute square one, hence a root of unity. Conversely all these phases
remain in J and have the specified profile.

This lists every original word with profile h, after pulling back all
2n phases and checking original membership and profile. Empty lines,
failed compatibility tests and every root phase are charged. No unknown
profile-realization oracle, cofactor allocation, or general ideal
optimizer is assumed; this is the prescribed-generator case of LS.

For the COMPLETE NONZERO original cap-two ball, (6) leaves only h=2. Apply the
processor to that one profile on the at most six lines. It makes at
most six prescribed-generator calls and O(n) output proposals, with
fixed polynomial written-bit cost after the already charged canonical
source acquisition. A nonempty answer proves the GLOBAL minimum is
exactly two; an empty answer proves mu(L)>=3. Zero may be appended
separately when the entire ball is requested. No optimizer above two
is asserted. The earlier [SMALL_ENERGY](../../SMALL_ENERGY.md) line recognition and complete
O(n^2) coefficient-ball enumeration also give a valid independent
composition, but the constant-profile/cofactor argument is sharper here.

More generally, for integer B>=1 run the [complete integral Fourier
list](../../FOURIER_SQUARE_RECOVERY.md) at mean-absolute-value budget B. Retain only real totally positive
h with av(h)<=B and 2/h in R, and apply (7)--(8) on all six lines.
Every desired profile occurs because positivity makes A_K(h)=av(h).
Profiles satisfying (5) can be rejected immediately. This produces
the COMPLETE NONZERO reflective slice at cost

    2^O((1+B^2)log^2(2n)) poly(original input bits+log B). (9)

All profile prefixes, failed profile/ideal tests, LS calls, phases and
output heights are included. The bit exponent is fixed. Thus B bounded
by a fixed power of log n gives QP readout of this slice; the claim is
not a complete higher-cap ball theorem. No profile with 2/h outside R
is covered merely by the reflection argument.

## 5. Cubic-field exclusion and the known-anchor continuation

Let E be the acquired spectral cubic etale algebra. The calibrated
isomorphism B_y:Gamma_K^2(KL)->E satisfies

    B_y(x^2) nonregular in E  <=>  T(x)=0.              (10)

The equivalence is invariant under determinant and chart scalings;
it holds for projective L. If E is a FIELD, every nonzero cubic
reading is regular. Since B_y is injective and x^2!=0 for x!=0,
(4) and (10) show directly that

    E a field  ==>  mu(L)>=3.                           (11)

When a low-energy word y is acquired, the existing [known-anchor shell
theorem](../../SYMMETRY_SHELL_MEASUREMENTS.md#one-known-vector-in-ring-rank-two) has a separate further consequence. If an integral isometric
embedding of det_R L into the coefficient lattice R is known, it lists
every original word of energy at most E0 in

    2^O((1+E0 q_L(y)) log^2(2n)) poly(original bits).

Its two readings are H(x,y) and vol(x wedge y). This determinant-line
condition is automatic for FREE selfdual binary sources and is retained
as an explicit gate on projective sources. Thus a successful cap-two
branch on a free source also supplies complete QP ordinary-cap-six
readout. The anchor theorem is prior work, not a new consequence of
reflection symmetry alone. An empty cap-two list supplies no anchor.

The complete cap-two result and the larger reflective slice concern
ORIGINAL words. They are distinct from the earlier complete K-square
supplier at corrected cubic energy strictly below eight. No theorem
here puts every positive original ordinary-six instance in either
acquired slice, and no unrestricted optimizer or higher-cap square
acquisition is asserted.

Prior credit: the linked trace-two classification and SMALL_ENERGY supply
the profile list and unary recognition; the LS prescribed-generator
theorem supplies the uniquely pinned profile readout. The
[octahedral-frame note](OCTAHEDRAL_FRAME_AND_ORIGINAL_GLUE.md) supplies
the original-unitary axis restriction in the free case; the linked
dual-annihilator theorem supplies the actual projective canonical
invariants. The [low-square supplier](CUBIC_LOW_SQUARE_COMPLETE_SUPPLIER.md)
records (10) and complete line-shell readout, and the linked shell
measurement theorem supplies the known-anchor continuation.
The new composition is the integral
reflection, its projective rational-basis consequence (4), the
quarter-turn exclusion (5), and the complete ORIGINAL cap-two and
reflective-profile suppliers.

All four full final repository-copy reviews through (11), links and scope: PASS.
The mathematical body is frozen; no further mathematical edits are planned.
