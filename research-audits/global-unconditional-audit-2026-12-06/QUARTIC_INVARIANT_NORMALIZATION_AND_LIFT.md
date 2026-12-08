# Quartic invariant normalizations and the cost of integral lifts

**Review status:** author, root, proof auditor and results auditor completed
full saved reviews of this repository copy through (21), all PASS.
The mathematical text is frozen; no review corrections remain.
No mathematical program, experiment, producer, verifier or build was run.

The actual canonical quartic supplies a common invariant ideal of norm root
strictly below two and a finite family of bounded real and complex tag
normalizations. A passing contraction of any member gives the complete
ordinary-six readout already proved for two quartic covariants. No uniformly
passing member, or strictly larger passing-input class, is proved here.

The associated ideal-sum map also has an explicit rational minimum-norm
right inverse. Its integral correction is a separate closest-vector problem.
A bounded-root positive-pair example makes that distinction quantitative,
without claiming to arise from an actual canonical quartic.

## 1. Retained source and the common invariant ideal

Use the FREE integral selfdual binary source over K=Q(zeta_(2n)),
R=O_K, n>=4 dyadic, and unitary determinant orientation of the
[quartic-Hessian readout](QUARTIC_HESSIAN_TAG_ORDINARY_BALL.md).
Its first canonical fourth-power piece has R-rank four. The actual
saturated dual line is C=A F, where A may be nonprincipal and F is
U-real and squarefree. Put delta_C=nd(C)^2<=96^(-1/5).
Write q_0(x)=av_K(x bar(x)). In the saved coefficient conventions,

    I=I_cl(F)=6||F||^2>0,
    J=J_cl(F)!=0, Delta=disc(F)>0,
    J^2+27Delta=4I^3,
    b=(I)A^2, j=(J)A^3, d=(Delta)A^6 subset R.       (1)

I and Delta are positive embeddingwise; J need not be positive.
These are actual integral coefficient-image
ideals, not guessed principal replacements. The
[cubic-resolvent invariant bound](CUBIC_RESOLVENT_ORDER_AND_RAMIFICATION.md)
gives

    Norm(d)^(1/n)+Norm(j)^(2/n)/27<=32delta_C^3.       (2)

Set g=j^2+d, with ideal addition meaning ideal gcd. Since j^2 and d
are contained in g, their norms are at least Norm(g). Thus

    Norm(g)^(1/n)<=(27/28)32delta_C^3<2.              (3)

At delta_C=96^(-1/5), the last strict inequality is equivalent to
3^12<2^5*7^5, namely 531441<537824. At primes away from two and three,
local trivialization of A in (1) also proves

    v_P(g)=min(2v_P(j),3v_P(b)).                      (4)

Here min(v(x),v(y-x))=min(v(x),v(y)), and 4,27 are local units.
Every positive exponent in (4) is at least two. This isolates common
invariant degeneration; it does not yet put a useful bounded tag in g^-1.

The integral [determinant-twisted real structure](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
preserves C after the unitary determinant trivialization. Since U fixes F,
bar(A)=A. No principal generator of A is needed.

## 2. Bounded real normalization pencils

For each integer 1<=k<=27 define

    D_k=J^2+kDelta, q_k=(D_k)A^6.

These are acquired nonzero integral ideals. Equation (1) gives

    4I^3/27<=D_k<=4I^3,
    r_k=I^3/D_k in [1/4,27/4],
    Norm(q_k)^(1/n)<=4(6delta_C)^3.                  (5)

Thus their coefficient-lattice root parameters are bounded by the
dimension-independent constant [4(6/96^(1/5))^3]^2. This is not a
small-degree contraction assertion.

Let H_F=F_XX F_YY-F_XY^2 be the UNDIVIDED Hessian, distinct from J.
For an original word z put

    s_k(z)=I^2 F(z)^2/D_k,
    t_k(z)=I^2 H_F(z)/D_k.                           (6)

Both numerators are coefficient-integral laws of degree six in F, so
both tags belong to q_k^-1. Equivalently they are r_k times the prior
tags s=F(z)^2/I and t=H_F(z)/I. If h=H(z,z), the prior pointwise
estimates imply

    |s_k(z)|<=9h^4/8, |t_k(z)|<=81h^2/2.             (7)

The already-computed ordinary-six moment budget R_6 can therefore be
replaced by ceil((27/4)^2 R_6). Given both tags, divide by the known
nonzero r_k and apply the existing decoder, with at most 32 vector
proposals and all zero cases retained.

The first two ideals satisfy exactly

    q_1+q_2=(J^2,Delta)A^6=g.                       (8)

Indeed D_2-D_1=Delta and 2D_1-D_2=J^2. At a prime away from two and
three dividing b but not j, Delta is a unit in the local A^6 chart,
and D_k is congruent to (k-27)Delta. Both first pencils remove such
old primes of residue characteristic greater than 27. They may introduce
new large primes. Equation (8) controls their common support only.

The tighter containing ideal for either tag is

    b^2 q_k^-1=r_k b^-1.                            (9)

Scalar homothety of this tighter ideal is not a new acquisition step:
its ball is the old b^-1 problem with a bounded pointwise weight.
The sufficient algorithm below instead lists a containing q_k^-1 ball
under an explicitly verified contraction gate.

## 3. The two-component invariant frame is a complex pencil

Put v=(J^2,Delta) and M=A^6 v subset R^2, with coefficient metric
on each component. For a in K,

    q_0(aJ^2)+q_0(aDelta)=q_0(a(J^2+iDelta)).

Thus (x,y)->x+iy restricts to an exact K-linear isometry

    M -> q_+, q_+=(J^2+iDelta)A^6.                  (10)

This is a standard coefficient-metric ideal, not an unspecified weighted
unary presentation. Its Hermitian dual is isometric to q_-^-1 because
bar(A)=A. For N=I^2 F(z)^2 or N=I^2 H_F(z), the vector

    N(J^2,Delta)/(J^4+Delta^2)

maps under (10) to N/(J^2-iDelta). These readings lie in q_-^-1,
where q_-=(J^2-iDelta)A^6. Both q_+ and q_- are integral.
Indeed pairing that vector with a(J^2,Delta), a in A^6, gives
N bar(a) in R. Thus the vector belongs to the actual dual frame.
Cauchy--Schwarz and (1) give

    4I^3/sqrt(730)<=|J^2-iDelta|<=4I^3,
    |I^3/(J^2-iDelta)|<=sqrt(730)/4,
    Norm(q_-)^(1/n)<=4(6delta_C)^3.                  (11)

This is another explicit bounded-energy normalization, with budget
ceil((730/16)R_6) and the same decoder after removing its known scalar.

The actual saturation of the frame in R^2 is M_sat=A^6 g^-1 v.
The numerator N defines an integral functional a v -> aN on M.
It extends integrally to M_sat exactly when

    N in A^-6 g.                                    (12)

Coefficient integrality alone does not imply (12). Over a DVR of
residue characteristic at least five, with A=R locally, take

    F=X^3Y+pi X Y^3+pi^2 Y^4.

Then I=-3pi, J=-27pi^2, Delta=-pi^3(4+27pi), and v(g)=3.
At z=(1,1), F(z)=1+pi+pi^2 and H_F(z)=-9+18pi+63pi^2 are units.
Both numerators N have valuation two and fail (12). This primitive
squarefree LOCAL example identifies the missing saturation condition;
it is not an actual canonical-source example or a global impossibility.

## 4. Exact ideal-sum right inverse and integral cost

The first two real pencils give an exact surjection

    Phi:g^-1 directsum g^-1 -> A^-6,
    Phi(x,y)=D_1 x+D_2 y,                            (13)

since (D_1,D_2)g^-1=A^-6. Its kernel is
{(D_2 a,-D_1 a):a in A^6 g^-2}, by intersecting D_1^-1 g^-1 and
D_2^-1 g^-1. For the sum coefficient metric the rational minimum-norm
right inverse is

    rho(N)=(D_1 N,D_2 N)/(D_1^2+D_2^2),
    q(rho(N))=av(|N|^2/(D_1^2+D_2^2)).              (14)

The D_i are real, so these are rational K-linear formulas. For the
two actual tag numerators, (14) has bounded energy at original cap six
by the known moments. The vector need not be integral. All integral
lifts form one affine kernel coset; orthogonality gives exactly

    minimum integral lift energy
      =q(rho(N))+minimum kernel-coset energy.         (15)

The latter is closest-vector search in A^6 g^-2 with weight
D_1^2+D_2^2. Equivalently it is coefficient-ideal coset CVP in
(D_1+iD_2)A^6 g^-2, via the exact isometry a->(D_1+iD_2)a.
HNF acquires a lift and kernel but does not bound this
energy by a constant or polylogarithm. This is the existing distinction
between quotient metric and
[original integer-fibre energy](PROJECTED_FIBER_COST_AND_CONDITIONING.md).
The [joint value-module construction](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md)
also separates exact image/divisibility acquisition from affine-fibre
optimization. The rational frame itself IS explicitly acquired here.

## 5. A bounded-root positive-pair control

The following example is not claimed to come from a canonical quartic.
It tests the inference from positive comparable coefficients, small
ideal roots and a bounded rational right inverse to short integral lifts.
Let t=zeta+zeta^-1 and p_2=(1-zeta), and take A=R and

    D_1=4, D_2=6-t, g=(D_1,D_2)=p_2^2.              (16)

Both coefficients are positive and 1<D_2/D_1<2. Their ideal norm roots
are 4 and less than 8, while Norm(g)^(1/n)=4^(1/n)<2. To check the
gcd, 4 has only dyadic support with valuation 2n, and
6-t=4+(2-t) has valuation two because 2-t=(1-zeta)(1-zeta^-1).

The map (13) is onto R, and at N=1 its rational optimum satisfies

    q(rho(1))=av(1/(16+(6-t)^2))<1/32.              (17)

Every integral lift has energy at least n/8. First note
that both coordinates cannot lie in R, since their image would lie
in p_2^2. Thus one is in p_2^-2 minus R. Now p_2^-2 is contained in
(1/2)R, and under R/2R=F_2[X]/((X+1)^n) the image of 2p_2^-2 is
the ideal (X+1)^(n-2). Its basis consists of the even and odd combs

    1+X^2+...+X^(n-2), X+X^3+...+X^(n-1).

The three nonzero words have weights n/2,n/2,n. Hence any nonintegral
coordinate has at least n/2 half-integral coefficients and squared
coefficient norm at least n/8. This proves

    minimum integral lift energy>=n/8.              (18)

This is an energy-gap example, not an algorithmic lower bound. Sparse
coset structure may still permit easy readout. It does not exclude
stronger consequences of actual canonical quartics, a source-specific
sparse lift bank, or mixed/higher tensor corrections.

## 6. Charged readout and precise remaining scope

The constructions above give 27 real pencil ideals and one complex
pencil ideal, all with explicitly bounded ordinary-six tags. Use

    R_*=ceil((730/16)R_6)

as one written squared-energy budget for the entire bank. The prior
profile-bank algorithm computes R_6; its fixed-cap uniform bound is
proved, not guessed. For a candidate q and a standard subfield R_m,
test the measured contraction condition

    a_m=q intersection R_m,
    Norm(a_m)^2<=C^m, C>=1.                         (19)

If it passes, the existing [contraction supplier](FRACTIONAL_SPLIT_PRODUCT_TAG_REDUCTION.md#7-a-measured-contraction-supplies-the-complete-tag-ball)
lists every tag in q^-1 through energy R_*. Apply the finite-fibre
decoder to every ordered pair, remove the known scalar normalization,
and check all proposals in ORIGINAL L with 0<q_L(z)<=6. The full
nonzero ordinary ball is obtained. A least-energy output is a global
minimum; an empty list certifies only mu(L)>6. A failed contraction
test is branch refusal, not a negative answer about original words.

Apart from the already-charged canonical source, all profile banks,
candidate lists, pairs, roots, memberships, duplicates and failures cost

    [2^{O(log^2(2n))}
     +sum_q exp O(R_* C_q[log(2n)+m_q log(2R_* C_q)])]
       poly(original and budget written bits),      (20)

over the constant-size bank of tested passing gates. The polynomial
input-bit exponent is absolute; exact gate tests and failed tests are
also charged. All invariant, fractional-ideal and frame presentations
have polynomial written height. The squared tag budgets remain bounded
uniformly at the fixed cap six. Consequently any member with
polylogarithmic contraction degree AND normalized norm supplies QP
complete readout, but no such member is proved to exist uniformly.

One real endpoint has exactly the old QP gate. Since q_27=(4)b^3,
write a_m=b intersection R_m and e_m=q_27 intersection R_m. Then

    (4)a_m^3 subset e_m subset a_m,
    c_b(m)<=c_27(m)<=16 c_b(m)^3,                    (21)

where c_b(m)=Norm(a_m)^(2/m) and similarly for c_27. Thus this endpoint
does not enlarge the polylogarithmic contraction regime. Other pencils
may have different support; strictly larger passing coverage is unproved.

The common ideal (3), complex frame (10), all saturations and the
rational right inverse (14) ARE acquired. Nonprincipality alone is not
an obstruction to the coefficient-ideal supplier. What remains absent
is a uniform passing contraction, a bounded tag on the saturated frame
when (12) fails, or a priced short integral correction in (15). The
local and numerical examples identify these distinct steps without
excluding source-specific arithmetic, sparse mixed tensors or other
selectors. The [scalar invariant-tensor threshold](QUARTIC_INVARIANT_TENSOR_THRESHOLD.md)
is treated separately; no general tensor impossibility follows from this note.

## Review record

The author, root, proof auditor and results auditor each completed a full
saved review of this repository copy through (21), all PASS. The final
companion crosslink was read back. Frozen companions are unchanged.
