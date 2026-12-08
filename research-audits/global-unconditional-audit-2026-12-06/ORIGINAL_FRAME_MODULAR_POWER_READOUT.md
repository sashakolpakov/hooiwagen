# Modular power readout through the original short frame

**Status.** Analytic continuation, 2026-12-07. The construction received
independent mathematical pre-write checks from the root, proof auditor,
results auditor, and Socratic peer. Full saved-text reviews by the root,
proof auditor, and Socratic peer passed. The finite-field circuit-prefix
composition also passed the proof auditor's saved-section review.
No mathematical execution, import, experiment, verifier, or frozen replay
accompanied this note. The later polynomial-branch refinement in Section 7
passed the proof auditor's full saved-section review as well as the root's
mathematical check.

After acquiring the existing short integral orbit frame, one can choose a
dimension-polynomial prime and invert a **supplied modular common-pivot
power tuple** with at most $4n^2$ candidates. The power is $e=2^h$, where
$h$ is given in binary. The decoder costs polynomial time in the written
length of $h$; it neither constructs the integer $e$ nor expands a powered
lattice or a symmetric tensor.

The statement applies to arbitrary invariant positive rational metrics and
nonfree marked modules. Its coverage premise is supplied modular data at
the acquired prime. It does not assert that an arbitrary characteristic-zero
chart retains its image after reduction, or acquire a minimum-containing
modular chart family on every input.

## 1. Existing coordinates and prior credit

Let $n\ge4$ be a power of two, $K=\mathbb Q(\zeta_{2n})$,
$R=\mathbb Z[\zeta_{2n}]$, and $D=rn$. The original input is a marked
lattice $L=\mathbb Z^D$ with positive rational Gram matrix $G$ and integral
isometry $J$ satisfying $J^n=-I$. Put $q(x)=x^{\mathsf T}Gx$.

Use the cap $B$ and short integral covectors $v_1,\ldots,v_r$ of
[ORIGINAL_FRAME_POWER_READOUT](ORIGINAL_FRAME_POWER_READOUT.md). Their
signed orbits form a rational dual basis. The map

$$
 A(x)=(\ell_1(x),\ldots,\ell_r(x)),\qquad
 \ell_i(x)=\sum_{k=0}^{n-1}v_i^{\mathsf T}J^{-k}x\,\zeta^k       \tag{1}
$$

is an invertible $K$-linear map from $L\otimes\mathbb Q$ to $K^r$.
Its rational inverse is retained. For every original capped word,

$$
 x\in L,\quad q(x)\le B
 \quad\Longrightarrow\quad
 y=A(x)\in R^r,\qquad |[\zeta^k]y_i|\le U.                       \tag{2}
$$

Here the measured $U\ge1$ is an integer, and the existing source
preparation gives $U\le121D^3$. The image $A(L)$ need not equal $R^r$;
the final inverse and original membership checks are essential.
The source cost and its correct-output-or-explicit-failure convention are
charged separately. Everything below is deterministic after a successful
frame preparation.

The original-frame note credits
[dense projective pricing](../../DENSE_PROJECTIVE_PRICING.md),
[projective residue descent](../../PROJECTIVE_RESIDUE_DESCENT.md),
[tight orbit readings](../../TIGHT_ORBIT_READINGS.md), and the
[short-frame construction](SHORT_MODULE_GENERATOR_ACQUISITION.md).
The decomposition at primes $3\bmod8$ already appears in
[INDECOMPOSABLE_NORM_SIX_NEIGHBORS](../../INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md).
[ROTATION_INVARIANT_QUARTIC_TAG](../../ROTATION_INVARIANT_QUARTIC_TAG.md)
already proves uniformly bounded tag fibers and exact centered physical
readout in a different local setting.
[FOLDED_PHYSICAL_WORD_DECODING](../dyadic-single-row/FOLDED_PHYSICAL_WORD_DECODING.md)
already selects an auxiliary prime above a prescribed threshold by Linnik's
theorem and completes modular roots to physical words.

The composition here uses the original short frame to make every nonzero
coordinate a unit at **both** factors of one small prime, and then uses the
fixed size of their two-primary multiplicative subgroups to invert arbitrary
implicitly written powers $2^h$. No novelty is claimed for the individual
finite-field group identities, CRT, centered lifting, or short coordinates.

## 2. An input-acquired prime and two explicit fields

Put $H=(nU)^2$. Choose the first power of two $M>H$ and the residue
$a=M+3$ modulo $2M$. Since $n\ge4$ and $U\ge1$, one has $M\ge32$,
$a\equiv3\pmod8$, $\gcd(a,2M)=1$, and $H<a<2M$.
Scan $a,a+2M,a+4M,\ldots$ with exact primality tests. Linnik's theorem
gives a prime

$$
       p\equiv a\pmod{2M},\qquad
       (nU)^2<p\le(nU)^{O(1)},\qquad p\equiv3\pmod8.          \tag{3}
$$

The absolute constant and exponent in the polynomial bound can be absorbed
uniformly; the search costs polynomial time in the **numerical** $nU$.
No unproved prime-distribution hypothesis is used. The primary theorem
states effective absolute constants in this least-prime bound; see
[Xylouris, Introduction and Theorem 1.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83078).
With the prepared $U\le121D^3$, this acquisition is polynomial in dimension
and has no height-dependent search exponent. For a different supplied
frame, its actual numerical $U$ must be charged.

Let $d=n/2$. The order of $p$ modulo $2n$ is $d$: for $s\ge1$,

$$
 v_2(p^{2^s}-1)=v_2(p-1)+v_2(p+1)+s-1=s+2.
$$

Thus $X^n+1$ has exactly two irreducible factors of degree $d$ over
$\mathbb F_p$. They are explicit. Since $-2$ is a square when
$p\equiv3\pmod8$, put

$$
 a_0=(-2)^{(p+1)/4}\pmod p,\qquad a_0^2=-2.
$$

Then

$$
 X^n+1=
 \bigl(X^{n/2}+a_0X^{n/4}-1\bigr)
 \bigl(X^{n/2}-a_0X^{n/4}-1\bigr).                            \tag{4}
$$

Their degrees and the order calculation prove irreducibility. They are
coprime, so ordinary polynomial extended gcd gives the explicit CRT
isomorphism

$$
 \overline R=R/pR\ \simeq\ F_+\times F_-,
 \qquad F_\pm\simeq\mathbb F_{p^{n/2}}.                       \tag{5}
$$

The image $\zeta_\pm$ of $X$ has exact order $2n$ in each field.
Indeed it satisfies $X^n=-1$, and $n$ is a power of two in odd
characteristic. These field presentations require neither a search for an
irreducible polynomial nor a factorization of a large multiplicative-group
order.

## 3. Every nonzero bounded coordinate is a unit at both places

For $0\ne y\in R$ with all power-basis coefficients bounded by $U$,
each complex embedding has absolute value at most $nU$. Consequently

$$
                 0<|N_{K/\mathbb Q}(y)|\le(nU)^n.             \tag{6}
$$

If $y$ vanished in either factor of (5), a prime ideal of norm
$p^{n/2}$ would divide $(y)$. The nonzero integer $|N(y)|$ would then
be at least $p^{n/2}>(nU)^n$, contradicting (6). Hence

$$
 0\ne y,\quad |[\zeta^k]y|\le U
       \quad\Longrightarrow\quad
       y\bmod p\in F_+^\times\times F_-^\times.               \tag{7}
$$

Moreover $p>2U$, so centered reduction modulo $p$ is injective on these
bounded coefficient vectors. A nonzero original word has a nonzero
coordinate under the invertible map $A$, and every such coordinate is a
unit in both finite fields. Thus one common pivot works simultaneously in
both components; unrelated pivots need not be combined.

## 4. Inverting the power $2^h$ with at most $2n$ roots per field

Write

$$
 Q=p^{n/2},\qquad N_2=2n=2^v,\qquad
 Q-1=N_2m,\qquad m\text{ odd}.                                \tag{8}
$$

The valuation formula above gives exactly $v=v_2(Q-1)=\log_2(2n)$.
In either field the subgroup generated by $\zeta_\pm$ is therefore the
entire two-primary subgroup, of order $N_2$. Its odd-order complement has
order $m$.

Let $h\ge0$ be supplied in binary and set $e=2^h$ symbolically. Given
$c\in F_\pm^\times$, the following procedure lists **all** solutions
of $t^e=c$, with at most $N_2$ outputs.

If $h\ge v$, the power map kills the two-primary subgroup and is an
automorphism of the odd-order subgroup. Reject unless $c^m=1$. For $m>1$
compute

$$
 b=2^h\bmod m,\qquad d_0=b^{-1}\bmod m.
$$

The complete root list is

$$
                 c^{d_0}\zeta_\pm^k,\qquad 0\le k<N_2.       \tag{9}
$$

For $m=1$, require $c=1$ and use the same list with base root one.
The residue $2^h\bmod m$ is computed by modular integer exponentiation
whose exponent is the written binary integer $h$; it does not take $h$
successive squarings of a field element.

If $h<v$, then $2^h<N_2$. One can use the following explicit small-subgroup
procedure, without general field-root finding or discrete logarithms.
For $m>1$ put

$$
 E=N_2(N_2^{-1}\bmod m),\qquad
 c_{\rm odd}=c^E,\qquad c_2=c/c_{\rm odd}.
$$

Here $E$ is zero modulo $N_2$ and one modulo $m$, so $c_{\rm odd}$ is
the odd-order component and $c_2\in\langle\zeta_\pm\rangle$.
Set $u=c_{\rm odd}^{(2^h)^{-1}\bmod m}$. Enumerate $0\le k<N_2$
and retain precisely those

$$
             t=u\zeta_\pm^k
             \quad\text{with}\quad
             (\zeta_\pm^k)^{2^h}=c_2.                       \tag{10}
$$

For $m=1$, set $c_{\rm odd}=u=1$ and $c_2=c$. Every admissible target
has exactly $\gcd(2^h,N_2)\le N_2$ roots; an inadmissible one has none.
The algorithm works also at $h=0$, when the power map is the identity.

All field exponents actually evaluated have $O(n\log p)$ bits, except
that the integer modular exponentiation uses the already written $h$.
The root-list cost is polynomial in $n,\log p$, and $1+\log(h+1)$.
No integer factorization, multiplicative generator search, or scan of the
field of size $Q$ is used.

## 5. Common-pivot decoding and exact original checks

Fix a pivot $j\in\{1,\ldots,r\}$. The supplied modular tuple is

$$
       Z_i\in\overline R,\qquad
       Z_i=y_j^{e-1}y_i\pmod p,\quad 1\le i\le r,             \tag{11}
$$

for the words it is intended to cover. Thus $Z_j=y_j^e$. A false input
tuple is allowed; the decoder still has the same size bound and only
returns physically verified words.

Reject if either component of $Z_j$ is zero. Otherwise apply the preceding
root procedure separately to its two components and combine each root pair
by CRT. There are at most

$$
                        N_2^2=4n^2                          \tag{12}
$$

possible unit values $t\in\overline R$ with $t^e=Z_j$.
For each, recover all coordinates by the **same** pivot value:

$$
                    \overline y_i=Z_i\,t/Z_j
                    \quad\text{in }\overline R.             \tag{13}
$$

Division is legal componentwise. Equation (13) gives $\overline y_j=t$
and is equivalent to (11), because $t^{e-1}=Z_j/t$.
Convert every $\overline y_i$ to its degree-less-than-$n$ power-basis
representative modulo $p$, center its integer coefficients, and reject if
any coefficient has absolute value greater than $U$. Apply the rational
inverse $A^{-1}$ and check

$$
                 x\in L,\qquad x\ne0,\qquad q(x)\le B.       \tag{14}
$$

Original congruences or additional original constraints are checked here
as well. One may also check (11) directly on each accepted word by modular
exponent reduction; it does not require materializing $e$.
The inverse $A^{-1}$ is applied over the rationals **after** centered
integer lifting. The prime therefore need not avoid its denominators or
the index of $A(L)$ in $R^r$.

For any actual capped word with $y_j\ne0$, (7) makes the pivot a unit,
its two roots occur in the complete lists, and (13) recovers its exact
residue coordinates. Centering recovers the original bounded coefficients
uniquely, so $A^{-1}$ recovers its original word. Conversely every accepted
candidate satisfies (11) and (14). Thus one tuple has an exact finite
preimage list through the original cap, with nonzero pivot, of size at most
$4n^2$. Trying all $r$ pivots covers every nonzero capped word for which
the corresponding correct modular tuple is supplied.

## 6. Costs and the remaining acquisition condition

After prime and frame acquisition, each tuple costs

$$
       \operatorname{poly}\bigl(n,r,\log p,
                 1+\log(h+1),\beta\bigr),                   \tag{15}
$$

with a fixed polynomial exponent, where $\beta$ includes the written
original input and acquired frame. Field elements have $n/2$ coefficients
modulo $p$; $Q$ itself has $O(n\log p)$ bits. Rational inversion and
original-coordinate checks have the usual polynomial bit cost in this
written data. The $r$ pivot choices and the number and written size of
supplied tuples are charged. With $U\le121D^3$, prime acquisition costs
polynomial dimension time; the earlier quantum short-frame preparation
retains its separately stated quasipolynomial dimension cost times a fixed
polynomial in original bits.

In particular, the decoder has **no numerical dependence on $e=2^h$**.
For units, powers can be evaluated after computing $2^h\bmod(Q-1)$
by modular integer exponentiation with binary exponent $h$.
Zero components are handled explicitly as zero for positive powers,
rather than interpreting a reduced zero exponent as $0^0$.
No coefficient alphabet $n^{e-1}U^e$, expanded symmetric power, powered
ideal, or quantum source at a lifted rank is constructed.

This does not remove the cost or coverage obligation for **supplying** the
modular tuples (11). If they are given by finite-field rational charts,
their actual finite-field image coverage, denominator conditions, parameter
counts, and prefix-search rank or degree costs must be proved and charged.
The characteristic-independent prefix argument in
[ALGEBRAIC_CHART_SEARCH](../../ALGEBRAIC_CHART_SEARCH.md) can be used with
its stated finite-field implementation costs. The explicit
[finite-field circuit-rank implementation](CIRCUIT_PREFIX_RANK_READOUT.md#the-same-operation-over-a-supplied-prime-field)
uses identity tests over an acquired extension of the supplied prime field.
With $N=nr$ coefficient labels, alphabets $\mathbb F_p$, written chart
circuits of size $S$, and a final formal prefix-rank cap $R_0$, it costs
$\operatorname{poly}(S,N,p,R_0,\log(1/\delta))$. A completed list has
at most $R_0$ tuples. Composing it with the present decoder gives at most
$4n^2R_0$ original candidates per pivot, with bounded-error coverage and
exact output checks. All pivot charts and their construction are charged.
This tests formal rank over $\mathbb F_p$, not a quotient-ring rank, and
does not justify reduction of characteristic-zero image coverage.
Each $Z_i$ has $n$ scalar coefficients modulo $p$; enumerating all tuples
would cost $p^{nr}$ and is not made affordable by the short decoder.

In particular, a characteristic-zero parameter witness need not survive
at this input-acquired prime. Even the integral chart $P(t)=pt$, $Q(t)=1$
represents the label one over $\mathbb Q$ but loses it after reduction
modulo $p$. Denominator failures and base points give additional reasons
that an unrestricted chart cannot be silently reduced. A separate modular
coverage theorem, or an explicitly justified good-reduction construction,
is needed for such an application.

The present result therefore gives an unconditional, uniformly bounded
physical decoder for supplied modular power data. It preserves the
original metric and nonfree membership, and handles arbitrarily large
binary-written $h$. It does not yet provide the all-input acquisition and
global minimum-selection operation required for unconditional
quasipolynomial exact SVP. The field-degree case $n=2$ is outside this
statement and may be handled separately by Gaussian arithmetic.

## 7. Compile the root branches before searching the small original alphabet

The preceding composition first lists the $N=nr$ scalar coefficients of
$Z$ over all of $\mathbb F_p$, then decodes each listed tuple. There is a
second composition: put a covering set of root branches inside the chart
and search the original readings directly. Its alphabet is $[-U,U]$,
embedded injectively in $\mathbb F_p$, rather than all $p$ labels.

For $m>1$, use the projector and odd inverse

$$
 E=N_2(N_2^{-1}\bmod m),\qquad
 d_0=(2^h\bmod m)^{-1}\bmod m.
$$

In either field define $N_2$ polynomial branches

$$
 t_k(c)=c^{E d_0}\zeta_\pm^k,\qquad 0\le k<N_2.             \tag{16}
$$

For $m=1$, instead put $t_k(c)=\zeta_\pm^k$. If $c\ne0$ and
$t^{2^h}=c$, then the odd component of $t$ equals $c^{Ed_0}$;
its remaining component is some $\zeta_\pm^k$. Thus every actual root
occurs among (16), for every $h\ge0$. Some branches need not themselves
satisfy the root equation. Retaining them gives a covering family and
avoids having to enforce that equation before readout.

For each pair $(k_+,k_-)$, use the field-coordinate polynomial circuits

$$
 Y_i^{(\pm)}(Z)
   =Z_i^{(\pm)}\,
     t_{k_\pm}(Z_j^{(\pm)})\,
     (Z_j^{(\pm)})^{Q-2}.                                 \tag{17}
$$

Combine them by the fixed linear CRT map into $N$ scalar coefficients.
On actual $F_\pm$ points with nonzero pivot, the last factor is the
inverse of $Z_j^{(\pm)}$, so (17) agrees with (13) on the correct
root branch. Field multiplication in a fixed polynomial basis is a
polynomial map over $\mathbb F_p$. Repeated squaring constructs (16)--(17)
with circuit size polynomial in $n,r,\log p$ and the written length of
$h$. The exponents $Ed_0$ and $Q-2$ have $O(n\log p)$ bits. Computing
$2^h\bmod m$ uses binary $h$ and never materializes $2^h$.

This is a polynomial map on scalar coordinates, not a generic inversion
operation after extending the parameter field. In particular,
$F_\pm\otimes_{\mathbb F_p}\Omega$ may split for a PIT extension
$\Omega$, and $c^{Q-2}$ need not invert a generic nonzero element there.
No such identity is asserted. At a parameter witness representing an
actual target tuple $Z\in\overline R^r$, its scalar coefficients lie in
$\mathbb F_p$, where the required identities do hold. Other parameter
values can only add candidate readings to the covering search.

Now supply a finite-field rational chart for $Z$, allowing algebraic
parameter witnesses as in the prefix theorem. Compose its scalar
coordinate circuits with each of the at most $4n^2$ maps (17).
Rational-function numerators and denominators can be maintained as shared
division-free circuits. Only products of the original chart denominators
occur; their nonvanishing at each true witness is retained. There is no
new division by a symbolic field element.

Apply [finite-field circuit-prefix search](CIRCUIT_PREFIX_RANK_READOUT.md#the-same-operation-over-a-supplied-prime-field)
to these $N$ output coordinates using the distinct labels
$-U,-U+1,\ldots,U$ modulo $p$. For branch $\alpha$, let $S_\alpha$
be its written circuit size and $R_\alpha$ a cap on its final formal
prefix rank. If every search completes within its cap, the total cost is

$$
 \sum_\alpha
 \operatorname{poly}\!\left(
 S_\alpha,N,2U+1,R_\alpha,\log p,
 \log(4n^2/\delta)\right),                                \tag{18}
$$

plus prime/frame acquisition and original-word checks. The fixed
polynomial includes circuit construction and written labels. A completed
search returns at most $\sum_\alpha R_\alpha$ reading tuples.
The true reading of every covered capped word appears on at least one
branch, except with the allocated total PIT error $\delta$.
Recover its integer labels in $[-U,U]$, apply $A^{-1}$ over the rationals,
and check (14). Every returned word is physically valid on every run.
Unlike the exact per-tuple root list of Section 5, the composed branch
search may return extra words not represented by the original tag chart.
These extra valid words are harmless when selecting the least energy
from a family known to contain a global minimum.

The rank caps in (18) belong to the **composed reading charts**. A small
rank for the old $Z$-chart does not automatically bound them. This
composition removes numerical $p$ from the enumerated alphabet, but does
not remove its possible effect on the formal ranks. It also does not
repair characteristic-zero coverage under arbitrary chart reduction.
For the specific scalar multiplicative families in
[the all-prime toric compiler](TORIC_CHART_ALL_PRIME_READOUT.md), that
coverage is established separately; its direct tuple enumeration retains
the explicitly charged numerical-$p$ cost.
