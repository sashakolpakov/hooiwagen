# Generated phases: exact optimization and the remaining selection problem

Alexander Kolpakov

Independent proof audit, 7 December 2026. The algorithm in
[PHASE_PROFILE_SELECTION.md](PHASE_PROFILE_SELECTION.md) passes the algebra,
precision and output-size checks below. It optimizes a specified line, positive
profile and multiplicative phase family. These are inputs to the operation; the
audit does not infer that they contain an unrestricted shortest vector. No new
numerical experiment or quantum implementation was run.

## A finite computation despite unbounded exponents

Use the primary note's notation: $I=\{d:dv\in L\}$, $W=k/h_v$,
$\delta_j=\beta_j/\bar\beta_j$,
$V_{Pj}=v_P(\delta_j)$, and
$H_P=2v_P(I)-v_P(W)$. The generators $\beta_j$ are arbitrary elements of
$K^\times$, not necessarily norm-one elements. For exponent vector $a$,
the phase is $\Gamma(a)=\prod_j\delta_j^{a_j}$.

A feasible multiplier has
\[
 d^2=rW\Gamma(a),\qquad d\bar d=rW,
 \qquad q(dv)=r\operatorname{av}_K(k).
\]
At an odd rational prime, the minimum feasible exponent of $r$ is
\[
 z_p=\max_{P\mid p}(H_P-V_Pa),
\]
provided the displayed valuations of $W\Gamma(a)$ have compatible parity.
Since $H_P\equiv-v_P(W)\pmod2$, this maximum has the required parity.
At a conjugation-fixed prime the phase valuation is zero; the same formula
and parity test still apply.

At the dyadic primes $\pi$ of $K$ and $\lambda$ of $F=K^+$,
$v_\lambda(\beta\bar\beta)=v_\pi(\beta)$. Thus the remaining square test is
\[
 (n/2)z_2+v_\lambda(W)-\sum_j a_jv_\pi(\beta_j)=0\pmod2.
\]
For $n\ge4$, changing $z_2$ cannot repair a failed parity, and the least
membership exponent is optimal. For $n=2$, precisely the lower membership
exponent and its successor suffice. The use of the real dyadic field's odd
class number and square positive units is justified by the Weber results
already sourced in [the profile-ratio audit](PROFILE_RATIO_DENOMINATOR_AUDIT.md).
It does not assume that the real class number is one.

Solving the parity equations gives a binary exponent vector, when one exists.
Its exact rational cost $r_*$ has polynomial bit length. The conjugate-prime
lower bounds $b_p$ in the primary note give a common rational $r_0$, with

\[
 r/r_0=\prod_{p\text{ odd}}p^{z_p-b_p}\in\mathbb Z_{\ge1}.
\]

Consequently every improvement over $r_*$ has
$0\le z_p-b_p\le D=\lceil\log_2(r_*/r_0)\rceil$.
The value $D$, not just its bit length, is polynomial in the input size.
This is a bound produced by the input itself; no external energy cap or
enumeration of exponent vectors is needed.

In the mixed integer program, positive objective coefficients ensure that all
continuous prime-cost variables attain their least feasible values. Those
values are integers once the phase exponents are integral. If their products
are bounded by $2^M$, two different products have logarithms differing by
at least $2^{-M-1}$. The stated rational approximations to the logarithms
therefore preserve the exact order. Their precision is polynomial in the
written input size. This is not a real-arithmetic oracle.

The integer-programming parameter is the number of coupled integer variables,
not the number of prime-cost inequalities. Lenstra's mixed-integer extension
already allows arbitrarily many continuous variables with a fixed integer
dimension. The primary note's conservative $2^{O(u^3)}\operatorname{poly}(S)$
bound is consistent with this use. The cited later formulation gives
$u^{O(u)}\operatorname{poly}(S)$.
[Lenstra, §5](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf)
· [Nguyen–Rothe, Theorem 1](https://link.springer.com/article/10.1007/s10288-026-00628-z)

An optimizer can have exponents of enormous numerical magnitude. Expanding
$\prod\beta_j^{a_j}$ would not justify polynomial output cost. The proposed
reconstruction avoids it. The bounded vector $y=Va$ supplies a polynomial-bit
odd integer $A$ clearing the denominators of $\Gamma(a)$. Every complex
embedding of $\Gamma(a)$ has modulus one, so inverse Fourier transformation
bounds each power-basis coefficient of $A\Gamma(a)$ by $A$. All
$\delta_j^{\pm1}$ are integral at the dyadic prime. Binary powering modulo
$2^bR$, with $2^b>2A$, followed by centered reconstruction therefore
recovers the phase exactly in polynomial bit time.

Factoring $T^2-rW\Gamma(a)$ over $K$ gives $d$. Positivity and
$\Gamma(a)\bar\Gamma(a)=1$ force $d\bar d=rW$, and then
$d/\bar d=\Gamma(a)$. Hence
$d/\prod\beta_j^{a_j}\in F^\times$, as required by the original domain.
The final membership and energy tests take place in the original lattice.
[Polynomial factorization over number fields](https://ir.cwi.nl/pub/2541)

## The integer dimension can be reduced to valuation rank

Fix one component and its dyadic parity contribution. Write its parity
solutions as $a=a_0+Qz$, with $Q\mathbb Z^s$ a full-rank integer lattice.
Compute a column-Hermite basis $B$ for $VQ\mathbb Z^s$, together with
preimages. All possible valuation vectors are exactly

\[
             y=Va_0+Bb,\qquad b\in\mathbb Z^t,
             \qquad t=\operatorname{rank}_{\mathbb Q}V.
\]

The cost and membership inequalities depend only on $y$. Substitute this
formula into the same mixed integer program. The bounds on $y$, an
invertible $t$-row minor of $B$, and determinant bounds give a common
polynomial-bit box for $b$. Stored preimages recover an admissible $a$,
including its prescribed parity. Phase torsion does not affect membership
or energy, but the reconstructed exponent representative still belongs to
the supplied family.

Thus one may replace the component's generator count by its rational
valuation rank. Rank-zero components require only their parity test. This
is a deterministic reduction of the actual integer program; it does not
assume that the rank is small on arbitrary source inputs.

## What independent prime-pair moves omit

Let $(P_i,\bar P_i)$, $1\le i\le s$, be distinct nonfixed conjugate
pairs. Put $g_i=[P_i/\bar P_i]$ in the ordinary ideal class group and

\[
 \Lambda=\{a\in\mathbb Z^s:\sum_i a_i g_i=0\},\qquad
 o_i=\operatorname{ord}(g_i).
\]

The divisors of norm-one elements supported on these pairs are exactly
$\prod_i(P_i/\bar P_i)^{a_i}$, $a\in\Lambda$. To check the converse,
take a generator $z$ of such a principal divisor. The element $z\bar z$
is a totally positive real unit. Write it as $\epsilon^2$, and use

\[
                  u=z/\epsilon,\qquad u\bar u=1.
\]

The divisor kernel consists of roots of unity. Every $u$ is a phase
$\beta/\bar\beta$: take $\beta=1+u$ unless $u=-1$, when
$\beta=i$ works. Additional primes of $\beta$ cancel from its phase.
For the torsion kernel itself, $\beta=1+\zeta$ supplies phase $\zeta$;
$\beta=\zeta$ supplies only $\zeta^2$.

All principal single-pair moves generate only

\[
 \Lambda_{\rm axis}=\bigoplus_i o_i\mathbb Ze_i,
 \qquad
 \Lambda/\Lambda_{\rm axis}
 \simeq\ker\left(\bigoplus_i\mathbb Z/o_i\longrightarrow
                         \langle g_i\rangle\right).                 \tag{1}
\]

Unlimited powers, uphill intermediate words and additional single-pair
moves at other primes do not remove these coordinate residues. The
order-17 examples in the existing class certificates therefore give a
real omission of possible phases. This is a statement about the move
group, not a lower bound for an arbitrary Gram-dependent algorithm.
[Verified order and prime classes](../../PRESCRIBED_NORM_HARDNESS.md)
· [Order certificate](../../WITTPIC_ALLOCATION.md)

There is also an upper bound that prevents overinterpreting $1$. Set
$H=\langle g_i\rangle$ and

\[
             r=\max_\ell\dim_{\mathbb F_\ell}(H_\ell/\ell H_\ell).
\]

Then $1$ has generators supported on at most $r+1$ pairs. For each
prime $\ell$, select $r_\ell$ coordinate images generating
$H_\ell$, using Nakayama's lemma. Express every other coordinate image
using those selected coordinates, producing a relation on at most
$r_\ell+1$ sites. After eliminating the other coordinates, the remaining
kernel lies on the selected sites. Coordinatewise CRT embeds these
primary relations into $\bigoplus_i\mathbb Z/o_i$ without enlarging
support. Lift to $\mathbb Z^s$ and add the singleton relations.

In particular, a cyclic charge group permits support-two relations,
irrespective of its order. If all $s$ charges equal one element of prime
order $\ell$, $1$ is $(\mathbb Z/\ell)^{s-1}$: a fixed menu covering
every phase class needs $s-1$ independent joint generators, but each can
have support two. These relations may still form one large connected
optimization component. Neither the class-group order nor sparse
generating relations alone bound that component's valuation rank.

This support theorem is algebraic. It does not itself compute principal
generators with controlled height. The repository has a separately priced
bounded-error quantum relation-lattice procedure on specified primes;
its arithmetic and output guarantees must be charged if used.
[Specified-support relations](../../DYADIC_SPECIFIED_PRIME_RELATIONS.md)

## Why the profile-denominator bound is not a phase-width bound

A norm-one multiplier preserves $h=x\bar x$; a rational multiplier
rescales it by a rational square and still preserves $h/\tau h$.
The large-denominator theorem for that real ratio therefore concerns the
acquisition of profiles. In the primary algorithm arbitrary $\beta_j$
also change the real part, but the final profile is constrained to a
fixed rational ray. Nothing in the denominator count bounds the number
of generators required to reach that ray from a particular seed.

A large norm can come from one large prime or one large exponent. Even
a lower bound on the squarefree denominator norm does not force many
supporting primes without an upper bound on their individual norms.
Conversely, one supplied dense phase can encode an entire joint
correction. A lower bound for a fixed or bounded-support menu must not
be read as a lower bound against acquiring such a phase from the input.
[Profile-denominator theorem and scope](SHORTEST_PROFILE_RATIO_IDEALS.md)

## The Gaussian median removes a guide, but not the sector condition

The subsequent [Gaussian median descent](GAUSSIAN_PHASE_MEDIAN_DESCENT.md)
also passes its arithmetic audit. It works without a named real profile,
but searches the sector $\mathbb Q(i)^\times F^\times$ in a specified
field chart. If an anchor $v$ is used to form that chart, this means the
sector $v\mathbb Q(i)^\times F^\times$ in the original line.

For $p\equiv1\pmod4$, pair the primes of $K$ over each real prime and
orient them by a chosen Gaussian prime. Let $d_{\mathfrak p}$ be the
valuation difference of $I$, and $h_p$ the corresponding Gaussian
phase exponent of $x=et$. With $A=(x)I^{-1}$ integral,

\[
 \log NA\ge\sum_{\mathfrak p\mid p}
 f_{\mathfrak p}|h_p-d_{\mathfrak p}|\log p
 \ge {n\over4}|h_p-M_p|\log p,
\]

where $M_p$ is a weighted median. The weights sum to $n/2$; at least
half are on the opposite side of the median from $h_p$. AM–GM in the
actual metric gives $NA\le(B/g)^{n/2}$, hence

\[
                \prod_{p\equiv1\ (4)}p^{|h_p-M_p|}
                    \le(B/g)^2.                                  \tag{2}
\]

This also counts new primes not dividing the input ideal. Enumerate a
correction integer $d\le X=\lfloor(B/g)^2\rfloor$ and choose a sign for
each distinct prime divisor. The number is at most
$\sum_{d\le X}2^{\omega(d)}\le X(1+\log X)$.
The Gaussian dyadic factors introduce no additional queries: for

\[
             1+i=\zeta_8\sqrt2,
\]

the rotation preserves the metric and ideal, while $\sqrt2\in F$ is
absorbed by the real variable. The same holds for Gaussian units. The
rounded relative-norm mean in the primary note is an alternative valid
center: for integral $h$ and a nearest integer $M$ to $a$,
$|h-M|\le2|h-a|$. It gives the same bound $2$.

At the universal cap $B=ng$, the phase menu is polynomial, including
all rejected corrections. This is a genuine removal of the supplied
guide within that sector. Two remaining requirements cannot be dropped:

* The child $J_h=(e_h^{-1}I)\cap F$ is a totally real ideal with a
  positive trace metric. Its dimension is $n/2$, but it has no inherited
  irreducible isometric scalar of order $n$. Nontrivial multiplication
  by a real field element is generally self-adjoint, not isometric.
  The existing small-rank CM solver therefore does not price these
  queries merely because their degree is smaller.
* The sector can contain no global minimum, even after allowing all
  original scalar rotations and any proper phase field. In
  [FULL_DEGREE_PHASE_PAIR.md](../../FULL_DEGREE_PHASE_PAIR.md), the free
  unary lattice has precisely the minima
  $\zeta^j f,\zeta^j\bar f$, with $f=1-\zeta+\zeta^3$, up to signs.
  For every $j$, $\zeta^j f/\bar f$ generates $K$. Thus the phase
  of every minimum, including all its root twists, generates $K$.
  If a minimum were $et$ with $e$ in a proper conjugation-stable
  subfield $E$ and $t\in F$, its phase would be $e/\bar e\in E$,
  a contradiction. In particular the Gaussian sector based at $1$
  misses the entire shell. This family is easy by other methods; it
  tests sector coverage, not the complexity of SVP.

An adaptive anchor could evade the second example. Its acquisition and
the resulting real-child cost need a uniform proof. The precise remaining
problem is to obtain a line and searchable sectors containing a minimum,
with a bounded total cost on every marked Gram input. The generated-phase
algorithm removes exponent enumeration and unbounded-output concerns
once its data are supplied; the median operation removes a guide within
a chosen sector. Neither gives the missing unrestricted acquisition.
The general exact-SVP target remains open.

## Small CM fields: construction cost and child-query count

The extension [SMALL_PHASE_FIELD_LIST.md](SMALL_PHASE_FIELD_LIST.md) passes
the same audit without assuming that the lower CM field $E$ is principal.
Here $m=[E:\mathbb Q]$, $d=n/m$, and $Y=B/g$. Weighted medians in the
fibers over $E$ give the proposed phase ideal
\[
       (u)=U_0D/\bar D,\qquad N_ED\le Y^m.
\]
The number of integral-ideal proposals is at most
$Y^{2m}\zeta(2)^m$. Scanning prime ideals and constructing and rejecting
proposals is included in the $n^{O(m)}\operatorname{poly}(S)$ bound at

\[
                         B=ng.
\]

For a specified embedded field, $O_E=R\cap E$ and its multiplication
table are computed by integer linear algebra. Every proposed $U$
satisfies $U\bar U=O_E$; the prescribed-generator test applies to this
polarized ideal even if it is nonprincipal. It reconstructs a norm-one
generator or rejects. This uses the already cited Lenstra–Silverberg
algorithm, not a principal-ideal-ring assumption.

The stricter relative-norm filter gives, for any two surviving phases,
\[
 N_E\operatorname{den}(u/u')\le Y^m.
\]
For $u\ne u'$, the nonzero principal ideal of $1-u/u'$, multiplied
by its allowed denominator ideal, is integral. Therefore
$|N_E(1-u/u')|\ge Y^{-m}$. At least one of the $m/2$ complex chords
has length at least $1/Y$. On the product of circles, open angular boxes
of side $1/Y$ about the phases are disjoint. Thus at most
\[
                         (2\pi Y)^{m/2}
\]
distinct phases need real-ideal calls. This bounds calls after filtering;
it does not replace the larger construction bound.

The Gaussian improvement to $\lfloor\pi Y\rfloor$ calls needs the
canonical representatives of the Gaussian proof, or explicit reuse under
scalar rotations. Deduplicating identical phases alone does not suffice:
at $n=4$, $I=R$, $Y=1$, all four phases $1,i,-1,-i$ pass the filter.
They give four different real lines but only one rotation class, since
$\zeta_8^2=i$. The general circle bound allows four; the Gaussian
$\lfloor\pi\rfloor=3$ bound requires sharing that one query.

More generally, if $E\subsetneq K$, every root of unity in $E$ is a
square of a root in $K$. If $u'=\xi u$ and $\rho^2=\xi$, then
\[
                          e'F=\rho eF.
\]
Multiplication by $\rho$ preserves $I$ and its metric and explicitly
transports a child witness. Thus one query per reconstructed phase ideal
suffices for a proper $E$. At $E=K$ there are at most two such rotation
classes. This is a normalization of a computed list, not acquisition of
a missing phase. The primary notes were informed of the qualification.

## An arbitrarily accurate anchor can still miss every proper phase field

The full-degree example gives a stronger exact consequence. Let $G$
be the Gram from [FULL_DEGREE_PHASE_PAIR.md](../../FULL_DEGREE_PHASE_PAIR.md),
in any dyadic degree $n\ge64$. Its roots have energy $67$; its entire
minimum shell consists of root multiples of $f=1-\zeta+\zeta^3$ and
$\bar f$, with energy $63$ and coefficient energy $3$. Every word
outside that shell and the roots has $G$-energy at least $66$ and
coefficient energy at least $2$, whether or not it is an algebraic unit.

For any integer $M\ge1$, form the integral positive invariant Gram
\[
                 A_M=(4M-1)\operatorname{Id}+(2M+1)G.
\]
The three exhaustive cases give
\[
\begin{array}{c|c}
 \text{words}&q_{A_M}\\ \hline
 \zeta^j f,\ \zeta^j\bar f&138M+60\\
 \text{roots of unity}&138M+66\\
 \text{all remaining nonzero words}&\ge140M+64.
\end{array}
\]
Consequently the exact shortest shell is unchanged, and the available
anchor $1$ satisfies
\[
 {q_{A_M}(1)\over\mu(A_M)}
       =1+{1\over23M+10},\qquad q_{A_M}(1)-\mu(A_M)=6.
\]
Nevertheless every relative winning phase still generates the full
field $K$, even after arbitrary root twists. No proper CM field $E$
therefore supplies a winner in $E^\times F^\times$ relative to this
anchor. Choosing $M$ with a polynomial-bit binary description makes
the relative error as small as any prescribed inverse exponential in
those bits. Positivity of the two coefficients in $A_M$ and the three
exhaustive cases prove the assertion for all words, without a new finite
enumeration.

This rules out a bridge based solely on how close the anchor's energy is
to the minimum. It does not rule out an input-dependent operation that
changes the anchor using other arithmetic or metric information. The
minima of this control are explicitly known, so it gives no complexity
lower bound for general SVP.

## A polynomial scale budget does not remove phase allocation

There is a separate all-input bound for conformal improvement of a
supplied lattice word. Let $w\ne0$ lie in $L$, put
$I=(L:w)\supseteq R$, $C=I^{-1}\subseteq R$, and let $d\ge1$
be the rational content of $C\bar C$. Thus
$C\bar C=dD_0$ for an integral ideal $D_0$ of rational content one.
If $z\in I$ and $z\bar z\in\mathbb Q_{>0}$, then

\[
 A=(z)C\subseteq R,\qquad
 A\bar A=(z\bar z)C\bar C=(d z\bar z)D_0.
\]

Integrality and content one force $d z\bar z=t\in\mathbb Z_{>0}$.
Hence every strict improvement, and the original feasible word, are
among the scales $1\le t\le d$, with cost
$q(zw)=(t/d)q(w)$.

Write $h_w$ for the Hermitian profile and $g_{\rm line}$ for the
squared normalized determinant of $L\cap Kw$. Since

\[
 g_{\rm line}=\operatorname{GM}_K(h_w)(NI)^{2/n},
 \qquad q(w)=\operatorname{av}_K(h_w),
\]

integrality of $D_0$ and AM–GM give

\[
 d\le(NC)^{2/n}\le {q(w)\over g_{\rm line}}.
\]

For a first word supplied by Theorem B(b), its length bound and the
least normalized-determinant bound on every scalar line imply
$q(w)/g_{\rm line}\le\Phi_D^2$, where $D$ is the ordinary source
dimension and $\Phi_D=(\sqrt D+7)^2/(2\pi)$.
Thus the number of rational scales is polynomial in the dimension,
independent of the raw input height. This is a bound on the scales,
not on all possible phases.
[Released bound and previous use](DENSE_FIRST_WALL_AUDIT.md#a-priced-dense-quantum-move-at-the-endpoint)

For a fixed $t$, put $H_t=(t/d)C\bar C=tD_0$. A phase allocation is
an integral ideal $A$ with $A\bar A=H_t$. Test each allocation by
the prescribed-generator problem for $AC^{-1}$, with target absolute
square $t/d$. At self-conjugate primes the allocation is forced or
inconsistent. At a nonfixed pair with common exponent $e_P$ in $H_t$,
there are $e_P+1$ choices. Every odd prime ideal of $R$ has residue
field containing a primitive $2n$-th root, so its norm is at least

\[
                         2n+1.
\]

As $NH_t\le(NC)^2\le\Phi_D^{2n}$,

\[
 \sum_{\{P,\bar P\}}e_P\log NP\le n\log\Phi_D,
 \qquad
 \prod_{\{P,\bar P\}}(e_P+1)
 \le 2^{n\log\Phi_D/\log(2n+1)}.
\]

For fixed ring rank $r$, $D=rn$, and the last expression is
$2^{n+O_r(n/\log n)}$. Quantum search gives a bounded-error fallback
of $2^{n/2+O_r(n/\log n)}$, apart from polynomial factors and the
published preparation cost. A returned word is exactly verified.
Certifying that all lower scales fail is not a zero-error consequence
of Grover search; the probability of missing a better allocation must
be included. No quantum computation was run here.

Even exact optimization over every conformal ray furnished by a valid
short frame need not reach a global minimum. On the family $A_M$ above,
the $n$ power-basis roots are independent and all have $I=R$, hence

\[
                         C=R,\qquad d=1.
\]

Their unrestricted conformal minima therefore equal their original
energy $138M+66$. The true minimum is $138M+60$. The source identity
$4G=51\operatorname{Id}+P(J)^*P(J)$ gives

\[
 \lambda_{\min}(A_M)\ge(118M+47)/4,
 \qquad {138M+66\over g(A_M)}<5.
\]

For $n\ge64$ this is well inside the B(b) frame guarantee. Thus the
entire root frame is an allowed output under the published bounds.
This does not assert that a particular implementation outputs it.
It shows that those bounds, followed by any number of profile-preserving
completions of the individual outputs, do not prove minimum coverage.
The three-term word $f$ repairs this easy control; a uniformly priced
profile-changing operation on arbitrary inputs remains unproved.
