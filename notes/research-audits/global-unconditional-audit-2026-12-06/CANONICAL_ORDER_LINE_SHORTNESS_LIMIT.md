# Small canonical order discriminant does not force a short order-line word

For every fixed \(\eta>0\), there are free integral unimodular binary
dyadic modules whose **actual first canonical invariant-square piece**
acquires a split quadratic order \(O\) satisfying
\[
 D^{1/n}\leq\min\{1+\eta,2^{1/6}\},
 \qquad
 \lambda_1\bigl(P(O)\bigr)^2
       =\Omega_\eta\!\left(\frac{\sqrt n}{\log n}\right).
 \tag{1}
\]
Here \(D=N_{K/\mathbb Q}\operatorname{disc}_R(O)\),
\(P(a)=a-\operatorname{Tr}_{E/K}(a)/2\), and the order-line metric is
\(H_M(t,u)=2\operatorname{Tr}_{E/K}(tu^\dagger)\), exactly as in the
[trace-profile menu](TRACE_PROFILE_CODIFFERENT_MENU.md#a-short-discriminant-line-word-would-compress-the-value-menu).
The lower bound is on **raw squared energy** in this specified metric.
It exceeds every fixed polylogarithm as \(n\) grows.

The construction is confined to the **split algebra \(E=K\times K\)**.
In fact, **no constant-profile-six word exists in this family**, by the
denominator test in Section 6 below. Thus it does not refute a short-order-line
theorem conditioned on a positive profile-six query. It also gives no
lower bound against arbitrary corrections, other measurements, or exact
SVP algorithms. The nonsplit CM-field question remains separate.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review of the construction, the strengthened coupled-
denominator proof, and the acquired exclusion pretest with its
unitary-class contrapositive in Section 6, and returned PASS.
No mathematical program, source call, experiment, import, build or replay
was executed.

## 1. Parameters and a polynomial-size prime supply

Let \(n\geq4\) be a power of two,
\(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathcal O_K\). Write
\[
 q_0(f)=\operatorname{av}_K(f\bar f)
       =\sum_{i=0}^{n-1}f_i^2
 \quad\text{for }f=\sum_i f_i\zeta_{2n}^i\in R.
\]
The coefficient lattice \((R,q_0)\) has covolume one. For an
\(R\)-lattice of rank \(j\), use the squared normalized determinant
\[
 \delta(A)=\operatorname{nd}(A)^2
         =(\det G_A)^{1/(nj)}.
 \tag{2}
\]

Choose the least prime \(p\equiv1\pmod{2n}\). Then
\(p\geq2n+1\), and there are effective absolute constants with
\(p\leq C(2n)^{5.18}\). This is the primary least-prime theorem of
[Xylouris, *On the least prime in an arithmetic progression and estimates
for the zeros of Dirichlet L-functions*, Acta Arithmetica 150 (2011),
Theorem 1.1](https://www.impan.pl/shop/en/publication/transaction/download/product/83078).
Scanning the progression with exact primality tests therefore costs
polynomial time in the numerical \(n\). A primitive \(2n\)-th root
in \(\mathbb F_p\) can also be found by polynomial numerical search.
No unproved prime-distribution hypothesis is used.

All \(n\) primes of \(R\) above \(p\) have degree one. Complex
conjugation pairs their evaluation sites \(r\) and \(r^{-1}\), with
no fixed site. Put
\[
 \varepsilon=\min\left\{
       \frac{\log(1+\eta)}8,\frac{\log2}{48}\right\},
 \quad
 m=\left\lfloor\frac{\varepsilon n}{\log p}\right\rfloor,
 \quad
 B=\left\lfloor
       \sqrt{\frac{m}{4\log(2n+1)}}\right\rfloor.
 \tag{3}
\]
All logarithms here are natural. We consider sufficiently large \(n\)
at this fixed \(\eta\), so \(1\leq B\), \(1\leq m<n/2\), and
\(B<p^2\).

Choose a uniformly random \(m\)-element subset of the \(n/2\)
conjugate prime pairs, and let \(\mathfrak P\) be the product of all
\(2m\) selected prime ideals. Thus
\[
 \overline{\mathfrak P}=\mathfrak P,
 \qquad T=N\mathfrak P=p^{2m},
 \qquad
 T^{2/n}\leq e^{4\varepsilon}\leq2^{1/12}.
 \tag{4}
\]
The prime, ideal arithmetic, CRT data and marked lattice presentations
below all have polynomial written size in \(n\). Constructing the input
for any selected subset takes polynomial time. This is a distributional
existence construction; no polynomial-time certificate that a sampled
subset has the short-word exclusion below is asserted.

## 2. Finite-field support and the short-word exclusion

We need only a product-support uncertainty bound, valid over this finite
field. Let \(0\ne f\in\mathbb F_p[X]/(X^n+1)\) have \(s\) nonzero
coefficient slots and \(r\) nonzero values at the roots of \(X^n+1\).
The span of its \(n\) negacyclic shifts is the image of multiplication
by \(f\). Since the roots are distinct and lie in \(\mathbb F_p\),
evaluation diagonalizes this map and its rank is \(r\).

Choose a basis consisting of \(r\) of the shifts. The union of their
coefficient supports is all \(n\) slots: otherwise every vector in
the span would vanish at a missing slot, although shifting any nonzero
coefficient of \(f\) into that slot gives a contradiction. Each basis
shift has support size \(s\). Consequently
\[
                         rs\geq n.                 \tag{5}
\]
This proof does not use a characteristic-zero Fourier inequality, a
prime-length Fourier matrix, or a nonvanishing-minors assumption.

Now fix a nonzero \(f\in R\) with \(q_0(f)\leq B\). Its reduction
modulo \(p\) is nonzero, since every coefficient has absolute value
at most \(\sqrt B<p\). Its coefficient support has size \(s\leq B\).
By (5), at least \(n/s\) evaluation sites are nonzero, so at least
\(n/(2s)\) conjugate pairs contain a nonzero site. Membership
\(f\in\mathfrak P\) requires every selected pair to avoid these pairs.
Sampling without replacement therefore gives
\[
 \Pr[f\in\mathfrak P]
    \leq(1-1/s)^m\leq e^{-m/s}\leq e^{-m/B}.
 \tag{6}
\]
If fewer than \(m\) permissible pairs exist, the probability is zero
and the bound still holds.

There are at most \((2n+1)^B\) integer coefficient words through this
energy: \(\sum_i|f_i|\leq\sum_i f_i^2\leq B\), so each word is a sum
of \(B\) signed coefficient unit vectors, allowing zero terms for
padding. This is an upper bound, not a unique encoding. A union bound
and (3) yield
\[
 \begin{aligned}
 \Pr[\exists\,0\ne f\in\mathfrak P:q_0(f)\leq B]
 &\leq\exp\{B\log(2n+1)-m/B\}\\
 &\leq\exp\left\{-\tfrac32
                    \sqrt{m\log(2n+1)}\right\}.
 \end{aligned}
 \tag{7}
\]
Since \(\log p=\Theta(\log n)\), we have
\(m=\Theta_\eta(n/\log n)\) and
\(B=\Theta_\eta(\sqrt n/\log n)\). In particular good subsets exist,
and their probability tends to one with error
\(\exp(-\Omega_\eta(\sqrt n))\). Fix any such subset. Then
\[
                  \lambda_1(\mathfrak P,q_0)^2>B.
 \tag{8}
\]

## 3. A free integral unimodular graph

At each selected conjugate pair prescribe \(u\equiv1\) at one prime
square and \(u\equiv-1\) at its conjugate prime square. CRT gives
\(u\in R\) with
\[
       u^2\equiv1\pmod{\mathfrak P^2},
       \qquad u\bar u\equiv-1\pmod{\mathfrak P^2}.
 \tag{9}
\]
Define the rank-two module and metric
\[
 L=\{(x,y)\in\mathfrak P^{-1}\oplus\mathfrak P^{-1}:
                        y-u x\in\mathfrak P\},
 \qquad H((x,y),(x',y'))=x\bar x'+y\bar y'.
 \tag{10}
\]
Writing \(y=u x+a\) identifies the module with
\(\mathfrak P^{-1}\oplus\mathfrak P\). The corresponding triangular
coordinate map has determinant one. Its coefficient covolume is
\(T^{-1}T=1\). Its Steinitz determinant ideal is principal, so \(L\)
is free over the Dedekind ring \(R\). This proves freeness without
requiring the sampler to find an \(R\)-basis.

The Hermitian pairing in these coordinates is
\[
 (1+u\bar u)x\bar x'
       +u x\bar a'+\bar u\bar x'a+a\bar a'.
\]
Every term lies in \(R\), using (9) and
\(\overline{\mathfrak P}=\mathfrak P\). Thus its normalized absolute
trace is an integral ordinary metric. Covolume one proves ordinary
Gram determinant one and selfduality. Scalar multiplication by
\(\zeta_{2n}\) is an isometry. Integer normal forms give an ordinary
marked Gram presentation with polynomial bit size.

## 4. The actual diagonal order, its different, and its order line

Let \(E=K\times K\) act diagonally on the two coordinate lanes. The
intersection of \(L\) with either lane is \(\mathfrak P\): at primes
dividing \(\mathfrak P\), the scalar \(u\) is a unit. An element
\((a,b)\in E\) preserving \(L\) must therefore have \(a,b\in R\).
For such an element, the graph condition in (10) is preserved exactly
when \((b-a)\mathfrak P^{-1}\subseteq\mathfrak P\). Consequently its
actual multiplier order is
\[
 O=E\cap\operatorname{End}_{\mathbb Z}(L)
   =\{(a,b)\in R^2:b-a\in\mathfrak P^2\}.
 \tag{11}
\]
Here \(\dagger\) is componentwise conjugation, and the quadratic
\(K\)-involution \(\sigma\) exchanges the components. The order is
\(\dagger\)-stable. The lattice \(I=L\), viewed as an \(O\)-module,
is locally principal: if \(\mathfrak P=(\pi)\) locally at a selected
prime, it is generated over \(O\) by \((\pi^{-1},u\pi^{-1})\).
Away from the selected primes it equals \(R^2\). Thus this is also
the actual invertible-ideal presentation, with metric coefficient
\(\beta=(1,1)\), not an enlargement to the maximal split order.

Locally an order basis is \((1,1),(0,\pi^2)\). The trace difference
of the second generator is \((-\pi^2,\pi^2)\). The usual quadratic
trace-dual calculation gives, globally,
\[
 \begin{aligned}
 \operatorname{Diff}(O/R)&=(-1,1)\mathfrak P^2O,\\
 \operatorname{Diff}(O/R)^{-1}&=(-1,1)\mathfrak P^{-2}O,\\
 \operatorname{disc}_R(O)&=\mathfrak P^4,
       \qquad D=T^4.
 \end{aligned}
 \tag{12}
\]
These identities also follow from the
[endpoint different calculation](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md).
The maximal-order index is \([R^2:O]=T^2\); it need not be
quasipolynomial in \(n\).

The image under the trace-zero projection is precisely
\[
 M=P(O)=\{(j/2,-j/2):j\in\mathfrak P^2\}.
 \tag{13}
\]
For these elements the prescribed metric is
\[
 2\operatorname{Tr}_{E/K}
   \bigl((j/2,-j/2)(\bar j'/2,-\bar j'/2)\bigr)
       =j\bar j'.
\]
Thus \(M\) is isometric to the coefficient lattice
\((\mathfrak P^2,q_0)\). Its exact Hermitian value ideal is
\(\mathfrak P^4\), and
\[
 \delta(M)=T^{4/n}=D^{1/n}
       \leq e^{8\varepsilon}
       \leq\min\{1+\eta,2^{1/6}\},
 \qquad
 \lambda_1(M)^2\geq\lambda_1(\mathfrak P)^2>B.
 \tag{14}
\]
In particular this is the actual image lattice \(P(O)\), not a
different saturation or a rescaled substitute.

## 5. The endpoint plane is the actual first canonical piece

It remains essential to check that (11) is the order produced by the
canonical branch, not merely an unrelated small-discriminant algebra
acting on the input.

Use the invariant tensor square \(\Gamma_R^2L\), with inherited
tensor metric and single scalar marking. In the coordinate model write
\[
 E_0=e_1\otimes e_1,\qquad
 E_1=e_1\otimes e_2+e_2\otimes e_1,\qquad
 E_2=e_2\otimes e_2.
\]
The coefficient metric on \(\Gamma_R^2R^2\) is
\(\operatorname{diag}(1,2,1)\). Let
\(W=K E_0+K E_2\), and let \(S=\Gamma_R^2L\cap W\).

At a selected prime take the graph basis
\(b_1=(1,u)/\pi\), \(b_2=(0,\pi)\). The tensor
\(aE_0+bE_2\) has invariant orbit coefficients
\[
            \pi^2a,\quad -ua,\quad (u^2a+b)/\pi^2
 \tag{15}
\]
in that basis. Since \(u\) is a unit there, integrality is equivalent
to \(a,b\) being integral and \(u^2a+b\in\mathfrak P^2\).
Away from these primes there is no extra condition. Using (9),
\[
 S=\{aE_0+bE_2:a,b\in R, a+b\in\mathfrak P^2\}.
 \tag{16}
\]
Its index in the orthonormal endpoint module \(RE_0+RE_2\) is
\(T^2\). Hence
\[
                   \det G_S=T^4,
                   \qquad\delta(S)=T^{2/n}.
 \tag{17}
\]

For comparison, let \(A\) be any rank-two \(R\)-submodule of
\(\Gamma_R^2R^2\). Write its exterior module as
\(\bigwedge_R^2A=\mathfrak a\,v\), and denote the three Plücker
coordinates of \(v\) by \(v_{01},v_{02},v_{12}\). Every nonzero
\(\mathfrak a v_{ij}\) is an integral ideal. Cauchy--Binet and the
geometric-mean inequality for a sum give
\[
 \begin{aligned}
 \delta(A)^2
 &=N(\mathfrak a)^{2/n}\operatorname{GM}_{\tau}
    \bigl(2|\tau v_{01}|^2+|\tau v_{02}|^2
                         +2|\tau v_{12}|^2\bigr)\\
 &\geq
   2N(\mathfrak a v_{01})^{2/n}
      +N(\mathfrak a v_{02})^{2/n}
      +2N(\mathfrak a v_{12})^{2/n},
 \end{aligned}
 \tag{18}
\]
where zero coordinates are omitted. If \(KA\ne W\), at least one
of \(v_{01},v_{12}\) is nonzero. Therefore
\(\delta(A)\geq\sqrt2\). A noncoordinate plane has at least two
nonzero coordinates and in fact gives \(\delta(A)\geq\sqrt3\).
The weaker uniform bound \(\sqrt2\) is all that is needed.
This is the weighted version of the existing
[Plücker separation argument](../../SEMISTABLE_FRAME_SPLITTING.md#a-proper-destabilizing-space-must-be-a-coordinate-space).

For any rank-two \(C\subseteq\Gamma_R^2L\), we have
\[
 \mathfrak P^2C\subseteq\Gamma_R^2R^2,
 \qquad
 \delta(\mathfrak P^2C)=T^{4/n}\delta(C).
\]
The inclusion follows from \(L\subseteq\mathfrak P^{-1}R^2\);
the determinant identity is the ordinary ideal-twisting formula.
Thus if \(KC\ne W\),
\[
 \delta(C)\geq\sqrt2\,T^{-4/n}>T^{2/n}=\delta(S).
 \tag{19}
\]
The strict inequality uses \(T^{2/n}\leq2^{1/12}<2^{1/6}\).
Within \(W\), the saturated intersection \(S\) already has the
least determinant.

The full invariant square of a unimodular binary input has
\(\delta(\Gamma_R^2L)=2^{1/3}\), which is strictly larger than
\(\delta(S)\). Its first canonical piece cannot have rank one,
by the unconditional
[quadratic canonical rank-one exclusion](QUADRATIC_CANONICAL_ENDPOINT_BRANCH.md).
That exclusion uses the determinant-line real structure and an integral
quadratic line map; it does not assume a short vector in \(M\).
Canonical spaces are \(K\)-linear because they are invariant under
the scalar isometry. The first piece therefore has rank two, and
(19) forces it to be exactly \(S\).

Its Hermitian orthogonal complement is \(K E_1\). Factoring the
mixed tensor symbol, with the primal-factor convention of the
quadratic canonical theorem, gives precisely the two coordinate
lanes \(Ke_1,Ke_2\). Their diagonal algebra and actual multiplier
order are (11). This completes the canonical, rather than merely
existential, assertion in (1).

## 6. A positive constant-profile query needs a larger discriminant

There is a useful additional restriction on this particular coefficient
graph model. Let \(\mathfrak P\) be any proper odd conjugation-stable
integral ideal, let \(u\bar u\equiv-1\pmod{\mathfrak P^2}\), and
use exactly the graph and coefficient metric (10). The extra condition
\(u^2\equiv1\) is unnecessary here. Its actual diagonal order still
has \(D=(N\mathfrak P)^4\), by (11)--(12).

For an integer \(k\geq1\), assume
\(\mathfrak P+kR=R\). If this graph contains a word \(v=(x,y)\)
with the **constant Hermitian profile** \(H(v,v)=k\), then
\[
                         D^{1/n}>2^{2/k}.
 \tag{20}
\]
This implication does not assume that the graph's endpoint plane is
canonical. Its metric and denominator presentation are essential.

First suppose \(x,y\in R\). Write \(y=ux+a\) with
\(a\in\mathfrak P\). The expansion in Section 3 puts \(H(v,v)\)
in \(\mathfrak P\): the two cross terms have one factor of
\(\mathfrak P\), and the other terms have at least two.
Thus \(k\in\mathfrak P\), contradicting the coprimality assumption.
There is no claim here that those cross terms lie in
\(\mathfrak P^2\).

The graph coupling makes the two scalar denominator ideals equal.
Indeed \(u\) is a unit at every prime dividing \(\mathfrak P\).
At such a prime, any negative valuation of \(x\) is also the
valuation of \(y=ux+a\), because \(a\in\mathfrak P\) has positive
valuation; the reverse implication is the same. Away from
\(\mathfrak P\), both coordinates are integral. Consequently
\[
 \mathfrak d(x)=\mathfrak d(y)=\mathfrak d(v),\qquad
 \mathfrak d(x)=\{a\in R:ax\in R\}.
\]
Thus if one coordinate is integral, both are, which is the excluded
case above. Otherwise both coordinates are nonzero and nonintegral.
Their common denominator norm \(h\) satisfies
\(1<h\leq N\mathfrak P\), and \(h\) is odd.

Apply the existing
[sharp denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)
to each scalar coordinate separately. For \(h\leq2^n\), its
strict odd-denominator clause gives
\[
 q_0(x)\log_2 h>n/4,
 \qquad q_0(y)\log_2 h>n/4.
\]
Adding and using \(q_0(x)+q_0(y)=k\) gives
\(k\log_2 h>n/2\). If \(h>2^n\), this conclusion instead
follows immediately from \(k\geq1\). Hence
\[
          k\log_2 N\mathfrak P>n/2,
\]
which is (20).
The earlier application of the theorem once to the whole tuple gave
the valid weaker bound \(D^{1/n}>2^{1/k}\). The factor of two here
comes from the exact common denominator in both coupled coordinates;
no stronger denominator theorem for arbitrary constant-profile tuples
is asserted.

For the family (3), the selected prime is greater than six and
\(D^{1/n}\leq2^{1/6}\). Equation (20) proves that there is no
constant-profile-six word. More generally it excludes constant
integer profiles one through six. It does not equate an arbitrary
energy-six word with constant profile six.

The stronger bound also closes the apparent planting interval for this
construction. The all-plane separation in (19) works whenever
\(T^{6/n}<\sqrt2\), equivalently \(D^{1/n}<2^{1/3}\).
A constant-profile-six word would instead require
\(D^{1/n}>2^{1/3}\). Therefore no modification retaining this
coefficient graph and that sufficient canonical-separation regime can
plant such a word. This does not say that the regime is necessary for
the endpoint plane to be canonical. Nor does it impose a restriction
on arbitrary metrics, other graph presentations, or nonsplit CM fields.

### An acquired split-order exclusion test

There is a priced way to recognize a subclass to which this exclusion
applies, without receiving the coefficient axes in advance. Suppose the
input is an integral unimodular binary lattice with an already acquired
orthogonal split algebra and its **actual** multiplier order \(O\).
The acquisition of that algebra retains its separate stated cost.
Use its two idempotents to write the original lattice as an invertible
\(O\)-ideal \(I\subset K\times K\), with metric
\(\beta_1x\bar x+\beta_2y\bar y\). These are the exact original
module and metric, not their maximal-order enlargement. Let
\[
 O=\{(a,b)\in R^2:a-b\in\mathfrak a\},\qquad
 I_i=\operatorname{pr}_i I.
\]
The conductor \(\mathfrak a\) and both projection ideals are
computed by integer normal forms. Local principality of \(I\) and
\(\beta I I^\dagger=\operatorname{Diff}(O/R)^{-1}\) give
\[
 I\cap K e_i=\mathfrak a I_i e_i,
 \qquad \beta_i I_i\bar I_i=\mathfrak a^{-1}.
 \tag{21}
\]
For example, locally write \(I=(v_1,v_2)O\). Its projections are
\(v_iR\), its axis intersections are \(\mathfrak a v_iR\),
and the two projections of the codifferent are \(\mathfrak a^{-1}\).
This proves (21) and includes nonprincipal projection ideals.
The exact invertibility and duality statements are those of
[the original-module transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md).

Test that \(\mathfrak a\ne R\),
\(\mathfrak a+6R=R\), and \(\mathfrak a=\mathfrak P^2\)
for an integral ideal \(\mathfrak P\). Conjugation-stability of
\(\mathfrak a\) makes its ideal square root conjugation-stable.
If any test fails, this procedure declines. Ideal factorization finds
and verifies the square root with polynomial quantum bit cost, charging
integer factorization and finite-field factorization; a supplied square
root can instead be verified directly by ideal multiplication and HNF.
No numerical enumeration of the conductor quotient is used.

The two weighted unary lattices
\[
 B_i=\mathfrak P I_i
      =\mathfrak P^{-1}(I\cap Ke_i),
 \qquad \beta_i B_i\bar B_i=R
 \tag{22}
\]
are now acquired. Run one deterministic polynomial prescribed-generator
test on each, asking for \(b_i\in B_i\) with
\(\beta_i b_i\bar b_i=1\). This is the norm-one special case of
the existing [unary prescribed-value interface](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md#3-one-prescribed-generator-call-per-endpoint),
with unit cofactor. If either test fails, the procedure declines; it
does not report absence of a mixed-site word. Successful tests give
\(B_i=Rb_i\), hence actual orthonormal coefficient axes.

In these axes, (21)--(22) put both projections at
\(\mathfrak P^{-1}\) and both axis intersections at
\(\mathfrak P\). The quotient gluing is an isomorphism of the
rank-one \(R/\mathfrak P^2\)-modules
\(\mathfrak P^{-1}/\mathfrak P\), so it is multiplication by
some \(u\in(R/\mathfrak P^2)^\times\). Solve the linear
congruences \(y_j-u x_j\in\mathfrak P\) for the written original
basis by HNF, and verify equality with the full resulting graph
lattice. Integrality gives \(u\bar u\equiv-1\pmod{\mathfrak P^2}\);
this congruence can also be checked directly. These operations cost
polynomial time in the written ideal and lattice data, including large
conductor bit lengths. They do not search all residues for \(u\).

If, in addition,
\[
                  (N\mathfrak P)^{12}\leq2^n,
 \tag{23}
\]
equation (20) certifies that the **original** lattice has no
constant-profile-six word. The comparison (23) is an exact integer
comparison of polynomial bit length. The requirement
\(\mathfrak a\ne R\) is essential: at the maximal split order,
successful norm-one generators would instead give profile-six words.
The postprocessing uses at most two prescribed-generator calls,
polynomial quantum factorization, and polynomial exact arithmetic.
This is an acquired negative test. It does not prove that the unary
ideals in (22) principalize on positive queries, or decide the branches
where it declines.

In particular, under the proper-conductor, coprimality, square-ideal
and size hypotheses above, a positive profile-six query forces at
least one \(B_i\) to represent a nontrivial weighted unitary class.
Here it is also a nonprincipal ordinary ideal class: if
\(B_i=bR\), then \(\beta_i b\bar b\) is a totally positive unit
of \(F\), and the dyadic
[positive-unit-square theorem](../../CLASS_COFACTOR_HEIGHT.md)
rescales \(b\) to a norm-one generator. This implication is specific
to the dyadic unit theorem, not a general CM principle. Moreover,
\(\det_R L\simeq\mathfrak a I_1I_2=B_1B_2\). Thus for free
\(L\) the two ideal classes are inverse; their cancellation does
not make either class principal. The pretest retains this branch.

The later [mixed determinant test](MIXED_DETERMINANT_PROFILE_EXCLUSION.md)
uses precisely that product cancellation while preserving the two
individual classes. One norm-one generator of the determinant line
gives a same-word scalar tag with exact denominator \(A^2\) and
coefficient energy at most \(k^2/4\). Under the same proper odd
square-conductor and coprimality hypotheses, a represented constant
profile requires \(D^{1/n}>2^{2/k^2}\). For \(k=6\), the test
therefore excludes \((N\mathfrak P)^{72}\leq2^n\) even when both
endpoint ideals are nonprincipal, provided the product generator is
acquired. This generator always exists for free \(L\). Its failed
tests decline, and the stronger exponent12 threshold above remains
available when both individual endpoint generators exist.

## 7. Cost, provenance, and the remaining positive questions

For each fixed \(\eta>0\), preprocessing the prime and evaluating
the selected congruences, ideal products, CRT and integer normal forms
costs polynomial time in \(n\). The ordinary input bit length is
polynomial in \(n\). The event (8) is established by the probability
bound, not by running an SVP certificate or enumerating the ball.
Computing the canonical filtration from an arbitrary presentation
retains the existing published source cost; its value on these
inputs was proved above, not executed here.

The construction credits three earlier mechanisms separately:

* [Visible denominator shortest frames](../../VISIBLE_DENOMINATOR_SHORTEST_FRAMES.md)
  already uses polynomial-size split primes and random conjugate-pair
  ideal masks. Its inverse-ideal shortest-shell theorem has a different
  determinant regime and conclusion.
* [The rank-two discriminant lift](../../RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md)
  already supplies norm-minus-one graph gluing, integrality,
  unimodularity and the inverse-ideal Steinitz cancellation.
* [Semistable frame splitting](../../SEMISTABLE_FRAME_SPLITTING.md)
  already supplies the integral Plücker-coordinate separation and
  scalar ideal-twisting determinant formulas.

The elementary shift-span proof (5), CRT, quadratic different formulas
and the least-prime theorem are not claimed as new. The composition
here combines a single-prime mask excluding short coefficient words
with a strict slope comparison proving that the resulting split order
is acquired by the actual first canonical invariant-square piece.
The positive-query restriction (20) is an application of the earlier
sharp denominator-energy theorem, with the graph's exact denominator
and order discriminant substituted into that theorem.

Consequently a bound on \(D^{1/n}\) alone, even a fixed bound
arbitrarily close to one, cannot supply a universally polylogarithmic
energy cap for the phase-one Fourier processor on \(P(O)\).
This is not a running-time lower bound for that processor or any other
algorithm. It refutes that proposed source of a universal cap.

In particular the following remain open after this example:

* the corresponding short-word implication for a **nonsplit CM field**;
* a stronger implication using actual profile-six representability,
  beyond the determinant and canonical-piece hypotheses;
* other input-derived measurements or corrections that compress the
  trace-value menu without a short word in this particular order line;
* the subsequent original-ideal realization cost, even if a complete
  quasipolynomial value menu has been acquired.

No change to the global exact-SVP completion status follows from this
scoped counterexample.
