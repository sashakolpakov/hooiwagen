# Selecting a native word with several integer lifts

Let \(X\) be an ordinary coefficient slice of fixed squared energy
\(e\le B\) and integer score. Impose \(\sum_i\omega^i x_i=0\bmod p\).
For a nonzero multiplier \(g\bmod p\), lift \(g\omega^i\) to \(h_{gi}\)
and put \(V_g(x)=\sum_i h_{gi}x_i\). Compute a set \(J_g\) containing
the possible native carries, for example all integers \(j\) with
\(|pj|\le B\max_i|h_{gi}|\). This follows from
\(\sum_i |x_i|\le\sum_i x_i^2\). The replay intersects this bound
with the Cauchy–Schwarz interval after projecting out the known score.
Put \(R_g(v)=\prod_{j\in J_g}(v-pj)\). A native word annihilates every
column \(C_{g,l}(x)=V_g(x)^lR_g(V_g(x))\), \(0\le l\le k\). An empty
carry set certifies an empty native slice.

## Joint bound and extraction

Fit the rational least-squares residual
\[
 F(x)=1-\sum_{g,l} c_{g,l} C_{g,l}(x),\qquad U=\sum_{x\in X}F(x)^2 .
\]
Each native word contributes one to \(U\). For each pair \(g,h\)
tabulate \(\sum_{x\in X} V_g^a V_h^b\) up to the column degrees,
with energy and score counters. Adding a digit translates both forms,
so two binomial transforms give the recurrence. The Gram matrix and linear
term use \(G(G+1)/2\) tables for \(G\) multipliers, without enumerating
tuples of carries. Solve on independent columns if the Gram is singular.
For \(|h_{gi}|\le Cp\) and fixed \(C\), the column degree is
\(O(CB+k+1)\). The bit cost is polynomial in \(G,k,n,B\), the numerical
score range and \(\log p\). Moments have
\(O(n\log(2+B)+(CB+k+1)\log(2+CpB))\) bits.

When \(U<1\) the slice is empty. When \(U<2\) at most one prefix per
depth can have mass at least one. Keeping the fitted coefficients fixed
makes child masses sum to the parent mass. Price prefixes by translating
the residual into the cached suffix tables and check the remaining leaf.
Alternatively, price the squared residual with each digit bit marked.
If a native word exists, all other words together weigh \(U-1<1\), so
the floors of the marked sums give its bits. Physical verification
decides the slice.

## Choosing a lift from an exponential family

For a centered baseline row \(h\), take independent signs \(a_i\) and set
\[
 \psi_a(x)=\prod_{|j|\le 2B}\big((h+p a)\cdot x-pj\big).
\]
This vanishes on every native word since \(|(h+p a)\cdot x|\le3pB/2\).
It is also possible to use \(\psi_a^2\), with twice the degree. This
matters on a negation-invariant slice, where an odd column has zero
correlation with an even residual.

For the current residual compute \(A=\mathbb E_a\langle F,\psi_a\rangle^2\)
and \(D=\mathbb E_a\|\psi_a\|^2\), with the inner product summed over \(X\).
If \(D>0\), choose a sign vector with gain at least \(A/D\) by fixing
one sign at a time. The parent's ratio is a denominator-weighted average
of the child ratios. A zero-denominator child has zero numerator. Choose
a maximizing positive-denominator child. The optimal scalar update for
the resulting column decreases the squared mass by exactly
\(\langle F,\psi_a\rangle^2/\|\psi_a\|^2\). A joint re-fit can only
increase this gain.

To compute the numerator, expand the sum over two independent words
\(x,y\in X\) and terms of \(F(x)F(y)\). Retain moments of at most four
forms, one previously selected form and the proposed lift on each word.
Two copies of the energy and score counters enforce membership in \(X^2\).
At each site choose two digits and one shared sign for their proposed
lifts. Sum before advancing the site. Fixing some signs gives the required
conditional expectations. The denominator uses just one word. Summing
unnormalized sign counts adds at most \(n\) bits. These computations
have polynomial cost in the numerical parameters above and the number
of previous columns. A new rational solve on the integer columns controls
coefficient heights over successive updates.

If \(M\) counts native words and an affordable baseline yields
\(A/D\ge(U-M)/\Gamma\) whenever \(U-M\ge1\), then
\(O(\Gamma\log(2+|X|))\) updates reach \(U-M<1\), starting with \(F=1\).
Here \(\Gamma\ge1\). At an isolated winning score that bound suffices
to extract its word. Evaluating the update requires only \(A,D,U\).
A uniform estimate on \(\Gamma\) remains open.

## Combining all lifts at once

For a fixed lift family let \(K(x,y)=\mathbb E_a\psi_a(x)\psi_a(y)\).
It is positive semidefinite and has zero rows on native words. For an
explicit residual \(F\), \(KF\) is one allowable update combining the
entire family. Indeed \(\langle F,KF\rangle=A\) and
\(\|KF\|^2\le AD\) by Cauchy–Schwarz. When \(A>0\), fitting its
coefficient decreases the mass by at least \(A/D\).

Powers of this same operator are also accessible without materializing
it. Take base columns \(b_0=1\) and the explicit native-vanishing columns
\(b_1,\ldots,b_m\). Fit the residual jointly with \(K^j b_i\) through
order \(t\), fixing the coefficient of the bare constant to one. Every
positive-power column vanishes on native words. To price
\(\langle K^r b_i,K^s b_j\rangle\) at a physical prefix, expand a path
of \(r+s\) edges and \(r+s+1\) words. Restrict only the middle word at
the prefix. The two endpoint marks are \(b_i,b_j\). Each edge gets one
independent vector of signs, shared by its endpoint words. Sum over
digits and signs site by site, with energy and score counters per word
and two polynomial power indices per edge. This costs
\(\mathrm{poly}(n,B,k,\text{score range},\log p)^{O(t+1)}\) per entry.
There are \(O((m+1)^2(t+1)^2)\) entries. Normalizing an edge average adds
only \(n\) denominator bits. Finite sums and the final rational solve have
bit cost within the same bound. Thus polylogarithmically many powers of
one fixed kernel can be priced in quasipolynomial time when the numerical
parameters are polynomial in the input length. Reaching a sufficiently
small residual within that order is an additional requirement.

## Exact replay

The [joint selector](../code/experiments/joint_carry_selection.py) scans all
34 strictly negative scores in the Cauchy–Schwarz range at \(e=6\)
for \((n,p,\omega)=(8,337,191)\). It uses \(g=1,\ldots,8\), \(k=3\),
and 97,562 cached pair-table digit updates. Each single-multiplier
comparison uses its full set of columns from the joint fit.

| Score | Ordinary words | Best single-multiplier upper bound | Joint upper bound | Outcome |
|---:|---:|---:|---:|---|
| \(-16\) | 42 | \(6.691<U_g<6.692\) | \(0.255<U<0.256\) | Empty |
| \(-21\) | 35 | \(10.038<U_g<10.039\) | \(1.157<U<1.158\) | One native word |

At score \(-21\) the residual recovered \((-1,0,0,-1,0,0,0,-2)\)
in 22 prefix queries. Two further slices with \(1\le U<2\) were empty
after four and five queries. The joint Gram matrices in the displayed
rows have rank 32. Independent enumeration after selection checks each
Gram entry and all native words on every selected slice. This replay
uses the eight specified multipliers. The conditional-expectation
construction above is analytic.
