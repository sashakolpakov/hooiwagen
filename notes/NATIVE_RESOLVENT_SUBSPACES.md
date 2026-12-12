# Selecting a resolvent parameter for a whole donor subspace

Let \(K=\mathbb Q(X)\), \(X^n=-1\) with \(n\) dyadic, \(F=\mathbb Q(Z)\), \(Z=X^k\), and \(m=[F:\mathbb Q]=n/k\). Write \(S=\mathbb Z[Z]\), \(R=\mathbb Z[X]\), \(H=X^r\notin F\), and let \(G\subset K\) be a written \(F\)-space of rank \(1\le d<k\). We seek a nonzero original native word \(f\) of squared coefficient length at most \(B\) satisfying
\[
                         (v-uH)f\in G
                       \qquad (u:v)\in\mathbb P^1(F).
\]
This promise specifies a subspace, allowing an arbitrary vector of it as the donor. A sufficient finite-place condition below gives a list of at most \(d\)-dimensional original field cuts. It does not enumerate the integral donors of \(G\). [Individual resolvent donors](NATIVE_RESOLVENT_ZERO_FORM.md)

## Common valuations measured from the subspace

Take the saturated integer lattice \(D=G\cap R\) by rational linear algebra and an integer kernel computation. At each supplied lower place \(\mathfrak q\) at which the upper extension splits completely, define, for every upper place \(\rho\),
\[
                       a_\rho=\min_{g\in D,\ g\ne0}\nu_\rho(g).
\]
This is the minimum among the written basis rows of \(D\). The same minimum bounds valuations throughout \(D\otimes_S S_{\mathfrak q}\), where \(S_{\mathfrak q}\) is the localization with denominators units at \(\mathfrak q\). Computation by lifted root evaluations stops after a number of digits bounded by the written norms of nonzero basis elements. Certified lower bounds on the minima can be used instead.

For a covered word, choose a locally primitive parameter \((u:v)\) at \(\mathfrak q\). Then \(g=(v-uH)f\) is integral over this localization and belongs to \(D\otimes_S S_{\mathfrak q}\). Divide \(g\) by its common local content, the minimum of its upper valuations, to obtain a primitive local vector in the same module. This division stays inside because \(G\) is an \(F\)-space and the divided vector is integral. For each \(\rho\), writing \(b_\rho=\nu_\rho(f)\), it follows that
\[
                          \nu_\rho(v-uH)\ge a_\rho-b_\rho.
\]
If a prescribed \(h_{\mathfrak q}\ge1\) is reached at that upper place, \(u\) must be a unit, and \((u:v)=(1:H(\widehat\rho))\) modulo \(\mathfrak q^{h_{\mathfrak q}}\). The root of unity is evaluated at the lifted upper place. It can be computed in the completed lower ring since the extension splits.

If all such digits miss, then \(b_\rho\ge\max(0,a_\rho-h_{\mathfrak q}+1)\) at every supplied upper place. The absolute norm bound \(|N_{K/\mathbb Q} f|\le B^{n/2}\) therefore gives the following sufficient condition for some named place to supply the parameter:
\[
            \sum_{\mathfrak q}\sum_{\rho\mid\mathfrak q}
                \max(0,a_\rho-h_{\mathfrak q}+1)\log N\mathfrak q
                           > (n/2)\log B .
\]
Use distinct lower primes and compare integer norm products. Try just the upper places with \(a_\rho\ge h_{\mathfrak q}\). Every inferred local constraint concerns the same whole-word parameter.

The test can retain the grouping of upper places. At an odd split place, distinct dyadic root-of-unity values of \(H\) remain distinct after reduction. At most one class \(T\) of upper places with equal \(H(\rho)\) can have \(\nu_\rho(v-uH)>0\) for a primitive parameter. If there is no hit at the required depth, the contribution to the lower bound on \(\sum_{\rho\mid\mathfrak q} b_\rho\) improves to
\[
       \min_T\left(\sum_{\rho\notin T}a_\rho
                   +\sum_{\rho\in T}\max(0,a_\rho-h_{\mathfrak q}+1)\right),
\]
including \(T=\varnothing\). For a named class that hits the depth, the first sum still bounds the norm contribution outside that class. This gives an optional exact pruning check using the same local data.

## Charging the parameter lift and the original search

Compute an \(F\)-basis \(\alpha_1,\ldots,\alpha_{k-d}\) of linear forms annihilating \(G\), and clear their denominators in the physical power basis. If both \(\alpha_j(f)\) and \(\alpha_j(Hf)\) vanish for every \(j\), the known space \(G\cap H^{-1}G\) is sufficient. Otherwise some such pair is nonzero and represents \((u:v)\). At each lower place every integral extracted pair is an integral local multiple of a primitive representative, so its congruence persists even when both entries are nonunits. For coefficients \(a_{j,\ell}\in S\) of \(\alpha_j\), the integral pair has squared coefficient length at most
\[
                 C=2mB\max_j\sum_\ell q_S(a_{j,\ell}).
\]
Multiplication by \(H\) is a coefficient isometry. Each lower multiplier has operator norm at most its coefficient \(\ell_1\)-norm, so Cauchy–Schwarz gives this formula. Over Gaussian slots one can omit the factor \(m\) because multiplication scales Euclidean length by the Gaussian absolute value.

For each inferred local parameter, compute the exponent-\(h_{\mathfrak q}\) homogeneous congruence lattice on \(S^2\) of coefficient covolume \((N\mathfrak q)^{h_{\mathfrak q}}\). Taking this index greater than \(C^m\) makes its canonical filtration through normalized determinant \(\sqrt C\) have \(F\)-rank at most one, containing every bounded representative. One can also price all representatives by fixed-dimensional enumeration when \(m\) and the numerical cap are affordable. Use the recovered \(F\)-directions as exact parameters. For each, take the original native lattice intersected with \((v-uH)^{-1}G\), of rank at most \(d\) over \(F\), and price it with the original metric. Include the simultaneous-annihilator case. When \(d,m\) are polylogarithmic, the filtration and terminal exact searches are quasipolynomial with the specified finite-place data and written subspaces. A family of input spaces is charged in full. Uniform acquisition of a covering space satisfying the valuation condition is open. [Rank-two parameter lifting](NATIVE_PARAMETRIC_DIRECTION_LIFT.md#lifting-one-residue-to-an-exact-parameter)

## Degree-eight replay

At \(n=8,p=10193,\omega=3604\) take \(H=X\) and \(F=\mathbb Q(i)\). Ordinary LLL gives cap 11. Run LLL also on the squared native ideal and test all 28 pairs of supplied basis rows. Twenty-six saturated rank-two Gaussian donor spaces have common valuation at least two at the original upper native prime. The input inequality \(p^2>11^4\) certifies this place as the parameter source at depth one. It also excludes any nonzero affordable word in the simultaneous-annihilator case.

The parameter cap across the spaces is 4,026. Exact rank-four enumeration through it at the one inferred residue gives 1,242 field directions before per-space clipping. The 25,992 exact space searches take 130,194 enumeration nodes and recover all 16 original shortest words of squared length 11. Testing only the transformed lines of the two basis donors in each space recovers 12 of them. One of the additional words comes from input rows numbered 0 and 6, with zero-based indexing. An independent full-ball search verifies the first minimum and the complete shell. This is a previously studied fixture. The replay forms all spaces from the input bases and uses no word or exact parameter in the solver. [Exact replay](../code/experiments/native_resolvent_subspaces.py)
