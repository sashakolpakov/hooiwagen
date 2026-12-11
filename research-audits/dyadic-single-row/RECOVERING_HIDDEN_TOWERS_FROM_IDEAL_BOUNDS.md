# Recovering a hidden tower from two ideal bounds

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\), with \(n\) dyadic. In any cyclic chart of a marked unary input, write its lattice as a fractional ideal \(I\) and its metric as \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\). The positive \(\alpha\) and the chart are computed from the marked Gram. Let \(E\supseteq\mathbb Q(i)\) be a standard dyadic subfield of degree \(b\) and relative index \(m=n/b\). Suppose \(F\in K^\times\) is a specified tower multiplier and \(d\in R\setminus\{0\}\) is a specified factor. Write \(J=I/F\). The hidden condition is that for some \(c\in K^\times\) and fractional \(E\)-ideal \(A\),
\[
 dC\subseteq J\subseteq \bar d^{-1}C,\qquad C=c A R,\qquad
                       \alpha c\bar c\in E.                            \tag{1}
\]
Neither \(c\) nor \(A\) is supplied. Changing the input's cyclic chart scales \(I,c,\alpha\) compatibly and preserves (1). The factor \(F\) is removed only for recovering \(C\). The eventual reference ideal is \(FC\), with the original metric. A bank of factors, fields or tower shapes requires one charged trial per choice. [Marked chart and tower tests](RECOGNIZING_TWISTED_TOWERS_FROM_A_MARKED_GRAM.md)

The aligned Galois-sum argument for arbitrary intermediate ideals was proposed in the two headless dialogues, round 74. Here the algorithm also recovers the hidden alignment. Use a fixed rational \(1<T<\sqrt2\,3^{4/27}\) and test
\[
 |N_{K/\mathbb Q}d|^2\le T^n,\qquad
 \sum_{\sigma\in\mathrm{Gal}(K/E)}\sigma\big((d\bar d)R\big)=R.        \tag{2}
\]
The norm bound accounts for uncertainty over all finite primes at once. The method does not enumerate the divisors of \(d\).

## Recover the semilinear action

Put \(P=\bar d J,\ V=J/d\), so \(P\subseteq C\subseteq V\). Choose a generator \(\gamma\) of the cyclic relative Galois group; for trivial relative extension use the small base directly. Ideal division denotes multiplication by the inverse ideal. The unknown multiplier \(\lambda=\gamma(c)/c\) has prescribed field norm
\[
                 \lambda\bar\lambda=h=\alpha/\gamma(\alpha).
\]
Acquire any \(a\in K\) with \(a\bar a=h\) by the field-norm algorithm, or decline when none exists. The original fractional ideal constraints are retained separately. [Prescribed field norm with polynomial written height](NAMED_PROFILE_FIELD_REALIZATION.md)

The ideal \((\lambda)=\gamma(C)/C\) is between \(\gamma(P)/V\) and \(\gamma(V)/P\). Divide both endpoints by \((a)\) to obtain two input-computable fractional ideals \(U_1,U_2\) bounding \((\lambda/a)\). For \(H_U(x)=\sum_{\mathfrak p}|v_{\mathfrak p}(x)-v_{\mathfrak p}(U)|\log N\mathfrak p\), the sum of its two distances is exactly
\[
    H_{U_1}(\lambda/a)+H_{U_2}(\lambda/a)
               =2\log[V:P]=4\log|N_{K/\mathbb Q}d| .
\]
This follows one prime at a time from the order of the three valuations. Since \((\lambda/a)\overline{(\lambda/a)}=1\), one of the complete norm-one lists through \(n\log T\) contains \(\lambda/a\). Both lists, including the losing center, are obtained in zero-error expected quantum \(2^{O_T(\log^2(2n))}\operatorname{poly}(\beta)\) time. [Norm-one listing at arbitrary ideal centers](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

For every returned \(u\), set \(\lambda'=au\) and solve \(\gamma(z)=\lambda' z\) by rational linear algebra. Decline a zero solution space. Otherwise take a nonzero \(c'\) in it. All nonzero solutions are \(c'E^\times\) since their ratios are fixed by \(\gamma\). At the correct multiplier \(c'E=cE\). Form \(M=\sum_{\sigma\in\mathrm{Gal}(K/E)}\sigma(\bar d J/c')\). At this trial \(C/c'\) is an extended ideal and \(d\bar d(C/c')\subseteq\bar dJ/c'\subseteq C/c'\). Taking the Galois sum and using (2) gives \(M=C/c'\). In every trial verify \(M=(M\cap E)R\), \(\alpha c'\bar c'\in E\), and (1) with the recovered \(C'=c'M\). A different trial satisfying the same checks is equally suitable. All HNF operations and linear solves have polynomial cost in their input bit lengths. Every trial starts from \(I,\alpha\); the norm and phase routines supply polynomial original bit heights.

## Complete the search in the original metric

Use a certified \(D\ge\max_\sigma|\sigma(d)|\) and put \(L=F C'\). Multiplying a shortest word of \(L\) by \(d\) gives \(\mu(I)\le D^2\mu(L)\). Every original minimizer \(x\) has \(\bar d x\in L\) and \(q(\bar d x)\le D^4\mu(L)\). List the complete reference ball through \(D^4\mu(L)\), divide each word by \(\bar d\), verify membership in \(I\) and compare the original grades.

For example take \(F=\prod_{j>b}(3+\zeta_{2j})\) over \(j=2b,4b,\ldots,n\) in \(K\). In coordinates \(Fc'y\), \(y\in M\), the extended base lattice has positive base weight \(\alpha c'\bar c'\). Each factor restores the verified two-child recurrence. At fixed \(D\) and \(b=O(\log^2(2n))\), the reference minimum and its ball cost \(2^{O_D(b+\log(2n))}\operatorname{poly}(\beta)\). The ordinary base leaf can use exact SVP and one CVP for every class modulo \(s(M\cap E)\) with integer \(s>2D^2\). Each such class contains at most one point through \(D^4\mu(M\cap E)\) in the base metric. Empty classes and all ties are accounted for. Other verified listable towers give the same implication with their respective costs. [Tower recurrence](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md) · [All-depth lists](ALL_DEPTH_SMALL_INDEX_TOWER_LISTS.md)

This gives strict quasipolynomial time at fixed \(D,T\), including a quasipolynomial bank of polynomial-height choices. On the promised family it returns the original minimum and every tie. Exhaustion only rejects the chosen bank.

## A fixed factor of small Mahler measure

Take \(d=p(\zeta_{2n})\) for the Lehmer polynomial
\[
          p(X)=X^{10}+X^9-X^7-X^6-X^5-X^4-X^3+X+1 .
\]
Its Mahler measure \(M(p)<1.18\) gives \(|N d|\le 2^{10} M(p)^n\) by the resultant formula. For each root \(u\) of \(p\), use \(|u^n+1|\le2\max(1,|u|)^n\). Thus the norm test in (2) holds for all sufficiently large \(n\) with \(T=3/2\). Smaller cases may test the exact norm or use fixed-dimensional SVP. The coefficient one-norm gives \(D=9\). The ideal-sum test holds for relative degree \(m>20\). At an odd place the \(m\) conjugates of \(\zeta_{2n}\) are distinct modulo that place. For all conjugates of \(d\bar d\) to vanish, these \(m\) elements would be roots of the product of \(p\) and its reciprocal, of degree 20 with nonzero leading coefficient. At two, \(p(1)=-1\) gives a unit. No assumption on the number of primes dividing the resultant enters this proof. [Smyth on Lehmer's polynomial](https://www.maths.ed.ac.uk/~chris/papers/Salem_survey0814.pdf)

The squared determinant scale of \(I\) is at most \(D^2 g(L)\) by the first containment, and \(\mu(I)\ge\mu(L)/D^2\) by the second. Thus the \((3+\zeta)\)-tower over a fixed base retains \(\mu(I)/g(I)\ge D^{-4}\mu(L)/g(L)\), which grows as a positive power of \(n\). All intermediate ideals are covered in arbitrary marked coordinates. The index relative to an endpoint may exceed any polynomial bound.

In fact the endpoint index \([V:P]=|N d|^2\) is exponential along infinitely many dyadic degrees. For a root \(u\) of modulus one, if \(|u^n+1|<2^{-r-2}\) then \(u^{2^l n}\) lies within \(1/2\) of \(+1\) for \(1\le l\le r\), by telescoping powers. Here \(r\) is the number of unit-circle roots of the fixed polynomial, counted with multiplicity. Among \(r+1\) consecutive dyadic degrees, these bad events cannot cover all degrees, since the same root cannot account for two. At a remaining degree the unit-circle factors in the resultant have product bounded below by a positive constant. The factors from roots outside and inside the circle contribute at least a constant times \(M(p)^n\) for all sufficiently large \(n\). Since \(M(p)>1\), this proves the index assertion with no Diophantine approximation assumption.

## Larger guards via a subexponential search

When \(D\) is fixed but the phase-height inequality in (2) fails, the multiplier can still be acquired subexponentially. It lies in the fractional ideal \(W=\gamma(V)/P\) and its required norm makes its grade exactly one under the invariant metric with weight \(h^{-1}\). Since \(N h=1\) and \(N W=|N d|^{-2}\), this unary lattice has squared determinant scale \(|N d|^{-4/n}\). The whole ball through one has radius ratio at most \(D^4\). Apply the arbitrary-fixed-ratio unary ball theorem and verify the norm, semilinear equation, inclusions and original score as above. Every point in that ball is charged. In particular this covers \(d=2-\zeta_{2n}\) and \(m>2\), for which the distinct-residue argument uses a quadratic. A separate interval descent now gives strict quasipolynomial time for all these allocations, and for larger normalized widths. [Later interval descent](DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md) [Complete unary balls at fixed normalized radius](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md)

## Direct phase search with a small base

The norm test can be weakened to \(|N d|\le T^n\) when all possible base ideal classes with their positive weights can be priced. The second condition of (2) is retained. Form the intrinsic ideal
\[
          H=\sum_{\sigma\in\mathrm{Gal}(K/E)}\sigma(\alpha P\bar P).
\]
When (1) holds,
\[
 (d\bar d)^2\,\alpha C\bar C\ \subseteq\ \alpha P\bar P\
                  \subseteq\ \alpha C\bar C.
\]
Here \(\alpha C\bar C=(\alpha c\bar c)A\bar A R\) is extended from \(E\). Since the conjugates of \(d\bar d\) generate the unit ideal, so do their squares, and \(H=\alpha C\bar C\). Compute \(H_E=H\cap E\) and check \(H_E R=H\).

Enumerate base pairs \((B,\beta_0)\) with \(B\) a fractional \(E\)-ideal and \(\beta_0\) totally positive in \(E^+\), whose product \(\beta_0B\bar B=H_E\). It suffices to cover the equivalence \((B,\beta_0)\sim(wB,\beta_0/(w\bar w))\) for \(w\in E^\times\). The Gaussian base has just one candidate \(B=O_E\) and \(\beta_0\) the positive rational generator of \(H_E\), if it exists. More generally the enumeration below costs \(\exp(O(b\log(2b)))\operatorname{poly}(\beta)\).

For the correct base pair one has \(C=c_0 B R\) with \(\alpha c_0\bar c_0=\beta_0\). Find one field solution \(a\bar a=\beta_0/\alpha\). Now \(P/(a B R)\subseteq(c_0/a)\subseteq V/(a B R)\). The total of the two phase distances is only \(\log[V:P]=2\log |N d|\). Search both complete phase lists and take \(C'=au B R\) for each trial. Verify both inclusions, the relative base structure, and restore the original metric to finish. For this direct search there is no ratio equation and no loss of a second copy of the log-width. The Gaussian case alone therefore covers, for example, \(d=1+\zeta-\zeta^3\), whose fixed polynomial has Mahler measure below \(4/3\). Indeed its unique real root in absolute value above one is the root of \(X^3-X-1\) in \((1,4/3)\); the other roots are a complex conjugate pair with product its reciprocal. The norm upper bound follows by the same resultant estimate. [Low-height relative phases](FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md)

### Pricing the base catalogue

Minkowski's ideal-class bound gives an integral representative \(B\) of each base class with \(NB\le H_0=|\mathrm{disc}(E)|^{1/2}\le b^{b/2}\). Enumerate prime ideals over rational primes up to \(H_0\), then their ordered products up to this norm. The number of ideals visited is at most \(H_0^2\zeta_E(2)\le H_0^2\zeta(2)^b\) by the Euler factors. Scanning rejected extensions of each product still fits \(\exp(O(b\log(2b)))\). Polynomial dependence on the numerical bound for these base primes suffices. This part does not scan up to a number depending on the original written height.

For each \(B\) put \(S'=H_E/(B\bar B)\), \(E_0=E^+\), \(f=[E_0:\mathbb Q]=b/2\), \(S=S'\cap E_0\), and check \(SO_E=S'\). We need representatives of all totally positive generators of \(S\) up to norms of \(E\)-units. Circular units \((1-\eta^a)/(1-\eta)\) for a primitive base root \(\eta\) and odd \(a\) give full rank in the centered absolute logarithms. At every embedding these units and their inverses have absolute value at most \(2b\). The logarithms of their norms down to \(E_0\) therefore span the centered real space, with entries bounded by \(2\log_2(2b)\) in base two. Select any independent \(f-1\) of these directions in the existence argument. Subtracting rounded coordinates in their basis shows that, for every positive generator of \(S\), some unit-norm multiple has all centered base-two logarithms bounded by \(f\log_2(2b)\). Such a multiplication preserves the base isometry class. No logarithmic coordinates of an unknown generator have to be found. [Circular-unit balancing in the dyadic field](CIRCULAR_UNIT_UNIFORM_BALANCING.md)

Set \(a_0=(N_{E_0}S)^{1/f}\). Enumerate integer tuples \(l_\sigma\) with \(|l_\sigma|\le\lceil f\log_2(2b)\rceil+1\) and \(|\sum l_\sigma|\le f\). One tuple is within one of every \(\log_2(\sigma(\beta_0)/a_0)\) for the balanced generator. Use a rational trace Gram \(Q_w(y)=\operatorname{Tr}_{E_0/\mathbb Q}(wy^2)/f\) with positive field weight \(w\in E_0\) whose conjugates lie between \(2^{-2l_\sigma-1}\) and \(2^{-2l_\sigma+1}\). This simultaneous approximation uses the invertible real embedding matrix on an integral power basis. Its entries have polynomial bit logarithmic heights and its determinant is the square root of the field discriminant. Certified approximation and rational rounding in that basis to polynomially many bits suffice for the indicated constant factors.

Every nonzero \(y\in S\) has \(|Ny|\ge NS\); hence \(Q_w(y)\ge a_0^2/8\) by AM–GM. The matching generator has \(Q_w(\beta_0)\le8a_0^2\). In each class modulo \(64S\) find a nearest representative to zero and test positivity and \((y)=S\). Members through \(8a_0^2\) occur uniquely in their class since the class spacing strictly exceeds the diameter. Exact radius comparisons may be made by rational powering. Keep every verified positive generator within this cap. Its bit length is polynomial in the original height and the base degree, by the metric bounds, the ideal denominators and the embedding matrix. This proves coverage without an initial principal generator. There are \(\exp(O(b\log(2b)))\) grids and base ideals combined, with \(2^{O(b)}\) work for all CVPs in one grid. The direct-phase variant therefore has strict quasipolynomial cost for \(b\log(2b)=O(\log^2(2n))\).

In either variant \(g(I)\ge D^{-2}g(L)\) and \(\mu(I)\le D^2\mu(L)\). Bounded factors around the displayed towers cannot establish coverage for all unitary inputs of linear normalized minimum. The missing step for general SVP is to acquire a minimum-bearing reference with a priced original ball on every input. [High-minimum unitary classes](../../IDEAL_CLASS_MINIMUM.md)
