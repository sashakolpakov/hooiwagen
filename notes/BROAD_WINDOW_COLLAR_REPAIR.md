# Repairing broad-window boundaries from ordinary additive moments

Let \(X\) be a duplicate-free physical digit source with an ordinary grade
transfer. The transfer must carry additive coordinate contributions and literal
prefix pins. The integer coefficient shell with prescribed digit alphabets has
this form. Let \(A\) be a known upper bound on its size, and let \(s(x)\) be the
native prime evaluation. Fix a panel of circular intervals \(I_j\) on
\(z_j(x)=\operatorname{ctr}_p(t_j s(x))\). Neither the joint inside counts nor
the attained score sets are supplied. The aim is to evaluate
\[
 \sum_{x\in X_\pi} e_p(cs(x))\prod_{j=1}^h
              z_j(x)^{a_j}1[z_j(x)\in I_j]
\]
on every physical prefix \(\pi\), as used in
[broad-window contraction](BROAD_NATIVE_FOURIER_WINDOWS.md).

## Price ordinary moments first

Choose one actual centered integer coefficient row per multiplier and write
\(S_j(x)=\sum_i \operatorname{ctr}_p(t_j\omega^i)x_i\). At coefficient energy
through \(B\) there is a bound \(|S_j|\le H=O(p(1+B))\), since the integer
digits satisfy \(\|x\|_1\le B\). Use any narrower bounds that the input
transfer can certify. Cut each circular interval into at most two
nonwrapping intervals in the centered field representatives. Their
preimages on \([-H,H]\) are \(O(1+B)\) disjoint ordinary integer intervals
\([\ell_j+kp,u_j+kp]\). On each such arm the target monomial is
\((S_j-kp)^{a_j}\).

All unconditioned twisted raw moments of degrees \(0\le r_j\le D_j\)
follow from the ordinary grade transfer. Given a local increment \(w_j\)
in coordinate \(j\), update moment indices by the binomial identities
\[
               (S_j+w_j)^{r_j}
                    =\sum_{u=0}^{r_j}\binom{r_j}{u} S_j^u w_j^{r_j-u}.
\]
The phase \(e_p(cs(x))\) supplies a unit local product factor. Multiplying
the elementary update across the \(h\) coordinates costs at most
\(\prod_j(D_j+1)^2\) operations per original transfer edge. Ordinary
unweighted moments are exact integers. Twisted moments can use complex
enclosures with a number of guard bits polynomial in the written
degree, coefficient heights, \(\log A\) and the log inverse target
accuracy. Absolute bit bounds follow by expanding the binomial products.
An exact univariate rational polynomial expectation is an untwisted
ordinary moment call.

## Positive guards and repair

Fix a boundary collar radius \(r>0\), in integer score units. Test at
half-integer endpoints of the ordinary arms, so that no integer score
is itself an undecidable equality. Scale \([-H,H]\) to \([0,1]\).
At a normalized endpoint \(\theta\), the binomial tail polynomial
\[
 B_{D,\theta}(v)=
 \sum_{k\ge\lceil D\theta\rceil}\binom Dk v^k(1-v)^{D-k}
\]
takes values in \([0,1]\) on the whole domain. The elementary exponential
moment bound for a sum of independent bits shows that it differs from the
step only by \(\tau\) outside the radius-\(r\) raw collar, when
\(D=O((1+H/r)^2\log(2/\tau))\) is chosen sufficiently large. The constant
also pays the shift by at most \(1/D\) in the binomial cutoff. Endpoints
outside the domain are constant steps. The difference of the two ordered
tails gives a nonnegative interval approximant \(P_{j,k}\le1\), with
error at most \(2\tau\) away from its two collars.

For each actual endpoint create a larger interval centered there with
radius \(2r\). Its similarly constructed interval approximant, multiplied
by two and with \(\tau<1/8\), dominates one throughout the original
radius-\(r\) collar. It is nonnegative everywhere and is at most
\(4\tau\) outside the radius-\(3r\) collar. Clamp larger intervals against
the raw domain using constant steps where necessary. Let \(G\) be the
sum of these univariate guards on their respective scores. Every bad
word in the union \(E\) of original collars satisfies \(G(x)\ge1\).
Compute the unconditioned mass \(U=\sum_{x\in X}G(x)\) by ordinary
univariate moments. In particular this mass is at most twice the count
of radius-\(3r\) collar incidences plus \(4\tau A\) times the number of
endpoints. Other written nonnegative rational polynomial guards with
the same domination property also work.

A measured bound \(U\le K\) certifies a complete exception list. Descend
the physical prefixes, discarding a prefix whenever its exact guard
mass is less than one. At each depth at most \(\lfloor U\rfloor\)
prefixes pass, because their nonnegative masses sum to at most \(U\).
Every bad word survives this search. Verify collar membership at
the leaves. The whole traversal uses at most one plus \(nK\) times the
maximum digit alphabet size in ordinary moment queries. Reuse the
resulting list for all later physical prefixes by simple comparison.
No native residue table and no window membership query over an
unexpanded source is used for this certificate.

For the joint target, put
\[
 V_j(S)=\sum_k P_{j,k}(S)(S-kp)^{a_j}.
\]
The product \(\prod_j V_j(S_j)\) is an ordinary polynomial of the raw
scores. Contract it with the twist using unconditioned moments. At each
exception, add the difference between the exact target weight and this
polynomial's weight, restricted to the requested prefix. Outside the
exception list, each interval error is at most \(2\tau\). For example,
if \(Q_j\) is the number of wrap arms and \(H_*\ge1\) bounds
\(|S_j-kp|\) on every arm's polynomial input domain, put
\(U_j=(1+Q_j)H_*^{a_j}\). All true and approximate factors are bounded
by \(U_j\) in absolute value. A telescoping estimate bounds the
uncorrected total error by \(2\tau A h\prod_j U_j\), since the twist
has unit magnitude. Choose \(\tau\) to make this a fixed fraction of
the requested additive accuracy and use sufficiently precise numerical
contraction for the rest. At zero twist and zero degrees the count
is recovered by rounding at additive error below \(1/2\).

This is a conditional quasipolynomial price on the native coefficient
shell if \(h\), the mark degrees, the logarithmic accuracy, \(K\), and
\(H/r\) have the bounds making
\(\prod_j(D_j+a_j+1)^{O(1)}\) and the traversal quasipolynomial.
The physical digit energies and grade state counts must also be
affordable. The certificate concerns the measured collar mass. A broad
interval on its own can have too many boundary words. All failed
guard attempts are charged if several collars are tried.

This condition cannot hold for every unconditioned random scale on a
linear-energy native first shell. Fix one word on the right half and
vary an exact-grade left half. As in
[the native rank lower bound](STOCHASTIC_BROAD_WINDOW_RANK.md),
there are exponentially many different attainable left labels when
both the half size and grade are linear and the grade is through
\(\lceil\mu/2\rceil\). Translate by the fixed right syndrome. Its
one-dimensional random-dilation discrepancy is at most
\(O(\sqrt N\log p)\) simultaneously on every circular interval
with constant probability, for \(N\) distinct labels. A radius-\(r\)
endpoint region with \(r/p\) inverse quasipolynomial has
\(\Omega(Nr/p)\) actual points on this event. All those words
contribute at least one unit of guard. The result permits structured
source cuts or special input-selected scales where the collar is thin.

## Exact controlled native replay

Use \(n=128,p=59649589127497217,\omega=2\) and a pinned binary grade-\(12\)
source. The main arms leave the first 37 low digits free and select
either zero or one at site 54. A disjoint arm has one at site 53
and a prescribed set of 11 low ones. The source has \(2,707,475,149\)
distinct physical words. In the native gauge one, the target interval is
\([2^{53},\lfloor p/2\rfloor]\). The actual raw reading has no wrap
on the allowed source. Two wide-margin clusters account for the main
arms, and the extra arm contains one collar word.

Normalize the raw score by its written maximum. In this coordinate
the collar is \([1/4,3/4]\), and the degree-eight guard is
\([16z(1-z)/3]^4\). Its exact total mass lies between three and four.
Guarded prefix descent checks three arm prefixes and locates the
single exception. Away from the collar, the normalized degree-511
binomial-majority approximation has error at most \((\sqrt3/2)^{511}\)
by an elementary exponential-moment bound. The total error
even after multiplying by the maximum raw score is less than
one quarter. Correct the single exception and round the two exact
rational contractions. This gives count \(854,992,153\) and
first wrapped moment \(15402204292790267883909783\), checked independently
by binomial formulas. The test uses one window on a controlled
clustered source. It prices the moments without listing physical
records or acquiring an AP histogram.
[Replay](../code/experiments/broad_window_collar_repair.py)
