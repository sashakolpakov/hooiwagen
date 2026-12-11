# Logarithmic-order reducible filters on compact cyclic tracks

Use the written cyclic lattice \(V=\mathbb Z^{rn}+\mathbb Zu/q\) of the [centered-track recurrence theorem](SHORT_RATIONAL_RECURRENCES_IN_CENTERED_SPLIT_PRIME_TRACKS.md), at fixed track count \(r\) and dyadic degree \(n\). In the prime case \(q=p\). Assume \(q\le A^n\) for a fixed \(A>1\). For each track of a centered first, let \(z\) denote its ordinary integer coefficients after multiplication by \(q\). Reading in an odd signed stride gives \(z_{i+n}=-z_i\), \(|z_i|\le q/2\), and
\[
                       z_i\equiv a b^i\pmod q
\]
for an unknown amplitude \(a\) and the known unit \(b\) of the trial stride. The strides and the recurrences can differ between tracks. Write \(Ez_i=z_{i+1}\) in that track's order.

Suppose some first of \(V\) has a nonzero rational filter on each track, each of degree at most \(1\le D<n\), with at most \(k\) failed cyclic starts in total. The filters may be reducible, repeated and of unbounded coefficient height. There is a search in the actual lattice that returns a shortest word in
\[
    \exp\!\left(O_{A,r}\big(D^2+D(k+1)+(k+1)\log(2n)\big)\right)
                      \operatorname{poly}(\beta)
\]
bit operations, where \(\beta\) is the total written input length. In particular \(D,k=O(\log n)\) are allowed simultaneously at cost \(\exp(O_{A,r}(\log^2(2n)))\operatorname{poly}(\beta)\). This extends the fixed-\(D\) compact-prime construction in the linked note. The algorithm seeks one unrestricted first under the retention promise. False trials can supply words outside the recurrence class. If the original compiler includes its inverse, apply it to the winning word.

## A first filter reduces all coefficient magnitudes

Test all stride tuples, at most \((2n)^r\). Clear the true filter's content and remove any initial power of \(T\) by shifting its failed starts. Call the resulting primitive polynomial \(F\). It has nonzero end coefficients. A zero track can be treated by including the constant filter one in the final list. The zero-label integer axes can also be compared directly. We work on a nonzero centered track. In particular its residue amplitude is nonzero modulo \(q\) and its entries never vanish.

If \(n\le8(D+1)(k+1)\), scanning all \(q\) class labels is within the stated bound, with polynomial work per label to center and compare all its coordinates. The nonzero integer axes handle the zero label. Otherwise cutting a length-\(n\) segment at its failed starts gives at least \((n-k)/(k+1)\) consecutive good starts somewhere on the track. Take that many consecutive physical entries, rounded up as available. Extend them bilaterally over \(\mathbb Q\) using \(F\), and let \(G\) be the primitive minimal annihilator of the resulting nonzero sequence. It divides \(F\) in \(\mathbb Z[T]\), up to sign, by polynomial division over \(\mathbb Q\) and Gauss's lemma. Its degree \(d\) lies in \([1,D]\).

For \(\ell\) consecutive entries in this window write \(m=\ell-2d+1\), so \(m\ge n/(2(k+1))\). The integer-window determinant estimate in the linked note gives
\[
                 M(G)^m\le d!\,q,\qquad
                 \|G\|_\infty\le2^d M(G)
\]
for Mahler measure \(M\). The same estimate holds for composite \(q\): in the difference of the two shifted Hankel matrices \(TH_0-H_m\), column \(j\) modulo \(q\) is \(b^j\) times column zero. Subtract these multiples to see the factor \(q^{d-1}\) in the determinant's integer content. Its coefficient one-norm is at most \(d!q^d\) by centering. The primitive polynomial of the \(m\)-th powers of the roots, with multiplicities and leading coefficient raised to \(m\), has Mahler measure \(M(G)^m\), as in the linked proof. It divides the determinant by a scalar integer multiple of absolute value at least \(q^{d-1}\).

Enumerate all nonzero primitive \(G\) through degree \(D\) with nonzero constant coefficient and height at most \(H=2^D\lceil(D!q)^{1/\lfloor n/(2(k+1))\rfloor}\rceil\). The search need not know the clean window. Here \(\log H=O_A(D+k+1)\), since \(\log q\le n\log A\) and the denominator in the exponent is at least \(2D\). On a correct trial one recurrence inside the clean window gives \(aG(b)=0\bmod q\), using only the invertibility of \(b\). Thus on the entire track, including failed starts, the unknown word
\[
                      w=G(E)z/q
\]
has integer entries bounded by \(U=\max(1,(D+1)H)\). At a prime with nonzero amplitude one may filter trials by \(G(b)=0\bmod p\). At a composite modulus the algorithm keeps the trials without that test. The unknown \(w\) is used only in the proof. The preceding steps work per track even if a nonzero amplitude is a nonunit modulo \(q\).

## Bounding individual factors on long residual runs

Set \(Q_0=F/G\), taking signs consistently. This integer polynomial has nonzero constant coefficient and degree at most \(D-d\). At every original good start we have \(Q_0(E)w=0\). On each maximal cyclic run of \(s\ge4D\) consecutive good starts, the actual values of \(w\) through the last start plus \(\deg Q_0\) agree with one bilateral rational sequence satisfying \(Q_0\). Use the signed extension across the seam when needed. If the entire cycle passes, its bilateral sequence is already defined. If \(Q_0\) is constant, every good-start value is zero.

Write \(G_j\) for the primitive minimal polynomial of this extension on the \(j\)-th long run, taking \(G_j=1\) for the zero sequence. Each \(G_j\) divides \(Q_0\). For a nonconstant \(G_j\) of degree \(d_j\le D\), use \(4D\) consecutive entries of this extension lying in the actual bounded run. The same Hankel determinant estimate, now with coefficient bound \(U\) and only integer content one, gives
\[
             M(G_j)^{4D-2d_j+1}\le d_j!(2U)^{d_j},
             \qquad M(G_j)\le \sqrt{2DU}.
\]
Indeed \(d_j!\le D^{d_j}\) and \(4D-2d_j+1\ge2d_j\). Let \(R_0\) be the primitive least common multiple of the \(G_j\), or one when there are no nonconstant ones. Then \(R_0\mid Q_0\). Each irreducible factor \(B\) of \(R_0\) occurs in a particular \(G_j\), and each nonzero integral complementary factor has Mahler measure at least one. Consequently
\[
                       \|B\|_\infty\le 2^D\sqrt{2DU}.
\]
This bound on each separate factor suffices even when the coefficient height of their product is much larger. All factors with their multiplicities have total degree at most \(D-d\).

Enumerate lists of positive-degree integer polynomials of total degree at most \(D-d\), including the empty list, with each coefficient bounded by \(2^D(2DU)\). The total number of coefficient positions in a list is at most \(2(D-d)\), and there are at most \(2^D\) ordered degree compositions. Hence all products \(R\) can be tried at cost \(\exp(O_A(D(D+k+1)))\), including the enumeration of \(G\). There is no need to test irreducibility. Products are nonzero and their bit lengths are polynomial in \(D,k,\beta\).

On a correct trial \(R=R_0\) kills \(w\) at every start of every long run. At the last starts this uses the agreement through the last start plus \(\deg Q_0\) and the degree bound \(\deg R_0\le\deg Q_0\). The remaining starts consist of failures and good runs of length less than \(4D\). They lie in the union of the **forward** stride intervals of length \(4D+1\) beginning at the failed starts. A track with no failures has a full long run. Thus the nonzero output positions of \(R(E)G(E)z\) are contained in these intervals. The proof never requires the same active modes on distinct runs.

## Exact search in the original lattice

Guess a total of at most \(k\) centers on the \(rn\) starts. For each track use the just-enumerated products for its own stride, and impose the exact vanishing of \(R(E)G(E)\) outside the forward intervals. For a proposed zero track one can instead impose its vanishing everywhere. Every nonzero trial product has degree at most \(D<n\), so its map on the signed cycle is invertible over \(\mathbb Q\), by irreducibility of \(T^n+1\). The rational solution space on all tracks therefore has dimension at most \((4D+1)k\). Intersect with the actual written \(V\) using integer normal forms, clearing the denominator \(q\) in its coordinate matrix. Exact SVP on each nonzero intersection in its physical coefficient metric costs \(2^{O(Dk)}\operatorname{poly}(n,\beta,D,k)\) using the same low-dimensional solver as the linked note. Every candidate is original, and a correct interval and factor trial retains a first. The center guesses take \((1+rn)^{O(k)}\) trials. The factors for independent tracks multiply costs only by the fixed \(r\) in the exponent.

For the extension beyond split primes the required model is the written cyclic cube with centered progressions on the individual tracks, unit stride ratios satisfying \(b^n=-1\bmod q\), and compact numerical modulus. The [same-rank cyclic construction](SAME_RANK_CYCLIC_CUBE.md) describes the original-word correspondence when that model comes from a compiler. Compactness and sparse recurrence failures are separate hypotheses; neither is supplied by this search.
