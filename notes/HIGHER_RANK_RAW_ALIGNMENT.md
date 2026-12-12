# Exact CRT alignment in a few auxiliary profiles

Let \(p\) be the original odd native split prime, \(\omega\) a root of order \(2n\), and \(W(t)_j=\operatorname{center}_p(t\omega^j)\). Fix an auxiliary modulus \(Q\) coprime to \(p\) and a written auxiliary affine profile \(a+U\subseteq(\mathbb Z/Q)^n\), where \(U\) has at most \(r\) generators. The task is to acquire an actual centered multiplier \(t\ne0\) whose raw row belongs to the profile outside at most \(k\) sites. The profile spans can differ independently across the CRT factors of \(Q\). Combine padded generator lists by CRT to get at most \(r\) common generators. Neither the multiplier nor its modulation coefficients are supplied.

There is an exact deterministic decision and acquisition algorithm of cost

\[
       n^{O(r+k+1)}2^{\operatorname{poly}(r)}(1+p/Q)
                           \operatorname{poly}(\text{input bits}).
\]

This needs no counter of size \(p\) or \(Q\). The same construction acquires the exact attained ordinary span at each auxiliary field, using actual raw rows as suppliers. [The rank-one planar case](PLANAR_CRT_RAW_ALIGNMENT.md)

## Small coordinate projections decide the whole chart

Fix a set \(G\) of required good sites, with \(|G|>r\). Let \(L=(p-1)/2\). On each \((r+1)\)-subset \(S\subset G\), put the native line congruence modulo \(p\) and the projected affine profile modulo \(Q\) on the same physical vector of \(d=r+1\) integers. This is an explicit lattice coset \(b_S+\Lambda_S\) of full rank. For its homogeneous basis use the \(pQ\)-coordinate rows and the CRT lifts of the native line generator and the auxiliary generators. HNF gives an integral basis. The index of the native line is \(p^{d-1}\), and the auxiliary image has at most \(Q^r\) elements. Thus

\[
                    \operatorname{covol}(\Lambda_S)\ge p^{d-1}Q .
\]

Run exact \(3/4\)-LLL, and write \(\beta_i\) for the Gram–Schmidt lengths and \(R=\sqrt d L\). The box \([-L,L]^S\) lies in the ball of radius \(R\). There are two cases.

1. If the last length is \(\beta_d\le2R\), all the earlier lengths are at most \(2^{d/2+1}R\) by the Lovász inequalities. Exact sphere enumeration on the coset has at most \(\prod_i(1+2R/\beta_i)\) full coordinate tuples, with at most \(d\) times this many visited partial coordinates up to a fixed factor. In this case the product is at most \(2^{O(d^2)} R^d/\operatorname{covol}(\Lambda_S)\le 2^{O(d^2)}p/Q\). A point in the actual box names \(t\) by dividing any of its coordinates by the corresponding nonzero \(\omega^j\bmod p\). Check that actual centered row on the entire chart \(G\). One such finite projection suffices to exhaust all possibilities.
2. Otherwise \(\beta_d>2R\). The last integer basis coefficient of any point in the box lies in an interval of length strictly less than one. The center of the interval follows from the orthogonal projection of \(b_S\) along the last Gram–Schmidt direction. Its nearest integer is the only candidate, tested by a rational squared comparison. If it is absent the chart is empty. If present, the whole box intersection is contained in a known affine hyperplane in \(\mathbb Q^S\).

If all projections are of the second type, pull those affine equations back to \(\mathbb Q^G\) and intersect them. A nonempty intersection has rational direction rank at most \(r\). Indeed a direction space of higher rank projects surjectively onto some \(r+1\) coordinates, contrary to their proper equation. Compute its intersection with the **original joint congruence coset on all of \(G\)** by integer normal forms, retaining the offset and all gluing. Within a rational-affine lattice of rank at most \(r\), impose the centered coordinate bounds by exact fixed-dimensional integer feasibility. To exclude \(t=0\), choose one site and test its positive and negative nonzero branches. A feasible section point names the actual multiplier. A rank-zero section is already a single candidate. The argument works for composite auxiliary moduli. [Fixed-dimensional integer feasibility](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf)

Try the complements of \(k\) sites, since any fewer exceptions meet one of them. Cases \(|G|\le r\) can use fixed-dimensional integer feasibility directly on the full congruence coset instead of projections. Every failed chart or projection is charged. The final bounded-dimensional feasibility is why a thin projection does not require enumeration of the scalings in its rational space.

In fact each coordinate subset can have its **own** auxiliary affine profile module and auxiliary modulus \(Q_S\). The condition is that the actual centered raw row meet all of these written constraints. There need be no single global profile whose projections they are. A finite projection still names the multiplier, which is checked against every local constraint. In the all-thin case join the actual local congruence cosets on the full set of coordinates by HNF, in addition to the thin rational equations. If all size-\((r+1)\) subsets are tested, the same coordinate-rank argument gives a direction space of rank at most \(r\). For a partial family the number of independent physical coordinates cannot exceed the largest set containing no tested subset. For example, pricing all size-\((r+1)\) subsets separately within each of \(b\) written bags gives direction rank at most \(br\). With that rank affordable, one fixed-dimensional integer feasibility call decides the joint constraint. For a collection of arbitrary local restrictions the finite-side cost uses the largest \(p/Q_S\) among the tested projections.

## Recover the attained module and demix physical readings

For an auxiliary field factor \(\ell\mid Q\), require that an extra specified linear form \(\varphi(W(t)|_G)\) be nonzero modulo \(\ell\). Check it directly on the finite list, or impose one extra wrap variable on the thin section by

\[
                  1\le\varphi(W(t)|_G)-\ell z\le\ell-1 .
\]

To recover the span of the attained residues, start with an empty row basis and test a basis of its annihilator. Any positive test gives an actual raw row that raises the span. If all tests fail, the span is exact. Repeat independently at each field. The same argument with differences from one attained base point obtains the affine span of attainable residues. This step allows different actual suppliers at different fields and does not require a common spectral root or common local change of basis.

Suppose the attained rows span the intended local profile module with dimension \(r_\ell\). Solve their finite coefficient matrix in the original requested local profile basis. The original carry of a chosen calibrated row \(w\) on a word through energy \(B\) is \(c=w\cdot f/p\in\mathbb Z\), with \(|c|\le\lfloor\sqrt{Bq(w)}/p\rfloor\). On all good sites replace \(w\) by its known combination of the requested rows, and on the excluded sites keep its actual residual coefficients. After an integer carry tuple and exceptional physical digits are guessed, invert the local coefficient matrix to obtain all requested additive evaluations. An affine profile contributes its known extra additive row, which must be named or kept among the requested evaluations. One need only guess the carries for the local basis used at that field. This directly supplies true local measurements for the binomial-ratio interpolator when its three components are covered. A small auxiliary module by itself does not guarantee that its attained rows span it or that a panel of recovered lists pays the global norm gap. [Binomial-ratio interpolation](LOCAL_BINOMIAL_RATIO_LISTS.md)

## Dense exact modal fits imply a sparse original native relation

There is a stronger limit when every CRT factor uses a homogeneous combination of at most \(r\) fixed exponentials \((\alpha_i^j)_j\). The mode sets can differ at every factor, and their coefficients are unknown. Let \(H=\lceil p/Q\rceil\). Suppose a row matches such a profile outside \(k\) sites. A consecutive good run has length at least \(\lceil(n-k)/(k+1)\rceil\). For \(r,k\) polylogarithmic in \(n\), this length is much larger than \(r\). On this run every consecutive tuple of length \(d=r+1\) belongs to the **same** homogeneous CRT lattice. Translating the start multiplies each modal coefficient by a power of its own \(\alpha_i\). It also multiplies the original native line generator by \(\omega\). The fixed CRT lattice has covolume at least \(p^{d-1}Q\), as above. More generally, the same proof applies whenever the projected auxiliary tuples from all starts belong to one written module generated by at most \(r\) rows. One can test this condition directly on a bank of non-exponential profiles by taking the span of their shifted length-\(d\) restrictions.

In the finite projection case, every Gram–Schmidt length is at most \(2^{d/2+1}R\). Their product lower bound then puts every length at least \(2^{-O(d^2)}Q\). Back substitution using the size-reduction coefficients bounds every ordinary integer basis coordinate of an actual tuple by \(2^{O(d^2)}H\). Choose \(d+1\) distinct starts in the good run. Their basis coordinates have a nonzero integer kernel vector of height \(2^{O(d^3)}H^d\), using maximal minors and a free column. Apply that combination to the first entries of the tuples. Reducing the equality at \(p\) cancels the actual shared \(t\), producing a nonzero native word supported on at most \(d+1\) physical sites.

The thin case also gives a bounded-height sparse relation. Its proper rational span gives a homogeneous linear recurrence of order at most \(r\) on the good run. Trim zero endpoints of its coefficient vector and drop at most \(r\) end sites of the run. The remaining recurrence has nonzero leading and trailing coefficients, and defines the finite segment as part of an invertible rational recurrence. Pass to its minimal cyclic order \(s\le r\), with primitive integer polynomial \(F(X)\). The first \(s\) output functionals on the cyclic state space determine a state: if they vanish, the order-\(s\) relation makes all outputs vanish, so the original companion state is zero. The first \(s\) shifted states span this space. Consequently the initial \(s\)-by-\(s\) Hankel matrix \(H_0\) of the integer segment is nonsingular.

Let \(m\) be the length of the trimmed segment minus \(2s-1\), so \(H_m\) is still an integer Hankel matrix. For the order-\(s\) companion operator \(C\),

\[
                        C^m=H_mH_0^{-1}.
\]

Write \(D=|\det H_0|\). Every entry of \(C^m\) has denominator dividing \(D\), and archimedean magnitude at most \(s!p^s/D\) by cofactors and the centered bound. At every finite place the absolute values of its entries are at most \(|D|_\ell^{-1}\). For every characteristic root \(\lambda\), therefore, \(|\lambda|^m\le s\,s!p^s/D\) at the archimedean place and \(|\lambda|_\ell^m\le |D|_\ell^{-1}\) at all finite places. These follow by choosing a largest coordinate of an eigenvector in the respective norm. The multiplicative nonarchimedean Gauss norm of the primitive polynomial gives \(|\operatorname{lead}F|_\ell^{-1}=\prod_\lambda\max(1,|\lambda|_\ell)\): after rescaling each factor the two nonzero reductions multiply to a nonzero polynomial. Taking the finite-place product shows \(|\operatorname{lead}F|\le D^{s/m}\). The archimedean root bound now cancels that determinant factor and yields

\[
                         \|F\|_\infty\le2^s (s\,s!p^s)^{s/m} .                  \tag{1}
\]

This is constructive by rational recurrence and Hankel linear algebra. On any recurrence block, reduction modulo \(p\) gives \(F(\omega)=0\) after cancelling \(t\omega^i\). Thus \(F\) itself is a nonzero original native word supported on at most \(r+1\) sites. Neither proof promises minimum energy for the extracted anchor.

In the hard interval \(2^{n/4}\le p<2^{1+n/4}\), with \(p/Q\) quasipolynomial and \(r,k\) polylogarithmic, both extracted anchors have quasipolynomial height. In the thin branch this uses \(m=\Omega(n/(k+1))\) in (1). The catalogue of physical sparse words of those heights is quasipolynomial. Each nonzero word has nonzero cyclotomic norm and accounts for at most quasipolynomially many hard primes. Except for quasipolynomially many primes in the entire hard interval, no such exact modal alignment exists on a dense good set. This applies uniformly to input-selected mode sets, different CRT profiles, roots, multipliers and omitted sites. It does not extend to arbitrary auxiliary profile vectors in the acquisition theorem. [Prime counting in the hard interval](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Exact finite replays

Take \(n=8,p=534241,\omega=137611,Q=17\cdot97\), and good sites \(\{0,1,2,3\}\). The local mode roots are \(3,10\) at 17 and \(8,79\) at 97. Their relative powers are three and five respectively. These are different even after swapping either pair, so treating the modes as one orbit with a shared exponent relation would miss this written profile. One three-coordinate projection uses 970 exact enumeration nodes and 328 full CRT tests. It obtains exactly the six centered multipliers \(21569,169452,191021,343220,364789,512672\). Their attained spans have rank two at both fields. Independent local basis inversions give the two actual evaluations at each place, from the raw integer carry labels and four exceptional digits of a native minimum of energy 39. An exact lower-grade sphere check takes 109 nodes. The input source search itself uses no minimum or carry.

In a separate affine control with \(p=193,\omega=3,Q=65537\), use a rank-two written profile on five sites spanned by the two centered rows at multipliers 1 and 4, translated by the row at multiplier 7. All ten three-coordinate projections are thin. The induced affine section has rank two and 26 sphere nodes suffice to test it. Its full solution is \(\{2,3,6,7,8\}\), verified by independent exhaustive comparison. The thin fixture deliberately uses an affine offset and a constructed non-modal profile. The general high-height thin-section guarantee uses fixed-dimensional integer feasibility, rather than the finite fixture's sphere enumeration.

A thin modal control at \(p=193\) recovers \(X-3\) from its good raw run. A rank-two modal control at \(p=99713,\omega=5096,Q=17\) finds two centered multipliers on six good sites and extracts \(-8+50X+11X^2+66X^3\) from four small-dimensional tuples. It verifies direct native membership and has energy 7,041. A separate integer recurrence control with roots \(1/2,3\) checks the rational companion identity and (1) with a nontrivial leading coefficient 2. [Executable replay](../code/experiments/higher_rank_raw_alignment.py)
