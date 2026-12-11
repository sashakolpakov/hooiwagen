# Gaussian sampling and approximation from complete affine ideal balls

Let \(M\) be any marked unary lattice over \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), with its positive rational invariant physical metric \(b\). Put \(g=g(M)=\det(\operatorname{Gram}M)^{1/n}\) and let \(\Lambda=M^\#\) be its ordinary physical dual. Then \(g_\#=g(\Lambda)=1/g\). The dual, its mark, its rational Gram and coordinates are obtained by integer and rational linear algebra. Neither an integral unimodular metric nor a special ideal class is assumed.

Suppose a bounded-error quantum algorithm lists every point of every such unary affine ball of squared radius at most \(C g(M)\), where \(C=C(n)\ge1\) is known. Write \(T(n,\beta)\) for the complete-list clock at binary input length \(\beta\). We use a clock with a fixed polynomial exponent in \(\beta\), as in the sources below. For \(C\le n/(\log(2n))^2\), one obtains **simultaneously on all unary inputs** an \(O(n/C)\) length approximation for SVP, SIVP and CVP at arbitrary rational targets. Below the input's original cutoff the answers for SVP and CVP are exact. The running time has the same quasipolynomial order as \(T(n,\operatorname{poly}(\beta))\), with fixed original-height exponent. The bound uses two applications of the cutoff: the dual list reduces the length of a Gaussian sample by a factor of order \(\sqrt C\), and the primal list handles optima below \(\sqrt{Cg}\). [Complete affine lists at every fixed cutoff](QUASIPOLYNOMIAL_AFFINE_IDEAL_BALLS_AT_EVERY_FIXED_DETERMINANT_MULTIPLE.md) · [One uniform growing cutoff](A_UNIFORM_GROWING_AFFINE_IDEAL_RADIUS_IN_QUASIPOLYNOMIAL_TIME.md)

## The finite-grid decoder

The precise Gaussian claim allows \(C\ge1\) and any rational center \(c\in\mathbb QM\). Write \(\rho_s(y)=\exp(-\pi\|y\|_b^2/s^2)\), and let \(D_{M,s,c}\) have weight \(\rho_s(x-c)\) at \(x\in M\). For rational \(0<\epsilon\le1/2\), put \(\ell=\lceil\log_2(1/\epsilon)\rceil\), \(\tau=10(\lceil\log_2(2n)\rceil+2)\), and choose a dyadic rational \(d\) with \(g_\#/2<d\le g_\#\) by comparing \(n\)-th powers. Use rational parameters
\[
 R^2=Cd,\qquad
 U=\max\{4,\ \tau^2+8(\ell+4),\ 8(n+\ell+4)/C\},\qquad s^2=U/d .
\]
Here \(C\) can be a rational lower bound for the supplied cutoff. All quantities have polynomial written height, including for fractional ideals and very uneven original metrics. A bounded circuit prepares the Gaussian amplitude state with squared amplitudes \(D_{M,s,c}\) to vector error at most \(\epsilon\), including ancillary registers relative to their clean reference. In particular the sampling error in total variation is at most \(\epsilon\).

Use the established finite Fourier decoder construction with \(\Lambda\) in metric \(S=s^2 b\) and with center \(s^{-2}c\). Its fine grid \(L=q^{-1}\Lambda\) for a power of two \(q\) has polynomial bit length per coordinate. The actual centered residual distribution in the decoder error is
\[
                      p(z)=e^{-4\pi\|z\|_S^2}/\rho_{1/2,S}(L).
\]
For any coset \(t+\Lambda\) query the dual ideal's complete affine list through \(R^2\) in metric \(b\), using center \(-t\) and adding \(t\) to each result. Filter membership and radius exactly, and return a least-norm residual, breaking ties in a fixed lexicographic order or declaring a tie. Independent repetitions followed by union of the filtered lists reduce pointwise probability of an incomplete list to \(\eta=\epsilon^2/512\). In the coherent decoder fix a finite time cap, defer all measurements and retain all work for inversion. All finite-grid targets have polynomial height uniformly, so a common circuit clock suffices. The Fourier lemma estimates its effect using the **average under \(p\)** of these pointwise error probabilities. There is no union bound over the \(q^n\) possible targets. This is the closest-from-list decoder of Construction 28.3 with the finite circuit of Construction B.1; the following estimates supply the new radius and error hypotheses for Proposition B.2. [Primary statements and proofs, §§28.2 and B.1–B.2](../../research_sources/anthropic_lattices/papers/01-quasi-polynomial-quantum-algorithms.txt)

First, the probability of missing the ball is at most \(2^{n/2}e^{-2\pi s^2R^2}\). Split off half the exponent and use the centered Gaussian mass ratio on \(L\), which is at most \(2^{n/2}\) by Poisson summation. Second, for fixed \(0\ne v\in\Lambda\), on \(\|z-v\|_S\le\|z\|_S\) one has
\[
 e^{-4\pi\|z\|_S^2}\le
           e^{-\pi\|v\|_S^2}e^{-4\pi\|z-v/2\|_S^2}.
\]
Summing the shifted Gaussian over \(L\) costs at most the centered mass by Poisson summation. Hence the probability that **any** competing representative is as close or closer is at most \(\delta_\Lambda=\sum_{v\in\Lambda\setminus0}e^{-\pi\|v\|_S^2}\). This bound includes all ties and uses no pointwise uniqueness premise. The total decoder error obeys
\[
             \delta_{\rm dec}\le\eta+2^{n/2}e^{-2\pi s^2R^2}+\delta_\Lambda .
\]

To bound the last term, \(\Lambda/\sqrt{g_\#}\) is an ordinary stable determinant-one lattice. Indeed the unique first canonical space is invariant under the mark and would otherwise span a proper nonzero \(K\)-subspace of the unary field line. Thus every nonzero sublattice of this rescaled lattice has covolume at least one and its shortest squared length is at least one. Reverse Minkowski bounds its nonzero Gaussian mass at exponent \(-\pi\tau^2\|y\|^2\) by \(1/2\). Pulling out the additional exponent at each nonzero point gives
\[
                \delta_\Lambda\le \tfrac12\exp[-\pi(s^2g_\#-\tau^2)] .
\]
Both the radius-tail bound and \(\delta_\Lambda\) are at most \(\epsilon^2/512\) with the parameters above. [Regev and Stephens-Davidowitz, reverse Minkowski theorem](https://annals.math.princeton.edu/2024/199-1/p01)

Proposition B.2 gives vector error at most \(\sqrt{2\delta_{\rm dec}+3\delta_\Lambda}+\epsilon/2\le\epsilon\). Its Fourier transform identifies the \(S\)-dual with \(s^{-2}M\); multiplication by \(s^2\) on its labels produces the stated physical center and width. The finite-grid circuit and its inverse charge the full uniform list cost with amplification polynomial in \(\log(1/\epsilon)\) and binary heights. In particular this construction applies when the dual has several short points in the decoder radius. It uses the primary circuit rather than postselecting a short word. [Finite Fourier implementation and error theorem](../../research_sources/anthropic_lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf#page=254)

## The achieved approximation

Set \(\epsilon=1/64\). On \(C\le n/(\log(2n))^2\), the chosen width has \(s=O(\sqrt{ng/C})\), with absolute constants. Poisson summation on \(M\) gives, uniformly in \(c\),
\[
 (1-\delta_\Lambda)s^n/\det M \ \le\ \rho_s(M-c)\
            \le (1+\delta_\Lambda)s^n/\det M,
\]
where \(\det M\) is its covolume. The nonzero dual mass at width parameter \(\sqrt2s\) in the Poisson exponent can only decrease. Splitting the primal tail exponent in half gives
\[
 \Pr_{D_{M,s,c}}[\|x-c\|_b>2s\sqrt n]\le
 e^{-2\pi n}2^{n/2}(1+\delta_\Lambda)/(1-\delta_\Lambda).
\]
At \(c=0\) the probability of zero is at most \((\sqrt g/s)^n/(1-\delta_\Lambda)\), and \(s\ge2\sqrt g\). These inequalities and the finite state error give constant success for a point within \(2s\sqrt n\) of any rational target, and for a **nonzero** such point at the origin. Membership, length and nonzeroness when required are tested exactly. Repeat for any requested overall bounded confidence.

On the primal input, run the exact closed list through \(Cg\). Actual squared grades of a rational target lie on a known rational grid, so floor the endpoint to that grid by rational power comparisons if necessary. For SVP take the cheapest nonzero point if the list contains one. Otherwise \(\lambda_1>\sqrt{Cg}\) on the joint completeness event, and the verified sample has length at most \(O(n\sqrt{g/C})\). Dividing gives \(O(n/C)\) in length. The rotations of that nonzero sample are \(n\) independent words of the same length, and the rotations of a shortest word show all successive minima equal \(\lambda_1\). This gives the same SIVP factor. For CVP take a closest point in a nonempty primal list, including distance zero. An empty list implies distance greater than \(\sqrt{Cg}\), giving the same ratio for the shifted sample. Allocate separate failure probabilities to the complete primal list and sampling; an exact membership check cannot certify completeness of an empty randomized list.

For every fixed requested \(C\) the affine-list algorithm has the strict \(2^{O_C(\log^2(2n))}\operatorname{poly}(\beta)\) clock (use a fixed-degree fallback for bounded \(n\)). The uniform unbounded cutoff in the linked finite-menu theorem yields the approximation with its \(2^{O(\log^2(2n)\log(2+\log(2n)))}\operatorname{poly}(\beta)\) clock. Apply the Gaussian result with any smaller rational cutoff to enforce the displayed size condition at finite degrees, or handle those degrees by fixed-dimensional exact search. For a source with normalized squared minimum \(\gamma=\lambda_1^2/g>C\), the achieved SVP length ratio is \(O(n/\sqrt{C\gamma})\); the worst-case bound above substitutes only \(\gamma>C\). The argument supplies an approximation on the empty-list branch. It supplies exact firsts there only if some additional operation recovers them.
