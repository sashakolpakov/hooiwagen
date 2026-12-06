# Recovering a native center from a contaminated physical cloud

Let \(f\in\mathbb Z^D\) be an unknown nonzero vector. Let \(\mu\) be an integer noise law invariant under independent coordinate sign changes. The input supplies a sampler for \(\pi\), with common mass
\[
 \sum_x\min\{\pi(x),\mu(x-f)\}\ge\alpha>0.
\]
The search uses lower bounds on \(\alpha\) and on the signal parameter below. The template may depend on the input. Its probabilities and the center do not enter the computation. If the guarantee is instead a Hellinger affinity \(a=\sum_x\sqrt{\pi(x)\mu(x-f)}\), one may use \(\alpha=a^2/2\) by Cauchy–Schwarz applied to the pointwise minimum and maximum.

## Coordinate reflection

Normalize the common mass and translate its center to zero, giving a law \(\nu\le\mu/\alpha\) with \(f+\nu\) present in \(\pi\) with mixing weight at least \(\alpha\). Write \(P_i\) for the \(i\)-th marginal of \(\nu\) and \(R_c P\) for reflection of a scalar law about \(c\). Let \(b_i=\|P_i-R_0P_i\|_{\rm TV}\).

Choose an odd bounded scalar function \(\phi_i\) with \(\mathbb E_\nu\phi_i(Z_i)=b_i\), by assigning \(+1\) to the more likely atom in each pair \(z,-z\), \(-1\) to its opposite, and zero on ties. Signs under \(\mu\) are independent fair signs conditional on all magnitudes, with zero coordinates fixed. For every \(u\in\mathbb R^D\), the conditional product of coshes gives
\[
  \log\mathbb E_\mu e^{\sum_i u_i\phi_i(Z_i)}\le \|u\|_2^2/2.
\]
The elementary entropy inequality \(\mathbb E_\nu g\le {\rm KL}(\nu\Vert\mu)+\log\mathbb E_\mu e^g\) follows from Jensen applied to the change of measure. Here \({\rm KL}(\nu\Vert\mu)\le\log(1/\alpha)\). Taking \(u_i=b_i\) proves
\[
                          \sum_i b_i^2\le2\log(1/\alpha).
\]

Fix \(0<\eta\le1\). Assume at most \(s_0\) marginals \(P_i\) have largest atom less than \(\eta\). The remaining coordinates with \(b_i>\eta/4\) number at most \(32\eta^{-2}\log(1/\alpha)\). At each coordinate use the samples to minimize
\[
       d_{\rm K}(\widehat P,R_c\widehat P)
       \quad\text{over } c\in\mathbb Z,
\]
where \(d_{\rm K}\) is the supremum distance between scalar cumulative distribution functions and \(\widehat P\) is the empirical law of the observed coordinate. Both translations and reflections preserve \(d_{\rm K}\), using left limits at atoms for reflections. Write \(P\) for the true coordinate law of \(f+\nu\). At the true center, \(d_{\rm K}(P,R_{f_i}P)\le b_i\). Composing reflections about a distinct integer \(c\) and \(f_i\) translates by a nonzero integer. A shift by any nonzero integer moves a CDF by at least its largest atom in sup norm, by evaluating the mass in an interval of that length containing the atom. Therefore
\[
       d_{\rm K}(P,R_cP)\ge\eta-b_i\qquad(c\ne f_i).
\]
If \(d_{\rm K}(\widehat P,P)\le\eta/16\), every reflection score changes by at most \(\eta/8\). Thus the empirical minimizer is uniquely \(f_i\) at each of the stated good coordinates, including atomic laws with no mass at the center.

Conditional on \(t\) independent draws from \(f+\nu\), taking \(t=O(\eta^{-2}\log(2D/\eta))\) achieves this CDF accuracy simultaneously with probability at least \(3/4\). For an elementary proof, couple each sample through the quantile function to a uniform number on \([0,1]\); all scalar CDF evaluations are then evaluations of the uniform empirical CDF. A grid of mesh at most \(\eta/32\), Hoeffding at its endpoints with deviation \(\eta/32\), and monotonicity give the claim. Independence between coordinates is unnecessary. The empirical minimization costs polynomial bit time per coordinate. The ordering of observed and reflected atoms changes only at the \(O(t^2)\) pair midpoints. Test all integral breakpoints and an integer from every intervening interval containing one, with a fixed tie convention.

## When energy guarantees informative atoms

Suppose also that \(\mu\) is invariant under coordinate permutations and \(q(Z)=\sum_i Z_i^2\le B\) with probability one. Put \(L=\max(1,\lceil\sqrt{8B/D}\rceil)\). In each realization at most \(D/8\) sites have \(|Z_i|\ge L\). Given their number they are a uniform subset. For any fixed \(S\subseteq[D]\), let \(N_S\) count its sites with \(|Z_i|\ge L\). Expanding \(2^{N_S}\) over subsets and bounding each hypergeometric inclusion probability by \(8^{-|J|}\) gives
\[
                 \mathbb E_\mu 2^{N_S}\le (1+1/8)^{|S|}.
\]
Take \(S=\{i:\nu(|Z_i|\ge L)\ge 1/2\}\). The entropy inequality now gives
\[
        |S|\big((\log2)/2-\log(1+1/8)\big)\le\log(1/\alpha).
\]
On the other coordinates the integer interval \((-L,L)\) has more than half the mass, so \(\max_z P_i(z)\ge1/(4L)\). Thus \(s_0=O(\log(1/\alpha))\) suffices at \(\eta=1/(4L)\). This covers the full \(B=O(D)\) energy range, even a signed shell with every site occupied. More generally it covers \(B/D=\operatorname{polylog} D\) with the costs below. Another criterion, at any height, is a fixed scalar alphabet of size \(s\) containing the entire noise support at each coordinate. Then \(\eta=1/s\), \(s_0=0\), and no permutation symmetry or energy bound is needed. The common alphabet may be replaced by a known upper bound on the number of distinct allowed values per coordinate.

## Acquiring and validating the center

Each batch of \(t\) input draws consists entirely of common-component draws with probability at least \(\alpha^t\). The algorithm samples only from \(\pi\) and never identifies this event. On a good batch, except with conditional probability \(1/4\), its center estimate agrees with \(f\) at all but
\[
        k=\min(D,s_0+\lceil32\eta^{-2}\log(1/\alpha)\rceil)
\]
coordinates. Try all subsets of size \(k\) as the free sites, retaining the estimate on every complementary site. For the original native coefficient problem the prime equation on the free sites is an integral affine lattice obtained by HNF. Exact fixed-dimensional closest-vector enumeration minimizes the physical squared norm there, and the original checks verify the output. If the slice contains zero, the requested nonzero optimum on a homogeneous slice is found by SVP. On a slice containing a true global minimum, its cheapest nonzero solution is a global minimum. An unknown bound on the minimum can be replaced by trying the original energy caps, or retaining the cheapest verified nonzero candidate; no negative certificate for a cap follows from a failed batch.

With \(O(\alpha^{-t}\log(1/\delta))\) batches the success probability is at least \(1-\delta\) under the stated promise. Charge \(O(D^k)\) slices per batch, a dimension-\(k\) exact CVP or SVP in each, and the actual input sampler and coordinate encoding. The resulting bound is quasipolynomial in the input size at inverse-quasipolynomial \(\alpha\), polylogarithmic \(s_0,1/\eta\), polynomial physical dimension and bit heights, and quasipolynomial sampler cost. A clean coherent sampler is unnecessary. Existence of an input-generated physical cloud with this common mass at a true optimum remains a separate requirement.
