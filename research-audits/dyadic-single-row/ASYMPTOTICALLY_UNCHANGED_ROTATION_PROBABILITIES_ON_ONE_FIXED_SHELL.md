# Conditioning on one grade preserves the rotation probability asymptotically

Use the hypotheses of [Sharp rotation incidence on one uniformly preparable shell](SHARP_ROTATION_INCIDENCE_ON_ONE_UNIFORMLY_PREPARABLE_SHELL.md). The source \(P\) has integral working Gram \(q\), ordinary dimension \(d=rn\) for fixed native rank \(r\), and polynomial numerical bounds on its cap \(B\), largest canonical length slope and chosen integer Gaussian width \(s\). Write \(m=s^2\), \(U\sim D_{P,s}\), and \(T=\sum_{i=1}^n b_i^2\) for the independent free track with \(b_i\sim D_{\mathbb Z,s}\). Write \(\nu_s=\mathbb E b_i^2\). For \(0\ne v\in P\) with \(q(v)\le B\), and a dyadic divisor \(k\mid n\) with \(k\le C\log(2n)\), let \(A_v\) be the event \(U-v\perp \mathbb Q(\zeta_{2k})v\) and \(p_v=\Pr(A_v)>0\).

For any fixed \(C_0\), every integer \(G\) with \(|G-md/(2\pi)-n\nu_s|\le C_0m\sqrt n\) satisfies
\[
      \frac{\Pr(A_v\mid q(U)+T=G)}{p_v}=1+o(1).                    \tag{1}
\]
This includes the computable grade within \(2m\) of the center used in the predecessor. The error tends to zero uniformly over arbitrary sequences of admissible inputs, words, packet degrees and grades, for fixed rank, cap and width exponents and fixed constants \(C,C_0\).

## The two source energy laws

Let \(X=(\pi q(U)/m-d/2)/\sqrt d\). Under the unconditional source law and under its law conditional on \(A_v\), \(X\) converges weakly to the centered normal distribution of variance \(1/2\). To prove this, use \(K=P\cap(\mathbb Q(\zeta_{2k})v)^\perp\) with the perpendicular taken to the real span. The conditional source is \(v+D_{K,s}\) in an orthogonal sum. For the unconditional case set \(v=0,k=0,K=P\). In both cases the preceding source proves that the decreasing convex function
\[
         F(a)=\log\sum_{y\in K^\#}e^{-\pi m a\|y\|^2}
         \quad\text{satisfies}\quad 0\le F(1/2)=O(1+k\log(2n)).
\]
For \(1/2\le u\le1\), convex interpolation bounds \(F(u)-F(1)\) by \(2(1-u)F(1/2)\). For \(u\ge1\), the slope from \(1\) to \(u\) is at least the slope from \(1/2\) to \(1\), giving \(0\le F(1)-F(u)\le2(u-1)F(1/2)\).

Fix any real \(t\), put \(z=t/\sqrt d\) and \(u=(1-z)^{-1}\). Poisson summation gives the exact real log moment generating function
\[
 \log\mathbb E e^{tX}
   =z(\pi q(v)/m-d/2)-\tfrac{d-k}{2}\log(1-z)+F(u)-F(1).
\]
Here the expectation uses the specified source law. For all sufficiently large \(n\) this is \(t^2/4+O_t((1+k\log(2n))/\sqrt d)\), by the preceding bound, \(q(v)/m\le1\), and the second-order expansion of \(-\log(1-z)\). The error tends to zero uniformly. For clarity, the exponential moments at \(t=\pm1\) give tightness, and those at \(\pm(2|t|+1)\) allow passage of each moment generating function to any weak subsequential limit by truncation. This identifies every limit by the normal moment generating function. Weak convergence gives convergence in bounded-Lipschitz distance. Applying this to any proposed violating sequence proves uniform convergence of the distance between the two laws to zero.

## Uniform smoothing on the integer grade grid

Write \(f(j)=\Pr(T=j)\), including \(f(j)=0\) for \(j<0\). The eight-square mixture in the predecessor reveals data leaving, up to an integer translation, one uniform residue on \(\{0,\ldots,m-1\}\) and an independent \(\operatorname{Bin}(l,1/2)\). Except on a set of probability \(e^{-\Omega(n)}\), one has \(l\ge c n\). Let \(b_l(a)\) denote this binomial mass, extended by zero. To bound its first difference, split it into two binomials of sizes \(\lfloor l/2\rfloor,\lceil l/2\rceil\). The first has maximum \(O(l^{-1/2})\), and by unimodality the sum of absolute first differences of the second is twice its maximum. Convolution therefore bounds the maximum absolute first difference by \(O(1/l)\). Given the revealed translation \(j_0\), the conditional mass at \(j\) is \(b_l(\lfloor(j-j_0)/m\rfloor)/m\). Averaging, for all integers \(j,j'\),
\[
 \sup_j f(j)=O((m\sqrt n)^{-1}),\qquad
 |f(j)-f(j')|
 \le {C_1\over mn}\big(1+|j-j'|/m\big)+e^{-\Omega(n)}.            \tag{2}
\]
The rare flags are absorbed in the first estimate since \(m\) is polynomial numerically.

For any integer \(G\), set \(x_j=(\pi j/m-d/2)/\sqrt d\). At the **coarse** grid points \(x_{am}\), \(a\in\mathbb Z\), prescribe \(h_G(x_{am})=m\sqrt n\,f(G-am)\) and interpolate linearly on each interval. The functions \(h_G\) are uniformly bounded by (2). Adjacent coarse values differ by \(O(n^{-1/2})\), while their spacing is \(\pi/\sqrt d\). Thus their Lipschitz constants are uniformly bounded at the stated rank. For every fine grid point \(x_j\), both adjacent coarse labels differ from \(j\) by at most \(m\). A second application of (2) gives
\[
     \sup_{G,j}|h_G(x_j)-m\sqrt n\,f(G-j)|=O(n^{-1/2}).
\]
This interpolation allows \(G,s\) and the source lattice to vary. Since \(q(U)\) is an integer, the bounded-Lipschitz comparison now gives
\[
 \sup_{G\in\mathbb Z} m\sqrt n\,
 \left|\Pr(q(U)+T=G\mid A_v)-\Pr(q(U)+T=G)\right|=o(1).            \tag{3}
\]
With probability at least \(3/4\) the source energy differs from \(md/(2\pi)\) by at most a fixed multiple of \(m\sqrt n\). On the central range in (1) the predecessor's padding point-mass bound then gives unconditional grade mass at least \(c_{C_0}/(m\sqrt n)\). Division in (3), followed by Bayes' rule, proves (1). Outside that band (3) remains an absolute comparison.

## Preparation and sampling accuracy

The theorem compares ideal probabilities. The predecessor's finite Gaussian preparation has vector error \(2^{-\Theta(d)}\) at the chosen width. Conditioning on the central grade multiplies this error by at most \(O((m\sqrt n)^{1/2})\). The resulting additive event error is \(o(p_v)\) uniformly by the [original projection bound](FINDING_SAMPLED_SHELLS_WITH_A_RELATIVE_ROOT_ORBIT_THROUGH_AN_ORIGINAL_MINIMUM.md#a-lower-bound-for-the-actual-endpoint-law). Thus measured circuit probabilities have the same relative asymptotic for each successfully prepared state, with independent fresh preparations for repeated samples.

For the one chosen grade, both probabilities can also be estimated on supplied words. Take \(p_{\rm low}\) a positive rational lower bound from that projection estimate uniform in the allowed \(k\), with \(\log(1/p_{\rm low})=O(\log^2(2n))\). Multiplicative Chernoff bounds applied to independent unconditioned and shell samples give relative sampling error \(O(1/\log(2n))\) simultaneously for every protected event except with probability \(\delta\), using \(O(p_{\rm low}^{-1}\log^2(2n)[d\log(2+B)+\log(2n/\delta)])\) samples of each law for all sufficiently large \(n\). This uses the constant-factor comparison from the predecessor, the packing bound \((1+2\sqrt B)^d\), and at most \(n\) choices of \(k\). The known shell-retry cost is polynomial per accepted sample, with its failure probability budgeted separately. Exact pairings with a supplied \(v\) evaluate its empirical count on these shared sample sets. Identifying an unknown shortest displacement remains a separate search.
