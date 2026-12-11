# One high-cost padding track at quadratic grade

Let \(P\) be integral unimodular with positive squared norm \(q\), ordinary dimension \(d\), and a cyclotomic isometric mark of dyadic degree \(n\), with \(d/n\) fixed. Write \(B=d\); the squared minimum \(\mu\) of \(P\) is at most \(B\). The [sharp fixed-shell theorem](SHARP_ROTATION_INCIDENCE_ON_ONE_UNIFORMLY_PREPARABLE_SHELL.md) keeps the conditional incidence of an original direction using one ordinary coefficient track. Here every nonzero padding displacement costs more than \(B\), at the same quadratic grade. We retain the full mark on the padding. In particular the maximum of one linear score on a whole target shell gives an original first on a captured trial from a neighboring grade.

## A marked padding form with three adjustable energies

Take sufficiently large \(n\), an integer \(s\in[300\sqrt d,601\sqrt d]\) and \(m=s^2\). Let \(h\) be the least odd integer at least \(2d\), and \(L=\lceil\sqrt h\rceil\). In \(R=\mathbb Z[\zeta_{2n}]\) put \(\xi=\zeta_{2n}^{n/8}\), of order 16, and
\[
 a=h+(\xi+\xi^{-1})+L(\xi^2+\xi^{-2}),\qquad
 q_a(b)=\operatorname{av}(a b\bar b).
\]
Every embedding of \(a\) lies in \([h-2-2L,h+2+2L]\), whose lower endpoint exceeds \(B\) for sufficiently large \(d\). Its coefficient Gram is integral since the normalized trace takes integral elements to integers in this dyadic field. Consequently every nonzero \(b\in R\) has \(q_a(b)>B\). Multiplication by the full mark is isometric. In the power basis over \(\mathbb Z[\xi]\) the trace of each off-diagonal term is zero. The padding is thus the orthogonal sum of \(n/8\) ordinary rank-eight packets with the same form. In a single packet the energies of \(1,\ 1+\xi,\ 1+\xi^2\) are respectively
\[
                   w_1=h,\qquad w_2=2h+2,\qquad w_3=2h+2L .                 \tag{1}
\]
This follows by taking the constant coefficient of \(a|b|^2\) modulo \(X^8+1\).

Draw the padding from the Gaussian with weight \(\exp(-\pi q_a/m)\); its total integer energy is \(T\). Each of the three points in (1), and zero, has probability at least a fixed positive constant on its own packet. Indeed the packet eigenvalues divided by \(m\) lie in a fixed compact interval in \((0,\infty)\), so its Gaussian normalizer is bounded by a fixed rank-eight scalar Gaussian sum. For the same reason a packet energy has mean \(O(h)\) and second moment \(O(h^2)\). In particular \(\operatorname{Var}(T)=O(nh^2)\).

For any fixed \(C_0\), uniformly in the integer \(j\),
\[
 \Pr(T=j)\le C n^{-3/2},\qquad
 |j-\mathbb E T|\le C_0 h\sqrt n\quad\Longrightarrow\quad
 \Pr(T=j)\ge c_{C_0} n^{-3/2}.                                             \tag{2}
\]
Partition the packets into three groups of sizes differing by at most one. In group \(i\), subtract from the original packet law a fixed small positive weight \(\delta\) times the equal-probability distribution on zero and the indicated point of energy \(w_i\). The remaining law is nonnegative. Reveal the independent mixture flags and all inactive energies. The conditional sum has the form \(t_0+\sum_{i=1}^3 w_i X_i\), where the independent \(X_i\) have laws \(\operatorname{Bin}(l_i,1/2)\) and \(l_i\) are the active counts. With probability \(1-e^{-\Omega(n)}\) all \(l_i\ge c n\). By total variance and Chebyshev the conditional mean is within \(C_1 h\sqrt n\) of \(\mathbb ET\) with probability at least \(3/4\) for an absolute sufficiently large \(C_1\).

For the lower bound restrict to both good events, of joint probability at least \(1/2\). Round the three conditional binomial means to integers. The unresolved difference \(k\) from the target \(j\) is \(O_{C_0}(h\sqrt n)\). Since \(h\) is odd, take the representative \(r\in[0,h-1]\) of \(2^{-1}k\bmod h\); write \(r=y+Lz\) with \(0\le y<L\), \(0\le z\le h/L\). Then
\[
                  x=(k-w_2y-w_3z)/h\in\mathbb Z .
\]
All three adjustments \(x,y,z\) are \(O_{C_0}(\sqrt n)\), since \(h\asymp n\) and \(L\asymp\sqrt n\). Each adjusted binomial count is in its range at large \(n\) and has mass at least \(c_{C_0}/\sqrt n\) by the central binomial estimate and consecutive probability ratios. The joint choice proves the lower half of (2).

For the upper bound, on good flags consider all integer triples hitting any fixed \(j\). The second and third counts \(y,z\) satisfy \(y+Lz=r_0\bmod h\), and they determine the first count uniquely. In a box \(|y-l_2/2|,|z-l_3/2|\le R\sqrt n\) with \(R\ge1\) there are \(O((1+R)^2)\) such pairs. The number of possible levels \(y+Lz\) is \(O(1+R\sqrt n(1+L)/h)\), and on one such level the interval for \(y\) gives \(O(1+R\sqrt n/L)\) integer choices for \(z\). For \(c n\le l\le n\), a binomial point at distance \(u\) from \(l/2\) has mass at most \(C n^{-1/2}e^{-c' u^2/n}\), by multiplying the central probability bound by the consecutive ratios away from the mode (adjust the constant at the two central integers). Summing the three-fold point bound over the consecutive annuli \(R-1<\max(|y-l_2/2|,|z-l_3/2|)/\sqrt n\le R\), and separately including the inner box, gives \(O(n^{-3/2})\). The probability of bad flags is exponentially smaller. All flags, counts and residue choices in this proof are analytical; they are absent from shell preparation.

## One score on a target shell

Choose a positive integer \(G\) within \(2m\) of \(md/(2\pi)+\mathbb ET\). The mean uses one rank-eight sum repeated \(n/8\) times. Truncation of packet coefficients at \(C_2\sqrt d\) has exponentially small weighted tail, including for the energy expectation, so enumeration of the bounded eight-dimensional box and rational approximation to the weights compute this grade in polynomial bit time. We have \(G=O(d^2)\).

Let \(Z=(U,b)\sim D_{P,s}\times D_{(R,q_a),s}\). Both for an unconditioned draw and conditional on \(U\perp v\) for any fixed shortest \(v\), with probability at least \(3/4\) one has \(|q(U)/m-d/(2\pi)|\le C_3\sqrt n\). For the conditional draw \(U\in K=P\cap v^\perp\) use the kernel concentration in the sharp fixed-shell theorem with zero translate; that proof works for the centered kernel as well as its translate by \(v\). The Gaussian projection bound in the [sampled-shell theorem](FINDING_SAMPLED_SHELLS_WITH_A_RELATIVE_ROOT_ORBIT_THROUGH_AN_ORIGINAL_MINIMUM.md) also gives \(\Pr(U\perp v)\ge (1+s\sqrt B)^{-1}\) by taking the zero fiber in the same projection. By (2) both unconditionally and conditionally the probability of any written grade \(G-j\), \(0\le j\le B\), is \(\Theta(n^{-3/2})\), uniformly since \(B\le m\) and \(m\asymp h\). Thus on its uniform shell \(\Pr(U\perp v\mid G-j)=\Theta(\Pr(U\perp v))\ge c/d\).

Prepare these full shells by preparing the source Gaussian with the fixed-native-rank theorem cited in the sharp shell construction, preparing the independent rank-eight padding packets by finite sums, and retaining the desired total energy. Polynomially many repetitions per copy, increased by the logarithm of the inverse failure probability, suffice. Exponentially small initial error tolerates this conditioning; all accepted ideal amplitudes are equal and positive. For bounded exceptional dimensions the original problem has a fixed-dimensional exact optimizer.

For \(1\le j\le B\), take an endpoint \(Z\) from the uniform \(G-j\) shell. The remaining oracle returns a maximizer of the single linear score \(\langle Z,W\rangle\) over the full \(G\) shell of \(P\perp(R,q_a)\); it can equivalently return the scalar optimum with a bounded injective linear tie break. At \(j=\mu\), if \(U\perp v\), then \(W=Z+(v,0)\) lies on \(G\). On the whole target shell maximizing the score minimizes \(q(W-Z)\), where here the displacement uses the joint metric. The displacement is nonzero because the grades differ. Its least possible squared length is therefore exactly \(\mu\), and **every** maximizing displacement on this trial has padding zero and an original shortest source component. On any trial candidate source components can be filtered for nonzero membership and compared in the original objective. If a scalar-only oracle is used, bound the written integral coordinates of all \(W\) by the diagonal entries of \(G\) times the inverse joint Gram and a square root. A balanced radix linear encoding of those coordinates is injective with polynomial bit length; scale the integral primary score to exceed its entire range before adding it. The optimum then specifies an optimizing word. The unknown \(j\) incurs at most \(d\) trials per repetition. Preparing target and endpoint states does not implement the score oracle.

## Deterministic normals on the same quadratic-grade shell

The same \(G\) also admits a deterministic reduction using at most \(B\) full-target support queries. For each \(1\le j\le B\), split the least representative of \(2^{-1}(G-j)\bmod h\) as \(y+Lz\), \(0\le y<L,\ 0\le z\le h/L\). The integer
\[
                 x=(G-j-w_2 y-w_3 z)/h
\]
is nonnegative for large \(n\): the subtracted terms are \(O(h^{3/2})\), while \(G\ge md/(2\pi)-2m=\Omega(d^2)\). Express each of \(x,y,z\) as a sum of four integral squares. Lagrange's theorem guarantees a representation; here exhaustive search is polynomial because all three integers are \(O(d)\). Use four separate degree-eight packets for each type in (1), multiplying the corresponding written ray by each of the four integer coefficients. There are at least twelve packets for \(n\ge96\). Their sum gives a padding vector \(b_j\) of exact grade \(G-j\), with at most \(4+8+8=20\) nonzero ordinary coefficients. This count concerns \(b_j\); the linear functional in coefficient coordinates uses \(a b_j\), which has at most \(4(5+6+7)=72\) occupied positions before any tie break.

Use \(Z_j=(0,b_j)\) as the score normal. At \(j=\mu\), **every** shortest \(v\in P\) gives \(Z_j+(v,0)\) on the full target shell. Conversely every maximizer has a shortest source component and zero padding displacement, by the same distance identity. Verify a maximizing word on each trial as above. This construction uses the two-grade score reduction of the preceding section deterministically. Its special normals depend only on public parameters and \(G\); the earlier random-normal estimates concern the distribution over the entire endpoint shells.
