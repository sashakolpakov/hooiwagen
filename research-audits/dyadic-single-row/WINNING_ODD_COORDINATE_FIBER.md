# The odd coordinate of a shortest graph word

Let \(R_n=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) a power of two, and let \(G\) be a nonsingular \(m\)-track systematic graph basis. In the interleaving construction, put \(t=2^{\lceil\log_2 m\rceil}\), \(X=Z^t\), and \(Au=\sum_{i=1}^m Z^{i-1}u_i\). Expand each \(u_i\) in blocks \(Z^rR_n\). The constant coefficient of \(Au\) reads one coefficient in block \(r=1-i\bmod t\) of lane \(i\). The \(m\) selected blocks are distinct and their energies add. If the parity sum is odd, one selected block already has odd parity. Keeping that block alone can only reduce the energy. A signed rotation within it takes the selected site to site zero. Hence the affine minimum is exactly
\[
  \min_{1\le i\le m}\ \min_{v\in R_n^m,\ [X^0]v_i\ {\rm odd}}\|Gv\|^2.
\]
Each inner problem is one ordinary exact CVP in dimension \(mn\), with target \(Ge_i\) and lattice \(G\{v:[X^0]v_i\ {\rm even}\}\). Every shortest free parameter has an odd coefficient somewhere, since an even parameter can be halved. Consequently at least one inner problem attains the homogeneous minimum. [Interleaving proof](HALF_CENTER_GLOBAL_BIT.md)

## A winning coordinate far from zero

For an integer \(s\ge2\), set
\[
 c=2^s,\qquad a=4c+1,\qquad b=3c+1,\qquad
 Q=(4c)^4,\qquad H=(b+cQ)/a.
\]
Here \(Q\equiv1\bmod a\), and \(b+c=a\), so \(H\) is an odd integer with \(0<H<Q/2\). The graph \((x,y)=(x,Hx+Qz)\) is an orthogonal sum of \(n\) copies of one planar lattice. Let \(E=a^2+b^2<Q\). On any coefficient pair of a graph word of squared norm at most \(E\),
\[
  ay_j-bx_j=0\bmod Q,\qquad
  |ay_j-bx_j|\le\sqrt E\,\sqrt{x_j^2+y_j^2}\le E<Q .
\]
Thus each pair is an integer multiple of \((a,b)\), since \(\gcd(a,b)=1\). Conversely \((a,b)\) belongs to the planar graph, with free parameter \((a,-c)\). The first shell consists exactly of its \(2n\) signed placements, each of energy \(E\). Only the first free lane wins the odd-coordinate test. At its specified site the two winning values are \(k=\pm a\).

Conditioning on \(x_0=k\), continuous minimization over all remaining free variables costs exactly \(k^2\). Integer minimization costs \(k^2+\operatorname{dist}(Hk,Q\mathbb Z)^2\), since other sites can be zero. Consider an algorithm that proposes an odd \(k\) and returns a word only by completing a proposed fiber. If its proposal probabilities are sign-symmetric and nonincreasing in \(|k|\), then all \(a+1\) signed odd integers in \([-a,a]\) have individual probability at least \(\Pr(k=a)\). Therefore
\[
 \Pr(k\in\{-a,a\})\le {2\over a+1}.
\]
This includes centered one-dimensional Gaussians on the odd integers at every width and every mixture of widths. If the width depends on earlier completed fibers, the bound holds conditionally at each fresh draw. The chance of success within \(T\) draws is at most \(2T/(a+1)\), even with exact integer completion. For \(s=n\), constant success requires exponentially many draws from proposals of this kind. Direct planar CVP solves the same winning branch in polynomial bit time. For example, at \(s=32\) the exact squared minimum is \(461168601902868332546\) and \((a+1)/2=8589934593\).

There is also an obstruction to restoring the dyadic action on the winning branch's even kernel. Its shortest vectors are the signed placements on the remaining \(n-1\) sites. Their rational span has odd dimension \(n-1\) and is preserved by every isometry of the kernel. An isometric dyadic action of field degree \(d\ge2\) would make that span a vector space over a field of even degree, which is impossible.
