# Two-sided reflection neighbors of an orthogonal cyclotomic extension

Let \(d\mid n\) be dyadic degrees. Start from a positive integral marked \(R_d=\mathbb Z[\zeta_{2d}]\)-lattice \(L_d\) of any ring rank, with squared minimum \(\mu>2\). Give \(L_n=L_d\otimes_{R_d}R_n\) the original Hermitian form followed by normalized trace. As an ordinary lattice it is the orthogonal sum of \(n/d\) copies of \(L_d\).

**Small rational words.** For \(0\ne z\in L_n\otimes\mathbb Q\) with \(q(z)\le2\), set
\[
 H(z)=[L_n+R_n z:L_n],\qquad D=\max(d,8).
\]
Then \(H(z)\ge2^{n/D}\). No basis or bound on the spectral norms of dual probes enters the exponent.

**Two-sided reflection obstruction.** Suppose also that \(L_d\) is self-dual. If a commensurable \(R_n\)-stable lattice \(M\) in the same Euclidean space has an ordinary reflecting vector, then, for \(P=L_n\cap M\),
\[
            \max\big\{[L_n:P],[M:P]\big\}\ \ge\ 2^{n/D}.
\]
The bound is attained on both sides by ring-rank-two examples for every dyadic \(d\ge16\) and all dyadic \(n\ge d\). The large-degree examples attaining it are ordinary orthogonal extensions of indecomposable base examples.

## Short-word proof

A nonzero word through two is outside \(L_n\); in particular \(H(z)\ge2\). This suffices for \(n<8\). Otherwise replace the base by its orthogonal extension to \(D\) if necessary and write \(d\) for the resulting degree, which is at least eight.

For each dyadic \(h\) between \(d\) and \(n\), let \(L_h=L_d R_h\) and in \(L_n\otimes\mathbb Q/L_n\) set
\[
 M_h=R_h[z],\quad W_h=\log_2|M_h|,\quad W=W_n,\qquad
 C_h=\{a\in R_h:az\in L_n\}.
\]
Here \(R_h[z]\) denotes the additive module of scalar multiples of the class of \(z\). The annihilator is the integral ideal \(C_h\) and \(N C_h=2^{W_h}\). In the \(b=n/h\) orthogonal \(L_h\)-blocks let \(S_h\) consist of the positions of the nonintegral blocks and write \(s_h=|S_h|\). Then
\[
          bW_h\le s_h W .
\]
Indeed \(M_h\) is supported on \(S_h\). Shifting cyclically by the ring action preserves \(M_n\) and the sizes of support subgroups. For a coordinate set \(T\), the log-size \(u(T)\) of the subgroup of \(M_n\) supported on \(T\) is supermodular, by the subgroup product and intersection formula. Fix a coordinate ordering; the marginal increments for \(T\) are at most the increments over the full list at those same positions. Sum this bound over all cyclic translates of \(S_h\): each position occurs \(s_h\) times, and each translate contains a subgroup of size \(2^{W_h}\). This is the support inequality of the [coefficient denominator proof](SHARP_DENOMINATOR_ENERGY_GAP.md).

For a nonzero block \(v\), one has \(C_hv\subset L_h\), hence
\[
        H_h(v,v)\,C_h\overline{C_h}\subset R_h .
\]
Here \(H_h\) is the normalized Hermitian pairing. Its coefficients on integral vectors are their integral ordinary pairings with scalar rotations. This integrality persists on \(L_h\) by extension. Taking absolute ideal norms and applying AM–GM to the positive conjugates gives \(q_h(v)\ge2^{-2W_h/h}\). Combining the two bounds yields
\[
          q(z)W\ \ge\ n (W_h/h)\,2^{-2W_h/h}.
\]
Since \(M_{2h}=M_h+\zeta_{4h}M_h\), the ratios \(W_h/h\) decrease at doublings by a factor of at most two.

If \(W/n\ge1/2\) the conclusion follows immediately. Otherwise, if \(W_d/d\ge1/2\), choose the last level with ratio at least \(1/2\); its ratio lies in \([1/2,1]\). The function \(x2^{-2x}\) is at least \(1/4\) on this interval, giving \(W\ge n/8\ge n/d\).

It remains to consider \(W_d/d<1/2\). For \(W_d\ge4\) each occupied block costs strictly more than \(1/2\), so \(s_d\le3\) and \(W\ge(n/d)W_d/3>n/d\). For \(W_d<4\) the norm of \(C_d\) is below 16. No odd prime can divide it: each odd residue field contains a primitive \(2d\)-th root and has size at least \(2d+1\ge17\). Thus \(C_d=(1-\zeta_{2d})^k\) for \(1\le k\le3\), and \(1+i\in C_d\) since its dyadic valuation is \(d/2\). For every nonzero block \(v\), the word \((1+i)v\in L_d\) has squared length \(2q_d(v)\ge\mu>2\). There is consequently just one occupied block. Now \(s_d=1\) and \(W_d\ge1\) in the support inequality give \(W\ge n/d\).

## Reflection, duality and sharpness

Take a primitive reflecting vector \(y\in M\). Since its reflection preserves \(M\), the coroot \(y^\vee=2y/q(y)\) lies in \(M^\#\). Their squared lengths are \(q(y),4/q(y)\), so at least one has squared length at most two. If it is \(y\), its scalar multiples modulo \(L_n\) lie in \((M+L_n)/L_n\), of size \([M:P]\). In the coroot case, use \(L_n^\#=L_n\) and the scalar stability of \(M^\#\). Now \([M^\#:M^\#\cap L_n]=[L_n:P]\) by duality. The short-word theorem gives the asserted maximum in either case.

For sharpness take the [explicit rank-two index-two neighbor pair in degree \(d\)](TWO_SIDED_REFLECTION_NEIGHBOR.md). Its \(L_d\) is even unimodular with minimum four, its \(A_d\) is even unimodular with spanning roots, and \(L_d\cap A_d\) has index two in both. On scalar extension, in the common power-block coordinates the intersection is the direct sum of \(n/d\) copies of this intersection. Therefore both indices are exactly \(2^{n/d}\), and the extended \(A_d\) still has roots. Any base root \(z\in A_d\) generates the order-two quotient \((L_d+A_d)/L_d\). Its \(R_n\)-multiples generate that quotient independently in each power block, giving \([L_n+R_nz:L_n]=2^{n/d}\) as well. [Finite base replay](../code/experiments/two_sided_reflection_neighbor.py)
