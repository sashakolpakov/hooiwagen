# Approaching the linear normalized-minimum scale with a shrinking phase margin

The guarded split tower admits explicit parameters giving \(\mu/(\det G)^{1/n}=\Theta(n/(\log n)^3)\) at every sufficiently large dyadic degree, simultaneously for all of its orientations. The input remains an arbitrary marked rank-one presentation with unknown rational squared scale. A verified shortest word gives the complete signed shortest shell. The zero-error expected quantum running time is \(\exp((\log n)^{O(1)})\operatorname{poly}(S)\), where \(S\) is the input bit length. The fixed-envelope multiplicity remains \(2^{\Theta(n/\log n)}\) even at the shrinking margin. [Guarded split tower, including the exact shell certificate](CERTIFIED_SPLIT_TOWER_SVP.md)

## Parameters and deterministic exclusion

Write \(L=\log_2 n\), \(d=2^{\lceil\log_2 L^2\rceil}\), \(k=\lceil\log_2 L\rceil\), \(\rho=1-2^{-k}\), and \(s=L-\log_2d-k-3\). Use the same split prime \(n^4<p\le n^C\) as in the main construction. At each of the \(s\) successive birth levels take
\[
 m=\left\lfloor\frac{(1-1/L)d}{2\log_2 p}\right\rfloor
\]
new conjugate pairs in the degree-\(d\) base. This floor can be computed exactly by comparing \(p^{2mL}\) with \(2^{(L-1)d}\). Above the chosen sign of each pair occupy the complement of a consecutive interval of length \(e_j/2^k\) in the fiber of size \(e_j=n/(2^j d)\). In particular \(e_j/2^k=8\cdot 2^{s-j}\) is an integer. An additional \(m_f=\lfloor d/(16\log_2p)\rfloor\) fresh pairs receive the independent top-quarter signs from the main construction. There is room: \(ms<d/8\) and \(m_f=o(d)\). All possible allocations share the same known envelope \(A\bar A\). These parameters describe the construction for all sufficiently large \(L\).

For a nonintegral word, let \(j\) be the first birth level at which it has a pole. As proved by the consecutive-zero Vandermonde test, its squared coefficient length is at least
\[
 (1+e_j/2^k)\,p^{-2(m(s-j)+2m_f{\bf1}_{j=0})/d}.
\]
The exponent from the grouped bits has base-two logarithm in absolute value at most \((1-1/L)(s-j)\). The extra loss from the fine bits is at most \(4m_f\log_2p/d\le1/4\) in this logarithm. Thus the displayed lower bound exceeds \(8\cdot2^{-1/4}>1\) at every level. No fractional competitor can join the axes. Recover the scale and independently verify the cofactor, its guard runs, and their integer inequalities on a returned physical word exactly as in the main construction.

The squared normalized minimum satisfies
\[
 \log_2(\mu/g)=2s\rho\,m(\log_2p)/d+ (m_f/2)(\log_2p)/d=s+O_C(1).
\]
Indeed replacing \(m\) by its defining real value costs \(O(s\log p/d)=O_C(1)\); both \(s/L\) and \(2^{-k}s\) are bounded. Since \(2^s=n/(8d\,2^k)\), the asserted order \(n/L^3\) follows. The fine pool contributes \(m_fe_0/4=\Theta(n/\log n)\) independent bits. Root rigidity proves the marked class count as in the main theorem.

## Recovering a word with the shrinking margin

The true word cofactor \(A\) propagates by taking the smaller of sibling valuations at each quadratic contraction. A grouped pair born \(h\) edges earlier contributes \(2^{h-k}(\log_2p)/d\) for \(0\le h<k\), with zero charge elsewhere. Thus the combined interior load in \(\log_2\Delta\) is at most \(\rho m\log_2p/d\le(1-1/L)/2\). The fine pool costs at most \(1/64\), entirely at the first edge where the grouped load is only \(2^{-k}m\log_2p/d\le2^{-k-1}\). For \(L\ge4\) that combined first-edge load is also below \((1-1/L)/2\). Hence \(\Delta^2/2\le2^{-1/L}\) at **every** edge.

For the asymmetric prescribed-norm algorithm take an interpolation degree \(J=\lceil8L\log_2(2L)\rceil\). The condition needed in its polynomial-vanishing argument is \((J+1)(\Delta^2/2)^J<1\). It follows since \(J+1<(2L)^8\le 2^{J/L}\) for \(L\ge4\). Every successful interpolation calls the canonical filtration only at ring rank \(u=J+1\), then factors one polynomial over the current field and follows at most \(J\) roots per binary residue choice. There are at most \((2J+2)^{L+1}\) nodes including false branches. At a Gaussian leaf, enumerate candidate integers through the parameter \((NA)^{2/n}=\mu/g=O(n)\), with an input cutoff on irrelevant branches. Equivalently use the certified Gaussian norm-solving procedure in the reference. [Interpolation, contraction and physical height control](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md) · [Gaussian leaf bound for supplied norms](PROJECTIVE_RATIO_NORM_DESCENT.md#recursion-supplied-norms-and-cost)

The uniform rank bound for one certified filtration has logarithmic dimension cost \(O((u^2L+u^4)^2)\) and multiplies by a polynomial of absolute degree in its bit input. In each node, construct the shifted polynomial module with \(J+1\) explicit coefficient blocks. Ideal powers through \(J\), translation and the exact number-field Gram have bit length polynomial in \(n,J,S\). Refresh each surviving physical basis from the original Gram using saturation, the original determinant cutoff and LLL as in the reference: on a true node the lower scalar rotations are orthonormal in the root metric \(q_h\), so the cutoff preserves the true path. This prevents recursive algebraic heights on false branches from compounding over the tree. The logarithmic dimension cost for a traversal is consequently
\[
 O\big((u^2L+u^4)^2 + L\log(2J+2)\big),
\]
up to polynomial arithmetic and amplification, and \(J=O(L\log L)\). This uniform bound uses the rank dependence of the filtration theorem, rather than treating a fixed-gap constant as independent of \(n\). [Rank-dependent bound and fixed polynomial dependence on the input height](research-audits/original-target-2026-12-05/continuation/BINARY_METRIC_RANK_COMPLEXITY.md#filtration)

Each filtration call returns a checked certificate or reports failure. To run one bounded traversal, use \(O(\log((2J+2)^{L+1}))\) independent attempts at each node, with the constant chosen so the sum of all failure probabilities is at most \(1/4\), even for the adaptively reached nodes. Deterministic polynomial factoring over number fields suffices once the vanishing polynomial is acquired. If using any other bounded-error subroutine, allocate it the same inverse-tree failure budget. A completed traversal thus yields an accepted word with probability at least \(3/4\). Repeat independent entire traversals until the deterministic shortest-shell certificate accepts. The expectation is at most \(4/3\) bounded traversals; a fixed additional budget of \(h\) whole traversals bounds failure by \(4^{-h}\). No assumption of independent successful edges along a distinguished path is needed.

## A fixed-margin decoder by enumerating the grouped signs

Alternatively fix the modular ordering of the base pairs and windows deterministically in the family indexed by \(n\), as may be done above. In particular the value envelope, the grouping, and the fine slots are reproducible; the signs and the lattice coordinates remain hidden. There are only \(ms=O(L^2)\) grouped bits. Enumerate the \(2^{ms}\) grouped ideals \(T\). In each trial replace the written ideal \(I\) by \(TI\), retaining its Hermitian coefficient \(\alpha\) and the prescribed value \(\lambda/\alpha\). Multiplication by this integral ideal gives a sublattice of the original \(I\). For the true assignment its physical model is the inverse of the fine-pool ideal alone. That ideal has normalized norm \(p^{m_f/(4d)}\le2^{1/64}\); in particular even the older absolute-cofactor completion theorem applies with fixed slack. Every trial has the same determinant and the same known absolute cofactor parameter. The ideal arithmetic has polynomial written bit length, since \(\log NT=O(n\log n)\). A returned word is checked in the original lattice against the full deterministic guard certificate. [Absolute-cofactor completion](DYADIC_NORM_COMPLETION.md)

One sweep over the menu with fixed bounded work per trial has a constant probability of success on its true trial. An incorrect trial can never certify an incorrect answer. Repeating whole independent sweeps until acceptance gives zero-error expected \(n^{O(\log n)}\operatorname{poly}(S)\) time since the menu contains \(\exp(O(L^2))\) entries. This bound does not require the variable-rank interpolation estimate.

## One birth level gives a larger ratio with a polynomial sign menu

For each sufficiently large dyadic \(n\), keep \(p\in(n^4,n^C]\) split and put \(P=\lceil\log_2 p\rceil\), \(d=2^{\lceil\log_2(64P)\rceil}\), \(e=n/d\), \(K=2^{\lceil\log_2 L\rceil}\). Then \(d=\Theta(L)\), \(L\le K<2L\), and \(K\mid e\). All groups are born in the top field. Reserve \(f=\lfloor d/(16\log_2p)\rfloor=\Theta(1)\) base pairs for independent fine signs, using a consecutive quarter of top lifts over one side and their inverses. For the grouped signs choose \(t\) to be the largest nonnegative integer satisfying
\[
                    p^{2(t+2f)}\ \le\ (e/(2K))^d.                 \tag{1}
\]
Take \(t\) fresh base pairs. For each, select one entire sign and occupy that side except for a consecutive interval of \(e/K\) lifts. The positions and ordering are fixed publicly as a function of \(n\). For large \(n\), \(t=\Theta(L)\) and \(t+f<d/2\), since \(t\le dL/(2\log_2 p)<d/8\). Thus all sites are available, with unused sites for rational scale recovery.

For every assignment the base denominator of any coefficient block uses at most \(t+2f\) sites of norm \(p\). In a fiber with an active pole there are at least \(e/K\) consecutive omitted lifts. A fractional word therefore has squared length at least
\[
 (1+e/K)p^{-2(t+2f)/d}>2
\]
by (1). The complete shortest shell consists of the signed axes for every mask. Put \(X=p^{2t/d}\). Maximality in (1) and the boundedness of \((2f+1)(\log_2p)/d\) give \(X=\Theta(e/K)\). The normalized squared minimum is
\[
       \mu/g=X^{1-1/K}\,p^{f/(2d)}
             =\Theta(e/K)=\Theta(n/(\log n)^2).
\]
The factor \(X^{-1/K}\) is bounded below by an absolute positive constant because \(\log_2X\le L\) and \(K\ge L\). There are \(fe/4=\Theta(n/\log n)\) independently oriented fine bits at this fixed envelope, in addition to the \(t\) grouped bits. The same signed-axis rigidity counts marked classes, and the free quarter supplies the missing sibling used in the main theorem's indecomposability proof.

Enumerate the \(2^t=n^{O(1)}\) grouped assignments and use the fixed-margin algorithm on \(TI\). The fine cofactor bound is still \(p^{f/(4d)}\le2^{1/64}\). With independently repeated sweeps and verification on \(I\), expected quantum \(n^{O(\log n)}\operatorname{poly}(S)\) time suffices for exact shortest search and the complete shell. The bound applies to every orientation and every sufficiently large dyadic degree.
