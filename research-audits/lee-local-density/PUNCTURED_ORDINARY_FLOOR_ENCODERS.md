# Short linear encoders of a punctured ordinary first shell

Alexander Kolpakov

A small random deletion of physical sites preserves the ordinary planted reduction from Independent Set and forces every short endomorphism of its homogeneous data lattice to be an integer scalar. For this family, even partial linear recovery of a data difference after encoding into a dyadic marked lattice requires ring rank at least the entire retained data dimension, or a product of encoder and decoder norms greater than \(\sqrt{\lfloor d/4\rfloor}\). The degree, auxiliary dimension and target ideal checks are unrestricted. The result prices bounded linear transfer of this particular ordinary source. A complexity classification of dyadic first-minimum search remains open. [Unpunctured construction and its moment estimates](ORDINARY_FLOOR_AND_DYADIC_MARK.md)

## The physically retained sites

For a graph on \(s\) vertices put \(d=8s\), \(a=d/3\), \(k=\lceil2d/3\rceil\), and \(f=d-s=7d/8\). Choose a prime \(p\equiv3\bmod4\) in \([d^{32},2d^{32}]\), available for all sufficiently large \(d\) by the prime number theorem in the fixed progression. Set \(H=\lfloor(p-1)/(2d)\rfloor\) and \(D=dH\). The sites \(z=1,\ldots,D\) are partitioned into \(d\) consecutive equal blocks. Their locators \(t_z=z^2\bmod p\) are distinct up to sign. The corresponding columns are
\[
 v(t_z)=(t_z,t_z^3,\ldots,t_z^{2k-1})^{\mathsf T}.
\]
Over the entire original set, a nonzero integer relation on these columns modulo \(p\) has \(\ell_1\)-length greater than \(2k\). Indeed the odd power sums of the signed multiset of locators in any shorter relation vanish. Newton's identities make its elementary-symmetric generating polynomial even, forcing an opposite pair. Different sites have no opposite locators, and a single integer coefficient uses one sign. All integers in the Newton argument are smaller than \(p\).

Independently delete each site with probability \(\eta=2^{-\lceil\log_2(d^{12})\rceil}\), and write \(S\) for the survivors, \(D'=|S|\), \(H_i\) for the retained size of block \(i\), and \(V_S\) for the matrix of retained columns. With failure probability at most \(d\exp(-\Omega(\eta H))\), every block loses at most \(2\eta H\) sites. Use the following lattices on the retained coordinates only, writing \(C_i(x)\) for the retained block sum:
\[
\begin{split}
 K_S&=\{x\in\mathbb Z^{D'}:V_S x=0\bmod p,\quad C_i(x)=0\bmod3\},\\
 \Gamma_{S,b}&=\{(x,y)\in\mathbb Z^{D'}\oplus\mathbb Z:
           V_Sx=yb\bmod p,\quad C_i(x)=y\bmod3\},\\
 Q_0(x,y)&=\|x\|^2+a y^2,\qquad b\ \text{uniform in }\mathbb F_p^k .
\end{split}                                                     \tag{1}
\]
The retained Vandermonde matrix has full row rank on the block-size event. Its columns are weighted powers of the distinct \(t_z^2\).

Every nontrivial moment character averaged over one original block has modulus \(O(d^{-14}\log d)\) by the interval Weil estimate in the unpunctured construction. Deleting at most \(2\eta H\) changes the normalized average by at most \(4\eta\), giving a uniform bound \(B'=O(d^{-12})\) on each retained block. Nominate any two retained sites per payload block after deletion. For a fixed assignment choose one site uniformly in each of the \(f\) remaining blocks. Distinct choices in any \(k\) filler blocks have different syndromes by the original Lee bound. Parseval on those \(k\) blocks and the character bound on the others show that the relative variance over \(b\) of the number of completions is at most
\[
 \left(\frac{p}{\min_i H_i}\right)^k (B')^{2(f-k)}
 \le (4d)^k\,O(d^{-12})^{2(f-k)}
 =d^{-13d/3+o(d)} .
\]
The expectation is the product of the \(f\) actual filler sizes divided by \(p^k\). Conditional on the block-size event, Chebyshev and a union bound give a simultaneous completion for all \(2^s\) assignments with probability \(1-d^{-\Omega(d)}\).

At \(y=1\) the smallest possible squared data norm is \(d\), attained precisely by one \(+1\) per block. At \(y=0\) every nonzero word costs at least \(2k+1>d+a\), at \(|y|=2\) it costs at least \(d+4a\), and at \(|y|\ge3\) it costs at least \(9a\). Hence on the simultaneous event the entire first shell in (1) consists of the one-per-block words in the given syndrome, with both global signs. The ordinary rational score from the unpunctured reduction applies to the two nominated sites per block. With a sufficiently small rational perturbation it selects a maximum independent set from the genuine first shell, irrespective of the choices on filler sites. Even without the simultaneous event no nominated word can represent an independent set larger than the graph optimum. Prime scanning, independent deletion, sampling \(b\), and writing the lattice and score have polynomial cost in \(s\). The rigidity event below enters only the proof, with no need to detect it in the reduction. [Exact score and grade gap](ORDINARY_FLOOR_AND_DYADIC_MARK.md#the-corresponding-ordinary-first-shell)

## Rigidity of every short integer-lattice endomorphism

Put \(h=\lfloor d/4\rfloor\). With probability \(1-\exp(-\Omega(d^{19}))\) over the deletion, for sufficiently large \(d\),
\[
  P K_S\subseteq K_S,\quad \|P\|_{\rm op}\le\sqrt h
          \quad\Longrightarrow\quad P=cI_{D'}\quad(c\in\mathbb Z).
                                                               \tag{2}
\]
Here the operator norm uses the ordinary Euclidean metric and the hypothesis allows arbitrary real linear operators.

On the block-size event a dual vector of \(K_S\), modulo integer coordinates, has entries \(P_0(t_z)/p+c_i/3\) on each block, with \(P_0\) an odd moment polynomial of degree at most \(2k-1\). This follows by taking characters of the defining finite quotient. If \(P_0\ne0\), on any block the modulus of the mean exponential is at most \(B'\) after the constant block phase. The inequality \(1-\cos(2\pi u)\le2\pi^2\operatorname{dist}(u,\mathbb Z)^2\) gives squared dual cost at least \(H_i(1-B')/(2\pi^2)\). For \(P_0=0\) a nonintegral block phase alone costs at least \(H_i/9\). In particular all dual vectors through squared cost \(h\) are integer vectors and \(\lambda_1(K_S^\#)=1\). As \(P^{\mathsf T}K_S^\#\subseteq K_S^\#\), applying \(P^{\mathsf T}\) to the integer unit axes proves that \(P\) has integer entries. Each of its rows and columns then has \(\ell_1\)-length at most \(h\), since each has squared Euclidean norm at most \(h\).

Reduction of \(K_S\) modulo \(p\) equals \(\ker V_S\) by CRT with the block conditions modulo three. Thus \(V_SP=A V_S\bmod p\) for some \(A\in M_k(\mathbb F_p)\), including when \(P\) is singular. Fix one \(A\) in advance. For each original site \(i\) there is at most one integer word \(y_i\) on the **whole original alphabet** such that
\[
        \|y_i\|_1\le h,\qquad V y_i=A v(t_i)\bmod p.
\]
Two such words would give a relation of length at most \(2h\le2k\). If \(i\) survives and a short \(P\) induces \(A\), then \(y_i\) exists and is exactly the \(i\)-th column of \(P\) extended by zeros on deleted sites. If \(A\) is the reduction of \(bI\) with \(|b|\le h\), uniqueness immediately gives \(P=bI\).

Otherwise, for each integer \(|b|\le h\), at least one coordinate of \((A-bI)v(T)\) is a nonzero polynomial of degree at most \(2k-1\). Therefore at most \((2h+1)(2k-1)\) original sites admit an expansion supported only on themselves, including a zero expansion. For each of the other original sites for which an expansion exists, draw one directed edge to any different site occurring in \(y_i\), by a fixed rule. This graph depends on \(A\) and the original alphabet alone.

If \(A\) occurs after a deletion with \(D'\ge D/2\), then at least \(D/3\) retained sites have such an edge for large \(d\), and the other endpoint of each edge is retained. These edges have outdegree one and indegree at most \(h\) because the receiving row of the actual \(P\) has \(\ell_1\)-length at most \(h\). Greedily taking edges with disjoint endpoints shows that the original graph has a matching of size at least \(D/(6(h+1))\). If the original graph lacks such a matching, this \(A\) is already impossible on the block-size event. Otherwise fix one such matching *before deletion*. On every edge, retaining its source while deleting its target precludes \(A\) by uniqueness of the full expansion. These events are independent on the fixed matching. Hence the probability that \(A\) occurs and the block-size event holds is at most \(\exp(-\Omega(\eta D/h))\). Taking the union over the at most \(p^{k^2}\) matrices and adding the block-size failure probability gives
\[
 d e^{-\Omega(\eta H)}+p^{k^2}e^{-\Omega(\eta D/h)}
       \le e^{-\Omega(d^{19})}.
\]
This proves (2) without computing a single expansion or matching.

## A rank bound for arbitrary marked targets

Let \(\Lambda\) be any lattice with an isometric integral marking \(J\) satisfying \(J^N=-I\) for dyadic \(N\), and put \(r=\operatorname{rank}_{\mathbb Z}(\Lambda)/N\). Let \(i:\Gamma_{S,b}\to\Lambda\) and \(p_0:\Lambda\to\Gamma_{S,b}\) be linear lattice maps. Assume
\[
                  \|i\|_{\rm op}\|p_0\|_{\rm op}\le\sqrt h .
\]
Use \(Q_0\) on the source and the given invariant metric on \(\Lambda\). Let \(W=\mathbb R^{D'}\times\{0\}\), and let \(\pi_W\) drop the tag. On the rigidity event, if \(r<D'\), then
\[
                 \pi_W p_0 J^j i|_W=0\qquad(0\le j<N).             \tag{3}
\]

For \(x\in K_S\) the tag of \(p_0J^ji(x,0)\) is integer. As a linear functional on \(K_S\) it has dual length at most \(\sqrt{h/a}<1\), so it vanishes. Consequently \(P_j=\pi_W p_0J^ji|_W\) maps \(K_S\) into \(K_S\) and has norm at most \(\sqrt h\). By (2), \(P_j=c_j I\) with \(c_j\in\mathbb Z\). Write \(\zeta=\exp(\pi i/N)\). On complexification the operator \(\sum_{j=0}^{N-1}\zeta^{-j}J^j\) is \(N\) times the projection onto the \(\zeta\)-eigenspace of dimension \(r\). Indeed \(X^N+1\) is irreducible over \(\mathbb Q\) and has distinct roots, and the geometric sum vanishes on every other root. Therefore
\[
 \left(\sum_{j=0}^{N-1}c_j\zeta^{-j}\right) I_{D'}
       =\pi_W p_0\left(\sum_{j=0}^{N-1}\zeta^{-j}J^j\right)i|_W
\]
has rank at most \(r\). If any \(c_j\ne0\) the scalar is nonzero by the degree-\(N\) minimal polynomial of \(\zeta^{-1}\), proving (3).

In particular an integral section and retraction with \(p_0i=I\) require \(r\ge D'\) in this norm range. The same conclusion applies to any pair of maps that recovers even one nonzero data difference through some \(J^j\). Orthogonality and any bound on the auxiliary dimension are unnecessary. For maps with lattice denominators \(h_i,h_p\), the condition becomes \(h_i h_p\|i\|_{\rm op}\|p_0\|_{\rm op}\le\sqrt h\) after clearing denominators. If the source metric is a scored form between \((1-\theta)Q_0\) and \((1+\theta)Q_0\), multiply its measured product of norms by \(\sqrt{(1+\theta)/(1-\theta)}\) before comparing to \(\sqrt h\).

This excludes a transfer of the ordinary hard family with a controlled linear encoder and data readout, including through any number of auxiliary tracks later folded back to two. An unrestricted first-minimum reduction can use a nonlinear decoder, omit a linear readout of differences, or incur a larger product of norms or denominators. The existing dyadic first-minimum hardness theorem still uses an every-size prime window. [Uniform dyadic reduction](UNIFORM_PLANTED_CRITICAL_WINDOW.md)
