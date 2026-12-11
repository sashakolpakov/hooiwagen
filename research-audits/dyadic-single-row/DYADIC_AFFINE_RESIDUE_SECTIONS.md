# Recovering an affine half-degree section from joint dyadic residues

Alexander Kolpakov

A small power of two suffices to turn simultaneous residue constraints on a physical word into a lower-dimensional affine search in the original metric. At a cap within a factor two of the original squared minimum, \(s\) independent equations remove at least \(s\) half-field dimensions. This works at arbitrary translates and with polynomial numerical modulus independent of the binary heights. The number of right-hand sides or equation matrices searched still has to be paid. Earlier one-parameter line searches use congruences at an odd prime. An earlier affine tower algorithm uses a named absolute reading and list decoding after the filtration step. [Rational control lines](../../RATIONAL_CONTROL_LINE_CUTS.md) · [Absolute tower readings](../../ABSOLUTE_TOWER_READINGS.md) · [Half-degree recursion](HALF_DEGREE_HOMOGENEOUS_RECURSION.md)

## The section from a named residue

Assume \(\mu(L)\ge B/2\) on the original marked lattice at squared cap \(B>0\). At any stage keep an actual rational affine section \(c+P\) of \(L\) in original physical coordinates. Here \(P\subseteq L\) is the direction lattice, stable over the current dyadic field. On restriction to its half field \(E=\mathbb Q(\eta)\), write \(m=[E:\mathbb Q]\), \(O=O_E\), and \(d=\operatorname{rank}_O P\). A direction of parent rank \(u\) has \(d=2u\). A center outside the rational span of \(P\) is allowed. Write \(\|\cdot\|^2\) for physical energy and \(q_0\) for squared coefficient norm in \(O\).

Choose \(q=2^e>(4m(d+1))^{(d+1)/2}\) and \(A=O/qO\). The dyadic prime \(\pi=1-\eta\) has residue field \(\mathbb F_2\), and \((2)=(\pi)^m\). Compute \(\rho:P/qP\simeq A^d\) by lifting a basis of \(P/\pi P\). These lifts generate \(P/qP\) by Nakayama, and equality of the ordinary orders gives the isomorphism. HNF computes the maps in both directions, also for nonfree \(P\).

Take \(C\in A^{s\times d}\) of rank \(s\) modulo \(\pi\) and \(b\in A^s\). The condition is \(C\rho(y-c)=b\). Independence is tested on the actual direction lattice. A row already imposed by an input graph can vanish identically there.

Form the rank-\((d+1)\) augmented module
\[
 M_0=\{(f,y): f\in O,\ y-fc\in P\},\qquad
 G(f,y)=Bq_0(f)+\|y\|^2 .
\]
Take its submodule \(M\) defined by \(C\rho(y-fc)=fb\). Both are marked lattices with explicit rational Grams and HNF bases. Every nonzero word of \(M_0\) costs at least \(B/2\), by the tag payment for \(f\ne0\) and by \(P\subseteq L\) for \(f=0\).

Let \(Z\) be any \(E\)-subspace of rank \(j\) in the augmented space. Write \(N_0=M_0\cap Z\) and \(N=M\cap Z\). Saturation makes \(N_0\) a direct summand locally at \(\pi\). Its reduction has dimension \(j\) in the \((d+1)\)-dimensional residue space. The kernel of the equations there has dimension \(d+1-s\). Thus the restriction to \(N_0\) has a unit minor of size \(a=(j-d-1+s)_+\), where the size zero case gives the trivial bound. The minor remains a unit over \(A\), yielding
\[
 [N_0:N]\ \ge\ |A|^a=q^{ma},\qquad
 \operatorname{covol}(N)\ \ge\
       q^{ma}\big(B/(2\gamma_{mj})\big)^{mj/2}.
\]
The second inequality uses the ordinary Hermite bound on \(N_0\) for \(j>0\). For \(j\ge d+2-s\), \(a\ge1\). The choice of \(q\) and \(\gamma_{mj}\le mj\) put this strictly above \((2B)^{mj/2}\).

Compute the canonical filtration prefix of \(M\) through normalized determinant \(\sqrt{2B}\). Its span is \(E\)-stable, and it contains every tagged vector of squared grade at most \(2B\). The first remaining quotient has minimum normalized determinant strictly above the cutoff, including on the ordinary line of any nonzero projected lattice word. The prefix covolume is at most the cutoff to its ordinary dimension, by multiplication of successive slopes. Applying the inequality to its saturated span bounds its \(E\)-rank by \(d+1-s\). Compute the prefix by the certified fixed-rank quantum procedure. [Canonical filtration, Corollary 9.9](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

Intersect the prefix lattice with \(f=1\) by integer normal form. The system is empty or gives an actual affine sublattice of \(c+P\) of \(E\)-dimension at most \(d-s\). Every point satisfying the named residue through \(B\) occurs because its tagged grade is at most \(2B\). Every point of the output still obeys the named congruence. This proof uses the original physical directions. A lower bound on \(\mu(L)\) alone would give no such bound on the minimum of an arbitrary projection.

## Acquiring unknown equations and keeping the rank bounded

At parent rank \(u\), take \(s=u\). An example bank consists of all \(u\)-by-\(2u\) constant matrices modulo \(q\), keeping the ones of full row rank modulo two. Allow \(b\) to have at most \(h\) exceptional power-basis coefficients over all \(u\) entries. There are at most \(q^{2u^2}(1+qmu)^h\) trials up to a polynomial factor for listing the supports. Equivalently one may allow a fixed number of taps at unknown positions in each matrix entry, enumerate their positions and their coefficients modulo \(q\), and apply the same unit-minor check. A constant rational space of codimension \(u\) in the track coordinates is covered in the homogeneous case regardless of the heights of its defining equations. Its integral annihilator is a primitive row lattice and has rank \(u\) modulo two. All these statements refer to the chosen coordinates on \(P/qP\).

For each trial, search the entire recovered affine section at the next degree. Its direction still belongs to the original \(L\), and its rank has returned to at most \(u\). One can keep all affine representatives in the original coordinates without orthogonally recentering them. If recentering is used, subtract the squared length of the fixed perpendicular component from the available budget and transport the residue offset. At degree one use ordinary exact affine CVP in dimension at most the original rank \(r\). If the affine class contains zero, minimize over its nonzero words by homogeneous SVP on its direction; an isolated zero contributes no candidate.

The correct scale need not be supplied. Clear the denominators of the original Gram and try dyadic caps from the first possible positive grade through the first dyadic upper bound on a written incumbent. At least one cap satisfies \(\mu(L)\le B<2\mu(L)\). On any trial discard a prefix with \(E\)-rank above \(d+1-s\), and verify each returned vector in the original lattice and metric. Such a discard cannot lose a word satisfying the guessed residues on the good cap. The number of initial caps is polynomial in input bit length.

With a fixed number of taps and fixed \(h,r\), choose the least allowed power of two at each node. There are \(n^{O_r(1+h)}\) trials per node and at most \(\log_2 n\) levels. Each certified filtration computation uses expected quantum \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta_{\rm node})\) time. These times add over visited nodes. Prefix directions can be normalized by ordinary HNF. The covolume bound on the prefix bounds its integral minors in the input basis via the least eigenvalue of the tagged Gram. Their bit heights, and those of a particular solution of \(f=1\), are polynomial in dimension times the incoming bit height. This gives \(\beta_{\rm node}\le n^{O_r(\log n)}\operatorname{poly}(\beta)\) throughout. Consequently \(2^{O_{r,h}(\log^2 n)}\operatorname{poly}(\beta)\) covers the full search including failed equations and initial caps.

The guarantee is that an original shortest word is found if it survives at least one sequence of the tested residues on a good cap. A single named condition is an exact reduction of its affordable physical words to the resulting section; the subsequent lower-degree computations must also be paid. Empty results from a limited menu certify only its covered branches.

For a small endpoint check, take \(O=\mathbb Z[i]\), \(P=O^2\), \(B=2\), \(c=0\), \(q=128\), and \(y_2-y_1=1\bmod q\). At tagged grade through four, \(y_2-y_1-f\) has norm smaller than \(q\), hence vanishes. The tagged vectors \((0,1,1)\) and \((1,0,1)\) through that grade span the full predicted plane over \(\mathbb Q(i)\). The rank bound identifies the prefix as this plane intersected with the augmented lattice. Slicing at \(f=1\) gives \(y_2-y_1=1\); the points through \(B\) are \((0,1)\) and \((-1,0)\).

## What randomizing the modular coordinates costs

At the homogeneous root take \(P=L\), \(c=0\), \(d=2r\), \(m=n/2\ge2\), and \(q=2^e\). The following bound applies to **every** input. Choose a uniformly random \(A\)-basis for \(P/qP\) and let \(\mathcal F\) be a bank of affine residue conditions of corank \(s\ge1\) independent of this random choice. The bank can depend on the given source and Gram. Then
\[
 \Pr[\text{some shortest word satisfies some condition}]
   \ \le\ 3^{dm}|\mathcal F|(1-2^{-d})^{-1}
                2^{-s(me-m/2+1)} .
\]
For fixed rank, the polynomial numerical modulus selected above and a bank of \(2^{O_r(\log^2 n)}\) conditions, this is \(\exp(-\Omega_r(n\log n))\).

To see this, fix a shortest word \(w\). It cannot belong to \((1+i)P\) since dividing by \(1+i\) halves its squared length. Here \(i=\eta^{m/2}\) and \((1+i)=(\pi)^{m/2}\) as ideals. Its image in \(A^d\) has exact common \(\pi\)-valuation \(j\le m/2-1\), independent of the basis. The local general linear group acts transitively on the vectors of that valuation: divide by \(\pi^j\) and complete a vector with a unit coordinate to a basis over the shorter quotient, then lift its invertible matrix. The orbit has \(2^{(me-j)d}(1-2^{-d})\) elements. An affine fiber of a split surjection of corank \(s\) meets \((\pi^j A)^d\) in at most \(2^{(me-j)(d-s)}\) points by direct-summand coordinates. Dividing and taking the union over the bank and at most \(3^{dm}\) shortest words proves the bound. The latter count follows from disjoint open balls of half the minimum length.

Thus a blind basis randomization gives very little probability of selecting a winning condition, even when every subsequent operation on a named condition is free. A coordinate change computed to preserve correlations seen in the actual Gram can give a different distribution. The unresolved step is acquiring such information for an arbitrary shortest word.

## What the filtration reveals at intermediate precisions

At the homogeneous root let \(P=L\) have ordinary dimension \(D=dm\). Take any \(O\)-stable full-rank \(P_0\subset P\) of dyadic index \(2^j\) and any representative \(c\in P\). All representatives lie in the physical span of \(P\). For any scalar tag price \(\omega>0\) use
\[
 M_c=\{(f,y):f\in O,\ y-fc\in P_0\},\qquad
 \|(f,y)\|^2=\omega q_0(f)+\|y\|^2 .
\]
At physical cap \(B\), compute the canonical filtration prefix through \(\sqrt{B+\omega}\). Suppose that it deletes any dimensions. Let \(S\) be the dual of the quotient by that prefix, realized as the saturated orthogonal sublattice of \(M_c^\#\). All its slopes are strictly below \(1/\sqrt{B+\omega}\), by duality and the inclusive cutoff. Denote the ordinary dimension of \(S\)'s tag-only part by \(v\), and the dimension of its physical projection by \(h\). Then \(v\in\{0,m\}\), \(h\ge m\), and
\[
 j>\frac v2\log_2\frac{B+\omega}{\omega}
      +\frac h2\log_2\frac{(B+\omega)\mu(P^\#)}{\gamma_h}.
 \tag{1}
\]
Here \(\gamma_h\) is the ordinary Hermite constant, and the total number of deleted ordinary dimensions is \(h+v\).

Indeed, the projection of \(S\) lies in \(P_0^\#\), since \((0,P_0)\subset M_c\). Its intersection with \(P^\#\) has index at most \(2^j\), by the dual index identity. For \(h>0\) that intersection has covolume at least \((\mu(P^\#)/\gamma_h)^{h/2}\) in its own span. With zero tag kernel, orthogonal projection can only decrease \(h\)-volume. With a tag kernel, its \(E\)-stability and saturation include the entire tag-only dual lattice. This lattice has covolume \(\omega^{-m/2}\) since every integral tag is present and the coefficient cube is selfdual. The covolume then factors as the product of the kernel and projected covolumes. If \(h=0\), the pure tag slope \(1/\sqrt{\omega}\) is too large to enter \(S\). Otherwise \(h\) is a positive multiple of \(m\). Comparing the resulting lower bound on \(\operatorname{covol}(S)\) with \((B+\omega)^{-(h+v)/2}\) proves (1).

In particular take a canonically selfdual \(P\) with \(\mu(P)\ge c_0D\) for an absolute \(c_0>0\) and a cap within a fixed factor of the true minimum. Since \(\gamma_h\le D\), the first deletion requires \(j\ge (m/2)\log_2 D-O_{c_0}(m)\), and every deletion removes at most \(O_{c_0}(j/\log D)\) ordinary dimensions as \(D\) grows. The inequalities hold for every such kernel and every label, including Gram-dependent choices of either. Below this index the actual prefix is all of \(M_c\). Its \(f=1\) slice is the entire named coset even when the coset has no affordable word. Thus branching through all intermediate labels, using only an empty or smaller filtration section to prune, already encounters an exponential number of labels at fixed ring rank. A method selecting a particular deeper residue by other information in the full Gram need not visit those labels. The full-dimensional root assumption here leaves the affine section theorem above valid with centers outside the rational span of their directions. [Canonical high-minimum sources](../../IDEAL_CLASS_MINIMUM.md)

The exact test for whether *any* label produces a proper prefix uses one ordinary filtration on \(P_0\). Take the normalized determinant cutoff \(t=\sqrt{B+\omega}\). All \(M_c\) have full prefix at \(t\) if and only if the prefix of \(P_0\) at \(t\) is full. In one direction, any dual deletion would require a physical projected sublattice of \(P_0^\#\) with normalized determinant below \(1/t\), by the same covolume factorization and \(1/\sqrt{\omega}>1/t\). In the other direction take \(c=0\), for which the tagged lattice splits orthogonally. The criterion lets a search skip all class-by-class rank tests at that precision from the actual input. If a coherent fine congruence refines a coarse one, its prefix maps into the coarse prefix by functoriality of the slope filtration under the nonexpanding inclusion. A computed coarse affine span therefore contains every refined slice in that branch. Neither operation selects among the finer labels once the common full-prefix test ceases to hold. [Slope filtration, Theorem 10.7(c)](../../research_sources/formal-math/lattices/PaperDetails/P01/PartTwo.lean)

There is also a range where **all proper filtration terms** have the same physical lattices for every offset. If the last normalized slope of \(P_0\) is strictly less than \(\sqrt{\omega}\), take the entire filtration of \((0,P_0)\) inside \(M_c\), followed by \(M_c\). Its final quotient is the coefficient tag cube at scale \(\sqrt{\omega}\), since the physical span is full. The slopes are strictly increasing at that last step and all quotient terms are semistable, so uniqueness gives the actual filtration. This condition is directly testable. For example, \(aP\subseteq P_0\) and \(a^2<\omega\mu(P^\#)/D\) suffice by \(P_0^\#\subseteq a^{-1}P^\#\) and the ordinary Hermite bound in every dimension. The full lattices at the last step still carry their offset-dependent extension data.

The paired integral frame method gives a different input-dependent means to encode all the labels and their physical costs in one polynomial-size pairwise score. Its interaction width can be linear even on unary inputs after adapting the frames. [Pricing every right-hand side](ALL_RIGHT_HAND_SIDES_PAIRWISE_POLYNOMIAL.md)
