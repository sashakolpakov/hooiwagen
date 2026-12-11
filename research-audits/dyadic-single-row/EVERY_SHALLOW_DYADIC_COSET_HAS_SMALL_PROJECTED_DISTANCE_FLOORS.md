# Every shallow dyadic coset has small projected distance floors

Let \(I\) be a full Euclidean lattice of dimension \(n\), \(M\subset I\) a finite-index sublattice, and \(C=t+M\) any translate. Write \(\lambda=\lambda_1(M^\#)\) for the **length** minimum of the Euclidean dual. Suppose the following inequality holds for all real \(x\) in the physical space:
\[
        \|x\|^2\ \ge\ \sum_i\|T_i x-b_i\|^2-K .
\]
The finite bank of real linear maps, centers and constant may depend on \(C\). Each kernel is \(M\)-rational, and \(1\le\operatorname{rank}T_i\le k\). Positive semidefinite weights and nonnegative scalar multipliers are absorbed into the maps and centers; it is the resulting map whose rank and rational kernel are used. Constant terms can be absorbed into \(K\). Let \(m_i(C)\) be the exact minimum of the \(i\)-th cost on \(C\). The minimum may even omit one specified value of \(T_i x\) when a separate condition justifies that omission. Then
\[
                \sum_i m_i(C)-K\ \le\ \frac{32 n k}{\lambda^2}.       \tag{1}
\]
This charges individually minimized projections. Imposing additional common arithmetic conditions changes the lattice whose dual enters (1). Retaining a single common optimizing point across all projected problems would compute a different bound.

**Projected Gaussian estimate.** For \(T=T_i\) let \(E=(\ker T)^\perp\), \(p=\dim E\), \(A=T|_E\), and \(P_E\) be orthogonal projection. Then \(\Gamma=P_EM\) is a lattice and \(\Gamma^\#=E\cap M^\#\) has minimum length at least \(\lambda\). Write \(b=b_\parallel+b_\perp\) relative to the image of \(T\). The variable part of the cost is \(\|AV\|^2\) with \(V\) in the translate \(P_Et-A^{-1}b_\parallel+\Gamma\). A forbidden output removes at most one point of this translate. We give the constants for this estimate, which also follows from the projected Gaussian bound in [Affine guard floors, Eq. (3)](AFFINE_GUARD_FLOORS.md).

Use Gaussian weight \(\exp(-\pi\|V\|^2/s^2)\) with \(s=4\sqrt p/\lambda\). Balls of radius \(\lambda/2\) about dual points have disjoint interiors, so a shell of radii \([l\lambda,(l+1)\lambda)\) contains at most \((2l+3)^p\) points. By Poisson summation, for **every** translate of \(\Gamma\) its normalizer divided by \(s^p/\det\Gamma\) differs from one by at most \(\sum_{l\ge1}(2l+3)^p e^{-16\pi p l^2}<1/4\); for example \(2l+3\le5^{l^2}\). For each unit vector \(u\) and real \(z\), completing the square consequently bounds \(\mathbb E\exp(z\langle u,V\rangle)\) by \((5/3)\exp(s^2z^2/(4\pi))\). Use both signs with \(z=2\sqrt\pi/s\), and \(\cosh t\ge1+t^2/2\). This gives \(\mathbb E\langle u,V\rangle^2\le s^2(5e/3-1)/(2\pi)<s^2\). The packed dual balls contain cubes of side \(\lambda/\sqrt p\), hence \(\det\Gamma\le(\sqrt p/\lambda)^p\). The original normalizer is at least \(3\cdot4^p/4\ge3\). Removing any one point costs a factor at most \(3/2\) in the second-moment upper bound. Taking a right singular basis of \(A\) proves
\[
 m_i(C)\le \|b_{\perp,i}\|^2+
       (32 k/\lambda^2)\operatorname{tr}(T_i^*T_i).
\]
The global comparison on real rays gives \(\sum_iT_i^*T_i\preceq1\); at zero it gives \(K\ge\sum_i\|b_i\|^2\). Summation proves (1), with no bound on the size of the individual anchor translations. The witnesses for different projected minima can differ.

**Every prefix of the dyadic tree.** Take \(R=\mathbb Z[\zeta]\), \(\zeta\) a primitive \(2n\)-th root for dyadic \(n\ge2\), \(\pi=1-\zeta\). Let \(I\) be a fractional unary ideal whose canonical coefficient lattice is integral and self-dual, with squared minimum \(\mu\). The identities \((1-i)R=\pi^{n/2}R\) and \(|1-i|^2=2\) at every site imply, for \(h=\lceil 2j/n\rceil\),
\[
 (1-i)^h I\ \subseteq\ \pi^j I,\qquad
 \lambda_1((\pi^j I)^\#)^2\ \ge\ 2^{-h}\mu .
\]
For **every** coset of \(\pi^j I\) the bound in (1) is therefore at most \(32 n k\,2^{\lceil2j/n\rceil}/\mu\). It permits a new bank of optimally selected maps, exact projected CVPs and affine centers at each prefix. On the canonical families with \(\mu\ge c n\), even the empty nonzero ball of squared grade \(\mu-1\) defeats this pruning test simultaneously on all prefixes through
\[
    j_*=\left\lfloor \tfrac n2\log_2\!\left(\frac{c^2 n}{256 k}\right)\right\rfloor
\]
whenever \(j_*\ge1\) and \(n\) is sufficiently large for fixed \(c>0\). The upper bound is then at most \(cn/4\). One may instead specify the public grade \(B=\lfloor n/\log_2 n\rfloor\), using \(j\le(n/2)\log_2(cn/(128 k\log_2 n))\) whenever this is positive. These families have polynomial-height input bases. [Canonical minimum theorem](../../IDEAL_CLASS_MINIMUM.md)

The quotient \(I/\pi^j I\) has \(2^j\) elements. Even restricted to the local units in a fixed generator chart, it has \(2^{j-1}\) labels for \(j\ge1\); multiplication by a reference unit permutes these labels. Signed scalar rotations identify at most \(2n\) at a time. Thus explicit binary prefix search using only these floors must leave at least \(2^{j_*-1}/(2n)\) inequivalent live unit prefixes on the first cutoff, which is \(\exp(\Omega(n\log(n/k)))\) when \(k=o(n)\). No assumption about how a search stores or represents a union of prefixes enters the floor bound. The count prices explicit prefix handling. For arbitrary \(M\) the same proof replaces \(2^{\lceil2j/n\rceil}\) by \(D^2\) whenever \(DI\subseteq M\) for a positive integer \(D\).

Earlier affine-guard bounds allow unbounded-index common guards and additional geometric tests, and lower-bound the number of leaves in an arbitrary cover. Here the short dyadic similitude bounds every individual floor at every listed depth. Earlier near-minimum coset results bound physical labels and identify their geometry. [Common affine guards](AFFINE_GUARD_FLOORS.md) · [Near-minimum coset labels](../original-target-2026-12-05/continuation/NEAR_MINIMUM_COSET_LABELS.md)
