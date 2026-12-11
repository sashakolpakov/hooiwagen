# Unit-norm subfield sections with a bounded residue group

Let \(L\) have positive integral unimodular ordinary Gram, dimension \(N\), and an isometric dyadic mark \(J\) with \(J^n=-1\). Choose a dyadic \(2\le m\mid n\) with \(N/m\ge3\). Write \(E=\mathbb Q(\omega)\), \(\omega=\zeta_{2m}\), and use the action \(T=J^{n/m}\). Fix an integer squared cap \(B\ge1\). The three-probe construction already produces short-description \(E\)-lines perpendicular to each capped source word on some branch. Its original even-lattice version puts a root of squared length two on the line. The unit-norm version below works for every integral unimodular source. It makes an actual orthogonal split in a neighbor and bounds the **order** of the entire residue group by
\[
               \exp\!\big(O(m^2+m\log((N+2)(B+2)))\big).
\]
One may use \(B=N\) to cover every first. For \(m=O(\log N)\) this is a strict quasipolynomial numerical bound. [Three subfield probes and the explicit small-zero box](SHORT_ORTHOGONAL_SUBFIELD_ROOTS.md) · [A supplied line and the remaining residue condition](UNIMODULAR_NEIGHBORS_ALONG_A_SUPPLIED_FIELD_LINE.md)

## A unit line on the true branch

Use the normalized \(E\)-Hermitian form \(h(a,b)=\sum_{j<m}\langle a,T^j b\rangle\omega^j\), linear in its first variable. Acquire \(N\) independent integral words of lengths at most \(12N\) using ordinary unimodular short-dual preprocessing. Unimodularity identifies the dual words with source words. Select three \(E\)-independent words by testing the rank of their \(T\)-orbits. For a source word \(x\) of grade at most \(B\), each coefficient of the three pairings with \(x\) has magnitude at most \(12N\sqrt B\). Enumerate all such triples, including zero. One-pivot elimination on each trial row leaves two independent \(E\)-directions, and on the true row their entire span is perpendicular to \(x\). The zero row permits any two columns. This makes \((1+2\lceil12N\sqrt B\rceil)^{3m}\) trials independently of the source Gram height. [Ordinary short-dual preprocessing, Theorem 1.4(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartOne.lean)

Orthogonalize the two directions without division as in the three-probe proof. This gives \(a,b\in L\) with positive Hermitian diagonal \(A,C\in O_{E^+}\). Their coefficient bit lengths are \(O(\log((N+2)(B+2)))\), since the calculation uses a constant number of negacyclic products of the guessed and physical readings. Over \(F=E^+\) find a nonzero integral zero of
\[
                 A(x_1^2+x_2^2)+C(x_3^2+x_4^2)-x_5^2=0 .
\]
The local-global argument of the preceding result applies with target \(1/A\), which is totally positive. Equivalently, the form in five variables is isotropic at every nonarchimedean completion and indefinite at every real embedding. Any nonzero zero has \(x_5\ne0\). The coefficient-space search proof uses \(\max(2,\|A\|_1,\|C\|_1)\), the real signature \((4,1)\), and multiplication in the real power basis. Replacing its coefficient \(-2\) by \(-1\) preserves those bounds. With \(d=m/2\) the coordinates of all five \(x_i\) can therefore be searched in a box of side \(\exp(O(m+\log((N+2)(B+2))))\) in \(5d\) dimensions. This prices all trials, with the first accepted zero enough for each row. [Coefficient-box argument](SHORT_ORTHOGONAL_SUBFIELD_ROOTS.md#finding-the-root-with-a-uniform-height-bound) · [Quaternion norm theorem](https://doi.org/10.1007/978-3-030-56694-4_14)

Put \(u=((x_1+i x_2)a+(x_3+i x_4)b)/x_5\). Then \(h(u,u)=1\), so \(u,Tu,\ldots,T^{m-1}u\) have ordinary Gram \(I_m\). In particular \(U=O_Eu\) is integral and unimodular in its own space. On the branch from \(x\), the word \(x\) is physically perpendicular to \(U\).

## The two equal indices and the source section

Inside the original rational space set
\[
    H=(L+U)^\#,\qquad L'=H+U,\qquad
    K=L\cap(Eu)^\perp,\qquad K'=L'\cap(Eu)^\perp .
\]
Since \(L=L^\#\), the lattice \(H\) consists of source words pairing integrally with \(U\), and \(L\cap U\subset H\) by integrality of \(U\). Thus \(L\cap L'=H\) and \(L'\) is integral. Duality gives \([L:H]=[L+U:L]=[U:U\cap L]=[L':H]\), so \(L'\) is unimodular. It splits as \(U\perp K'\) because the projection to \(U_\mathbb Q\) of every element of \(L'\) belongs to \(U^\#=U\). All the constructions preserve the \(E\)-action. In particular \(K\subseteq K'\) and \(K'\cap H=K\). For each capped source word one of the constructed \(K\)'s contains that same word.

The denominator used here is an \(E\)-ideal. Let \(\mathfrak a=\{c\in O_E:cu\in L\}\). Then
\[
       L'/H\simeq O_E/\mathfrak a,\qquad
       K'/K\hookrightarrow L'/H,\qquad
       [L:H]=N\mathfrak a\le |N_{E/\mathbb Q}(x_5)|.
\]
Indeed \(x_5u\in L\), so \(x_5 O_E\subseteq\mathfrak a\). Each real embedding of \(x_5\) is bounded by \(2d\) times its coefficient sup norm in the real basis. Each contributes twice in the \(E\)-norm. The logarithm of the last bound is \(O(m^2+m\log((N+2)(B+2)))\). Using only the rational integer \(N_{F/\mathbb Q}(x_5)\) that clears every coefficient would raise its magnitude to the \(m\)-th power in the index bound. The ideal computation avoids that loss, including when \(m\) grows. HNF and Smith form compute the displayed lattices, groups and residue maps exactly. Neither ideal factorization nor extraction of a global ideal generator is needed.

Basis sizes need only polynomially many bits in the original input, \(N\), and \(\log(2+B)\). Matrix powers up to \(n\), the fixed number of field products, inversion of \(x_5\), rational Gram duality, and fixed-depth lattice sums and intersections have this bound by rational linear algebra and determinant bounds. Each branch starts with the input frame and works in original coordinates. No cumulative change of field or recursion on a newly written high-rank source enters the estimate.

## Two ways to use the residue group

Suppose \(K'=\perp_i C_i\) has a verified ordinary decomposition with block ranks at most \(k\). If searching just the section \(K\), let \(G=K'/K\). Restrict its quotient map to each block. For every element of the image, its preimage in \(C_i\) is a translate of an explicit full-rank kernel. Exact CVP in dimension at most \(k\) gives a shortest representative. For the zero class also retain a shortest nonzero kernel word using exact SVP. Minimize the sum of squared grades over the blocks by dynamic programming on the cumulative residue and a nonzero flag. A predecessor gives the physical minimizer; the required final residue is zero. This computes \(\mu(K)\) without enumerating every word in a radius-\(\sqrt B\) ball inside each block. Process only branches passing the chosen block-size test. If one such section contains a first, taking the least actual candidate solves source SVP.

There is a stronger use of any passing branch. The decomposition \(L'=U\perp K'\) also has blocks of size at most \(k\) after splitting \(U\) into its \(m\) unit axes. Enumerate all \([L:H]\) representatives \(t\) of \(L/H\). Words of \(t+H\) are \(t+y\) with \(y\in L'\) having residue zero in \(G'=L'/H\). Project the center \(-t\) onto every block. Compute one local affine CVP minimum for each supported block residue and convolve these costs in \(G'\). For the nontrivial translates zero is impossible; for \(t=0\) use the previous nonzero flag and kernel SVP. Compare across all translates and verify the winning source word. This includes words outside the constructed perpendicular section. **Any** cheap decomposed neighbor in the list suffices, regardless of which branch captured a particular first. This is the commensurable-lattice CVP calculation applied with the numerical index just proved. [Exact optimization on small orthogonal blocks and two finite quotients](THETA_FORWARD_ON_PRIME_MODIFICATIONS_OF_SMALL_PACKETS.md)

Either decoder takes \(2^{O(k)}\operatorname{poly}(N,[L:H],\beta,\log(2+B))\) classical bit operations per branch after the blocks are supplied. Here \(\beta\) is the original bit length; coordinates of the quotient representatives are included via their polynomial bit bounds. All block lattice kernels and lifting maps come from integer normal forms. The block acquisitions can be charged as well: \(K'\) is integral unimodular, so ordinary short-dual acquisition and the ordinary unimodular-summand algorithm apply even when its new ring rank grows. Verify any proposed full orthogonal decomposition, discard a branch exceeding the chosen size bound, and allocate error across the explicit list. The list cost bounds the number of attempts, including failures. For \(B=N\), \(m=O(\log N)\), and \(k=O(\log^2 N)\), the total cost is \(2^{O(\log^2 N)}\operatorname{poly}(\beta)\) under the passing-branch hypothesis. [Unimodular-summand algorithm, Theorem 1.4(d)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartOne.lean)

A linear-minimum source cannot satisfy this last small-block condition at large \(N\). Write \(S=[K':K]\), let \(a\) be the number of blocks of \(K'\), and order their ranks increasingly. If \(a\ge t=\lfloor\log_2 S\rfloor+1\), two subset sums of a shortest word in each of the \(t\) smallest blocks agree in \(K'/K\). Their nonzero difference lies in \(K\subset L\) and costs at most the sum of the chosen ranks, hence at most \(t(N-m)/a\). Each block is integral unimodular, so the elementary Minkowski bound by its rank applies. When \(a<t\) it already has fewer than \(t\) blocks. Therefore \(\mu(L)\ge cN\), \(B=N\), and \(m=O(\log N)\) force \(a=O_c(\log^2 N)\) and some block of dimension \(\Omega_c(N/\log^2 N)\) when \(N/m\ge3\). The affordable index and guaranteed true-word perpendicular branch do not give a general exact algorithm for these blocks.

The size of the transverse group also has an intrinsic lower bound. Set \(A=L\cap Eu\). The primitive perpendicular sections \(A,K\) of a unimodular \(L\) have equal Gram determinants, since \(L/(A\oplus K)\) projects isomorphically onto both discriminant groups. As \(K'\) is unimodular,
\[
       [K':K]=\operatorname{covol}(K)=\operatorname{covol}(A)
                   \ \ge\ \big(\mu(L)/m\big)^{m/2}.
\]
The inequality is the ordinary rank-\(m\) Minkowski bound applied to \(A\). Consequently on linear-minimum inputs and \(m=\Theta(\log N)\) the actual transverse group always has \(\exp(\Omega(\log^2 N))\) elements. This is a lower bound on the group order, independently of how a reader might process it. The same index identity applies to simultaneously acquired ordinary unit directions. [Simultaneous ordinary perpendiculars and the exact index](SIMULTANEOUS_SQUARE_PERPENDICULARS_WITH_ONE_READING_TUPLE.md)
