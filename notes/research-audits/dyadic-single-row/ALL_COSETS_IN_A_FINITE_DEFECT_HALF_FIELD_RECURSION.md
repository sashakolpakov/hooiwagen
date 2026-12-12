# Searching all cosets of a finite-defect half-field split

Let \(K=\mathbf Q(\zeta_{2N})\) for dyadic \(N\ge4\), \(R=\mathcal O_K\), \(\tau\zeta=-\zeta\), and \(E=K^\tau\). A unary lattice is a fractional ideal \(I\) with squared norm \(q(x)=\operatorname{av}_K(\alpha x\bar x)\), \(\alpha\) totally positive. Assume the root Gram is integral. A canonical unitary input has \(I\bar I=R\) and \(\alpha=1\). A root cap \(B\ge1\) is assumed to contain a shortest vector. For a canonical unitary input one may take \(B=N\).

A rational involution \(S=c\tau\) of finite defect gives an affine reduction using at most twice its domain index in cosets. Its distortion contributes a multiplicative factor to squared costs that composes along a chain. The acquisition procedure below tests the entire class of involutions with a stated small index and distortion. On typical canonical inputs every half-field involution has a large index. A further denominator estimate forces exact isometry for the low-distortion regime on small-defect canonical inputs.

The prior near-isometry algorithm recognizes an exact ideal extension and proves that pure child minima suffice. Here the search keeps arbitrary shifts, including parent minima outside the domain of \(S\). The previously established determinant bounds concern isometric projections and small index changes. The class count and Hermitian profile estimates used below come from the asymmetric-cofactor analysis. [Near-isometry recognition](../../NEAR_ISOMETRY_TOWER.md) · [Small changes before half-field projection](SMALL_INDEX_CHANGES_BEFORE_A_HALF_FIELD_PROJECTION.md) · [Relative cofactor and profile bounds](../../SLOPE_IDEAL_DESCENT.md)

## 1. The integral eigenspaces and their exact glue

Write \(D=(c)\tau I/I=D_+/D_-\) in coprime integral ideals. Then \(SI=ID\), \(I\cap SI=I D_+\), and \([I:I\cap S^{-1}I]=ND_-\). The last identity follows by applying \(S\) to the intersection and taking its index in \(SI\). For an involution \(c\tau c=1\), one has \(D_-=\tau D_+\), so both indices are \(a=ND_+\). Put \(U=I\cap SI\), which \(S\) preserves. Solve \(c\tau t=t\) over the rationals for any nonzero \(t\). Such a solution exists by Hilbert 90, or directly by applying \(1+S\) to a rational basis, since multiplication by \(\zeta\) exchanges the two eigenspaces. Their rational spaces are \(tE\) and \(\zeta tE\).

The ideal \(J=U/t\) is \(\tau\)-invariant. Consequently \(J=\pi^\epsilon J_0R\) for \(\pi=1-\zeta\), \(\epsilon\in\{0,1\}\) and a fractional \(\mathcal O_E\)-ideal \(J_0\). Indeed, stable valuations descend at unramified primes and only the unique dyadic valuation needs its parity removed. The \(\mathcal O_E\)-basis \(1,\zeta\) of \(R\) gives \(J_0R=J_0\oplus\zeta J_0\). Let \(\mathfrak q=(1-\zeta^2)\mathcal O_E\), of norm two. Inside \(J_0R\) the subideal \(\pi J_0R\) comprises exactly the pairs \((u,v)\) with \(u+v\in\mathfrak q J_0\). The displayed congruence kills the image of multiplication by \(1-\zeta\), and both submodules have index two. This argument applies to fractional \(J_0\) as well.

Set \(A_\pm=I\cap\ker(S\mp1)\). These also equal the corresponding intersections in \(U\), since \(Sy=\pm y\) for any such \(y\). For \(\epsilon=0\), \(A_+\oplus A_-=U\). For \(\epsilon=1\), the two pure sections in \(U/t\) correspond to \(\mathfrak qJ_0\) in each coordinate, and their sum has index two in \(U/t\). Thus
\[
 A_-=\zeta A_+,\qquad j=[I:A_+\oplus A_-]=2^\epsilon a .
\]
All spaces, intersections, indices and coset representatives follow from linear equations and ordinary normal forms. No class-group computation is required for a given \(S\).

## 2. Targets, nonzero words and distortion

Let \(D_{\rm op}=\|S\|_q\ge1\), and put \(q'(z)=(q(z)+q(Sz))/2\). Its rational Gram is explicit. The two eigenspaces are orthogonal for \(q'\), and \(q'\) restricts to the original \(q\) on each. For every physical displacement, including a displacement from a rational target, one has
\[
  \tfrac12(1+D_{\rm op}^{-2})q(z)\le q'(z)
       \le\tfrac12(1+D_{\rm op}^{2})q(z).
\]
The ratio of the two comparison constants is \(D_{\rm op}^2\).

Given a target \(z\), visit every \(\ell\in I/(A_+\oplus A_-)\). Within its coset write the word as \(\ell+u+v\). The \(q'\)-cost separates into two \(q\)-costs, with targets \((1+S)(z-\ell)/2\) and \((1-S)(z-\ell)/2\), respectively. Transport the second problem to \(A_+\) by \(\zeta^{-1}\), which preserves \(q\). To exclude the zero word choose zero as the representative of the zero coset. Only there require either \(u\ne0\) or \(v\ne0\), trying both cases. The same rule works for a nonzero target with zero excluded. At a terminal Gaussian lattice in dimension two, exact affine search with this flag costs polynomial bit time, for instance by planar reduction.

If each child call achieves a factor \(F\ge1\) on squared cost, adding the two costs preserves that factor for \(q'\). Take the candidate of least actual \(q\)-cost across all visited cosets and flags. Its cost is at most \(D_{\rm op}^2 F\) times the true parent optimum. A chain of such splits down to exact leaves therefore has factor \(\prod_i D_{{\rm op},i}^2\). One structural child per level suffices, independently of the number of targets. If this product is strictly less than \(1+1/B\), the root search with zero excluded gives a shortest word. Indeed its original integral grade is strictly less than \(\mu+1\).

## 3. Acquiring and pricing a chain

At each level supply a numerical budget \(X\) for \(a\) and a rational \(\epsilon_0\le1/3\) for \(D_{\rm op}^2-1\). Enumerate integral \(D_+\) of norm at most \(X\) coprime to \(\tau D_+\), and set
\[
 C=(I/\tau I)D_+/(\tau D_+),\qquad
 V=(\alpha/\tau\alpha)C\bar C .
\]
If \(c\) exists then \((c)=C\) and \(h=(\alpha/\tau\alpha)c\bar c\in V\), with \(h\tau h=1\) and \(\max_\sigma\sigma h=D_{\rm op}^2\). The maximum formula follows by comparing the conjugate weights in \(q(Sx)\) and \(q(x)\). Consequently every embedding of \(h\) is within \(\epsilon_0\) of 1.

The ideal \(V\) has absolute norm one and the coefficient trace metric. Its least normalized determinant in length units is one, by rank-one semistability under the irreducible isometric root action. Apply the unary radius decoder with parameter three to the target 1. Its complete list includes every required \(h\), even when \(1\notin V\). Test total positivity, the bound on the conjugates, and \((h)=V\). Use the prescribed-generator algorithm on \(C\) with required absolute square \(h\tau\alpha/\alpha\), for which the necessary ideal equality has just been checked. Try all root-of-unity multiples of one solution and verify \(c\tau c=1\) and the index and norm tests. This gives the whole bank at the declared parameters. Integral ideal enumeration through \(X\) costs \(X^{O(1)}\operatorname{poly}(\beta)\) by the prime enumeration and count in the relative-cofactor theorem. [Ideal inventory](../../SLOPE_IDEAL_DESCENT.md#getting-the-ideal-from-the-input) · [Unary radius decoder](../../SPLIT_PRIME_DESCENT.md) · [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

For example take a root of degree \(n\), \(B_1=\max(n,B)\), \(s=\max(1,\lceil\log_2 n\rceil)\), and \(\epsilon_0=1/(4B_1s)\) at every node. Then \((1+\epsilon_0)^s\le\exp(1/(4B_1))<1+1/B\). Search the banks for any full chain, testing failed branches too. For \(X\le n^{C_0}\) with fixed \(C_0\), there are \(n^{O(1)}\) structural branches per level, since the radius list has at most one member and there are at most \(2N\) root phases per ideal. At most \(n^{O(\log n)}\) nodes are visited. On a successful chain at most \(\prod_i 8a_i\) terminal affine problems suffice, including flags. Each node has bounded-error expected quantum quasipolynomial acquisition cost, with verification of candidates and amplification for completeness across the tree. Total cost is \(2^{O_{C_0}(\log^2(2n))}\operatorname{poly}(\beta)\), where \(\beta\) includes the written cap. An exhausted search certifies absence of such a chain to the chosen confidence.

For height control the full-rank inclusion and the \(q'\)-orthogonal arms give
\[
 \det G_{\rm child}=j\sqrt{\det G'_{\rm parent}}
 \le 2a\,\big((1+D_{\rm op}^2)/2\big)^{N/2}\sqrt{\det G_{\rm parent}} .
\]
Every child Gram uses the original integral metric restricted to its original section. Thus all child log determinants are polynomial in the original bit length and dimension, uniformly over discarded branches. For a canonical unitary root and the budgets just given, every determinant is at most \((C_1 X)^2\) for an absolute constant \(C_1\). LLL in the section gives an original-coordinate basis of polynomial height, using positive integral prefix determinants and the root inverse Gram. Rebuild the half-field chart there by the scalar orbit and trace equations. The matrix of \(aS\) in a node basis is integral since \(aI\subset U\). Its entries are bounded by \(aD_{\rm op}\sqrt{(G^{-1})_{ii}G_{jj}}\). All projection matrices and bounded-index representatives therefore have polynomial original bit length. The rational targets propagate by affine maps of these fixed heights. Using a common denominator per matrix, the log height adds at each multiplication, so all target heights have a fixed polynomial bound in the original input.

## 4. Index and distance on canonical inputs

Write \(\mathcal H=(1-\mathrm{bar})\mathrm{Cl}(K)\). For a general nonzero \(c\), set \(a=ND_-\), \(b=ND_+\). The ordinary class difference \([D_+]-[D_-]=(\tau-1)[I]\) follows immediately from \(D\). The number of ordered integral ideal pairs with norm product at most \(X\le n^{n/2}\) is at most \(X\exp(O(n))\). Use \(s=1+1/\log n\) in \(X^s\zeta_K(s)^2\) and the dyadic Euler-product estimate. The cited relative class estimate gives \(|(\tau-1)\mathcal H|\ge n^{n/8}\exp(-O(n))\). All image fibers have equal size. Thus for some absolute \(C_2\), on a proportion \(1-\exp(-\Omega(n))\) of canonical classes, every \(c\) satisfies
\[
  ab\ \ge\ n^{n/8}\exp(-C_2n),\qquad
  a^2\|c\tau\|_{q_0}^{n}\ \ge\ ab .
\]
The second inequality uses \(b/a=|N_K c|\). For involutions \([D_-]=[\tau D_+]\), so a single integral ideal \(D_+\) determines the image class. The same count then yields \(a=b\ge n^{n/8}\exp(-C_2n)\). Hilbert 90 also identifies this last assertion directly with the earlier asymmetric-cofactor bound by scaling a nonzero point of the fixed line into \(I\). Multiplication of that point by a rational integer leaves the asymmetric factor unchanged. The same counting argument applies simultaneously to the three quadratic involutions using their respective image sizes. [Relative class estimates and the single-ideal bound](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

Absolute index matters even if its finite group needs few generators. Choose the standard split-prime chart \(I=P/\bar P\), \(p^{4/n}>n\), for any canonical unitary class. For the conductor flip \(S=\tau\), the four sites \(P,\bar P,\tau P,\tau\bar P\) are distinct and \(U=P\,\tau P\). The quotient \(I/U\) has order \(p^2\) and exponent \(p\) by its two distinct degree-one ideal factors. Every nonzero word in \(U\) has squared norm at least \(p^{4/n}\) by AM–GM, while \(\mu(I)\le n\). Thus even an exact isometry of the ambient space with just two nontrivial Smith factors can lose every first on its domain. The all-coset reduction in Section 2 charges the full index. [Class-prescribed split representative](CLASS_PRESCRIBED_SPLIT_PRIME_TWISTS.md)

For the conductor flip the profile estimate gives an additional archimedean limit on the same class family after intersecting the good events. At every first \(x\), \(h=x\bar x\) satisfies \(\mu-\operatorname{av}\sqrt{h\tau h}\ge c_3 n\) for some absolute \(c_3>0\). Minimizing over unit-modulus phases separately in each pair of embeddings shows that every such isometric involution has
\[
       \operatorname{dist}_{q_0}(x,\mathrm{Fix}(S))^2
        \ \ge\ (\mu-\operatorname{av}\sqrt{h\tau h})/2 .
\]
Indeed the smaller pairwise residual is half the squared difference of the two absolute amplitudes. For an involution of operator norm \(D_{\rm op}\), each complex two-slot line has slope of magnitude \(d\in[D_{\rm op}^{-1},D_{\rm op}]\). Replacing \(d\) by 1 at the same phase changes its orthogonal projector in operator norm by \(|d-1|/\sqrt{2(1+d^2)}\). Thus for some fixed \(\epsilon>0\), every \(D_{\rm op}\le1+\epsilon\) still gives distance \(\Omega(\sqrt n)\) for every first, using \(\mu\le n\). Changing \(S\) to \(-S\) gives the same bound for the opposite section. The estimates allow arbitrary input-dependent phases, and also apply after translations of norm \(o(\sqrt n)\). [Archimedean profile gap](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

Finally put \(P_0=\alpha I\bar I\), the integral polarization ideal of a node in its current cyclotomic chart. Its norm is the ordinary Gram determinant. For an involution,
\[
 (h)=(P_0/\tau P_0)\,
      D_+\bar D_+/(\tau D_+\,\overline{\tau D_+}).
\]
The denominator ideal of \(h\) has norm at most \(NP_0\,a^2\). If \(h\ne1\), this gives \(|N(h-1)|\ge (NP_0\,a^2)^{-1}\). Since \(h\tau h=1\), pairing reciprocal real values also gives
\[
     D_{\rm op}-D_{\rm op}^{-1}\ \ge\
     |N(h-1)|^{1/N}\ \ge\ (NP_0\,a^2)^{-1/N}.
\]
Indeed \(|h-1||h^{-1}-1|=(\sqrt h-1/\sqrt h)^2\) at a paired embedding. On a canonical unitary root \(NP_0=1\). Thus an index \(\exp(o(N))\) forces any nonisometric involution to have \(D_{\rm op}\ge(1+\sqrt5)/2-o(1)\). With the polynomial index budgets of Section 3 and a canonical root, \(NP_0\) remains polynomial in \(n\). A passing nonisometric node must then have bounded dimension (with a bound depending on \(C_0\)), since \(D_{\rm op}^2-1\le1/(4ns)\). The finite-defect recursion is consequently a measured affine processor on canonical inputs. Its successful high-dimensional steps at these budgets are exact isometries. The class and profile estimates concern this choice of maps and sections.
