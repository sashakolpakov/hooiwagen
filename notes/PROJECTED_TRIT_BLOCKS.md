# Joint ternary costs in a projected lattice

Let $L$ be a semistable Euclidean lattice of dimension $n$, with $g=\operatorname{covol}(L)^{2/n}$. Equip the image of a rational linear map $H$ with a positive rational metric. For $b$ trit readings $r:L\to\mathbb F_3^b$, the joint cost of an attained assignment is
$$
d(\delta)=\min_{x\in L,\ r(x)=\delta}\|Hx\|^2 .
$$
Use orthonormal coordinates in domain and range when taking traces.

## Exact prices with a finite table between blocks

Suppose $\Lambda=HL$ has finite index $I$ in a written lattice $D=D_1\perp\cdots\perp D_j$, each block of dimension at most $d$. Compute $\Lambda_0=H(\ker r)$ by integer normal form. It contains $3\Lambda$ and has index at most $3^b$ in $\Lambda$. In the group $A=D/\Lambda_0$ each attained trit vector has target class $Hx_\delta+\Lambda_0$, using any integral lift $x_\delta$ of its trits. This construction also handles trits varying inside $\ker H$.

For each block compute its image in $A$. Price one closest-vector problem in $D_i\cap\Lambda_0$ for every class of the block image. Combine the block tables by adding class labels and minimizing the sum of their costs. The target class imposes the original image and all trits simultaneously. Orthogonality proves exactness. Backpointers give a projected witness; normal form lifts it to an original point with the required trits. There are at most $j|A|$ closest-vector calls in dimension at most $d$ and $O(j|A|^2)$ comparisons and additions. The bound is quasipolynomial for polylogarithmic $b,d,\log I$, with polynomial bit heights. It assumes a supplied decomposition and charges the finite index.

The same price can be much smaller than the full group. For a fixed block order let $G_S$ be the sum in $A$ of the images of the prefix blocks and $G_{S^c}$ that of the suffix. At target $a$, the possible prefix labels form $G_S\cap(a-G_{S^c})$, an explicitly computable translate of $K_S=G_S\cap G_{S^c}$. Normal form gives this translate and generators before enumeration. Between consecutive cuts, use one block closest-vector call for each attainable difference of two live labels. This costs at most $\sum_i |K_{i-1}||K_i|$ calls per target and avoids scanning either the entire group or a block's private alphabet. Rational block completion of squares gives the same algorithm when an input metric becomes orthogonal after a rational triangular change of coordinates. Both the image lattice and the target group must be transformed in that change.

## A limit at every projection rank

Every inhabited bin contains $x_\delta+3L$. Consequently, regardless of the masks, the prime retained in $L$, the block structure, or the rank of $H$,
$$
d(\delta)\le (18e/\pi)g\,\|H\|_F^2. \tag{1}
$$
For $H=0$ this is immediate. Otherwise project onto the orthogonal complement of its kernel. On this span $v\mapsto\|Hv\|$ is a norm. The projection of $L/\sqrt g$ has weakly stable dual by primal-dual semistability and restriction. The covering theorem in this norm bounds the covering radius by $\sqrt{2e/\pi}\,\mathbb E\|HZ\|\le\sqrt{2e/\pi}\,\|H\|_F$, for a standard Gaussian $Z$ there. Rescaling by $3\sqrt g$ gives a lattice witness for (1). [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v1#S1.SS1)

Suppose a local residue field contains $\mathbb F_9$, and a scalar rotation $J$ has order $R$. In the relative trace array, one column $z\in\mathbb F_9^b$ costs at least $c(z)=\sum_{u\in\mathbb F_9^*}d(\operatorname{Tr}_{9/3}(uz))$. Each of the eight trit vectors comes from one rotation. Off a written list of exceptional field directions, suppose the columns must span a fixed space $C_0$ of dimension at most $b$. Let $W$ be its minimum basis cost. Assume its columns have attainable trit readings. For covectors on a surjective local residue map, this follows by testing every $\mathbb F_3$ dependency of the trits. Such a dependency gives a zero covector by nondegeneracy of the trace, so it also vanishes on the readings of the space annihilating all covector dependencies. If the required dimension exceeds the available number of columns, dimension already excludes the generic case.

The basis-energy test excludes the generic case through squared energy $B$ when $W>B\lambda_{\max}(S)$, where $S=\sum_{j=0}^{R-1}(J^j)^*H^*HJ^j$. But $W\le 8b\max_\delta d(\delta)$ and $\lambda_{\max}(S)\ge(R/n)\|H\|_F^2$. Thus the strict inequality can succeed only if
$$
 BR/(ng)<(144e/\pi)b .
$$
At a dense native root with $R=\Theta(n)$ and $B=\Omega(ng)$, polylogarithmically many trits cannot exclude the generic class by this basis-energy comparison. The projection may have full rank and its bin prices may be exact. Extra restrictions coupling columns of an actual word, integral conditioning that changes the parent lattice, and higher ternary precision make different tests.

## When a projection loses the prime

Write $P=\{x\in\mathbb Z^n:x(\omega)=0\bmod p\}$ with $p\ne3$. If $H(P)=H(\mathbb Z^n)$, there is an integral vector $v$ in the rational kernel of $H$ with $v(\omega)\ne0$. Indeed apply the equality of images to the first coordinate vector and subtract a native lift. For any ambient $y$ there is then $t\in\mathbb Z$ with $x=y+3^T t v\in P$. This realizes the same projection and the entire ambient class mod $3^T$. Inclusion identifies $P/3^T P$ with the full ambient quotient. Consequently, all exact bin costs on such a projection agree with the corresponding ambient costs, even at arbitrarily high trit precision.

At the first conductor split let $Y=X^2$ and let the ternary residue field of the lower field have degree $f$ and be generated by the reduction of $Y$. The words $a(Y)+X$, with arbitrary binary coefficients in the first $h=\min(f,\lfloor B\rfloor-1)$ positions of $a$, realize $2^h$ distinct projective slopes at energy at most $B$ when $B\ge1$. Independence of the first $f$ powers proves distinctness. Their full rotation arrays pass every separate bin lower bound from projections losing the prime, even when different trits, precisions and projections are used. This identifies an input-checkable requirement for a prime-sensitive cost: the projection must retain the index $p$ in its image, or its price must be joined to an additional constraint on the same lift.

## Replay

At $n=8,p=337$, the identity projection costs six in each of the eight nonzero trit bins, with multiplicity two in each. A second projection retains the prime and identifies three trit patterns through its kernel. Its Euclidean costs are zero in three bins and 25 in the other 24. Adding the neighboring-coordinate energy $\|(1-Y)y\|^2$ changes the latter costs to 53. The transfer stores the boundary digits along with the finite-group class. The numerical checks compare every bin with direct enumeration. [Exact finite-group transfer](../code/experiments/projected_trit_blocks.py)

A degree-64 example uses $p=257$, $\omega=9$ and the map $(a,b)\mapsto(2a+(1+Y)b,b)$ in the physical coefficient split. Its image has index $2^{32}\cdot257$ in the ambient cube. In the interlaced coordinate order, fixing the wrap parity leaves one running parity together with the prime residue and the trits. The exact transfer reached 4,627 states and found 128 minimizers at measured squared energy six. Direct enumeration through seven confirmed the nine bin minima and their multiplicities. This is the energy of the displayed map, which is invariant under the lower-field rotation. Its table still pays for the prime residue. [Degree-64 replay](../code/experiments/projected_trit_blocks.py)
