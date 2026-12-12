# A conductor fold from nonzero child vectors

A rank-one lattice can have a shortest vector in the fixed half of an artificial sign change even when **no integral isometry induces the conductor involution**. The following test uses the minimum energy of a nonzero integral child vector. It can certify one half-degree child at every level of a growing family. A second example passes outside the coefficient convex hull used by the earlier asymmetric cover. [Exact isometry and convex-hull tests](CONDUCTOR_FOLD.md)

## The cut

Let $K=\mathbb Q(\zeta)$ have power-of-two degree $n\ge4$, $F=\mathbb Q(\eta)$, $\eta=\zeta^2$, and $m=n/2$. Use an actual split chart $L=A\oplus\zeta A$, with $A$ an integral lattice over the lower ring. This hypothesis concerns membership. It is checked by taking the two coordinate projections and comparing their integral direct sum to $L$. On this chart $(a,b)\mapsto(a,-b)$ is an integral involution. Its fixed child is $A$. Write $\mu(Q)$ for the minimum of a positive quadratic form $Q$ on $A\setminus\{0\}$.

Suppose the metric has the exact identity

$$
q(a+\zeta b)=D(a)+D(b)+W(a+b)+W(a+\eta b),                    \tag{1}
$$

where $D,W$ are positive lower-field metrics invariant under multiplication by $\eta$. Put $d=\mu(D)$, $w=\mu(W)$, and $M=\mu(D+2W)$. The minimum on each pure axis is $M$. When $a,b$ are both nonzero, at least one of $a+b,a+\eta b$ is nonzero, since their difference is $(1-\eta)b$. Hence

$$
                2d+w\ge M\quad\Longrightarrow\quad\mu(q)=M.    \tag{2}
$$

This discards all mixed vectors in a search for one shortest vector. Ties are safe. A minimizer for $D+2W$ gives an original vector through $a\mapsto a+\zeta\,0$. The proof uses the integer lattice inside the small problem. The same inequality over unrestricted real vectors gives no positive lower bound $w$.

If both last rows are nonzero the bound improves to $2d+2w$. On either cancellation line the restricted energy in the coordinate $b$ is $2D(b)+W((1-\eta)b)$. Thus one can also compute its minimum $M_c$. The condition $2d+2w\ge\min(M,M_c)$ certifies the exact answer $\min(M,M_c)$ and supplies a lift on a winning line.

### How to find the forms and charge the recursion

These two rows are fixed in advance. In an integral basis of $A$ let $U$ represent $\eta$ and let $G_{11},G_{12},G_{22}$ be the blocks of the given symmetric Gram matrix in the split coordinates. Equation (1) requires

$$
       G_W=G_{12}(I+U)^{-1},\qquad G_D=G_{11}-2G_W .
$$

Here $I+U$ is invertible. Check symmetry, positive definiteness, invariance under $U$, and the entire identity (1) by exact matrix arithmetic. For instance $G_{22}=G_{11}$ is required. Rational forms are fine, with known scaling factors retained in (2). Lower bounds for $d,w$ and a vector giving an upper bound for $M$ suffice to certify coverage. When $D,W$ are known positive multiples of one metric, only one lower minimum is needed.

There are at most four lower-degree exact minimum calls at a node, including the optional cancellation line. All use the **same** underlying lower module $A$ and the same ring rank. One can run this as a recognizer which returns an exact minimum with a witness on success, or reports an uncertified edge. It can try (2) before constructing the fourth child. On a tree of successful applications down to degree two, the total number of calls is $O(4^{\log_2 n})$. Degree two has fixed additive dimension at fixed ring rank and admits exact lattice reduction and enumeration in polynomial bit cost.

For the polynomial bit bound, keep inherited field coordinates throughout. On rational power coordinates, $\eta$ is a signed shift, $(1+\eta)^{-1}=(1-\eta+\cdots-\eta^{m-1})/2$, and the formation of each child Gram increases a common denominator by at most a factor of two. Each numerator sup norm grows by at most $O(n)$ per edge, also for $2D+W((1-\eta)\,\cdot)$. Along a path this adds $O(\log^2 n)$ bits. At any depth the underlying module is an iterated coefficient projection of the input in that chart. Its integer basis can be recomputed by HNF directly from the input projections. A field chart of polynomial input height can be obtained by choosing a field basis from the input vectors and expanding their scalar orbits. These bounds include chart checking and conversion from the returned child coordinates. Failure of a check leaves the parent unresolved by this procedure.

## An entire asymmetric tower

Take $A$ to be the full lower ring. Start at degree two with the ordinary coefficient norm, of minimum one. At each larger degree equip the full integer ring with $q_n(x)=\operatorname{Tr}(\alpha_n x\bar x)/n$, where

$$
        \alpha_2=1,\qquad
        \alpha_n=(3+\zeta+\zeta^{-1})\,\alpha_{n/2}(\zeta^2).
$$

Every embedding of the factor is positive. Taking the even part in the relative trace gives (1) with $D=W=q_{n/2}$. A mixed vector pays for at least three nonzero rows, and a pure shortest vector pays for exactly three. The recurrence is

$$
          \mu_n=3\mu_{n/2}=3^{\log_2 n-1}.
$$

Each edge takes a single recursive call. The unit $1$ is one returned witness. Verifying the input identities and lifting the witness cost polynomial time. More generally, start with any lower-field module and metric $Q$, with its minimum unknown, and use (1) with $D=W=Q$ on its scalar extension. The identity alone certifies that a shortest vector lies on the fixed half, before finding the child minimum. With $j$ such layers, one exact call on the original lower module suffices and the squared minimum is multiplied by $3^j$. Adding these layers to an arbitrary problem therefore recovers that problem after folding. Speedup on a given input comes from certifying cuts in its existing dimensions.

The original isometry test fails at **every** edge $n\ge4$. Write $s=3+\zeta+\zeta^{-1}$ and $\sigma\zeta=-\zeta$. Both $s,\sigma s$ have norm greater than one, since every conjugate exceeds one. A common prime would divide $s+\sigma s=6$. Above two, $s\equiv1$. At a prime above three, $s=0$ would imply $\zeta^2=-1$ in the residue field, whereas reduction preserves the order $2n$ of this root at odd characteristic. Thus $(s)\ne(\sigma s)$. The two polarizations generate different ideals, since the other factor $\alpha_{n/2}$ is fixed. An integral semilinear isometry on the full ring would give a unit whose product with its conjugate equals $\sigma\alpha_n/\alpha_n$, which is impossible.

The continuous convex mean of the two pure projections also fails from degree eight on. Its cross block in normalized pure coordinates has operator norm $\|I+U\|/3=2\cos(\pi/n)/3>1/2$. For a weight $t$ on the first projection the Schur inequality requires that squared norm to be at most $t(1-t)\le1/4$. The integral cut still takes one child.

This family has growing determinant-normalized minimum. Put $g_n=(\det G_n)^{1/n}$ and $\lambda=(3+\sqrt5)/2$. Multiplication by $s=\lambda(1+\zeta/\lambda)(1+\zeta^{-1}/\lambda)$ gives

$$
   g_n/g_{n/2}=\lambda(1+\lambda^{-n})^{2/n},
   \qquad
   \mu_n/g_n=\Theta\!\left(n^{\log_2(3/\lambda)}\right).
$$

The product of the small correction factors converges. The exponent is about $0.1965$.

## Different row metrics outside the coefficient convex hull

At degree $64$ set $\eta=\zeta^2$, use the standard coefficient norm on the lower ring, and take

$$
 D(a)=2\|a\|^2,\qquad W(a)=\|(1-\eta^2)a\|^2,\qquad
 \alpha=2+|1+\zeta|^2\,|1-\eta^2|^2 .
$$

The operator $(1-\eta^2)$ is injective and its image has even coefficient sum modulo two. Every nonzero image therefore has squared length at least two. The unit $1$ attains that bound as well as $\mu(D)=2$. Thus $M=6=2d+w$, and (2) proves that a pure vector attains the exact minimum six.

For this input the normalized cross coefficient in the earlier convex-hull test is

$$
    p=(1+\eta)\frac{2-\eta^2-\eta^{-2}}{6-2(\eta^2+\eta^{-2})}.
$$

The exact rational coefficient norm is $\|\operatorname{coeff}(p)\|_1=2438/2207>1$ in the indicated chart. The replay checks this by arithmetic modulo $\eta^{32}+1$. This illustrates the extra information in two different lower metrics, even with the choices of rows fixed before reading the input. [Exact replay](../code/experiments/integral_child_cuts.py)

## Keeping the gluing of an arbitrary input module

For a general lattice $L$ in a rational field chart, compute the actual lower modules
$$
 A=\{a:\exists b,\ a+\zeta b\in L\},\quad H=\{a+b:a+\zeta b\in L\},\quad
 C=L\cap F^r,\quad N=\{b:(\zeta-1)b\in L\}.
$$
All are obtained by integer linear algebra. Multiplication by $\zeta$ sends $(a,b)$ to $(\eta b,a)$, so both coordinate images equal $A$. The images of $a+b$ and $a+\eta b$ both equal $H$. Each pure axis uses $C$, and both cancellation lines use $N$ up to sign, with the same restricted metric.

It suffices that the right side of (1) is a lower bound on the parent form, verifiable by a positive semidefinite matrix test. Use $d=\mu(A,D)$, $w=\mu(H,W)$, $M=\mu(C,a\mapsto q(a))$, and $M_c=\mu(N,b\mapsto q((\zeta-1)b))$. Then (2) and the two-line test still hold. A winning witness lies in the original lattice. There are again at most four lower calls. If $M_0R^r\subset L\subset D_0^{-1}R^r$ at the root, all four child modules satisfy these same bounds over their own ring. Apply the indicated projections, sums and intersections to the two bounding modules. Their HNF bases therefore have polynomial bit heights throughout. The Gram construction above works on the rational span of $A\oplus\zeta A$. Additional choices of lower bounds must charge their construction and bit heights.

The fixed rows have a concrete limit on the coefficient-norm prime ideal $L=\{f:f(\omega)=0\bmod p\}$, with $\omega$ of order $2n$. Both $A$ and $H$ are the full lower ring. For any prescribed $t=a+b$, choose $b(\omega^2)$ to solve $t(\omega^2)+(\omega-1)b(\omega^2)=0\bmod p$. The assertion for $A$ follows by solving the evaluation equation for $b$ directly. Consequently $d\le D(1)$ and $w\le W(1)$. The PSD lower bound tested on the real span at $(1,0)$ gives $D(1)+2W(1)\le1$, hence $2d+2w\le2$. These rows cannot certify a native minimum greater than two in this chart. The degree-64 prime ideal of minimum four meets this obstruction. [Native prime replay](ARTIFICIAL_SYMMETRY_CUTS.md)

The critical open step is to construct a controlled number of comparisons whose actual child images capture the missing congruence or otherwise preserve a shortest vector. The integer-profile face test can use other observable families for the same purpose. [Integral profile faces](INTEGRAL_PROFILE_FACES.md)
