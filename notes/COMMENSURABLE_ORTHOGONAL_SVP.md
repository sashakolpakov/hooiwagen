# Exact lattice search using a finite-index change of lattice

Let \(L\) be a Euclidean lattice of dimension \(D\) with positive Gram \(G\). Put \(\mu=\lambda_1(L)^2\), \(g_L=(\det G)^{1/D}\) and \(\rho=\mu/g_L\). For a lattice \(E\) commensurable with \(L\), put \(N=L\cap E\), \(a=[L:N]\), \(b=[E:N]\) and \(H=\max(a,b)\).

## A lower bound valid in every coordinate system

**Theorem.** If \(E\) is an orthogonal direct sum of lattices of dimensions at most \(m\), then
\[
                  \rho\ \le\ \max(4m,\,8\log_2 H).
\]
More precisely, order its components by increasing squared determinant scale \(g_i=\operatorname{covol}(E_i)^{2/\dim E_i}\). At the dimension \(d\) of every nonempty prefix one has
\[
       \left(\frac{\rho}{\gamma_d}\right)^{d/2}
                \le a^{d/D} b^{1-d/D}.                       \tag{1}
\]
Here \(\gamma_d\) is the Hermite constant in dimension \(d\). One may use the elementary bound \(\gamma_d\le d\).

**Proof.** For a prefix \(S=\bigoplus_{i\le j}E_i\), the logarithm of its determinant scale is a dimension-weighted average of the smallest \(\log g_i\). Thus \(g_S\le g_E\). The injection \(S/(S\cap L)\hookrightarrow E/N\) gives \([S:S\cap L]\le b\). The shortest nonzero word in \(S\cap L\) has squared length at least \(\mu\). Applying the Hermite bound in that sublattice gives
\[
   \mu\le\gamma_d\,b^{2/d}g_S\le\gamma_d\,b^{2/d}g_E,\qquad
   g_E=(a/b)^{2/D}g_L .
\]
This proves (1). The bound \(\gamma_d\le d\) follows by applying Minkowski's theorem to a cube in orthonormal coordinates. If \(m\le\rho/4\), the first prefix of dimension at least \(\rho/4\) has dimension \(d\le\rho/2\). It exists since \(\rho\le D\). Its left side in (1) is at least \(2^{d/2}\ge2^{\rho/8}\), and the right side is at most \(H\).

The inequality also handles a positive comparison form \(q'\) with \(u q'\le q\le v q'\). The Gram determinant in \(q\) is at least \(u^D\) times that in \(q'\), and the minimum in \(q\) is at most \(v\) times the one in \(q'\). Thus if \(E\) splits in \(q'\), then
\[
          \rho_q(L)\le(v/u)\max(4m,8\log_2 H).
\]
For the canonical unimodular dyadic ideals with \(\mu\ge c n\), any bounded-distortion comparison with factors of dimension \(o(n)\) requires \(H\ge 2^{\Omega(n)}\). This holds for arbitrary ordinary factors, including ones that the scalar action does not preserve. It covers both indices in the change of lattice. [Existence of the canonical instances](IDEAL_CLASS_MINIMUM.md)

For rank-one inputs there is a stronger arithmetic obstruction if \(E\) is scalar-stable and the metric is scalar-invariant. Its indecomposable orthogonal summands form one orbit under \(\zeta\), since the rational span of each orbit is a nonzero \(K\)-space. If there are \(s>1\) summands then \(s\mid n\), since \(\zeta^n=-1\) fixes each. One summand is stable under \(\zeta^s\), spans a line over \(F=\mathbb Q(\zeta^s)\), and its translates give \(E=wA O_K\) for a fractional \(O_F\)-ideal \(A\). Thus \([E]\) is fixed by the standard involution \(\sigma(\zeta)=-\zeta\). This remains true for \(F=\mathbb Q\). The assertion uses uniqueness of the indecomposable orthogonal summands in a positive definite lattice. [Orthogonal decomposition](BLIND_SMALL_GLUE_FRAMES.md)

In fractional ideal coordinates for \(I=L\), put \(\mathfrak a=N I^{-1}\), \(\mathfrak b=N E^{-1}\). Their norms are \(a,b\), and
\[
     (1-\sigma)[I]=(1-\sigma)([\mathfrak b]-[\mathfrak a]).
\]
The number of ordered pairs of integral ideals with norm product at most \(X\le n^{n/2}\) is at most \(X^s\zeta_K(s)^2\le X e^{O(n)}\) with \(s=1+1/\log n\), by the dyadic Euler product bound. In the canonical unimodular subgroup, \((1-\sigma)\) has image of order \(n^{n/8}e^{O(n)}\), and each element of the image has the same number of preimages. Consequently outside a fraction \(e^{-\Omega(n)}\) of these classes, **every** scalar-stable comparison lattice with at least two orthogonal summands has \(ab\ge n^{n/8}e^{-O(n)}\). This applies even if only the first nontrivial split is requested. [Class image and ideal count](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

## Balanced recursive splits, including oblique splits

Let a node lattice \(P_v\) have dimension \(D_v\). Choose \(E_v=C_1\oplus C_2\) commensurable with \(P_v\) in its span, with both children of dimension \(D_v/2\). Set \(a_v=[P_v:P_v\cap E_v]\), \(b_v=[E_v:P_v\cap E_v]\), \(H_v=\max(a_v,b_v)\). Give each child the restricted original metric. Let \(\delta_v\) bound the absolute normalized inner product of any nonzero vector in one real child space with any nonzero vector in the other. Put \(R_v=(1-\delta_v^2)^{-1/2}\).

Starting from \(L\), descend to the child with smaller squared determinant scale. At every reached depth \(h\), with \(d=D/2^h\), one has
\[
 \rho\ \le\ \gamma_d
      \prod_{v}R_v\,
      \left(\prod_v a_v^{d/D_v} b_v^{1-d/D_v}\right)^{2/d},        \tag{2}
\]
where both products run over the preceding nodes on this path. Indeed, take orthonormal frames for the two child spans and let \(T\) be their cross Gram. Its singular values are at most \(\delta_v\). The determinant of the joint frame Gram is \(\det(1-T^{\mathsf T}T)\ge(1-\delta_v^2)^{D_v/2}\). Multiplying by the two child Gram determinants gives \(\sqrt{g_{C_1}g_{C_2}}\le R_v g_{E_v}\). The chosen child's scale is at most \(R_v(a_v/b_v)^{2/D_v}g_{P_v}\). Also \([C_i:C_i\cap P_v]\le b_v\), and intersecting further with the root loses a factor at most \([P_v:P_v\cap L]\). Induction bounds the endpoint's index over its intersection with \(L\) by \(\prod_v b_v\). Hermite's bound in that intersection proves (2).

Suppose \(\rho\ge cD\) for fixed \(c>0\). If all \(\delta_v\le\delta<\sqrt3/2\), put \(R=(1-\delta^2)^{-1/2}<2\). Choose a fixed \(h\ge1\) with \((R/2)^h\le c/2\). If the tree has \(h\) full levels, (2) and \(\gamma_d\le d\) imply \(\prod_v H_v\ge 2^{d/2}\). One of these first \(h\) splits has \(H_v\ge 2^{D/(2^{h+1}h)}\). Thus changing the comparison independently in every descendant still forces an exponential index near the root. The candidates and splitting spaces may be unrelated to the scalar action.

For a complete tree with leaf dimension \(m\), \(H_v\le H\), and \(R_v\le R<2\), put \(\alpha=\log_2 R\). At depth \(h\), (2) gives \(\rho\le D^\alpha d^{1-\alpha}H^{2h/d}\). Choosing a reached dimension \(d\) within a factor two of \(m+1+\log(2D)\log(2H)\), or using the root when this exceeds \(D\), gives
\[
    \rho=O\!\left(D^\alpha
            [m+1+\log(2D)\log(2H)]^{1-\alpha}\right).
\]
For \(H=1\) the direct endpoint bound is \(\rho\le D^\alpha m^{1-\alpha}\). In the binary near-isometry theorem the child spans have \(\delta_v\le1/2\). The cross term in their relative two-block Gram has normalized magnitude \(|\beta-\tau\beta|/(\beta+\tau\beta)\le1/2\) at each embedding. Thus \(R=2/\sqrt3\) applies, including small-index changes of lattice. [Binary recognition and metric criterion](RECURSIVE_NEAR_ISOMETRY.md)

## Recognition at fixed ring rank

Suppose \(R=\mathbb Z[\zeta_{2n}]\), \(n\) dyadic, \(L\) has fixed \(R\)-rank \(r\), \(D=rn\), and its isometric scalar action is given. Fix integer budgets \(H,m\ge1\). One can recognize whether some \(R\)-stable \(E\) meets both index bounds and splits in the input metric into ordinary components of dimensions at most \(m\). On success one can return an exact shortest vector of \(L\), or an exact closest vector to any rational target, in bounded-error quantum time
\[
        H^{O_r(1)}\,2^{O(m)}\,D^{O(\log(2D))}\operatorname{poly}(\ell).
\]
Here \(\ell\) includes the input, target and budget bit lengths. In particular \(m,\log H=O(\log^2(2n))\) give the requested quasipolynomial exponent. The module may be nonfree. The two lattices can be incomparable under inclusion, and \(E\) may have a rational Gram.

Enumerate all \(R\)-submodules \(N\subset L\) of index at most \(H\), then all \(R\)-supermodules \(E\supset N\) of index at most \(H\). Keep pairs for which \(N=L\cap E\). This reaches every promised \(E\). Supermodule enumeration is submodule enumeration on the additive dual with its contragredient scalar action, followed by dualizing back. Every projective module \(P\) of rank \(r\) has at most \(O_r(H^{r+1})\) submodules of index at most \(H\), uniformly in \(n\).

To see the count, localize at a prime ideal of norm \(Q\). The completion is a discrete valuation ring and \(P\) is free locally. Triangular bases for a submodule with diagonal valuations \(e_1,\ldots,e_r\) give \(Q^{\sum_i(r-i)e_i}\) choices for the off-diagonal entries, with index \(Q^{\sum_i e_i}\). Multiplying the local series over primes by the Chinese remainder theorem, the sum of index to the power \(-s\) over all submodules is \(\prod_{i=0}^{r-1}\zeta_K(s-i)\), \(K=\mathbb Q(\zeta_{2n})\). At \(s=r+1\) this is at most \(\zeta_K(2)^r=O_r(1)\). The last bound uses the unique dyadic prime and the odd prime ideal norms \(1\bmod 2n\), with at most \(n\) primes for any given norm. The log Euler product at two is bounded by a constant plus \(2n\sum_{j\ge1}(1+2nj)^{-2}\). [Rank-one ideal count](HIDDEN_DIAGONAL_DOMINANCE.md)

To enumerate, lift each residue-field hyperplane of \(P/\mathfrak p P\) at primes \(\mathfrak p\) whose norm fits the remaining index budget. The residue space has dimension \(r\). Every submodule is reached by successive simple quotients. Maintain a table keyed by integer Hermite normal forms and expand each encountered submodule only once. There are polynomially many trials per visited submodule in \(H^r,n,\ell\), including prime generation and finite-field factorization by enumeration over prime fields of size at most \(H\). Integer HNF entries of the coordinate submodules are bounded by their index. These facts and the count above give \(H^{O_r(1)}\operatorname{poly}(\ell)\) for both enumerations together. [Hyperplane enumeration and residue construction](BLIND_SMALL_GLUE_FRAMES.md)

For each candidate compute the finest integral orthogonal decomposition of the rational Gram of \(E\). The quantum orthogonal decomposition theorem takes \(D^{O(\log(2D))}\operatorname{poly}(\ell)\) time. Test that the proposed basis is unimodular, gives mutually orthogonal blocks and has maximum block dimension at most \(m\). The finest decomposition refines every orthogonal splitting, so the test recognizes the promised property when the routine succeeds. Amplify over the bounded number of calls. [Orthogonal decomposition theorem and time bound](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartFive.lean#L298)

## Returning a vector in the original lattice

Write \(E=C_1\perp\cdots\perp C_s\) for an accepted splitting. Smith normal form gives the group \(U=E/N\), of size \(b\), its quotient map \(\pi\), and representatives \(c\) of the \(a\) cosets of \(N\) in \(L\). For each \(c\), solve the nearest-point problem to \(t-c\) in \(N\). Its component targets \(t_i\) are the orthogonal projections of \(t-c\). For each \(u\in\pi(C_i)\), the elements of \(C_i\) with label \(u\) form a computable coset of \(C_i\cap N\). Compute the least squared distance from \(t_i\) to this coset and a realizing vector. Exact CVP in the component costs \(2^{O(m)}\) times a polynomial in the input size. Rational Grams can be used through a rational Euclidean realization, for instance by rational \(LDL^{\mathsf T}\) and expressing a positive rational as a sum of polynomially many rational squares via binary expansion of its numerator times denominator. [Micciancio and Voulgaris](https://eccc.weizmann.ac.il/report/2010/014/)

A dynamic program carries the accumulated label in \(U\), adding one component label and its squared distance at each step. Keep the least cost and a predecessor at each label. A terminal label zero enforces membership in \(N\). Backtracking gives \(z\in N\), so the returned point for that coset is \(c+z\in L\). Taking the best of the \(a\) choices solves CVP. For SVP set \(t=0\). In the coset \(c=0\), add a flag recording whether any component vector is nonzero. In a component with label zero where a nonzero vector is required, the target is zero and exact SVP on \(C_i\cap N\) gives its least cost. Every other coset already excludes the origin. This computes a witness in \(O(as(b\,2^{O(m)}+b^2))\) local work up to polynomial bit factors, including all label combinations.

The index obstruction concerns methods whose running time explicitly enumerates these groups or comparison lattices. It leaves open searches that exploit an implicitly represented quotient of exponential order or avoid an orthogonal comparison altogether.

## Exact checks

In degree four take \(E=R=\mathbb Z[\zeta_8]\), \(L=uR\) for \(u=(2-\zeta_8)/(2-\bar\zeta_8)\), and the coefficient norm. Their intersection is \((2-\zeta_8)R\) and both indices are 17. The quotient computation gives minimum one and eight shortest vectors, all outside \(E\). The intersection has minimum five. For target \((5/3,-7/4,11/6,1/2)\) it gives the unique closest point \((35,-32,38,8)/17\) at squared distance \(817/2448\). Independent rounding in the orthonormal \(uR\) basis verifies the answer. A separate count tests the rank-two Euler factors by enumerating all ordinary HNFs of index at most ten in \(\mathbb Z[i]^2\) and retaining those stable under multiplication by \(i\). [Exact replay](../code/experiments/commensurable_orthogonal_svp.py)
