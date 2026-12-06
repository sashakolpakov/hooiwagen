# A scalar descent test without enumerating boundary cosets

At a quadratic conductor edge, two nonzero residuals give a lower bound on the energy of every vector outside two explicit lower-field lines or subspaces. The test applies to arbitrary ring rank, ideal class and invariant metric. All minima below denote **squared** lengths.

Put $F=\mathbb Q(\eta)$, $K=F(\zeta)$, $\eta=\zeta^2$, and $S=\mathbb Z[\eta]$. Use any rational $K$-basis to write $x=a+\zeta b$ with $a,b\in F^r$. Multiplication by $\zeta$ sends $(a,b)$ to $(\eta b,a)$ and preserves the original energy $q$. The projections of $L$ onto either component are the same $S$-lattice $P$. Both component kernels identify with $C=\{a:(a,0)\in L\}$. On $P/C$ the lattice is the graph of an $S$-linear bijection $\theta$, with $[a]=\theta[b]$ and $\theta^2=\eta$. Indeed, fixing $b$ determines $a$ modulo $C$, and scalar rotation gives the square relation.

**Compute a lift.** The full $S$-lattice $P$ is torsion-free over a Dedekind domain, hence projective. Thus $P\to P/C\xrightarrow{\theta}P/C$ lifts through $P\to P/C$ to an $S$-linear $U:P\to P$. One lift costs polynomial bit time. In an integer basis of $P$, lift the images of the basis residues using preimages from $L$. If this integer lift is $U_0$ and $D$ is a basis matrix for $C$ in $P$, solve for an integer matrix $Z$ such that $U=U_0+DZ$ commutes with multiplication by $\eta$. These are linear Diophantine equations. Projectivity proves consistency and HNF supplies a polynomial-bit solution. The quality of this particular lift enters the energy test.

**Test the metric.** With $Q_C(y)=q(y,0)$, compute or certify a rational $\rho$ such that

$$Q_C(a-Ub)+Q_C(\eta b-Ua)\le\rho q(a,b). \tag{1}$$

For a proposed $\rho$, (1) is a rational positive-semidefinite matrix comparison. The two residuals belong to $C$ because $(a,b)$ and $(\eta b,a)$ both belong to $L$. The graph $\Gamma_U=\{(Ub,b):b\in P\}$ is contained in $L$. It and $C$ are actual rank-$r$ child lattices with the restricted original metrics.

For any $x\ne0$, either $x$ or $\zeta x$ belongs to $\Gamma_U$ when a residual vanishes. When both are nonzero, $2\mu(C)\le\rho q(x)$. It follows that

$$\min\{\mu(\Gamma_U),2\mu(C)/\rho\}\le\mu(L)\le M=\min\{\mu(C),\mu(\Gamma_U)\}. \tag{2}$$

Therefore **$2\mu(C)\ge\rho M$ certifies $\mu(L)=M$**, including equality at the boundary. Every child witness is an original vector. A certified lower bound $\ell\le\mu(C)$ and an actual graph witness of energy $V$ with $2\ell\ge\rho V$ suffice to reduce the entire minimum to the graph alone. For decision at threshold $B$, the strict comparison $2\ell>\rho B$ excludes every feasible point outside the graph and its rotation.

Several lifts $U_j$ can be used together. If a probability-weighted sum of the left sides of (1) is bounded by $\rho q$, set $M=\min(\mu(C),\min_j\mu(\Gamma_{U_j}))$. Outside the union of all tested graphs and their rotations, every residual pair contributes at least $2\mu(C)$. The same test $2\mu(C)\ge\rho M$ is sufficient. All matrices and nonnegative rational weights can be replayed exactly.

**A rank-one version for arbitrary rational slopes.** An integral endomorphism of a rank-one $P$ is multiplication by an element of $S$. A rational direction need not have such a slope in either orientation. Given any nonzero $y=c+\zeta d\in L$ at rank one, compute the $S$-ideal

$$D_y=\{da-cb:(a,b)\in L\}\subset F$$

and the saturated child $C_y=L\cap yF$. The image ideal is full in $F$, since $L$ spans $K$ over $\mathbb Q$. Rotation shows that the second residual $\eta db-ca$ has the same image. Vanishing of either residual places $x$ or $\zeta x$ in $C_y$, including when $c$ or $d$ is zero. Thus for any positive rational child form $Q$ on $D_y$ and any certified bound $Q(da-cb)+Q(\eta db-ca)\le\rho q(x)$,

$$2\mu(D_y,Q)\ge\rho\,\mu(C_y)\quad\Longrightarrow\quad\mu(L)=\mu(C_y).$$

There is an intrinsic choice with $\rho=2$. For $q(x)=\operatorname{Tr}_K(\alpha x\bar x)/n$, put $A_y=(\alpha y\bar y+\sigma(\alpha y\bar y))/2$, $\gamma=\alpha\sigma(\alpha)/A_y\in F$ and $Q(t)=\operatorname{Tr}_F(\gamma t\bar t)/(n/2)$. The two residuals, up to their order, are the coefficients of $-\sigma(y)x$. Their total $Q$-energy is $\operatorname{Tr}_K(\gamma|\sigma(y)|^2 x\bar x)/n$. At each embedding, $A_y\ge\sigma(\alpha)|\sigma(y)|^2/2$. This proves the bound. Clear a common positive denominator in a rational child Gram to compute its minimum with the integral solver, then divide by the same factor. This criterion accepts a computable direction even when neither coefficient divides the other. Selecting a direction for which the two child minima compare favorably remains a separate arithmetic problem.

**Total cost on a certified hierarchy.** A single lift with $\rho\le2$ reduces exact SVP to both children with no minimum-dependent test. If this succeeds at every node using polynomial-time selected lifts, the resulting binary tree has $O(n)$ nodes. To control input height, observe that $x\mapsto(a-Ub,0)$ and $x\mapsto(Ub,b)$ are surjections from $L$ onto $C$ and $\Gamma_U$. Their operator norms in the physical metric are at most $\sqrt2$ and $1+\sqrt2$, respectively. Projecting generators through the path therefore gives spanning generators of norms at most $(1+\sqrt2)^{\log_2 n}$ times their original bound. A full lattice generated by vectors of norm at most $R_0$ has an integral basis of norm at most $dR_0$ in dimension $d$: take $d$ independent generators as rational coordinates and reduce an HNF basis of the resulting superlattice of $\mathbb Z^d$ in those coordinates. Its diagonal and reduced off-diagonal coefficients have absolute value at most one. Refreshing even with an additional factor $d$ per level adds $O(\log^2(rn))$ bits to the log norm bound. Child Grams are integral, so their positive integer determinants and the entry bounds control their inverse smallest eigenvalues. Action matrices and all lift-back coordinates thus have polynomial bit length. At fixed ring rank the terminal integer problem is fixed dimensional.

**Interaction with large tables.** In the native coefficient chart of $L=(a+\zeta)R$ for integers $a\ge3$, take $U=a$. Then $P=S$, $C=(a^2-\eta)S$, and the residual pair is the coefficient decomposition of $(\zeta-a)x$, up to the ordering of components. Thus $\rho=(a+1)^2$ suffices and the graph has metric $(a^2+1)\|b\|^2$. Its minimum is $a^2+1$. For $m=[F:\mathbb Q]$, arithmetic-geometric mean in $C$ gives $\mu(C)\ge(a^n+1)^{2/m}>a^4$. Since $2a^4\ge(a+1)^2(a^2+1)$ for $a\ge3$, (2) proves exactness at this edge. This directly bypasses the family on which both polarization slack and the explicit active table are large. The open quantitative problem is to find a good lift, a small family of lifts, or an efficient minimization of the surviving nonzero residuals on arbitrary inputs. Projectivity supplies the algebraic lift; it gives no bound of the required strength on (1).

## Keeping the nonzero residuals on a failed edge

There is an unconditional single-child reduction at every threshold $B\ge1$. Suppose the current ring rank is $k$. Use (1) and apply the exact canonical-filtration cutoff to $C$ with its restricted metric and squared threshold $\rho B/2$. Denote the resulting saturated $S$-submodule by $V$ and its $S$-rank by $s$. It contains every residual with squared energy at most $\rho B/2$. This computation uses rational determinant comparisons and the released filtration algorithm. [Canonical cutoff and short-vector containment](TOTAL_COOLING_BOUND.md)

Form the actual submodule

$$ L' = \{(a,b)\in L:a-Ub\in V\}=(V,0)\oplus\Gamma_U. $$

The sum here is algebraic. Restrict the **original** metric, retaining all cross terms. If $q(x)\le B$, at least one of the two residuals in (1) has energy at most $\rho B/2$. Thus $x$ or $\zeta x$ belongs to $L'$ with exactly the original energy. Conversely $L'\subseteq L$. The nonzero threshold decision and witness search therefore pass to a single child with

$$ (n,k)\longmapsto(n/2,k+s),\qquad 0\le s\le k. $$

This includes the case where infinitely many residuals lie in a retained rational subspace. There is no loop over their values. One computable choice of $\rho$ is the trace of the residual-pair Gram matrix multiplied by the inverse original Gram matrix; tighter rational PSD certificates may retain fewer ranks.

After this reduction apply the same canonical cutoff to $L'$ at the original $B$, and LLL-reduce the retained child. Its Gram determinant in integer dimension $d$ is at most $B^d$, by multiplying the squared slope bounds of the retained factors. A zero child gives NO immediately. Otherwise the determinant and the LLL bounds in the [conductor proof](CONDUCTOR_FOLD.md) give polynomial-bit physical squared lengths, in the sense that their logarithms are polynomial in the original input length. Each retained basis vector is integral in the original coordinates; its norm bound and the original $G^{-1}$ bound its coordinate bit length there. The same argument bounds child action matrices. One-edge HNF and filtration outputs can therefore be processed locally, and their potentially larger presentations do not accumulate across the tower.

For an exact decision let $k_{\max}$ include all pre-cut ranks encountered, in particular $k+s$. There are $O(\log n)$ filtration stages. For degree at most $n$ and rank at most $k_{\max}$ the released filtration cost has the bound

$$\exp\!\left(O\!\left((k_{\max}^2\log(2n)+k_{\max}^4)^2\right)\right)\operatorname{poly}(S_{\rm in}).$$

This follows from $\log m_*=O(k_{\max}^2\log(2n)+k_{\max}^4)$ in Corollary 9.9. Polynomial work on an intermediate output of this size stays within the same bound with changed constants. Stop at degree one or two and use bounded integer quadratic feasibility, recovering a nonzero witness by the union of the signed coordinate cases. Leaf dimension is at most $2k_{\max}$. For ordinary exact SVP, binary search integer thresholds up to a known basis energy and include the maximum rank over those calls. The number of calls and logarithmic error amplification are polynomial in the original bit length. [Released theorem and notation](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390) · [Bounded integer optimization](https://arxiv.org/abs/1006.4661)

This proves a quasipolynomial total bound when $k_{\max}=\operatorname{polylog}(S_{\rm in})$, independently of the quotient indices and the number of attainable boundary cosets. The initial rank is fixed.

**Why a choice of lifts alone cannot control this rank.** Suppose the underlying Euclidean lattice $L$ is semistable, and write $g=\operatorname{covol}(L)^{2/\dim L}$. For every saturated proper $L_0\subset L$, determinant multiplicativity and semistability give $\operatorname{nd}(L/L_0)\le\sqrt g$ in the orthogonal quotient metric. The map $R_1:(a,b)\mapsto a-Ub$ is onto $C$ and has operator norm at most $\sqrt\rho$ by (1). For any saturated $C_0\subsetneq C$, it induces a lattice bijection $L/R_1^{-1}(C_0)\to C/C_0$ of operator norm at most $\sqrt\rho$. Taking covolumes in the quotient dimension gives

$$ \operatorname{nd}(C/C_0)\le\sqrt\rho\,\operatorname{nd}(L/R_1^{-1}(C_0))\le\sqrt{\rho g}. $$

The last, largest canonical slope of $C$ is such a quotient's normalized determinant. For $B\ge2g$, the cutoff at $\sqrt{\rho B/2}$ therefore retains **all of $C$**, for every lift $U$. The child is the same Euclidean lattice $L$ with the field degree halved. Its cutoff at $\sqrt B$ also retains everything, so the rank doubles at every level if only this fallback is used. Rank-one cyclotomic inputs are semistable as Euclidean lattices, since their canonical filtration is invariant under the irreducible scalar action. These include families with $\mu(L)/g$ growing linearly in the dimension. [Dense rank-one family](ODD_DUAL_TRANSFERENCE_BOUNDARY.md)

The comparison (2) still uses the **actual** shortest length in the residual lattice and can succeed when determinant cutoffs retain every dimension. The critical question for this route is how to optimize or exclude short nonzero residuals when that comparison fails. A uniform quasipolynomial algorithm will need information beyond these quotient determinants in the semistable regime.
