# Finding short vectors from cyclotomic lattice isometries

Let \(K=\mathbf Q(\zeta_{2n})\) with \(n\ge2\) dyadic and \(R=\mathbf Z[\zeta_{2n}]\). The input consists of a positive integral Gram matrix \(G\) on a ring-rank-\(r\) lattice \(L\), and the integral matrix \(J\) for its isometric scalar action. Write \(H\) for its Hermitian form, linear in the first variable, with \(q(x)=\operatorname{Tr}H(x,x)/n\). The coefficients of \(H(x,y)\) in the power basis are ordinary integral pairings with rotations, so \(H(L,L)\subseteq R\). Rational linear algebra recovers a \(K\)-chart and \(H\) even for a nonfree module.

At fixed \(r\), a test on the isometries alone can certify that every vector of squared norm at most a given \(E\) can be found in bounded-error quantum time
\[
                 2^{O_r((1+E^2)\log^2(2n))}\operatorname{poly}_r(S),       \tag{1}
\]
where \(S\) is the full input bit length. This includes rootless lattices at \(E=4\) and permits \(E\) polylogarithmic in \(S\). In another version the test uses the determinant line. For ring rank two, a single moderately short input-acquired vector can take the place of the isometry test.

## Quadratic readings from conjugate-linear isometries

Compute the group \(\mathcal G=\operatorname{Aut}_R(L,q)\), and the set of all conjugate-linear isometries of \(L\), using Theorem 31.5 on the pairs of presentations \((G,J),(G,J)\) and \((G,J),(G,J^{-1})\), respectively. The second set, when nonempty, is \(\{g\kappa:g\in\mathcal G\}\) for any one of its members \(\kappa\). The costs of performing these calls, enumerating both lists and amplifying the success probability fit (1). In particular, the finite linear group has size \((2nr)^{O(r^3)}\). [Galactic module isometries, Theorem 31.5](research_sources/formal-math/lattices/PaperDefs/P01/PartFive.lean#L340) · [Trace-pairing proof of the size bound](BLIND_SMALL_GLUE_FRAMES.md)

Each conjugate-linear isometry \(s\) supplies an ordinary homogeneous quadratic polynomial over \(K\),
\[
                      Q_s(X)=H(X,sX).
\]
Indeed in a field chart \(H(X,Y)=X^{\mathsf T}M\bar Y\) and \(sX=A\bar X\), so the polynomial has matrix \(M\bar A\). It takes integral values on \(L\). Isometry of the rational quadratic form and conjugate linearity imply \(H(sx,sx)=\overline{H(x,x)}=H(x,x)\), by applying the coefficient pairing to every scalar rotation. Embeddingwise Cauchy–Schwarz therefore gives
\[
 A(Q_s(x))\le q(x),\qquad A(u)=n^{-1}\sum_{\sigma:K\hookrightarrow\mathbf C}|\sigma u|.
\]
For any \(T\ge1\) one can construct a superset of all \(u\in R\) with \(A(u)\le T\) in \(2^{O(T^2\log^2(2n))}\operatorname{poly}(S)\) deterministic bit operations. The Fourier power-basis coefficients lie in a scaled convex hull of \(4n+1\) bounded atoms. Every retained integral prefix is the coordinatewise rounding of the empirical mean of \(O(T^2\log n)\) scaled atoms, by Hoeffding's inequality. Rational convex-feasibility tests give a deterministic prefix enumeration meeting this bound, including prefixes with no completion. [Fourier-list construction and bit precision](FOURIER_SQUARE_RECOVERY.md)

**Test and recovery.** Select a basis of the \(K\)-span of the \(Q_s\) from the original polynomials, preserving their individual budgets. Check that these homogeneous quadratics have no common nonzero zero over \(\bar K\), for example by testing the \(r\) affine charts \(X_i=1\). On success, enumerate their tuples of possible scalar readings at budget \(E\). For each tuple solve \(Q_s(X)=u_s\) over \(K\), then test original \(L\)-membership and \(q(X)\le E\). The equations have finite fibers. Their projective homogenizations have no common point at infinity, whereas every positive-dimensional projective component meets the hyperplane at infinity. Fixed-variable, fixed-degree polynomial elimination, followed by univariate factorization over \(K\), lists the \(K\)-rational points in bit time polynomial in \(S\) and the reading lengths. There are at most \(r(r+1)/2\) readings per tuple, proving (1).

A sufficient condition with particularly simple reconstruction is the existence of one \(\kappa\) and
\[
                     \operatorname{span}_K\mathcal G=M_r(K).               \tag{2}
\]
Dimension \(r^2\) is a direct test. It is equivalent to absolute irreducibility of the action, by Burnside's matrix algebra theorem applied after extending scalars. Use the polynomials \(H(gX,\kappa X)=Q_{g^{-1}\kappa}(X)\). Their matrices \(g^{\mathsf T}M\bar A\) span all matrices since \(M\bar A\) is invertible. Their symmetric parts span every quadratic. Recover all \(X_iX_j\) by one linear solve, take both field square roots of a nonzero diagonal entry, and divide its row by the chosen root. Check the full system and the original input; the all-zero matrix gives \(X=0\). This procedure accounts for both signs and handles vanishing coordinates.

## Determinant readings

There is a second test when (2) holds, even if no conjugate-linear isometry has been acquired. Put \(D=\bigwedge_R^r L\), with the determinant Hermitian metric. It is an integral rank-one \(R\)-lattice, since pairings of decomposable vectors are determinants of integral pairings. Choose at most \(r^2\) group members spanning its matrix algebra. For each size-\(r\) subset form
\[
             W_I(X)=g_{i_1}X\wedge\cdots\wedge g_{i_r}X\in D\quad(X\in L).
\]
In a chart of \(D\) these are homogeneous polynomials of degree \(r\). At every nonzero vector over \(\bar K\), the columns \(g_iX\) span \(\bar K^r\) because all matrices are in the scalar extension of their span. Thus the polynomials have no common nonzero zero. A weaker sufficient test uses actual determinant polynomials whose common projective zero set is empty. As before, their exact readings specify a finite system and recover all its \(K\)-rational points.

If \(D\) admits an explicitly found isometric embedding into \(R\) with its coefficient metric, write \(\operatorname{vol}\) for this embedding. In rank two, Hadamard's inequality gives \(A(\operatorname{vol}(W_I(x)))\le q(x)\). This proves (1) under the determinant test. In particular every **free unimodular binary** input has the requisite isometry \(D\simeq R\). In a free basis the Hermitian determinant is a totally positive real unit, and every such unit in a dyadic real cyclotomic field is the square of a real unit. One proof takes the conjugates of \(1+\zeta+\zeta^{-1}\) whose norm is \(-1\); their sign vectors span since their binary weight is odd in a cyclic two-group. Dirichlet's unit theorem identifies the signature kernel with unit squares. For \(K=\mathbf Q(i)\) the assertion is immediate. Lenstra–Silverberg's prescribed-generator algorithm on the determinant line finds the isometry from the input, without a supplied free basis. In rank two the same orientation defines a conjugate-linear isometry via \(H(y,\kappa x)=\operatorname{vol}(x\wedge y)\), since unimodularity identifies the integral dual with \(L\). [Positive-unit and signature details](ALLOCATION_BRANCH_WIDTH.md) · [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

For any fixed \(r,E\), a free determinant line suffices even with an arbitrary positive integral input metric. The integral correlations of \(x\) with its scalar orbit have sum of absolute values at most \(C_E\), independent of \(n,r\), by the quantitative idempotent theorem on the cyclic group and antisymmetry at the half-turn. In particular every conjugate of \(H(x,x)\) is at most \(C_E\). Hadamard's inequality gives the determinant-line squared length bound
\[
             q_D(W_I(x))\le n^{-1}\sum_\sigma \sigma(H(x,x))^r
                         \le E C_E^{\,r-1}.                              \tag{3}
\]
In a fractional ideal chart \(D=(I,\alpha)\), test whether \(\bar I/I=tR\) with \(t\bar t=1\). This is a prescribed-generator test, successful whenever \(I\) is principal. On success \(t\alpha w^2\) is integral for \(w\in I\) and its mean embedding absolute value is exactly \(q_D(w)\). Apply the Fourier list at the fixed budget (3), take field square roots to recover \(w\), and verify. This lists the necessary readings in \(2^{O_{r,E}(\log^2(2n))}\operatorname{poly}(S)\). The large constant \(C_E\) is needed only in this general determinant variant. [Correlation estimate](CORRELATION_ROUTE.md) · [Determinant-line square reconstruction](FOURIER_SQUARE_RECOVERY.md)

The determinant ideal matters on nonfree inputs. For any integral rank-one module \(I\), its orthogonal sum \(I^r\) carries signed permutation isometries spanning \(M_r(K)\), yet its minimum is exactly that of \(I\). Thus discarding both the determinant-line condition and the conjugate-linear test in the fixed-cap theorem would solve unrestricted rank-one fixed-cap SVP as well.

## One known vector in ring rank two

Assume the integral isometric embedding \(\operatorname{vol}:D\hookrightarrow R\) is known and \(0\ne y\in L\) has squared length \(T\). For each \(x\) through cap \(E\), the scalar readings
\[
                 t=H(x,y),\qquad d=\operatorname{vol}(x\wedge y)
\]
are integral, with \(A(t),A(d)\le\sqrt{ET}\) by embeddingwise Cauchy–Schwarz and Hadamard followed by Cauchy–Schwarz over embeddings. The maps are \(K\)-linear in \(x\). Their kernels are \(y^\perp\) and \(Ky\), which intersect in zero. Enumerate the two Fourier lists, invert the resulting linear system, and verify. The deterministic cost is \(2^{O((1+ET)\log^2(2n))}\operatorname{poly}(S)\). An input basis column or a separately acquired vector with polylogarithmic \(T\) therefore suffices at every fixed cap, even when the isometry test fails. The algorithm does not establish that an arbitrary Gram presentation produces a vector at that scale.

The separate class count gives exponentially many binary even unimodular positive isometry classes of squared minimum four, even with a full frame of vectors of length two. It distinguishes these measurement conditions from matching the input to a fixed list of positive templates. [Class count](FOUR_FRAME_GRAPH_CLASSES.md)

## Exact finite checks

The standard-Python replay uses a sheared Gaussian \(A_2\) lattice at twice its ordinary Gram. Its determinant line has Gram 12. It builds six scalar-linear isometries from the two simple reflections, combines these with Gaussian conjugation, then runs both measurement reconstructions independently. Through squared length eight it tests 117,649 tuples of quadratic values and 9,261 tuples of determinant values. Both return the same 12 vectors of squared length four and 36 of squared length eight as a direct enumeration in the original basis. A separate Gaussian example with Gram \(4I\) uses a nonminimum vector of squared length eight and 169 pairs of linear readings to recover all 32 vectors through that length. The computations use explicit isometries, ordinary Gaussian disks for the scalar lists, and exact integer arithmetic. The published quantum isometry algorithm and the general-conductor Fourier-list construction enter the proof. [Run the exact replay](../code/experiments/symmetry_shell_measurements.py)
