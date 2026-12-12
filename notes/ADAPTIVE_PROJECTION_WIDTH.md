# Adaptive projections before solving an integral fiber

Let $L$ be a Euclidean lattice of dimension $n$, let $g=\operatorname{covol}(L)^{2/n}$, and suppose every nonzero sublattice $C$ has $\operatorname{covol}(C)^{2/\operatorname{rank}C}\ge g$. Rank-one native ideals with invariant metric have this semistability property. At each node fix exact values of rational linear readings. Retain every distinct next tuple for which the cumulative fiber is inhabited in $L$ and its real minimum squared norm is at most $B$. These tests allow different integral and real lifts. The next rows can depend on the input and every preceding target. Width counts explicitly visited tuples.

## Many small adaptive cuts

Suppose $B\ge\alpha n g$, put $k=\lfloor\alpha n/64\rfloor$, and suppose $1\le k\le n$. If every surviving path reaches cumulative codimension at least $k$ with each rank increment at most $k$ up to that first crossing, the tree visits **at least $2^k$ nodes**.

Truncate all paths at the crossing and suppose the tree has fewer than $2^k$ nodes. Each internal node supplies one projector onto its cumulative row space including its proposed next readings. There are $H<2^k$ such projectors, all of rank at most $2k$. Their collection is fixed for the counting argument even though different histories choose different spaces.

For every residue class $u+2L$ there is an actual $x$ in that class satisfying
$$
\max_i\|\Pi_i x\|^2\le (32e/\pi)g[\log H+k\log 2]<B.
$$
Project $(2\sqrt g)^{-1}2L$ onto the span of all images. Its dual is weakly stable, since the covolume-one normalization of $L$ is semistable, the primitive orthogonal complement identity gives the same property for its dual, and restriction preserves the dual lower bounds. Use the convex body with gauge $\max_i\|\Pi_i v\|$ in this span. The covering theorem bounds the radius by $\sqrt{2e/\pi}$ times the Gaussian mean of the gauge. Its squared mean is at most $4\log(H2^k)$ by the exponential moment of each projected standard Gaussian. Scaling back gives the inequality, since $64e\log2/\pi<64$. [Letwin, Reis and Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v1#S1.SS1) · [Simultaneous projection estimate](JOINT_PROJECTION_BOUND.md)

Follow the readings of $x$. Its integrality and the simultaneous bound put every next tuple in the tree. Every class modulo $2L$ therefore reaches a leaf. An affine fiber of codimension $r$ covers $2^{n-r}$ classes since its integral kernel is primitive. Covering the $2^n$ classes requires at least $2^k$ leaves. The counting witnesses may have large total energy.

## Short towers with larger rank drops

At $B\ge .053ng$, follow zero readings for $a$ steps down to residual rank $t$, dropping at most $n/2$ ranks per step. The path determines kernels $C_0=L\supset C_1\supset\cdots\supset C_a$. Let $Q_i$ be the projection of $C_{i-1}$ away from $C_i$ inside its span, $d_i=\operatorname{rank}Q_i>0$, and $N_i=\#\{y\in Q_i:\|y\|^2\le B\}$. For all sufficiently large $n$ at least one node on the path has
$$
N_i\ge1.02^{(n-t)/(2a)}.
$$
A polylogarithmic number of steps reaching polylogarithmic residual rank therefore requires superquasipolynomial width.

For $d_i\le n/32$, average a translated cube of side $\sqrt{B/d_i}$ over a fundamental domain of $Q_i$. Subtract one of its lattice points in a translate meeting the average. The differences have squared length at most $B$, so $N_i\operatorname{covol}(Q_i)\ge(B/d_i)^{d_i/2}\ge(1.696g)^{d_i/2}$. For $n/32<d_i\le n/2$, the dimension-uniform estimate (2) in the [attained projection bound](ATTAINED_PROJECTION_WIDTH.md) gives $N_i\operatorname{covol}(Q_i)\ge(1.02g)^{d_i/2}$. The limiting constant at $d_i=n/2$ exceeds $1.034$. Multiply the inequalities and use
$$
\prod_i\operatorname{covol}(Q_i)=\operatorname{covol}(L)/\operatorname{covol}(C_a)\le g^{(n-t)/2},
$$
with covolume one for the zero lattice. The full cap is available at every centered node.

## A threshold strictly below the first shell

For almost all split primes $2^{2n}\le p<2^{2n+1}$ in the [native prime family](ATTAINED_PROJECTION_WIDTH.md), every primitive root gives $\mu>.86n$ and $g=p^{2/n}\le16\cdot2^{2/n}$. For large $n$, $B=\lfloor.85n\rfloor$ satisfies $B\ge .053ng$ and $B<\mu$. Thus each search regime above can require superquasipolynomial work even to certify an empty positive ball. The same bounds apply at the minimum if all the specified tuples are visited. An algorithm that prices several targets together, solves an integral fiber early, or discards zero by a separate homogeneous price can bypass the corresponding hypothesis.
