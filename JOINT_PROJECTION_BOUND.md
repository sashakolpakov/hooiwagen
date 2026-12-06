# The dimension needed to reject a split-prime residue

Consider a power of two $n=2m$, a prime $2^{n/4}\le p<2^{n/4+1}$, and $\omega$ of order $2n$ modulo $p$. Split the coefficients as $a(X^2)+Xb(X^2)$, put $\theta=\omega^2$, and fix the residue $s=a(\theta)$. A completion must satisfy $b(\theta)=-s/\omega$. Each of the $p$ possible labels thus specifies one full coset $x_s+D$, where

$$
C=\{z\in\mathbb Z^m:z(\theta)=0\bmod p\},\qquad D=C\oplus C.
$$

For every rational $k$-dimensional subspace $Y$ in the joint coefficient space, there exists an actual integer point $x\in x_s+D$ satisfying

$$
             \|\Pi_Y x\|^2\le (2e/\pi) k\,p^{2/m}.
             \tag{1}
$$

This holds separately for every $s$ and every choice of $Y$, including choices made after reading $s$. It bounds the energy visible to the projection. The full energy of the point can be much larger.

## Proof

The signed shift with characteristic polynomial $X^m+1$ is an isometry of $C$ and its dual. Irreducibility implies Euclidean semistability. Since $C$ has covolume $p$, every rank-$j$ sublattice of $C^*$ has covolume at least $p^{-j/m}$. Thus every sublattice of $p^{1/m}C^*$ has covolume at least one. The same holds for the orthogonal direct sum of two copies. Indeed, project a subgroup onto the second factor. The kernel and image are sublattices of the two factors, and the covolume of the subgroup is at least the product of their covolumes, by orthogonal projection on the complement of the kernel. [Rank-one semistability](HN_LINE_EXPOSURE.md)

The lattice $\Lambda=p^{-1/m}\Pi_Y D$ in $Y$ has dual $p^{1/m}(D^*\cap Y)$. Its dual therefore satisfies the preceding sublattice bound. The covering-radius theorem of Letwin, Reis and Rothvoss gives $\operatorname{covrad}(\Lambda)\le\sqrt{2e/\pi}\,\mathbb E\|G_k\|\le\sqrt{2ek/\pi}$, where $G_k$ is standard Gaussian. Apply this to the translate of $\Lambda$ by $p^{-1/m}\Pi_Y x_s$ and rescale. Every point of the projected coset has a lift in the specified integer coset. The same proof gives (1) for one copy of $C$. [Letwin–Reis–Rothvoss, Theorem 1.2](https://arxiv.org/html/2610.29238v1#S1.SS1)

## Consequences for the search

There are native prime inputs with $\mu>n/64$, where $\mu$ is the squared length of a shortest nonzero vector. Put $B=\lfloor n/64\rfloor$. Since $p^{2/m}<2^{1+4/n}$, the exact projected integer minimum for **every** label is below $B$ whenever $k=o(n)$ and $n$ is large. Testing several projections separately still accepts every label. Requiring one common lift across projections has the same limitation if the combined span has dimension $o(n)$ and the test uses the energy of the orthogonal projection onto that span. Subsequent exact conditions on the full lift can change the lattice in (1). [Dense prime family](RAMIFIED_BLOCK_TRANSFER.md)

There is a stronger simultaneous statement. Choose $H\ge1$ rational positive semidefinite matrices $0\preceq A_j\preceq I$ with $\operatorname{tr}A_j\le k$. These can include orthogonal projections of rank at most $k$. For each label $s$, one and the same integer lift $x\in x_s+D$ satisfies

$$
       \max_{1\le j\le H} x^{\mathsf T}A_jx
       \ \le\ (8e/\pi)p^{2/m}\bigl(\log H+(k/2)\log 2\bigr).
       \tag{2}
$$

Here logs are natural. Let $Y$ be the span of all the matrix images. If $Y=0$ the claim is immediate. In $Y$ use the convex body $K=\{v:\max_j v^{\mathsf T}A_j v\le1\}$. Its interior contains zero and it is bounded because the forms have no common kernel on $Y$. Apply the same covering-radius theorem to $p^{-1/m}\Pi_Y D$ with this body. For a standard Gaussian $G$ on $Y$ one has

$$
\mathbb E e^{G^{\mathsf T}A_jG/4}
=\det(I-A_j/2)^{-1/2}\le 2^{k/2}.
$$

The eigenvalue estimate uses $-\log(1-\lambda/2)\le\lambda\log 2$ on $[0,1]$. Bounding the exponential of the maximum by the sum of the exponentials and applying Jensen gives $(\mathbb E\|G\|_K)^2\le 4\log(H2^{k/2})$. A lift of the resulting projected point satisfies (2), even when $Y$ is the whole coefficient space.

Consequently $H=\exp(o(n))$ tests of this kind with $k=o(n)$, each compared to the full threshold $B$, all pass on a common lift of every nonzero residue. The list of forms may depend on the input and residue. This conclusion concerns centered energy tests at that threshold. Splitting an energy budget between tests, imposing exact restrictions before the tests, or separating candidates with translated halfspaces requires a different argument.

There is also an exponential width bound for the character-filtered dynamic program in even-coordinates-first order. Take all binary words of weight $r=\lfloor n/512\rfloor$ in the even half. Throughout each word's prefix, all odd coordinates remain available. Set the remaining even coordinates to zero. Over the odd coordinates take the row span of that stage's rational character lifts, and apply the one-copy form of (1) to the odd residue required to finish the prefix. Project the resulting odd integer vector onto that span. This real suffix has exactly the same lifted character values and squared energy at most $(2e/\pi)k p^{2/m}$. The required residue also belongs to the exact suffix subgroup. For $k=o(n)$, every prefix therefore passes at $B$, even accounting for the at most $r$ units of energy it has already spent.

At the midpoint these $\binom{m}{r}$ words have distinct syndromes. Two words sharing a syndrome would give a nonzero kernel vector of energy at most $2r<\mu$. Thus the width in this order is $2^{\Omega(n)}$ already below the optimum and remains so at the optimum. This establishes a limit for these projected energy tests. The next section treats adaptive coordinate orders and adaptive choices of centered tests. [Filtered-width algorithm](JOINT_SYNDROME_SEARCH.md)

## Adaptive coordinate orders and prefix-dependent tests

Take a split-prime input of degree $n\ge8$ from the family with $\mu(P)>n/64$ and put $B=\lfloor n/64\rfloor$. A search may pick its next unused coefficient after seeing the ordered values already assigned. At each such history it may select $\exp(o(n))$ centered quadratic suffix tests, with their number bounded uniformly over histories. Each matrix obeys $0\preceq A\preceq I$ and $\operatorname{tr}A=o(n)$ uniformly. A prefix passes if it has an integer completion satisfying the congruence and each of these tests through the full remaining energy budget. The tests may require the same lift. This is stronger than testing separate real projections or separate integer minima.

**Every such exhaustive prefix search has exponential width.** At depth $j=\lfloor n/65536\rfloor$ there are $\exp(\Omega(n))$ distinct prefix syndromes passing every test on their respective paths. Keeping the cheapest prefix at each syndrome also leaves exponential width. The assertion holds for every deterministic rule for selecting coordinates and tests from the instance and prefix. Independent random choices of the rule may be fixed first. The test responses and descriptions at a history must be functions of available data; an oracle observing the unseen completion would be a different model.

### A distribution on actual lattice points

Write $g=p^{-1/n}$, the least normalized determinant of $P^*$ by rank-one semistability. The dual of $gP$ is weakly stable, meaning that every sublattice has covolume at least one. The rounding theorem of Letwin, Reis and Rothvoss, using the exponential-moment estimate in the proof of their Theorem 4.2, implies the following. For every center $t$ there is a random $X\in P$ with
$$
 \mathbb E[e^{\langle u,X-t\rangle}\mid t]
       \le e^{\nu\|u\|^2/2},\qquad
 \nu=2e/(\pi g^2)<3 .
$$
Apply their theorem at $gt$ and divide the rounded point by $g$. The numeric bound uses $p<2^{1+n/4}$. This distribution serves as a counting argument. The search needs no sampling procedure. [Letwin–Reis–Rothvoss, Theorems 1.6 and 4.2](https://arxiv.org/html/2610.29238v1#S4.SS3)

Choose the coordinates of $t$ independently and uniformly from $\{-1,1\}$. Since $\cosh u\le e^{u^2/2}$, the resulting $X$ satisfies the same moment bound centered at zero with parameter $V=1+\nu<4$. Two consequences will be used.

* For any specified $h$ coordinates $J$ and values $a\in\mathbb Z^h$, $\Pr[X_J=a]\le\rho^h$, with $\rho=(1+e^{-1/6})/2<1$. Conditional on $t$, Chernoff's bound in the direction $a-t_J$ gives a probability at most $\exp[-\|a-t_J\|^2/(2\nu)]$. In each coordinate at least one sign of $t$ is at distance at least one from $a$. Averaging the independent signs proves the bound.
* For any $0\preceq A\preceq I$ one has
$$
 \Pr[X^{\mathsf T}AX>u]\le 2^{\operatorname{tr}(A)/2}e^{-u/(4V)} .
$$
Indeed an auxiliary standard Gaussian $G$ writes $\exp(X^{\mathsf T}AX/(4V))$ as the Gaussian expectation of $\exp(\langle A^{1/2}G,X\rangle/\sqrt{2V})$. The moment bound on $X$ gives $\det(I-A/2)^{-1/2}\le2^{\operatorname{tr}(A)/2}$. Markov's inequality proves the claim.

### Counting the surviving histories

A sequence of $i$ observed integer values determines its queried coordinates by simulating the rule. Through depth $j$ there are at most $(j+1)70^j$ value histories of squared energy at most $256j$. To see this, extend a history of fixed length by zeros to dimension $j$. Exponentially weighting the integer ball bounds its size by $[e^{1/2}(1+\sqrt{512\pi})]^j<70^j$.

For each of these histories of length less than $j$, include the projection onto its queried coordinates together with its next one. For every history include all its specified suffix matrices, extended by zero on its queried coordinates. This is a list fixed before drawing $X$, even though the realized path depends on $X$. The first projections have trace at most $j$, and the suffix tests have trace $o(n)=o(j)$ as $n$ grows. At threshold $256j$ the quadratic tail is at most $2^{\operatorname{tr}(A)/2}e^{-16j}$. A union bound over the histories and the $\exp(o(j))$ tests per history shows that with probability $1-o(1)$ every listed quadratic value is at most $256j$.

On this event, following the actual entries of $X$ never exceeds the prefix cap: a first breach would violate the included projection for the preceding history. At each reached history the unqueried coefficients of $X$ are one actual integer completion satisfying the original congruence and all its suffix tests. The spent energy plus any tested energy is at most $512j\le B$. The full squared length of $X$ can be much larger.

Each good depth-$j$ history fixes $j$ particular coordinates and therefore has probability at most $\rho^j$. There are at least $(1-o(1))\rho^{-j}$ such histories. Insert zeros at the unqueried positions of each prefix. A deterministic history can be recovered by querying this padded vector for the same number of steps. Two distinct good histories thus give distinct padded vectors. If their syndromes agreed, their difference would be a nonzero element of $P$ of squared length at most $4\cdot256j\le n/64$, a contradiction. The same argument at every earlier depth excludes domination by a different prefix of equal or lower energy at the same syndrome, even one outside the counted family.

This rules out reordering coefficients or picking centered low-trace probes at the current prefix as a general cure for the width in the [joint-syndrome search](JOINT_SYNDROME_SEARCH.md). A test that optimizes the full suffix energy, shares a single additive budget across many directions, or enforces additional nonlinear restrictions can discard these histories. Its construction and cost are separate questions.
