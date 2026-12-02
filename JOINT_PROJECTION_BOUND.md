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

At the midpoint these $\binom{m}{r}$ words have distinct syndromes. Two words sharing a syndrome would give a nonzero kernel vector of energy at most $2r<\mu$. Thus the width in this order is $2^{\Omega(n)}$ already below the optimum and remains so at the optimum. This establishes a limit for these projected energy tests. It leaves open cuts using a different coordinate order, nonlinear conditions, or exact restrictions on the common unprojected lift. [Filtered-width algorithm](JOINT_SYNDROME_SEARCH.md)
