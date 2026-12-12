# Acquiring the unitary maps of a known native neighbor

Let $n=2m$ be dyadic, $X=\zeta_{2n}$, $Y=X^2$, $K=\mathbb Q(X)$ and $F=\mathbb Q(Y)$. Write $R=O_K=S+XS$, $S=O_F$ and $O=S^2$. Use the coefficient metric, and identify multiplication by $X$ with $J=\left(\begin{smallmatrix}0&Y\\1&0\end{smallmatrix}\right)$. A map of the two coordinates is unitary if $U^\dagger U=1$ over $F$.

**Theorem.** Given any fractional $R$-ideal $V$ in these coordinates and a positive rational integer $d$, one can list all $F$-unitaries $U$ with

$$d O\ \subseteq\ U V\ \subseteq\ d^{-1}O. \tag{1}$$

For $d$ bounded by a polylogarithm of input length, the full list and the construction cost are quasipolynomial in that length. In particular, one can use a small rational auxiliary prime of large residue degree without guessing a local line over that residue field. The norm of $dS$ can be exponential.

The native application starts with $P=\{f\in R:f(\omega)=0\bmod p\}$ and the known ideal $V=P/\bar P$. Suppose that the denominator ideal of $U$ at places above $p$ consists precisely of the place $\mathfrak q$ defined by $Y\mapsto\omega^2$, with exponent one. If $U$ sends one mixed physical minimum of $P$ into $P$, the self-dual neighbor proof gives $(UV)_p=O_p$. Away from $p$, $V$ is the ordinary coefficient lattice. If the remaining denominators are cleared by a rational integer $d$ coprime to $p$, the same clearing applies to $U^{-1}=U^\dagger$ away from $p$. Thus (1) holds everywhere. The input selects $V$ before a minimum is known. [Native pole and index calculation](NATIVE_UNITARY_POLES.md)

There is also a criterion requiring no prior hypothesis on the places or orders of the poles above $p$. Suppose a native $f$ has $v_p(N_K f)=1$. Then $(f)R_p=P_p$ by its split valuations, and $f,Xf$ span that ideal over $S_p$, where subscripts here denote tensor products with $\mathbb Z_p$. If $U$ sends some even rotation and some odd rotation of $f$ to $p$-integral words, $F$-linearity implies $U P_p\subseteq O_p$, since powers of $Y$ are units. Self-duality gives $(U^{-1}O)_p=O_p$ or $V_p$ by the same two-line calculation. In the second case $V_p=P_p/\bar P_p$ has exactly one restricted elementary divisor at the lower defining place, so $U$ has just the order-one pole there. Running the theorem on both $R$ and $P/\bar P$ acquires every such map whose off-$p$ denominators are cleared by $d$. The two rotations impose only integrality in this criterion. A line cut additionally needs the orbit relation proved below.

## Enumerate the transported rotation

Write $A=UJ U^{-1}$. Since $UV$ is invariant under $A$ and $dO\subseteq UV\subseteq d^{-1}O$, the matrix $d^2 A$ is integral. Moreover $A^2=Y$, $A^\dagger A=1$ and $T^2-Y$ is irreducible over $F$. Thus
$$d^2A=\begin{pmatrix}a&b\\c&-a\end{pmatrix},\qquad c\ne0,\qquad b=(d^4Y-a^2)/c.$$

Only the first column must be generated. Its two integral coefficients in $S$ have total squared physical coefficient length $d^4$, by the unitary identity at every embedding. Enumerate these $n$ integer coefficients by adding at most $d^4$ signed coordinate units, then check the formula, integrality and unitarity exactly. This costs $(2n+1)^{O(d^4)}$ and produces every possible $A$ without a $p$-sized loop.

## Determine every possible scalar intertwiner

For each retained $A$ take $e=(1,0)^{\mathsf T}$ and $B=[e,Ae]$. The two columns are $F$-independent by irreducibility, and $BJ=AB$. The lattice $L=O+AO$ is stable under $A$ because $A^2=Y$. Accordingly $I=B^{-1}L$ is a fractional $R$-ideal in the original copies of $K$. Compute it by rational basis arithmetic and integer HNF.

Every $F$-linear intertwiner from $J$ to $A$ is $B M_s$, where $M_s$ is multiplication by an element $s\in K$. Indeed the centralizer of $J$ is the regular action of $F[J]=K$. Also $J^\dagger B^\dagger B J=B^\dagger A^\dagger A B=B^\dagger B$, so $B^\dagger B=M_\alpha$ for an explicitly computable $\alpha\in K^+$. It is totally positive since $B$ is invertible at every embedding. The unitary equation becomes $s\bar s=1/\alpha$.

For a genuine answer $dL\subseteq UV\subseteq d^{-1}L$. For the first inclusion use $dO\subseteq UV$ and its stability under $A$. The second follows from (1). Therefore
$$(s)=I V^{-1}C,\qquad dR\subseteq C\subseteq d^{-1}R.$$

Enumerate $C$ by the valuations at primes dividing $d$. For each candidate fractional ideal $I V^{-1}C$, test whether it has a generator with prescribed absolute square $1/\alpha$. From one such generator obtain all by multiplying by the $2n$ roots of unity of $K$, since the quotient of two answers is a unit of absolute value one at every embedding. Form $U=B M_s$ and check (1) using the original lattices. This last test removes solutions introduced by passing from $O$ to $L$. [Prescribed-generator theorem already used for the conductor test](CONDUCTOR_FOLD.md)

For cost, the unique dyadic prime contributes $2n v_2(d)+1$ choices of valuation. For an odd rational prime $\ell\mid d$, its residue degree is $o=\mathrm{ord}_{2n}(\ell)$ and it has $n/o\le\ell+1$ factors. If $o=1$ this follows from $2n\mid\ell-1$. Otherwise $o=2^k$ with $k\ge1$, and repeated difference-of-squares gives
$$v_2(\ell^{2^k}-1)=v_2(\ell-1)+v_2(\ell+1)+k-1.$$
One of $\ell-1,\ell+1$ has dyadic valuation one. The valuation bound gives $n/2^k\le\ell+1$. There is no odd ramification. The number of ideals per rotation is at most
$$(2n v_2(d)+1)\prod_{\ell\mid d,\ \ell\text{ odd}} (2v_\ell(d)+1)^{\ell+1}.$$
Trial division of the numeric $d$ and factorization of $X^n+1$ over these small fields suffice. A deterministic finite-field factorization polynomial in $n$ and the numeric $\ell$ suffices here (Berlekamp splitting by all constants). For each candidate, the displayed rational matrices, ideals, HNF operations and prescribed-generator inputs have polynomial bit size in $n$, $\log d$ and the written ideal data. The prescribed-generator theorem has polynomial bit cost. Together with the first-column bound this charges construction, failed ideal tests and output size.

## Recovering a physical line

For every listed $U$ that is not multiplication by a scalar of $K$, form the at most $2n$ spaces $\ker_F(U-J^j)$ and intersect their nonzero members with $P$ using HNF. They have $F$-dimension at most one. If a minimizing $f$ and $Uf$ both belong to one signed rotation orbit, one of these lines contains $f$. This holds whenever $P$ has a single minimum orbit and such a $U$ admits one mixed minimum. All matrices, lines and original lattice intersections are computed without the orbit or word as input. Solving a surviving line is still an original-metric problem of degree $m$. If each subsequent level has an acquired preserving family of this cost, a logarithmic-depth tree of the charged lists has quasipolynomial total cost. Existence of a preserving family on an arbitrary input remains open.

On the small replay the neighbor has a unitary scalar generator $z$ acquired by principalizing the native prime. In this case the scalar fill can also be performed by enumerating the single bounded physical word $y=dU z$. It satisfies $q(y)=d^2$ and determines $s=B^{-1}y/(dz)$. This specialization is useful for checking the transported rotation and completeness of the returned matrices directly. The ideal-enumeration proof above allows $V$ to be nonprincipal.

## Exact small controls

The replay uses $n=4$, so $F=\mathbb Q(i)$ and a nonzero line is priced by one Gaussian gcd. After dividing to a coprime pair, its physical multiplier lies in all of $\mathbb Z[i]$ or in the one Gaussian prime for $i\mapsto\omega^2$. The norm of a shortest permitted multiplier is therefore $1$ or $p$. The table includes only nonscalar maps with a pole above $p$ and with all four matrix entries nonzero.

| $(p,\omega)$ | $d$ | transported rotations | maps satisfying (1) | mixing nonscalar polar maps | best physical line energy |
|---|---:|---:|---:|---:|---:|
| $(41,27)$ | 2 | 12 | 96 | 88 | 10 |
| $(41,27)$ | 3 | 36 | 416 | 392 | 10 |
| $(41,27)$ | 5 | 148 | 1,888 | 1,864 | 7 |
| $(73,10)$ | 2 | 12 | 96 | 88 | 22 |
| $(73,10)$ | 3 | 36 | 416 | 392 | 9 |

Independent signed-coefficient enumeration certifies eight minima at each prime. At $41$, the physical word $(-1+i)+X(2-i)$ attains seven, with all four real coefficients nonzero. At $73$, $(1-2i)-2X$ attains nine. At $73$, a second calculation independently generates the two integral column images of $z,Xz$ and scans original words against their signed orbits. It confirms the restricted minima $22$ and $9$ and the respective polar map counts without using transported rotations or line-kernel pricing. The determinants, Gaussian line kernels, integrality, original input congruences and output congruences are checked exactly. These small controls were selected after inspecting eight degree-four split primes and several small values of $d$. They are outside the asymptotic hard interval. The PARI principal generator used to build the scalar neighbor pilot already has minimum energy at both primes. The experiment tests acquisition of the mixing polar maps and the dependence on the auxiliary denominator. Run `gp -q experiments/native_unitary_neighbor_search.gp`. [Exact replay](../code/experiments/native_unitary_neighbor_search.gp)
