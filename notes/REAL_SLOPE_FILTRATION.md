# Selecting a half-degree line from a real slope

Consider the native coefficient metric on $R=\mathbb Z[X]$, $X=\zeta_{2n}$, $n=2m\ge4$ dyadic. Write $E=\mathbb Q(X+X^{-1})$, $T=O_E$, $A=X+X^{-1}$, $w=2-A$, and $\pi=1-X$. The input is an odd split prime $p$ and a root $\omega$ of order $2n$. Write $P=(p,X-\omega)$, $\kappa=\omega+\omega^{-1}\bmod p$, and $\mathfrak p=P\cap T$. Squared length is $q(f)=\mathrm{Tr}_{K/\mathbb Q}(f\bar f)/n$, with $K=\mathbb Q(X)$.

For a **written** dyadic slope, a determinant test returns a subspace of at most half the original dimension containing every compatible short word. It applies when both components of the word are dense. An exact search in degree eight finds a useful slope on a degree-16 input, including the price of choosing it. Trying one dyadic digit at a time using only the canonical-filtration test incurs a large compulsory layer on the dense family.

## One affine target and its lifts

Write $f=a+Xb$ using $R=T\oplus XT$. After multiplying $f$ by $X$ if necessary, $v_w(b)\le v_w(a)$: the new coefficients are $-b,a+Ab$ with $A\equiv0\bmod w$. Thus the dyadic slope $a/b$ is defined and integral locally for a suitable rotation of **every** nonzero word. This uses the convention $v_w(0)=+\infty$. Given any depth $j$, lift the slope modulo $w^j T$ to an element $s\in T$ satisfying
$$s(\kappa)=-\omega\pmod p.$$
CRT permits every dyadic residue at this same real affine target. If both coordinates have a dyadic factor, cancel it locally to take their ratio. The original rotated word still satisfies $a-sb\in w^jT$. No metric change is needed. This homogeneous slope condition can be used independently of the stronger assertion about relative norm readings and circular units. [Full real-unit normalization](REAL_AFFINE_NORM_TARGET.md)

For a given residue $s$ define the real coefficient lattice
$$
  \Gamma_s=\{(a,b)\in T^2:a-sb\in\mathfrak a,\ a(\kappa)+\omega b(\kappa)=0\bmod p\},\qquad \mathfrak a=w^j T .
$$
Its index is $p N\mathfrak a$ by CRT, since varying $a$ suffices at both places. The same formula applies to any written nonzero ideal coprime to $\mathfrak p$. At rational dyadic modulus $M$, take $\mathfrak a=MT$ and $N\mathfrak a=M^m$.

## Extracting the line

Extend $\Gamma_s$ to the $R$-module $\Gamma_s R\subset K^2$ with Hermitian form
$$ H=\begin{pmatrix}1&A/2\\ A/2&1\end{pmatrix} . $$
Use its trace divided by $n$. It is positive at every embedding and restricts on real coordinate pairs to $q(a+Xb)$. Freeness $R=T\oplus XT$ squares the index upon extension. Also $N_E(4-A^2)=4$ since $X-X^{-1}=X^{-1}(X^2-1)$ has absolute field norm four. Using the power basis of $R$ as orthonormal reference, the determinant of the real Gram is $(p N\mathfrak a)^4(4/4^m)^2$. The **squared normalized determinant** is its $1/(2n)$ power, namely $(2pN\mathfrak a)^{1/m}/2$.

If
$$                       2pN\mathfrak a>(2B)^m,                         \tag{1} $$
compute the canonical filtration at normalized-covolume cutoff $\sqrt B$. At least one slope exceeds the cutoff by the determinant calculation. The retained prefix contains all words of squared length at most $B$: the projected tail has minimum normalized covolume greater than $\sqrt B$, in particular on each integral line. The prefix is invariant under the scalar root isometry, hence its span is a proper $K$-subspace of $K^2$. Its intersection with $E^2$ is zero or a single $E$-line. Two real vectors in a $K$-line have real ratio, by any nonzero coordinate. Intersect with $\Gamma_s$ by integer linear algebra to retain the original slope constraint. For an optimizer one can also search the larger $P$ intersected with the resulting real line, since every returned native point is admissible for the original problem. Computing the filtration and extracting the line has quasipolynomial quantum cost at fixed module rank two and polynomial dependence on the written bit length. Minimization **within** the resulting real lattice is a separate half-degree problem. [Canonical filtration, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

There is also a direct uniqueness proof. For two compatible words $f=a+Xb$, $g=u+Xv$, the determinant $av-bu$ lies in $\mathfrak a\mathfrak p$. The identity $f\bar g-\bar f g=(X-X^{-1})(bu-av)$ and the arithmetic-geometric mean at all real places give
$$ |N_E(av-bu)|\le 2^{m-1}\big(q(f)q(g)\big)^{m/2}. $$
For energies through $B$, (1) forces $av-bu=0$. This proves the dimension statement by itself; the filtration computes the subspace without either word.

## What a digit-by-digit search costs

At modulus $w^j$, consider all positive $K$-Hermitian forms restricting to the stated physical metric on every real coordinate pair. Put $U=a+Xb$ and $V=a+X^{-1}b$. At each embedding the form has the shape $c|U|^2+(1-c)|V|^2$ with $0<c<1$. Indeed restriction to the real pairs fixes both diagonal entries and the real part of the off-diagonal entry. Positivity bounds its remaining imaginary part strictly between $\pm|\operatorname{Im}X|$, giving exactly this interval of weights. The assertion also follows for agreement of trace metrics on all real pairs by nondegeneracy of the trace pairing.

In these coordinates the extended lattice contains rank-one $R$-lattices on each of the two coordinate axes. They contain $(\pi^{2j+2}P,0)$ and $(0,\pi^{2j+2}\bar P)$ respectively. For the first set $b=U/(X-X^{-1})$, $a=-X^{-1}b$. The denominator generates the square of the dyadic prime ideal, so $b\in w^jR$ and the slope congruence holds for every $s$. The odd constraints on the extension are $U\in P$ and $V\in\bar P$. Evaluate its extended real row at both roots lying above $\mathfrak p$. The second inclusion follows by conjugation. Extension preserves the stated kernels because $R$ is free over $T$.

Both displayed sublattices have squared normalized covolume at most $p^{2/n}2^{(4j+4)/n}$, since each archimedean weight is at most one. If this bound is at most $B$, the filtration prefix must contain both $K$-lines. Otherwise its projection to the tail is injective on one entire line, since the prefix is $K$-linear. Projection cannot increase that sublattice's normalized covolume, contradicting the tail cutoff. The prefix therefore has full rank on **all** $2^j$ different slopes at depth $j$, even if the allowed Hermitian extension is chosen anew at each node. For $p\asymp 2^{n/4}$, $B=\Omega(n)$ this forces $2^{\Omega(n\log n)}$ visits for a binary prefix tree using this test alone. The conclusion concerns this explicit tree. It leaves open joint processing and source acquisition from the odd prime.

## Using a congruence to select several slope digits at once

Suppose a written polynomial $F(Z)\in T[Z]$ of degree $d\ge1$ has a coefficient prime to $w$, and the slope of some minimum satisfies $F(a/b)\equiv0\bmod w^K$. One can list at most $d$ candidate prefixes containing every such slope through depth $\lceil K/d\rceil$. This costs polynomial time in the degree, precision and coefficient bit lengths, including when the reduction of $F$ has repeated roots.

At a node use the normalized polynomial obtained by dividing out the common power of $w$. For each root $t\in\{0,1\}$ of its reduction of multiplicity $u$, substitute $Z=t+wZ'$. The coefficient of $(Z')^u$ has valuation exactly $u$ by the Hasse expansion. Higher powers have valuation greater than $u$. The common valuation gained is therefore at most $u$, and the degree of the next reduction is at most $u$. The sum of these multiplicities over children is at most the parent's reduction degree. A constant nonzero reduction has no children while precision remains. Thus no more than $d$ children can survive at any level, and the common valuation cannot reach $K$ before the last level. All calculations can be truncated at the required precision. Keeping the children at the last level covers all roots, including a child whose entire disk solves the congruence.

When the listed depth meets (1), each prefix gives at most one real line to search. This provides a way to use a known relation on the unknown slope. The given prime condition specifies its value at $\mathfrak p$ and supplies no such dyadic precision by CRT alone.

## Two fixed translations recover the whole word

Let $M$ be a rational power of two with $M>2\sqrt B$. There are two choices for a native translation $c$, namely $0$ and $pX$. For each choice use the pair of shifts $c,c+p$. For every native $f=a+Xb$ through energy $B$, exactly one choice makes the second coordinate $b'$ of $f+c=a'+Xb'$ a dyadic unit. This follows because the residue field at $w$ is binary and $p$ is odd. Both shifted words still belong to $P$.

Write $s_1,s_2$ for the slopes of $f+c$ and $f+c+p$ in $T/MT$ for this choice. Then
$$
s_1=a'/b',\qquad s_2=(a'+p)/b',\qquad
b'=p(s_2-s_1)^{-1},\quad a'=s_1 b'\pmod{MT}.
$$
The difference is always a unit. CRT lets both written slope representatives satisfy the same odd condition $s_i(\kappa)=-\omega$. Recombine $a'+Xb'-c$ in the power basis and center its integer coefficients modulo $M$. Every coefficient of $f$ has absolute value at most $\sqrt B<M/2$, so this procedure recovers $f$ exactly. For any proposed pair, reject a nonunit difference, center the reconstructed word, and verify its original energy, membership and nonvanishing. The possibly large sizes of the translated words do not appear in the decoding precision.

Thus two supplied lists of slope residues with lengths $L_1,L_2$ can be priced in $O(L_1 L_2)$ polynomial-time arithmetic trials per choice of $c$, with no shortest-vector search left in either field. The two choices of translations guarantee transversality on every input. The lists still have to contain both slopes of a common shortest word. Enumerating the whole residue ring to obtain that guarantee costs $M^m$ even for one list.

## Pricing real affine lifts on the input

Take $g=u+X$ with $u(\kappa)=-\omega$ and rational dyadic precision $M$. The compatible native words are exactly $f=g b+M c$ with $b\in T$, $c\in\mathfrak p$. This follows by substituting at the odd prime and dividing by $M$, a unit there. Price the $c=0$ fiber in $gT$. For the other fibers, project $M\mathfrak p$ orthogonally off $gE$ and enumerate its points through the energy cap. For each projected point solve the affine closest-vector problem on $gT$. All these searches have real dimension $m$. Their actual work includes the number of projected points and the price of each fiber.

Two integer comparisons often suffice. If $|N_K g|>B^m$, every nonzero pure point exceeds $B$ by AM–GM. If
$$       4^{m-1}B^m |N_Kg| < M^{2m} p^2 , $$
a nonzero residual $c$ is impossible through $B$. For the latter apply the determinant identity to $f,g$, using $|N_K f|\le B^m$, $av-bu=M c$ and $|N_E c|\ge p$. This test keeps the actual field norm of the source.

On $n=16$, $p=99713$, $\omega=43978$, take $M=8$ and search one explicit real affine target. Its nearest source has energy 22 and misses. Listing all sources through energy 80 gives 148, ordered by squared length with physical lexicographic ties. The native reduced-basis incumbent gives search budget nine. The first successful source is number 145, of energy 80 and absolute norm $199426=2p$. Its pure real fiber contains a word of squared length eight. The two determinant comparisons settle 119 sources without searching either fiber. The run visits 461 source-enumeration nodes, 48 pure-fiber nodes, 231 projection nodes and one mixed-fiber node. An independent original-lattice check visits 1,273 nodes and excludes every nonzero energy through seven; it is invoked only after acquisition. Each of the 148 prices was also compared with direct enumeration of its complete compatible lattice. The parameters and cutoff were chosen on this studied fixture. Neither the ordering nor the cutoff has a proved uniform hitting bound. [Ordered real-target replay](../code/experiments/real_affine_source_selector.py)

A joint search can also recover a word when all individual source searches miss. It tests translated slopes against the original prime check. The quantum bound counts the total written slope-translation records. [Joint proof and replay](REAL_SLOPE_CUT_JOIN.md)
