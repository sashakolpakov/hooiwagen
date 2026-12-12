# Joining two deletions at a nonzero native residue

Let $K=\mathbb Q(X)$, with $X$ a primitive $2n$-th root for dyadic $n$, and let the bar send $X$ to $X^{-1}$. Use the coefficient squared length. Let $p$ be an odd prime and $\omega$ a residue of order $2n$. At a node with pinned word $u_0$, seek $y$ satisfying $y(\omega)=t=-u_0(\omega)\bmod p$, the remaining pins, and the original energy bound on $u_0+y$. The argument also works for any named $t$.

## Two reflection equations

Write $R_a y=X^a\bar y$, for $a\bmod 2n$. For every proposed further deletion $v$ and axis $a$, compute

$$
d_a=v-R_av,\qquad K_a=\omega^{-a}(t-d_a(\omega))\bmod p .
$$

If $y-v=R_a(y-v)$, then $d_a=y-R_a y$ and $K_a=y(\omega^{-1})$. Each deletion can be tried before any residual coefficient is known. Group the equations by $K_a$. Two distinct axes in one group give a single candidate

$$
(1-X^{a-b})y=d_a+R_a d_b .
$$

The operator on the left is invertible. With $g=\gcd(n,a-b)$ and $m=n/g$, its inverse is $\tfrac12\sum_{j=0}^{m-1} X^{j(a-b)}$, since $X^{m(a-b)}=-1$. Compatibility follows because $R_a d_a=-d_a$ and $R_b d_b=-d_b$, and two distinct reflection lines over the real subfield meet in one point of the affine plane $K$. Check integrality, ordinary pins, original prime, energy and, where required, that each reported deletion is contained in the recovered residual. Duplicate equations can store all their possible deletion witnesses. For $N$ written charts the number of pair solves is at most $N(N-1)/2$. Grouping by the second residue can make the actual count smaller.

This prices the following conditional state. If a single affordable residual has two distinct axes for which a listed deletion leaves a fixed word, the algorithm recovers it. A failed search excludes all such double fits at that node. The two deletions can involve different positions and depend on the same unknown residual. One may rotate all the data for a branch together, carrying the phase of $t$ and the pinned coordinates.

The square of the residual gives a sufficient condition covering mixed integer digits. Let $h=q(y)$ and interpret a coefficient at any signed index with negacyclic sign. Then $[X^a]y^2=\langle y,R_a y\rangle$. If this coefficient is at least $h-k$, the squared length of $y-R_a y$ is at most $2k$. On a transposed pair $i,j$ with sign $\epsilon$, remove signed units conformally from the two entries until they agree up to $\epsilon$. This takes $|y_i-\epsilon y_j|$ units, at most the contribution $(y_i-\epsilon y_j)^2$ to $q(y-R_a y)/2$. A negative fixed coordinate costs $|y_i|\le 2y_i^2$, and a positive fixed coordinate costs zero. Thus a genuine deletion of at most $k$ signed units leaves a fixed word. If two distinct axes meet this bound on the same $y$, enumerating all signed deletions through $k$ units and joining the equations recovers it without knowing either peak. There are at most $(1+2n)^k$ such candidate deletions. Local span restrictions, if imposed, additionally require the corresponding deletions to fit them.

## Reciprocal interval products

For $A=1+X^j+\dots+X^{(D-1)j}\ne0$ one has $A/\bar A=X^{(D-1)j}$. For $1-X^j\ne0$ the ratio is $-X^j$, also a signed rotation. Any product, inverse, or composition of these factors has ratio a signed rotation. If two transported residuals $z_i=A_i(y-v_i)\ne0$ have been compressed to listed physical words, potentially by arbitrarily long sequences, they give

$$
y-v_i=\lambda_i\overline{(y-v_i)},\qquad
\lambda_i=X^{a_i} z_i/\bar z_i
$$

for some two rotations. Enumerate the rotations. Whenever the two $\lambda_i$ are unequal, solve the two linear equations for $y,\bar y$ and verify the physical result. This uses no length or intermediate-height bound on the products $A_i$. A compressed word of zero implies $y=v_i$, directly testable. For a written nonzero $z_i$ whose evaluations on the conjugate pair are both nonzero, its affine equation gives the join key $v_i(\omega^{-1})+(t-v_i(\omega))/\lambda_i(\omega)$. Pair charts with undefined or zero reduced multiplier directly if necessary.

Even just the supports of $z_i$ are sufficient on a transverse pair. For total support $s$, write their coefficients as $s$ unknown rational variables. Clearing the conjugate denominators gives two equations whose entries and right sides are linear in these variables over $K$. The determinant $\Delta$ and the Cramer numerator are quadratic. Rationalize $1/\Delta$ with the adjugate of multiplication by $\Delta$ on $K$. This writes all physical digits of $y$ as $N_j/D$ with rational coefficient polynomials of degree at most $2n$. The common denominator is nonzero at each transverse fit. All polynomial coefficients have bit length polynomial in the physical input heights and $n$. The terminal coefficients can have arbitrary height.

Here is an elementary extraction on this rational map. For each physical digit use its finite alphabet $S_j$ from the cap and known pins. At a prefix with proposed digits $x_j$, multiply the factors $\prod_{h\in S_j\setminus\{x_j\}}(N_j-hD)$ over those positions. Extend a retained basis of prefixes by all next digits, then keep a maximal linearly independent family of the resulting polynomials, retaining actual prefixes. At a parameter realizing a given bounded word, its prefix polynomial is nonzero, and all competing prefixes of the same length vanish. Thus its prefix survives every basis choice. If $A=\max_j |S_j|$, degrees through all $n$ sites are at most $2n^2 A$ and the retained dimension is at most $\binom{2n^2A+s}{s}$. For the native polynomial energy regime this is $n^{O(s)}$ per support pair. Verification in the original lattice handles additional returned words. For unknown terminal coefficients use the full list of pairs of supports.

With local sparse pin menus and sparse terminal supports the coverage hypothesis is restrictive. Before testing the prime, those menus define a prime-independent family of bounded physical outputs. Each fixed nonzero word of energy $B$ has integral norm of absolute value at most $B^{n/2}$ by arithmetic-geometric mean on its conjugates. Only $O(\log B)$ primes above $2^{n/4}$ can divide that norm. Consequently quasipolynomially many such bounded outputs cover at most quasipolynomially many hard native primes. Dense, prime-dependent centers are allowed by the same two-equation rule, without a coverage guarantee.

## A pinned degree-16 calculation

Use $n=16,p=99713,\omega=43978$, the grade-eight trial and the physical pin $f_0=+1$. The remainder $y=f-1$ has nonzero residue $-1$, $y_0=0$, and squared-length cap seven. A rotation can place any positive or negative unit of a native word at the pin. The subsequent check of the shell also includes every nonunit possibility.

Generate every one- and two-atom signed deletion lying in an interval of span at most eight on the 32-site signed circle, excluding physical site zero. Try all 32 axes. The 8,128 raw charts give 3,440 distinct equations in 3,354 conjugate-residue buckets. There are 524 transverse pairs, of which 468 produce a nonzero integral remainder within its cost cap before the original pins and further deletions are checked. The surviving word is

$$
f=1+X^2+X^3+X^4+X^5+X^9+X^{11}-X^{13}.
$$

At axis six the residual deletion is $X^5+X^{11}$, and at axis eight it is $X^2+X^9$. Each leaves a different five-atom remainder. The shared conjugate-site reading is $25567$. Both deletion witnesses are genuine positive subwords. For a separate exact shell check, each eight-dimensional half contributes 21,697 integral words through the cap. The joint count uses 40,165 label lookups. Grades one through seven are empty, and the 32 words at grade eight are precisely the signed rotations of the recovered word. This previously studied input was selected for a finite test of the affine join. [Self-contained replay](../code/experiments/affine_reciprocal_deletions.py)
