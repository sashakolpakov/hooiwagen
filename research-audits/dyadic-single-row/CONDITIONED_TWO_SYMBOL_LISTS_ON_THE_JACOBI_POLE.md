# Recovering a Jacobi-pole residue from two choices per coefficient

Let $n\ge4$ be dyadic, $m=n/2$, and $p\equiv1\bmod 2n$ a written prime with a written primitive $2n$-th root modulo $p$. At each of the $n$ physical coefficient positions prescribe a menu of at most two residues in $\mathbb F_p$. For an integer $0\le s\le\lfloor n/6\rfloor$, **every** word of the affine Jacobi inner code that misses at most $s$ menus can be listed in zero-error expected $2^{O(s)}\operatorname{poly}(n,\log p,\beta)$ bit operations. Here $\beta$ includes the written inputs and any target. The exponent on the written height is independent of $s$. The price is strict quasipolynomial at $s=O(\log^2 n)$ even when the alphabet prime is binary-large.

In the original problem $R=\mathbb Z[X]/(X^n+1)$, $P=(p,X-a)$ and the fixed pole requires $(1-X)z-1\in P$. The conjugate Jacobi half ideal is $(\gamma)$, with $\gamma\bar\gamma=p$ and $\gamma(a)\ne0$. Its generator comes deterministically from the ideal and the prescribed absolute square. Multiplication by $\gamma$ scales squared coefficient distances by $p$. Its image on the pole is the integral preimage of the affine residue condition consisting of the half-code checks and the additional check $y(a)=\gamma(a)/(1-a)$. This extra check fixes the boundary Fourier symbol. The same construction allows any prescribed value of that symbol. [Jacobi similarity](../../JACOBI_HALF_SYNDROME_SVP.md) · [Finite-field chart and ordinary errors](SELECTING_AN_AFFINE_COSET_BY_REED_SOLOMON_DECODING.md)

## Conditioning before interpolation

The outer half code has coefficient residues $u_iF(v_i)$, where $u_i\ne0$, the $v_i$ are distinct nonzero field elements, and $\deg F<m$. In one ordering the extra check fixes the leading coefficient of $F$. If it fixes the constant coefficient instead, replace $F(T)$ by $T^{m-1}F(1/T)$, replace $v_i$ by $v_i^{-1}$, and adjust the nonzero multipliers. Divide every menu by the appropriate multiplier. Subtract the known leading monomial, so the unknown polynomial has dimension $m-1$.

Set $t=2s$. Fix **one** pool of $3s$ coordinate positions, independent of the menus and the sought word. Try each $t$-subset of this pool and one of the at most two values at each chosen site. There are at most $\binom{3s}{2s}2^{2s}\le2^{5s}$ branches, including those whose predictions are wrong. Any word missing at most $s$ menus has a branch with $t$ correct predictions. Interpolate their residual values by a polynomial $P_0$ of degree below $t$. On that branch the remaining unknown is

$$
P_0(T)+\prod_{i\ {\rm chosen}}(T-v_i)\,G(T),\qquad
\deg G<k'=m-1-t .
$$

For $s=0$ use $P_0=0$ and the empty product one. On each of the $N'=n-t$ other sites the product is nonzero, so this changes the remaining menus by explicit affine bijections. There are at most $L=2N'$ site-symbol pairs, and a true $G$ hits at least $A=n-s-t$ sites. Writing $h=k'-1$, the strict agreement margin at $t=2s$ is

$$
A^2-2N'h=4n+s^2-8s>0 .
$$

For $k'=1$, try each listed constant and verify its hits. This includes the smallest degrees. For $k'>1$ and a nonempty collection of pairs, take $b=hL+1$ and $D=bA-1$. Compute a nonzero $Q(T,Y)$ of weighted degree at most $D$ for weights $(1,h)$, with vanishing multiplicity $b$ at every listed pair. There are at most $Lb(b+1)/2$ homogeneous Hasse conditions. The number of monomials is at least $(D+1)^2/(2h)$, strictly larger by $b(A^2-hL)>hL$. Specialization at a qualifying $G$ gives a polynomial of degree at most $D$ with at least $bA$ roots counted with multiplicity. Thus $Y-G(T)$ is a factor. Factor over $\mathbb F_p$, retain the polynomial linear factors, undo the substitutions, and verify the full affine code condition and all $n$ menus. Deduplicate overlapping branches. Empty lists with no possible hit return nothing. [Guruswami and Sudan, *Improved decoding of Reed–Solomon and algebraic-geometry codes*](https://doi.org/10.1109/18.782097) · [Explicit Hasse degree budget](RECOGNIZING_PHYSICAL_REED_SOLOMON_READINGS.md)

The Hasse systems, degrees and number of factors per branch are polynomial in $n$. Finite-field polynomial factorization has zero-error expected polynomial bit cost here. To fix a time budget with failure probability at most $\eta$, use verified complete factorizations and independent capped retries. Markov's inequality at twice a polynomial expectation bound makes each retry fail with probability at most $1/2$. $O(1+s+\log(1/\eta))$ retries per branch cover the union of at most $2^{5s}$ branches. If a required factorization remains unfinished, report an incomplete search. Verifying an individual residue alone does not certify list completeness.

The conditioning also works if no individual boundary coefficient is given. For the outer code use dimension $m-2s$ after pinning; the strict agreement margin is then $2n+s^2-4s>0$. On a fixed number $r$ of transported lanes, where only one linear combination of boundary symbols is prescribed, use this outer-code version separately on each lane. Form the Cartesian product of the verified lists and enforce the joint affine check. With missed-site bounds $s_i$ the expected cost is $2^{O(\sum_i s_i)}\operatorname{poly}(n,\log p,\beta)^{O(r)}$. This needs a coverage hypothesis on each lane of the same winning tuple. It does not impose separate boundary coefficients on an input that provides only their combination.

## Repricing and strict tests

In each listed residue coset, minimize exactly over its integral lifts by coordinatewise nearest representatives to the transformed target. Count the one- or two-way coordinate ties, divide a winning lift by $\gamma$, and verify its original congruence and score. The fixed pole has nonzero residue. For a homogeneous puncture, in the all-zero residue use the least admissible nonzero lift and its ties. Only disjoint residues enter the final count.

For a rational target $\theta$, put $b_i=\operatorname{dist}(\theta_i,\mathbb Z)^2$. Let $\Delta_i$ be the least physical cost at coordinate $i$ among residues outside its menu, minus $b_i$. Looking outwards from $\theta_i$ until three distinct residues have been seen suffices. Every word missing at least $s+1$ menus has cost at least

$$
V=\sum_i b_i+\text{the sum of the }s+1\text{ smallest }\Delta_i.
$$

If the best listed cost is $C<V$, all global minimizers and their exact count come from the tied listed cosets. If $C=V<\infty$, the minimum value and one witness are certified, and unlisted cosets may tie. For a supplied **closed** cap $B$, $V>B$ covers every residue coset having a lift through $B$, whereas $V=B$ covers all words strictly below $B$. These two comparisons distinguish a closed cutoff from strict improvement. With any separately known attained incumbent $S$ and $V\ge S$, the exact minimum is $\min(S,C)$, using $C=+\infty$ for an empty list. All ties are covered if $V>\min(S,C)$. The same comparisons apply to any independently certified lower bound on the unlisted cosets. Without such a test, or an independent coverage guarantee, the list gives the best covered candidate.

At the **original zero-target pole**, every nonzero lift has transformed cost $p\,q(z)\ge p>n$. Any two residue choices leave at least one of $0,1,-1$ outside the menu, so $b_i=0$ and $\Delta_i\le1$ on every coordinate. Thus $V\le s+1<p$ for every choice of these menus. The coordinatewise gate cannot certify an original pole minimizer. General local residue checks alone also lose information: choose an integer outside its menu from $\{0,1,-1\}$ at each of the first $n-4$ sites. Lagrange's four-square theorem fills the last four to give total squared grade exactly $p$. Each projection of this same assignment to at most $m-1$ sites extends to an actual affine residue word by the inner MDS property, and to an integral lift agreeing exactly on those coordinates. This does not bound the cost of the corresponding global extensions. Thus when $s<n-4$, even the quantized grade and all these separate residue projections can pass on a word missing more than $s$ menus.

On a compiler call, recovery of one covered raw minimizing residue returns a raw minimizing word. Comparison with the original source uses the compiler's grade separation and strict-winning flag. Counting ties in listed raw cosets is not a count of all original minimizers unless the applicable source coverage and transport guarantee it. [Fixed-pole transfer](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)

## Two predicted outer words

The menus may be the coordinatewise pairs from any two distinct outer message polynomials $F_1,F_2$. A different $F$ can agree on at most $n-2$ sites since each nonzero difference has degree at most $m-1$. At exactly $n-2$ agreements there is also a direct deterministic decoder. Try the two omitted sites $i,j$. With $a_\star$ the prescribed leading coefficient, one has

$$
(F-F_1)(F-F_2)=
(a_\star-\operatorname{lc}_{m-1}F_1)(a_\star-\operatorname{lc}_{m-1}F_2)
\frac{T^n-1}{(T-v_i)(T-v_j)} .
$$

Here $\operatorname{lc}_{m-1}$ means the coefficient in degree $m-1$, including zero, and the displayed two factors multiply the quotient in the formula. The sites in this Fourier chart are all $n$-th roots of unity. The two zero sets of the differences are disjoint and each has size $m-1$ on the nontrivial branch, so both scalar factors are nonzero. Add four times the right-hand side to $(F_1-F_2)^2$ and test whether the result is a polynomial square. At any of the $n-2$ enforced nodes where $F_1\ne F_2$, the two square-root constants are known. Expand each square root there by its triangular coefficient equations in odd characteristic and verify the entire identity. Recover $F$ from the quadratic formula and test it in the original data. Test $F=F_1,F_2$ directly as well. This costs $\operatorname{poly}(n,\log p)$ without an unknown field-scalar loop. For larger $s$ the conditioned decoder above handles arbitrary two choices per site, including choices that come from no physical seed word.
