# Hidden band decoding at two finite indices

The two-index extension in [the main proof](../../../HIDDEN_BAND_METRIC_RECOVERY.md) gives deterministic classical exact SVP and rational-target CVP in

    H^{O(1)} 2^{O(w² + w log(2+nκ))} poly(input bits).

Here the input is a marked rank-one module. A free comparison lattice in its rational span has a generating power basis with bandwidth at most $w$ and smallest Gram eigenvalue at least its average divided by $κ$. The two indices in the intersection must both be at most $H$. The algorithm recovers the comparison lattice and its chart from the written input. For small degree the generic exact solver can instead work directly on the input.

## Checking the two indices

In a rational ideal chart let $N=L∩E$. Invertibility of ideals gives integral ideals $A=NL^{-1}$, $B=NE^{-1}$ of norms $a=[L:N]$, $b=[E:N]$. Thus the list of candidates $B^{-1}AL$ contains the promised $E$. Computing each actual intersection removes losses from cancellation. Clearing a candidate's Gram denominator and dividing its Gram content preserve the band and relative spectral inequality. A verified generating basis is carried back to the original rational metric before comparing costs.

The ideal lists have size $O(H^2)$, by the earlier [uniform Euler-product estimate](../../../HIDDEN_DIAGONAL_DOMINANCE.md). The odd prime ideal norms are $1$ modulo $2n$, with at most $n$ prime ideals of any given norm. There is one prime above 2. Consequently $ζ_K(2)$ is bounded absolutely, and the number of integral ideals of norm at most $H$ is at most $H^2ζ_K(2)$. Sieving rational primes, deterministic finite-field factoring polynomial in $p≤H$, and enumerating products in sorted order give polynomial cost in $H,n$ and the written bit length. The weaker exponent from $ζ_K(3)$ in the main proof suffices.

One can apply the covering argument directly in the original quadratic metric. Its power-basis Gram matrix $G_E$ has diagonal $c_0$, so $(\det G_E)^{1/n}≤c_0$. Minkowski's cube bound in Euclidean coordinates gives a nonzero $v∈N$ with $q(v)≤n c_0 b^{2/n}$. The $n$ rotations $J^iv$ are independent because $v≠0$ in a one-dimensional field vector space. They belong to $N$, and each has energy $q(v)$. In that real basis, unbiased independent rounding of any target has expected squared error at most $nq(v)/4$. This gives a covering bound for every translate without having to identify $v$. The spectral floor therefore allows coordinate windows of length $O(1+n b^{1/n}\sqrt κ)$, including on the zero coset for nonzero SVP, where $q(v)$ itself supplies the cap.

For $t∈L/N$ optimize over $t+N$ in integral $E$-coordinates by shifting the target by $t$. The final syndrome in $E/N$ is zero. The zero SVP coset requires the separate nonzero bit. Both quotients and the coset representatives are obtainable by exact integer normal forms. Remembering the first and last $w$ coefficients costs at most $n W^{2w+1}$ arithmetic operations per syndrome and coset, where $W$ is the window length. The exponent $(2w+1)/n$ on $b$ is bounded in the band branch. All comparisons can use rational squared energies and exact integer window endpoints.

## A positive width-one family with an exponential spectral ratio

Let $n≥8$ be dyadic, $d=n/2$, $R=\mathbb Z[ζ_{2n}]$, and $β=ζ+ζ^{-1}$. Its largest real conjugate is $β_1=2\cos(π/n)$. Set $B=2^n$. Choose the smallest odd integer $A≥Bβ_1+1$, so $1≤A-Bβ_1<3$. The choices satisfy $B<A<2B$, since $2-β_1≥4/n^2$. Algebraic root isolation determines $A$ exactly. The primitive integral width-one profile on the free module $R$

    h = A − B(ζ + ζ⁻¹)

has mean $A$, all conjugates positive, and smallest conjugate less than 3. Its coefficients have $O(n)$ bits. Thus positivity at all cyclotomic embeddings allows a floor ratio exceeding $2^n/3$.

There is also an obstruction to changing the hidden generator for this same marking. Suppose that another generator has a band profile $h'=u\bar u h=F(β)$ of width $w≤d-3$, with $u∈R^×$. Write $c'_0$ for its mean and $κ'=c'_0/\min_σ σ(h')$. For $w≥1$,

    κ' ≥ min{d B^{d−w−2}/[2(2w+1)], B/[3 Σ_{j=1}^w j²]}.

In particular every such band has exponentially large ratio, even if its width grows to $n/2-3$.

To prove this, work in $S=\mathbb Z[β]$, the conjugation-fixed ring. Indeed conjugation in the power basis pairs the coefficients at $j$ and $n-j$ with opposite signs. The fixed generators $ζ^j+ζ^{-j}$ are the integral polynomials $2T_j(β/2)$, with $T_j$ the Chebyshev polynomial. The minimal polynomial of $β$ is $Ψ(X)=2T_d(X/2)$. Its leading coefficient is one, and its $d$ distinct roots are the real conjugates of $β$. With $α=A/B$ put

    D = |S/hS| = B^d Ψ(α) ≥ d B^{d−1}.

The bound follows by evaluating the factorization at $α>β_1$: the first factor gives $A-Bβ_1≥1$, and the product of the remaining differences at $β_1$ is $Ψ'(β_1)=d/\sin(π/n)≥d$. In addition $D≡A^d\pmod B$, so $B$ is invertible modulo $D$. In the quotient $S/hS$, the relation $Bβ=A$ expresses $β$ as an integer scalar because the group order $D$ annihilates this quotient. Hence its additive group is cyclic on 1, and any integer in $hS$ is divisible by $D$.

The integer $r=B^w F(A/B)$ belongs to $hS$ since $F(β)=h u\bar u$ and $Bβ≡A\pmod{hS}$. The geometric mean of the conjugates of $h'$ equals that of $h$, because $u\bar u$ has real norm 1. It is at most the arithmetic mean $A$. Hence $c'_0≤κ' A$. Positive definiteness bounds every band coefficient $|c'_j|≤c'_0$, and $α∈[-2,2]$ gives $|F(α)|≤(2w+1)c'_0$. If $r≠0$, the inequality $D≤|r|$ gives the first lower bound on $κ'$. If $r=0$, $F(α)=0$. On $[-2,2]$ the derivative of $2T_j(X/2)$ has magnitude at most $j²$. Thus

    0 < h'(β₁) ≤ (3/B) c'₀ Σ_{j=1}^w j².

This gives the second lower bound. At $w=0$ only the nonzero-residue case can occur. This argument fixes the marked action $J$ and the lattice $R$; it does not quantify over other comparison lattices or Galois relabelings.

For positivity on the entire unit circle, the width-two profile $2+(A-B(ζ+ζ^{-1}))^2$ is an additional example in the displayed basis. Its mean is $2+A^2+2B^2$, its minimum at the cyclotomic embeddings is less than 11, and the odd constant coefficient makes the band primitive since its highest-lag coefficient is $B^2$. These examples rule out a polynomial spectral ratio derived solely from positivity and bandwidth. They provide no runtime lower bound for solving SVP or CVP by other arguments.

## Arbitrary lag locations and all bounded-index comparison charts

For the width-one family, let $E=xR$ be any free comparison lattice in the original rational space $K$. Here $x$ can be any chosen generator. Put $N=R∩E$, $a=[R:N]$, $b=[E:N]$, and $C=b^2(a/b)^{1/d}$. Suppose the inherited profile in some odd-power relabeling has at most $s$ active nonconstant lag pairs, with

    8(2s+1) < 1 + n/4.

Then its ratio of mean to smallest eigenvalue satisfies

    κ' ≥ min{d B/[4(2s+1)C], √2 B/[6(2s+1)d²]}.

In particular, for quasipolynomial $a,b$ and polylogarithmically many lags, every such profile has ratio at least $2^{n-o(n)}$. The result is uniform over all $E$, their generators, and odd-power relabelings. It applies to the embedding-positive width-one example above.

**Proof.** A Galois relabeling permutes the signed coefficient positions and the embedding eigenvalues. Thus the original $h x\bar x$ has the same number of nonzero lag pairs and the same ratio. Since $bE⊂N⊂R$, the element $y=bx$ belongs to $R$. Work with $f=h y\bar y$, which is in $hS$. Multiplication by $b^2$ preserves the ratio. Let $c$ be the constant coefficient of $f$, its arithmetic mean over the real embeddings. Then

    c ≤ κ' [N₊(f)]^{1/d} ≤ κ' C A.

Indeed $N_+(y\bar y)=|N_K(y)|=b^{2d}a/b$, from the relative covolume of $xR$ and $R$. The geometric mean of $h$ is at most $A$.

In the negacyclic power basis modulo $n$ the coefficient support $T$ of $f$ has at most $2s+1$ positions. Let $U=\{d-2,d-1,d+1,d+2\}$, and choose $0≤\ell≤n/4$ such that $(T+\ell)∪(T-\ell)$ misses $U$. Each $t∈T$ and $u∈U$ forbids at most two residues for $\ell$. The count in the hypothesis guarantees a choice. The real integral product $f(ζ^\ell+ζ^{-\ell})$ has no coefficients in $U$, and its coefficient at $d$ vanishes by reality. It therefore equals $P(β)$ for an integral polynomial of degree at most $d-3$.

The sum of the absolute coefficients of $f$ in the negacyclic basis is at most $(2s+1)c$ by positivity. Multiplication by $ζ^\ell+ζ^{-\ell}$ increases this sum by at most two as a factor. In the real expansion $P(X)=p_0+\sum p_j 2T_j(X/2)$, its resulting coefficient sum is $|p_0|+2\sum|p_j|$. Hence on $[-2,2]$,

    |P(X)| ≤ 2(2s+1)c,                 |P′(X)| ≤ 2(2s+1)d²c.

As before, the integer $r=B^{d-3}P(A/B)$ is in $hS$, so $D$ divides $r$. If $r≠0$, apply $dB^{d-1}≤D≤|r|≤B^{d-3}2(2s+1)c$ and $A<2B$ to obtain the first term in the bound. If $r=0$, the derivative bound and $|A/B-β_1|<3/B$ give $|P(β_1)|≤6(2s+1)d^2c/B$. On the other hand the chosen multiplier equals $2\cos(\ell π/n)≥\sqrt2$ at $β_1$, and $f(β_1)≥c/κ'$. This gives the second term. The proof uses only the support count, so the lags may be arbitrarily placed.

## The determinant suffices for the chart search

The profile-recovery part itself needs only the ratio $\gamma=c_0/N_K(h)^{1/n}$. Use the notation $t=d_0g$ for the polynomial factorization in the [recovery proof](../../../HIDDEN_BAND_METRIC_RECOVERY.md). At each embedding $|d_0(ζ^a)|≤2^m M(d_0)$. Multiplying over all embeddings, using $|t(ζ^a)|=h(ζ^a)$ and $M(t)=M(d_0)M(g)≤\sqrt{m+1}c_0$, gives

    |N_K(g(ζ))|^{1/n} ≥ M(g)/(2^m √(m+1) γ).

This is precisely the norm lower bound used in the resultant search. Therefore its complexity and completeness for large-degree chart recovery continue to hold with a supplied upper bound on $\gamma$ in place of $\kappa$. Check the candidate ratio by taking an integer $n$-th power and comparing rational determinants. The prescribed-generator and Gram tests still verify the chart. For the width-one example, $\gamma=A/D^{1/d}<2 B^{1/d}=8$. Thus this family has polynomial-time band chart recovery despite its exponential spectral ratio in every sparse bounded-index chart. Controlling the coefficient windows for exact optimization is a separate problem here.
