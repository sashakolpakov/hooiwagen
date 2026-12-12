# Certified shortest shells at normalized minimum of order n/log n

For every sufficiently large power of two $n$, there are explicit families of coefficient overideals of $R=\mathbf Z[\zeta_{2n}]$ with
$$
 \frac{\mu}{(\det G)^{1/n}}=\Theta(n/\log n).
$$
Every mask in each family has a deterministic certificate for its complete shortest shell. A zero-error expected quantum $n^{O(\log n)}\operatorname{poly}(S)$ algorithm returns that shell from a rational Gram matrix and the marked action of $\zeta_{2n}$, with arbitrary integral basis and positive rational squared scale. The second family uses **one completely split rational prime** and has no common prime divisor with its conjugate. One hidden orientation controls the factor responsible for the growing normalized minimum. A further $\Theta(n/\log n)$ independent bits contribute a bounded normalized factor. The same ideal of Hermitian values serves all the masks at a fixed scale.

We give the construction at any fixed integer coefficient-energy cap $E\ge1$. This also permits nonconstant invariant metrics. Write $q_0(y)=n^{-1}\operatorname{Tr}(y\bar y)$, $L=\log_2 n$, $d=16$, $e=n/d$, and $c=1/(4096E)$. A prime of degree one is identified with the residue root of the marked scalar. All supports below have exponent one in the actual denominator ideal.

## Split primes at the required size

For $T=(cn/L)^j$, $j=4$ or $8$, there is a prime $p\equiv1\bmod 2n$ in $(T,2T]$ for every sufficiently large dyadic $n$. Apply Thorner and Zaman's estimate (3.2), following their Corollary 3.1, with modulus $2n$, residue $1$, $x=2T$ and interval length $T$. The squarefree kernel of the modulus is the fixed integer two. Hence the exceptional-zero term is absent for sufficiently large $n$, as their paragraph preceding (3.2) specifies. The size hypothesis holds with $\epsilon=1/12$, since
$$
 T/\varphi(2n)=x^{1-1/j+o(1)}>x^{7/12+\epsilon}.
$$
The relative error tends to zero. In their denominator the two growing terms are $O((\log n)^{3/4}(\log\log n)^{3/4})$ and $O((\log n)^{3/7}(\log\log n)^{3/7})$, both $o(\log x)$. The weighted prime count is therefore asymptotic to $T/n$. This also allows deletion of $o(T/(n\log T))$ individual primes. This interval estimate controls both endpoints of the prescribed prime range. Since $p\le2n^8$, deterministic scanning and trial division have polynomial cost in $n$. A primitive $2n$-th root can likewise be found by scanning for $w^n=-1\bmod p$. [Thorner and Zaman, Corollary 3.1 and equation (3.2)](https://arxiv.org/pdf/2108.10878#page=7)

## The block estimate

Let $d_0\mid n$ be dyadic, $e_0=n/d_0$, and expand $y=\sum_{i<e_0}\zeta^i y_i$ over $K_{d_0}=\mathbf Q(\zeta_{2d_0})$. Then $q_0(y)=\sum_i q_{d_0}(y_i)$. If $y$ lies in the extension of a lower inverse ideal $J^{-1}$, every coefficient lies in $J^{-1}$ by the relative integral power basis. Each nonzero coefficient costs at least $(NJ)^{-2/d_0}$ by the nonzero integral ideal $(y_i)J$ and AM–GM.

Suppose the denominator of $y$ is supported on a subset of the sites of $p$, with no exponent above one. Then $py\in R$, and its nonzero residue evaluations are exactly the poles of $y$. In a fiber over one lower root write the top roots as $r_0\omega^k$, where $\omega$ has order $e_0$. If the evaluations of $py$ are not identically zero in that fiber but vanish for $t$ consecutive values of $k$, at least $t+1$ of the blocks $y_i$ are nonzero. Indeed the sequence is a linear combination of the exponentials $(\omega^i)^k$. At most $t$ nonzero coefficients would contradict the invertibility of the square Vandermonde matrix on their distinct frequencies. A negative root orientation reverses the geometric order and preserves the length of a run. Thus such a pole requires $q_0(y)\ge(t+1)(NJ)^{-2/d_0}$. [Related guarded-fiber argument](VANDERMONDE_SWITCH_SHELLS.md)

## One visible factor

Take $j=4$ in the prime construction and put $G_0=p^{4/d}$, $t=\lceil E G_0\rceil$, $k=\lfloor e/(16L)\rfloor$. In a conjugate pair of degree-$d$ fibers, label paired top positions by a root and its inverse. Leave the first $t$ positions absent on both sides. On the next $k$ positions put exactly one of the two sites in the ideal $C$, with an independent choice at each position. Put both sites of every remaining pair in the ideal $H$. These intervals fit for every sufficiently large $n$.

The physical lattice is $(HC)^{-1}$. Its denominator support lies over two degree-$d$ sites. Any pole has a missing run of length $t$ in its own fiber, so it costs at least $(t+1)/G_0>E$. Every word through $E$ is integral. At cap one the complete shell consists of the $2n$ signed axes. The normalized squared minimum is
$$
 (N(HC))^{2/n}=p^{2(2e-2t-k)/n}
      =G_0^{1-t/e-k/(2e)}=\Theta(n/L).
$$
Indeed $G_0=\Theta(n/L)$, and both $t/e$ and $k/e$ are $O(1/L)$. The reference factor $H=\bar H$ is precisely the valuation-two part, taken to exponent one, of $D=(HC)\overline{HC}$. The residual $C$ satisfies $(NC)^{2/n}=p^{2k/n}\le 2^{1/32}$ for large $n$.

## A denominator coprime to its conjugate at one prime

Now take $j=8$ and $G_0=p^{2/d}$. Fix a primitive lower root $\beta$ of order $2d$ and put $t=\lceil E G_0\rceil$. A single bit chooses one main factor $B$ from two conjugates. On the first choice it occupies all but the first $t$ of the $e$ consecutive lifts of $\beta$. The second choice occupies their inverses above $\beta^{-1}$. The number of sites in $B$ is $e-t$ in both cases.

Choose the least power of two $d'\ge32L$, so $32L\le d'<64L$ and $d\mid d'\mid n$ eventually. Put $e'=n/d'$ and $k=\lfloor e'/4\rfloor$. Select a pair $\delta,\delta^{-1}$ of order-$2d'$ roots whose two restrictions to degree $d$ are disjoint from $\beta,\beta^{-1}$. For example with compatible primitive roots, choose exponent one for $\beta$ and exponent three for $\delta$. At each of the first $k$ paired positions above $\delta,\delta^{-1}$, independently choose just one of the two top sites. Their product is $C$. In either fiber the last $e'-k$ positions in its indicated geometric order are absent. The ideal $A=BC$ is coprime to $\bar A$ and its envelope $A\bar A$ is independent of all the choices.

First suppose $y\in A^{-1}$ has a fine pole. Expand over degree $d'$. The chosen bulk sign allows at most $d'/d$ lower sites above the single selected degree-$d$ root. There are also at most two fine sites, both disjoint from the bulk sites by construction. A permitted block denominator therefore has norm at most $p^{d'/d+2}$. The fine pole and its guarded fiber give
$$
              q_0(y)\ \ge\ \frac{e'-k+1}{G_0p^{4/d'}}>E .          \tag{1}
$$
Indeed $p\le n^8$ and $p^{4/d'}\le2$ for sufficiently large $n$, while $G_0\le2^{1/8}cn/L$ and $e'-k+1>3n/(256L)$. The common prime creates no cancellation between the bulk and fine evaluations: a bulk pole cannot occur at either fine lower root.

If $y$ has no fine pole, then $y\in B^{-1}$ by its prime valuations. At degree $d$ only the one chosen lower prime can occur. Any remaining pole now gives $q_0(y)\ge(t+1)/G_0>E$. Thus every word through the fixed cap is integral for **every** main and fine orientation, including words initially allowed to have a pole at every selected site. We get
$$
            (NA)^{2/n}=G_0^{1-t/e}\,p^{2k/n}=\Theta(n/L).
$$
The last factor is at most $2^{1/8}$, while $G_0=\Theta(n/L)$ and $t/e=O(1/L)$. There are $2^{k+1}$ choices. At a fixed common scale, an isometry commuting with the marked action is multiplication by a field scalar. It must send $1$ to a signed axis, so it preserves the literal fractional ideal. This gives $2^{k+1}$ distinct marked isometry classes, all with one value ideal. The same argument counts the visible construction's $2^k$ marked classes.

A second split prime can be used for the fine bits instead. In (1) replace $p^{4/d'}$ by the corresponding power of that prime. The calculation then reduces the fine prime times $y$ in the localization away from the bulk prime. Using disjoint base fibers at a common prime keeps $py$ integral everywhere.

## Recovering the frame and checking its price

Present the marked input by rational linear algebra as an ideal $I$ with metric $q_\alpha$. On the scaled coefficient model $I=wA^{-1}$ and $\alpha w\bar w=\lambda\in\mathbf Q_{>0}$. The ideal $V=\alpha I\bar I$ is $\lambda D^{-1}$, $D=A\bar A$. At least one site above $p$ is absent from $D$, so $V\cap\mathbf Q=\lambda\mathbf Z$. Compute its positive generator and $D=\lambda V^{-1}$ by ordinary ideal arithmetic. The rational prime is also recoverable from $ND$ on this polynomial prime range. The factor schedules and geometric orders can be fixed deterministically from $n,p$; the mark specifies their field coordinates.

For the visible family take the valuation-two part of $D$ to exponent one to obtain $H$. For the coprime family try the two possible large factors $B$. In each trial let $T_0$ denote this integral reference factor and use the marked ideal $T_0 I$. On the true trial it contains $w$ with cofactor $C$. Its prescribed Hermitian norm is $\lambda/\alpha$, and $(NC)^{2/n}$ has the fixed margin below two proved above. Even for the wrong bulk sign the ratio $(\lambda)/(\alpha T_0 I\overline{T_0 I})=C\bar C$ is the same, so every attempted search has the same cofactor budget. The fixed-slack quantum norm-completion algorithm has cost $n^{O(\log n)}\operatorname{poly}(S)$. Its Gaussian terminal norm at any genuine representation here is one: in physical coordinates a word of prescribed norm has $q_0=1$, so the shell proof makes it a signed axis; a nonunit Gaussian multiple would contradict its shortestness. One may equivalently take a single verified norm witness per terminal line. Repeat the finitely many trials until a certificate passes. The true trial succeeds with constant probability in each round. [Marked conversion](TRACE_BOUND_EXACT_SVP.md) · [Fixed-slack dyadic norm completion](DYADIC_NORM_COMPLETION.md) · [Gaussian line search](ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md)

The certificate itself uses no statistical promise. Given a proposed word $x\in I$, compute $A_x=(x)/I$ and verify $\alpha x\bar x=\lambda$. Check the squarefree valuations of $A_x$ and the indicated occupied, forbidden, paired and bulk sites. The field chart divided by $x$ now identifies the input exactly with $A_x^{-1}$ in metric $\lambda q_0$. For the visible test use $(t+1)^d>E^d p^4$. For the coprime test use
$$
        (t+1)^d>E^d p^2,\qquad
        (e'-k+1)^{d'}>E^{d'}p^{\,2d'/d+4}.
$$
These are exact integer comparisons. Together with the verified sites and the Vandermonde proof they certify the whole ball's integrality through $E$. At cap one, return the $2n$ signed rotations of $x$. HNF arithmetic, split-prime valuations and all comparisons have polynomial bit cost; the explicit root tables also have polynomial size.

## A fixed nonconstant metric and recognition at the split prime

Suppose the physical squared metric is $q_{\lambda h}$, where $h\in K^+$ is totally positive. If its shape $h$ is specified, divide $V$ by $h$ before recovering $\lambda$ and $D$. Prescribe $x\bar x=\lambda h/\alpha$ and use the same two possible reference factors. The word $w$ still has the residual cofactor $C$, and any solution of this true scalar has $q_0(x/w)=1$.

There is also an acquisition result with unknown $h$. Assume its valuations at all primes over the specified $p$ are equal; after rational rescaling this means that $h$ is a unit at every such prime. This is the precise primitivity condition used here. Allowing arbitrary valuations with only their minimum equal to zero would not identify $D$. For each $\mathfrak p\mid p$, set
$$
 v_{\mathfrak p}(D)=\max_{\mathfrak r\mid p}v_{\mathfrak r}(V)-v_{\mathfrak p}(V).
$$
One omitted site makes the formula exact. All other valuations of $D$ vanish by the model. The prime is public in this version or is deterministically regenerated. Thus $VD=(\lambda h)R$. Contract to the real subfield and apply the positive-generator trace list if $\operatorname{av}(h)/\operatorname{GM}(h)\le c_1<1.73345844$ for a fixed $c_1$. Verify each listed generator, run the reference-factor searches for all candidates, and accept a word only with the following certificate. [Positive scalar search and the cost of false candidates](TOWER_FRAME_METRIC_PERTURBATIONS.md)

In the chart of a proposed $x$, set $b=\alpha x\bar x$, verify the actual support of $A_x=(x)/I$ and the integer inequalities at cap $E$, and check $\operatorname{av}(b)\le E\min_\sigma\sigma b$ by exact real algebra or by positive semidefiniteness of the corresponding multiplication matrix. Every shortest physical word in that chart has coefficient energy at most $E$, since the chart unit is a competitor. The support proof puts all such words in $R$. Enumerate the integer coefficient vectors through $E$, multiply by $x$, and keep every tie at the lowest original energy. Any accepted candidate therefore certifies the original answer. Under $\operatorname{av}(h)\le E\min h$ the true branch passes. Repeating capped rounds until acceptance gives the zero-error expected bound on this promise. For any nonzero integral $v$, $q_h(v)\ge\operatorname{GM}(h)$ by AM–GM and $|N_Kv|\ge1$. The upper bound $q_h(1)=\operatorname{av}(h)$ shows that the same $\Theta(n/L)$ normalized comparison holds whenever the displayed mean-to-geometric-mean bound does.

For a specific fixed shape, take $h=|1-(3/5)\zeta|^{-2}$ and $E=4$. To enforce the prime-unit condition in either interval, omit primes dividing $5(5^n+3^n)$. There are $O(n)$ such rational primes by the size of this integer, far fewer than $T/(n\log T)$ in either case. The true coordinate-energy ratio is strictly below four, and the mean-to-geometric-mean ratio tends to $25/16$. The full minimizing orbit in the physical chart is $\{\zeta^i(1-\zeta):0\le i<2n\}$ for all dyadic $n\ge16$ satisfying the certificate, so the recovered unit is strictly longer than the answer. [Exact metric and orbit calculation](TOWER_FRAME_METRIC_PERTURBATIONS.md#a-dense-metric-whose-complete-minimizing-orbit-differs-from-the-acquired-one)

The earlier visible-prime ensemble attains order $n/(\log n)^4$ on almost all of its masks via a reverse Minkowski count. Here two explicit geometric-window tests apply to every allowed mask. Grouped hidden towers offer many conductor stages at a different parameter range. The present large bulk has only one hidden sign and an inexpensive two-choice search. Arbitrary split-prime ideals need not have either of the indicated missing windows. [Random visible denominator theorem](VISIBLE_DENOMINATOR_SHORTEST_FRAMES.md) · [Grouped deterministic towers](CERTIFIED_SPLIT_TOWER_NEAR_LINEAR.md)

## Exact finite parameter checks

At $n=2^{24}$ the replay certifies the following instances in their actual prescribed prime intervals. It verifies each prime by a Lucas certificate with the full factorization of $p-1$, the primitive $2n$-th root, the exact guard inequalities, the residual norm bound, and $p\nmid5(5^n+3^n)$. The entries in the last column are exact squared coefficient minimum divided by the squared determinant root.

| Construction | $E$ | $p$ | Main guard $t$ | Fine bits | Normalized coefficient minimum |
|---|---:|---:|---:|---:|---:|
| Visible part | 1 | 1,107,296,257 | 183 | 2,730 | $p^{261757/1048576}$ |
| Coprime to conjugate | 1 | 719,763,219,656,212,481 | 171 | 4,096 | $p^{1052501/8388608}$ |
| Coprime to conjugate | 4 | 10,983,170,899,969 | 171 | 4,096 | $p^{1052501/8388608}$ |

In the last row $d'=1024$, the fine guard has length $12,288$, and the deterministic cap certifies the nonaxis dense-metric answer above. The two coprime rows have one further bulk sign. The calculation uses the count of the explicitly described sites at degree $2^{24}$. The same executable independently exhausts the full rational coset space for smaller guards and performs a full finite Fourier round trip at degree $16,384$. It does not implement the quantum chart search. [Exact standard-Python replay](../code/experiments/guarded_tower_orientations.py)
