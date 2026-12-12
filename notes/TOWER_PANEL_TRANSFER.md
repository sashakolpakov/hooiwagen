# Selecting a tower line using an approximate cofactor

An auxiliary ideal can reveal the direction of a shortest vector even when it excludes that vector. At each conductor edge the algorithm searches for lines in the auxiliary ideal, intersects those lines with the original lattice, and passes residual prime information to the next edge. Its cost is quasipolynomial under a bound on the **largest loss at one edge**. The product of the losses can grow polynomially in the degree. The original isometry fold keeps a single child. Here several candidate field lines can survive, with a bound on the total branching. [Original symmetry theorem](CONDUCTOR_FOLD.md)

## The guarantee

Let $K=K_0=\mathbb Q(\zeta_{2n})$ for dyadic $n\ge 2$, with $K_j=\mathbb Q(\zeta_{2n}^{2^j})$ down to $K_s=\mathbb Q(i)$. Write $O_j$ and $n_j=n/2^j$ for the integer rings and degrees. The rank-one input is a fractional $O_0$-ideal $I$ with integral metric $q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n$, where $\alpha$ is totally positive. Equivalent integer basis and scalar-action data also suffice. Supply an integral ideal $T$ of $O_0$, called the panel, and fix a rational $1<c<\sqrt e$. The unit ideal is an allowed panel.

For a prospective nonzero word $f\in I$, define its cofactor $\mathfrak a=(f)I^{-1}$ and the logarithmic discrepancy
$$
 E(T,\mathfrak a)=\sum_{\mathfrak p}|v_{\mathfrak p}T-v_{\mathfrak p}\mathfrak a|\log N\mathfrak p
 =\log\frac{NT\,N\mathfrak a}{N(T+\mathfrak a)^2}.
$$
At each level put $\beta_j=\operatorname{Tr}_{K/K_j}(\alpha f\bar f)/[K:K_j]$, $b_j=(N_{K_j/\mathbb Q}\beta_j)^{1/n_j}$, and $\delta_j(f)=b_{j+1}/b_j$. Taking the arithmetic mean in each pair of embeddings gives $\delta_j\ge1$. At the last level $b_s=q(f)$. These parameters describe the guarantee. The search never uses the unknown $f$ to form its queries.

**Theorem.** Given a cap $B$, the algorithm finds an original nonzero word of energy at most $q(f)$, with bounded error, whenever $q(f)\le B$ and
$$
             \max_{j<s}\delta_j(f)\;\exp\!\big(2E(T,\mathfrak a)/n\big)\le c.                 \tag{1}
$$
For $n=2$ use binary reduction directly. If a global minimum satisfies (1), an initial cap from any nonzero basis vector suffices to recover the exact minimum. A list of input-generated panels costs the sum of their search costs.

## The line search on the auxiliary ideal

At a node write $D$ for the current field degree, $L$ for the original lattice restricted to the current field line and $T_0$ for the current panel. Use the original metric on the auxiliary lattice $L T_0$. For a lattice of integer rank $d$, write $g(L)=(\det G_L)^{1/d}$. The intrinsic binary-form algorithm lists every saturated line over the half-degree field $F$ with squared normalized determinant at most $c\,g(L T_0)$. It factors one nonzero homogeneous binary form of degree $O_c(\log(D+2))$ and can verify the determinant bound on each resulting line. [Binary-form construction and intrinsic line test](BINARY_FORM_DESCENT.md#intrinsic-line-bound-and-an-example)

For every listed rational line $W$, take the **original** child $C=L\cap W$. Discard it if $g(C)>B$. Rank-one arithmetic–geometric mean gives $q(x)\ge g(C)$ for every nonzero $x\in C$. At degree two compute the shortest word in the original child by binary reduction. This use of a rational line allows $f\notin LT_0$.

To prove that the correct line is listed, write $L=f\mathfrak a_0^{-1}$ on the path through $f$. This identification is only for the proof. Then $LT_0=fJ$ with fractional coefficient ideal $J=T_0\mathfrak a_0^{-1}$. Its intersection with $Ff$ is $f(J\cap F)$. For a base prime $\mathfrak q$ of $F$, put $u_{\mathfrak p}=v_{\mathfrak p}J$, and let $e_{\mathfrak p},d_{\mathfrak p}$ be the relative ramification index and residue degree. The contraction $J\cap F$ has exponent
$$
               h_{\mathfrak q}=\max_{\mathfrak p\mid\mathfrak q}
                                  \left\lceil u_{\mathfrak p}/e_{\mathfrak p}\right\rceil .
$$
On a half-degree edge one has
$$
 \sum_{\mathfrak p\mid\mathfrak q}d_{\mathfrak p}(e_{\mathfrak p}h_{\mathfrak q}-u_{\mathfrak p})
 \le \sum_{\mathfrak p\mid\mathfrak q} d_{\mathfrak p}|u_{\mathfrak p}|.
$$
At a split prime the left side is $|u_1-u_2|$, at an inert prime it is zero, and at a ramified prime it is zero or one according to parity. These identities hold for negative valuations as well.

In the coefficient power basis of a dyadic cyclotomic ring the normalized trace metric has identity Gram matrix. Thus the squared normalized determinant of $fJ$ is $b_j (NJ)^{2/D}$, including for a fractional $J$. At the next level it is $b_{j+1} N(J\cap F)^{4/D}$. Dividing and using the preceding valuation inequality proves
$$
       \frac{g(LT_0\cap Ff)}{g(LT_0)}
             \le \delta_j(f)\,\exp\!\big(2 E(T_0,\mathfrak a_0)/D\big).          \tag{2}
$$

## Transferring the discrepancy

For each returned original child compute the integral ideal $A=(C O_j)L^{-1}$, in any common coefficient chart for the two full lattices. On the correct line, if $C=f\mathfrak a_1^{-1}$ over $F$, then $\mathfrak a_0=A(\mathfrak a_1 O_j)$. Form $V=(T_0 A^{-1})\cap O_j$, and let $v_{\mathfrak q}$ denote the exponent of $\mathfrak q$ in the relative ideal norm $N_{K_j/F}V$. Make just **two** child panels. Use $\lfloor v_{\mathfrak q}/2\rfloor$ at all primes for the first, and $\lceil v_{\mathfrak q}/2\rceil$ at all primes for the second.

Indeed $v_{\mathfrak q}=\sum_{\mathfrak p\mid\mathfrak q}d_{\mathfrak p}(v_{\mathfrak p}T_0-v_{\mathfrak p}A)_+$. The positive-part function is 1-Lipschitz. The corresponding true exponents are the nonnegative integers $e_{\mathfrak p}v_{\mathfrak q}\mathfrak a_1$, and $\sum_{\mathfrak p\mid\mathfrak q}d_{\mathfrak p}e_{\mathfrak p}=2$. Consequently
$$
 \sum_{\mathfrak q}\left|v_{\mathfrak q}/2-v_{\mathfrak q}\mathfrak a_1\right|\log N\mathfrak q
                  \le \tfrac12 E(T_0,\mathfrak a_0).
$$
For an integer truth and a half-integer prediction the average of the floor and ceiling errors equals the error at the midpoint. The two whole panels therefore include one with $E(T_1,\mathfrak a_1)\le E(T_0,\mathfrak a_0)/2$. The degree also halves. The normalized error $2E/D$ never increases along at least one live path. Equation (2) and induction prove (1).

## Total cost

At each retained node there are at most $O_c(\log(D+2))$ lines and at most two panels per line. The total number of nodes, including unsuccessful branches, is $\exp(O_c(\log n\log\log(n+2)))$. The per-node quantum short-form call has polylogarithmic auxiliary ring rank and quasipolynomial cost. Allocate its failure probability across the entire node bound. [Short-form runtime and basis refresh](BINARY_FORM_DESCENT.md#descent-and-total-running-time)

Each child panel has log norm at most its parent's, since rounding up half of a positive integer never exceeds that integer. Its primes contract from the original panel. A supplied factorization suffices for the updates. Alternatively quantum integer factorization of the written norm and polynomial factorization of the cyclotomic polynomial modulo its rational prime factors give the required support, with ordinary ideal arithmetic supplying the exponents. With $T=(1)$ no finite-prime operations are required beyond the original lattice intersections.

For a retained original child of degree $m$, the determinant is at most $B^m$. Refresh its basis in the original coordinates by exact LLL. Positive integral prefix Gram determinants and the LLL inequalities bound the bit lengths of the reduced Gram entries polynomially in $m$ and $\log B$. The original Gram inverse then bounds the original coordinate bit lengths. A nonzero refreshed basis element identifies the line with its current field by rational linear algebra against its scalar orbit. Multiplying by a panel adds index at most $NT$. These bounds control the descriptions at every node directly in the original input and avoid repeated growth in bit length along the tower.

The algorithm provides no general guarantee that a polynomial or quasipolynomial input list of panels attains (1). The maximum in (1) can also exceed $c$ for a proposed target even when its cofactor is known.

## Signed transfer of the relative norm

Choose a stopping field $E=K_s$ of degree $h=n_s$, between $2$ and $n$. The following variant charges the finite-prime error only where it changes the determinant ratio of a conductor edge. It permits $h$ polylogarithmic in the input length.

Use additive notation for formal ideals. At a visited node of level $j$, store a finitely supported rational divisor $S_j$, with $S_0=v(T)$. For each $t=k/2^j$, $0\le k<2^j$, use the fractional ideal with exponents $\lfloor S_j(\mathfrak p)+t\rfloor$ as the panel for the ordinary intrinsic line list. For every resulting line form the original child $C$ and $A_j=(CO_j)L^{-1}$ as above. Transfer the **unrounded** divisor by
$$
 S_{j+1}=\tfrac12 N_{K_j/K_{j+1}}(S_j-v(A_j)),\qquad
 (NS)(\mathfrak q)=\sum_{\mathfrak p\mid\mathfrak q}d_{\mathfrak p}S(\mathfrak p).
$$
Its denominator divides $2^{j+1}$. The update depends only on the original child and the divisor at its parent. If two offsets yield the same line they may share the child.

For a prospective word $f$, define the signed divisor
$$
 U_j=2^{-j}N_{K/K_j}\big(v(T)-v(\mathfrak a)\big).
$$
At a split prime $\mathfrak q$ of $K_{j+1}$, write $u_+,u_-$ for the two entries of $U_j$ above it. At a ramified prime use $u$ for the single entry. Put
$$
 V_j=\sum_{\mathfrak q\ {\rm split}}|u_+-u_-|\log N\mathfrak q+
     \sum_{\mathfrak q\ {\rm ramified}}\operatorname{dist}(u,2\mathbb Z)\log N\mathfrak q .
$$
The search recovers a word of energy at most $q(f)$ if $0<q(f)\le B$ and
$$
             \delta_j(f)\exp(2V_j/n_j)\le c \qquad(0\le j<s).
$$
There is no condition at or below the stopping field. The algorithm constructs its queries using the supplied panel, the computed original children, and the finite offset grids.

Indeed, write $L=f\mathfrak a_j^{-1}$ on the path of $f$. The identity $\mathfrak a_j=A_j(\mathfrak a_{j+1}O_j)$ and the degree-two norm of an extended ideal give $S_j-v(\mathfrak a_j)=U_j$ by induction. At offset $t$ the local discrepancy exponents of the actual fractional panel are therefore $\lfloor U_j(\mathfrak p)+t\rfloor$. At a split prime the exact log-index contribution in the line determinant ratio is the absolute difference of the two rounded exponents times $\log N\mathfrak q$. For any $2^{-j}$-integral $u$, the mean of $\lfloor u+t\rfloor$ on the grid is $u$. The two rounding functions preserve their ordering for every **common** $t$, so the mean absolute difference is $|u_+-u_-|$. At an inert prime the contribution is always zero. At a ramified prime it is the parity of the rounded exponent times $\log N\mathfrak q$, also for negative exponents. Linear interpolation of parity between consecutive integers gives grid mean $\operatorname{dist}(u,2\mathbb Z)$. Thus one of the input offsets has total finite log-index contribution at most $V_j$. For its panel $T_t$ the determinant calculation above gives
$$
       g(LT_t\cap K_{j+1}f)/g(LT_t)\le\delta_j(f)\exp(2V_j/n_j).
$$
The intrinsic list includes the line, and intersecting it with the original lattice retains $f$.

These tests are invariant under multiplying the input panel by any fractional ideal extended from $E$. At level $j$, this translates $U_j$ by the integral extension of the same bottom ideal. It adds equal entries at a split pair, an even entry at a ramified prime, and contributes nothing at an inert prime. In particular $T=(1)$ incurs zero finite loss throughout the searched tower whenever $\mathfrak a$ extends from $E$, however large its norm. At the Gaussian bottom this applies to all extended Gaussian fractional ideals as shifts of the panel.

For the height bound let $H_j=\sum_{\mathfrak p}|S_j(\mathfrak p)|\log N\mathfrak p$. On a retained edge, Fischer's determinant inequality for $CO_j=C+\zeta C$ gives $N A_j=[L:CO_j]\le(g(C)/g(L))^{n_j/2}\le B^{n_j/2}$. The two summands have the same metric determinant, $g(C)\le B$, and integrality of the original Gram gives $g(L)\ge1$. The norm map contracts weighted absolute mass, so $2H_{j+1}\le H_j+\log N A_j$, and hence
$$
                 2^j H_j\le H_0+j(n/2)\log B.
$$
Every nonzero entry of $S_j$ has magnitude at least $2^{-j}$. The sum of the log norms of its support primes is consequently at most $2^jH_j$. A rounded panel has total absolute logarithmic mass at most $(1+2^j)H_j$, bounding both its integral numerator and denominator. Factor any new support from $A_j$ with the same quantum integer factorization and residue-polynomial arithmetic as for the initial panel. Rational Gram denominators may be cleared for each intrinsic list, since its criterion is invariant under uniform metric scaling.

There are at most $2^j$ panel queries per visited node and $O_c(\log(n_j+2))$ lines per query. The total number of calls is $\exp(O_c(\log^2(n+2)))$, including unsuccessful branches. At degree $h$ use exact SVP on the original child. For example, a $3/4$-LLL basis gives $\|b_i^*\|^2\ge 2^{-(h-1)}\|b_1\|^2$. Exact enumeration through $\|b_1\|^2$ visits $2^{O(h^2)}$ nodes with polynomial cost per node. Thus polylogarithmic $h$ preserves quasipolynomial bit cost. Amplify the short-form and factorization calls against the total call bound.

At a fixed margin one can also reduce the number of offset trials. Choose fixed rational $c<c'<\sqrt e$ and run the intrinsic list at $c'$. At any edge meeting the displayed hypothesis, Markov's inequality gives probability at least $\log(c'/c)/\log c'>0$ that a uniform grid offset meets the looser line gate. Sampling independent offsets at each of $s$ levels gives the whole path inverse-polynomial probability. A polynomial number of repetitions suffices at constant confidence. Alternatively $O_{c,c'}(\log((s+1)/\epsilon))$ offsets per level cover the fixed target path with probability at least $1-\epsilon$, since the unrounded divisor on that path is independent of all those choices.

## Selecting the exceptional prime ideals from rational data

A list of rational primes suffices when the cofactor has few exceptional valuations above it. One input-only choice of this list is to factor the absolute norms of the nonzero input basis vectors in any fixed coefficient chart after clearing denominators. The algorithm can include norms of further computed vectors. Let $\mathcal P$ be the resulting set, let $k$ be an enumeration budget, and keep the stopping field $E$. Factor each $p\in\mathcal P$ in $O_K$ and place all the prime ideals above it in a common list. Splitting in the upper field can give up to $n$ different choices for one rational prime.

Suppose a minimum $f$ of energy at most $B$ has the following property. After subtracting the extension of one divisor of $E$ from $v(\mathfrak a)$, the result is supported at most at $k$ upper prime ideals, all over $\mathcal P$. Assume also $\delta_j(f)\le c$ at each searched edge. Then the input list yields a shortest vector in quasipolynomial time for polylogarithmic $k$ and a polynomial-size list of written rational primes. The vector, the divisor of $E$, the exceptional prime ideals, their orientations, and their exponents are all unnecessary as inputs.

Indeed, $N\mathfrak a\le(B/g(I))^{n/2}\le B^{n/2}$ by the mean inequality on $f\bar f\alpha$. Hence all true exponents lie in $[0,V]$ for $V=\lfloor n\log_2 B/2\rfloor$ (a larger integer bit-length bound suffices). For any prime of $E$, all the ramification indices above it equal some $e\le n$. If at least one upper valuation is matched by the extended divisor, its lower exponent times $e$ lies in $[0,V]$. If none is matched, set that lower exponent to zero. This cannot increase the number of exceptions and leaves the same upper support available. Thus it suffices to take signed residual exponents in $[-V,V]$. Enumerate at most $k$ prime ideals and these exponents to construct fractional starting panels, clearing rational denominators for each line query as above. The correct panel differs from $\mathfrak a$ by an extended ideal, so all $V_j$ vanish. With $m=|\mathcal P|$ the number of panels is at most $(1+2Vnm)^k$, by encoding each as a sequence of up to $k$ signed prime powers with a null choice. The preceding height proof applies with $H_0$ the total absolute log mass of the fractional starting panel. Each original word returned is verified in $I$.

This permits different input rows to supply different rational primes. The proof does not establish that their norms contain the exceptional rational primes on an arbitrary input.

## A growing ratio with strong coupling at every large conductor edge

Let $n=2^k\ge2$, let $\zeta=\zeta_{2n}$, and give $R_n=\mathbb Z[\zeta]$ the integral metric
$$
 q_n(f)=\frac1n\operatorname{Tr}_{K_n/\mathbb Q}(\alpha_n f\bar f),
 \qquad \alpha_n=\prod_{j=0}^{k-1}(3+\zeta^{2^j}+\zeta^{-2^j}).
$$
Every factor is totally positive. The normalized trace picks out the constant coefficient in the power basis, so the unweighted metric $q_0(f)=\operatorname{Tr}(f\bar f)/n$ is the squared coefficient length. The minimum of $q_n$ is $3^k$, attained exactly by the signed monomials.

To prove the minimum, write $\pi=1-\zeta$ and $v_\pi(\pi)=1$. The prime 2 is totally ramified, with $(2)=(\pi)^n$. For a nonzero integral $z$ of valuation $t$,
$$
 q_0(z)\ge m_n(t)=4^{\lfloor t/n\rfloor}\,2^{\operatorname{popcount}(t\bmod n)} .
$$
Indeed divide first by $2^{\lfloor t/n\rfloor}$. In $\mathbb F_2[X]/(X^n+1)$, valuation is now exact divisibility by $T=1+X$. Put $h=n/2$ and split the word as $a+X^h b=(a+b)+T^h b$, with both parts of degree less than $h$. At valuation $t<h$, the parity weight is at least that of $a+b$, of exact valuation $t$. At valuation $h\le t<n$, $a=b$ and the weight doubles that of $b$, of exact valuation $t-h$. Induction gives $2^{\operatorname{popcount}(t)}$ as the lower bound on the parity weight. All odd coefficients contribute at least one to $q_0$.

For a subset $S\subseteq\{0,\ldots,k-1\}$ put $u=\sum_{j\in S}2^j$ and $W_u=\prod_{j\in S}(1+\zeta^{2^j})$. The valuation of each factor is $2^j$, since its absolute norm in $K_n$ is $2^{2^j}$ and all primes over 2 coincide. Each binary subset sum gives a distinct coefficient of $W_u$, so $q_0(W_u)=m_n(u)$. Expanding $3+z+\bar z=1+|1+z|^2$ on the unit circle now gives, for $s=v_\pi(f)$,
$$
 q_n(f)=\sum_{u=0}^{n-1}q_0(W_u f)\ge A(s),\qquad
 A(s)=\sum_{u=0}^{n-1}m_n(s+u).
$$
Here $A(0)=3^k$ and $A(s+1)-A(s)=m_n(s+n)-m_n(s)=3m_n(s)>0$. At $f=1$ equality holds throughout, as it does for any signed monomial. Conversely equality requires $s=0$, and then equality in the $u=0$ term requires $q_0(f)=1$.

Write $g(L)=(\det G_L)^{1/\operatorname{rank}_{\mathbb Z} L}$. In this chart $g(L_n)=|N_{K_n/\mathbb Q}\alpha_n|^{1/n}$, since the metric matrix is multiplication by $\alpha_n$ in an orthonormal power basis. The saturated line through $1$ over the half-degree field is $R_{n/2}$, whose restricted metric is $3q_{n/2}$ by relative normalized trace. Use $\alpha_1=1$ if referring to degree one. Write $\lambda=(3+\sqrt5)/2$. The geometric mean of $3+\zeta+\zeta^{-1}$ equals
$$
       H_n=\lambda(1+\lambda^{-n})^{2/n},
$$
by $3+\zeta+\zeta^{-1}=(\lambda+\zeta)(\lambda+\zeta^{-1})/\lambda$ and $\prod_{\xi^n=-1}(\lambda+\xi)=\lambda^n+1$ for even $n$. Thus $g(\mathrm{child})/g(\mathrm{parent})=3/H_n<3/\lambda<6/5<\sqrt e$ on every edge, including after rescaling either inherited metric and its child by the same factor. But
$$
 \frac{\mu(L_n)}{g(L_n)}
 =\prod_{r=1}^{k}\frac3{H_{2^r}}
 =\Theta\!\left(n^{\log_2(3/\lambda)}\right).
$$
The correction to $(3/\lambda)^k$ has logarithm $-\sum_{r=1}^k2^{1-r}\log(1+\lambda^{-2^r})$, bounded uniformly. At $n=2$, $\alpha_2=3$, $H_2=3$, and the ratio is one. Degree two can be solved directly.

For the actual even/odd decomposition $x=a+\zeta b$, put $\eta=\zeta^2$. The equal diagonal blocks are $3G_{n/2}$ and the cross block acts by multiplication by $1+\eta$, or its conjugate, relative to $G_{n/2}$. The operator norm after normalizing the equal diagonal blocks is $2\cos(\pi/n)/3$. This exceeds $1/2$ for $n\ge8$. Even allowing another integral scalar-compatible splitting cannot restore the weak-edge certificate here. A successful splitting would put a minimum in a pure child. Every minimum is a signed monomial. That child's field line and its $\zeta$-translate must therefore be the canonical pair of even and odd field lines, whose normalized coupling is independent of bases on those lines.

The rank-one conductor isometry test also fails for $n\ge4$. Let $\sigma(\zeta)=-\zeta$ and $\beta=3+\zeta+\zeta^{-1}$. Since $\alpha_n/\beta$ belongs to the fixed field, a scalar-twisted $\sigma$-isometry of $R_n$ would give $(\beta)=(\sigma\beta)=(6-\beta)$. Its scalar must be a unit to preserve $R_n$, and the isometry preserves the ideal of the metric weight. This equality would force every prime dividing $\beta$ to divide 6. At the dyadic prime $\beta\equiv1$. At a prime over 3, vanishing would give $\zeta^2=-1$. The reduction of $\zeta$ has order $2n$ because its $n$-th power is $-1\ne1$ in characteristic three and $2n$ is dyadic. Finally all the real values of $\beta$ exceed 1, so $\beta$ is a nonunit. This is a contradiction.

After an arbitrary integral unimodular change of coordinates, give the solver the transformed Gram matrix **and** transformed scalar action. At each edge the intrinsic binary-form algorithm with $c=6/5$ lists every saturated half-field line of squared normalized determinant $\le c\,g(\mathrm{parent})$, without knowing a minimum or the hidden chart. The preceding calculation exhibits one retaining a minimum at every stage on the winning path. Filter the returned lines by this intrinsic bound and minimize over degree-two leaves. There are $O_c(\log(n+2))$ lines per call and $O(\log n)$ levels. Even off the winning path the child's $g$ is bounded by $c^{\log_2 n}g(L_n)$, so reduced bases have polynomial bit height in the original input by the integral Gram determinant bound. Amplifying the bounded-error calls over the tree yields quasipolynomial total time on this family.

## Arithmetic replay in degree 128

Take the coefficient metric on the split prime ideal
$P=\{f:f(3567123032)=0\bmod 5233184513\}$ in $\mathbb Z[X]/(X^{128}+1)$.
The shortest row of the initial native LLL basis has squared length 8. The replay sets the improvement cap to 7, changes the chosen root by successive odd powers, and tests only rows strictly above this cap as sources. For each such row in the range $(7,14]$ it computes a norm test, then tries exact division by signed odd binomials.

The first successful longer source has squared length 10. It occurs in the chart with exponent 89 at row 125 (numbering from zero). Division by $1+X^{61}$ gives an integral $f\in P$ of squared length 7. This binomial has absolute norm 2. Consequently the unmodified panel $T=(g)P^{-1}$ constructed from the longer row $g$ has discrepancy $E(T,(f)P^{-1})=\log 2$. The auxiliary ideal $PT=(g)$ excludes $f$, since the inverse of this binomial is fractional.

For this same $f$, form the Gram determinant $D_j$ of the vectors $X^{2^j i} f$ for $0\le i<n_j$. The replay checks $28^{n_j}D_{j+1}^2<43^{n_j}D_j$ at every edge by integer arithmetic. This gives $\delta_j<43/28$. The inequality $4(5\cdot43)^{128}<(8\cdot28)^{128}$ includes the entire discrepancy cost, so the longer row's panel qualifies for (1) at $c=8/5$. Exact factorization and modular polynomial gcds recover the two foreign prime ideals in the witness. A separate enumeration using only $P$ excludes every nonzero word of squared length at most 6.

The schedule inspected 5,758 rows and tried 112,446 signed binomial divisions. The same exponent-89 chart contained five minimum rows. The schedule endpoint was chosen after studying this instance. This replay certifies panel acquisition from a longer row and checks the theorem's hypotheses in exact arithmetic. It uses binomial division to recover the word. [Longer-row replay](../code/experiments/nonminimal_panel_replay.py)

A second replay uses the exponent-3 chart to recover a different minimum. Along that word's principal ideal the global ratio exceeds 1.7428 and every edge ratio is below 1.3035. It also checks the Riesz family at degrees 32 and 64, where the corresponding global ratios exceed 1.7059 and 1.9548 and every edge passes $6/5$. [Tower determinant replay](../code/experiments/tower_line_heights.py)

The same longer-row example also meets a deterministic recovery theorem for arbitrary dyadic binomial products in a general invariant metric. [Dyadic anchor recovery](DYADIC_ANCHOR_RECOVERY.md)
