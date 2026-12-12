# Local Hermite interpolation: radius, agreement and the first filtration slope

Alexander Kolpakov

The [unknown-divisor decoder](SHIFTED_REAL_UNKNOWN_DIVISOR.md) tests all large matching divisors in one polynomial module. It does not enumerate their masks. This audit verifies its determinant accounting and gives an exact limitation of the resulting whole-module bound: on the hidden-thinning family, a fixed positive relative RMS radius requires almost complete prediction of the mask. At a shrinking radius, uniform multiplicities do work. These statements concern that bound; a smaller first filtration slope is a separate, input-computable source of improvement.

## 1. The charged interpolation inequality

Let $K=\mathbb Q(\zeta_{2n})$, $F=K^+$ and $m=n/2$. Write $\mathfrak a$ for a fractional $O_F$-ideal, $t\in F$ for the center, and $u$ for a totally positive metric weight. Set
\[
 \kappa=(N_F\mathfrak a)^{1/m}(N_Fu)^{1/(2m)},\qquad
 \|x-t\|^2=\operatorname{av}_F(u(x-t)^2).
\]
Fix $k\ge1$, $0<r<1$, and a positive rational squared radius $R^2$. On
$M_0=\bigoplus_{j=0}^k\mathfrak a^{-j}T^j$, use the translated Hermite metric from the [shifted decoder](SHIFTED_REAL_IDEAL_DECODING.md). Its evaluation majorant is
\[
 E_k(c,r)=(1-r^2)^{-1/2}
 \left(c\sqrt{\frac{2e}{kr(1+r)}}\right)^k
 \left(\prod_{j=0}^k j!\right)^{1/(k+1)},\qquad c=R/\kappa.
 \tag{1}
\]
This bounds the squared normalized determinant times the geometric mean of the squared local evaluation norms.

Suppose $M\subset M_0$ has finite ordinary index $\Delta$. Extend the modules to $O_K$ before applying the marked filtration. Their ordinary index is $\Delta^2$, so the squared normalized determinant increases by
$\Delta^{2/[m(k+1)]}$. If evaluation at a candidate $x$ lands in an integral $F$-ideal of norm at least $A$, every nonzero evaluated subideal has squared normalized determinant at least $A^{2/m}$. Consequently the sufficient whole-module condition is
\[
 E_k(R/\kappa,r)\Delta^{2/[m(k+1)]}<A^{2/m},
\]
or, equivalently,
\[
 \log A-\frac{\log\Delta}{k+1}>
                   \frac m2\log E_k(R/\kappa,r).
 \tag{2}
\]
Semistability and the saturated evaluation-kernel quotient then force the same first filtration term to vanish at every eligible candidate. Factoring one nonzero polynomial in that term gives at most $k$ candidates. Exact membership, residue and radius tests recover the whole eligible list.

For fixed $k$, explicitly written coefficient ideals, constraints and centers have polynomial arithmetic cost, followed by the existing zero-error expected quantum filtration. With variable $k$, its stated rank dependence is
\[
 2^{\,O(((k+1)^2\log n+(k+1)^4)^2)}
        \operatorname{poly}(\text{written module bits}).
\]
Polylogarithmic $k$ is therefore quasipolynomial, but arbitrary growing degree is not free. Binary multiplicities may also create ideals with very large written norms: their actual representation and construction costs must be charged. [Filtration rank bound](../../research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean#L53) · [Zero-error evaluation audit](SHIFTED_REAL_PROFILE_AUDIT.md#completeness-and-error-model)

## 2. Unknown divisors and overlapping predictions

For a written integral ideal $Q$ and $0\le l\le k$, take coefficient ideals
$\mathfrak a^{-j}Q^{(l-j)_+}$. Then
\[
 \Delta=(N_FQ)^{l(l+1)/2}.
\]
For $x\in\mathfrak a$, let $D=(x)\mathfrak a^{-1}+Q$. Prime by prime, each evaluated term has valuation at least
$jv(D)+(l-j)_+v(Q)\ge lv(D)$. Thus $M(x)\subseteq D^l$. No factorization of $Q$ or enumeration of its divisors is needed to construct this module.

For $k=256,r=999/1000$, the finite Hermite certificate gives $E_k(5/4,r)<1$. Writing $X=(N_FQ)^{1/m}$ and $Y=D_0^{1/m}$, (2) therefore proves the radius
\[
 R\le \frac54\kappa\,
        Y^{2l/k}X^{-l(l+1)/[k(k+1)]}
 \tag{3}
\]
for all candidates with $N_FD\ge D_0$. This is the claimed unknown-divisor guarantee.

For residue predictions, locally trivialize $\mathfrak a$. A prediction $a$ modulo $\mathfrak p$ of multiplicity $s$ imposes Hasse-derivative conditions with orders $(s-j)_+$. Taylor expansion proves evaluation divisibility by $\mathfrak p^s$ on a match, including in small characteristic. For $s\le k$, its index is at most $(N\mathfrak p)^{s(s+1)/2}$. HNF intersections give the actual index, which can be smaller than the product of these bounds.

At a repeated prime, matched conditions from an intersection certify the **maximum** valuation, not their sum. For example, the constant polynomial $p^2$ belongs to both $(p^2,T)$ and $(p^2,T-p)$, but its value at $x=p^2$ has valuation two, not the sum of the two partial match depths, $2+1$. Distinct primes can be multiplied. A product construction at one prime needs its own index accounting.

There is also an existing safe skip for full residue menus. If $k<N\mathfrak p$, order-zero conditions modulo $\mathfrak p^s$ at $k+1$ distinct residues have an invertible local Vandermonde matrix. They force every coefficient into $\mathfrak p^s$. This common ideal contributes equally to the determinant cost and the evaluation divisibility. Independently adding more such full menus creates no surplus in (2). At odd primes of this real dyadic field, $N\mathfrak p=p^f\equiv\pm1\pmod{2n}$, so $N\mathfrak p\ge2n-1$. The observation therefore applies to every odd full menu at polylogarithmic degree for large $n$. Dyadic places and correlated constraints require separate treatment. [Earlier full-menu argument](../../SATURATED_BINOMIAL_SLOPE_MENUS.md#a-safe-skip-before-the-three-auxiliary-registers)

## 3. An exact mask-error identity

Here is a controlled subfamily of hidden thinning. Let $\mathfrak q_1,\ldots,\mathfrak q_N$ be distinct real primes of norm $p$, where $N=\Theta(n)$ and $p$ is polynomially bounded with $\log p=\Theta(\log n)$. A mask $S$ has $K_0=\theta N$ selected sites, with $\theta$ bounded away from zero and one. Choose a totally positive $\beta$ with
$v_{\mathfrak q_i}(\beta)=2\,1_S(i)$ and put
\[
 \mathfrak a=(\beta)\prod_{i\in S}\mathfrak q_i^{-2},
 \qquad G=\mathrm{GM}(\beta),\qquad
 \kappa=G p^{-2K_0/m}.
 \tag{4}
\]
The metric weight for this real-value problem is one. The ideal $\mathfrak a$ is a unit at all these sites. CRT and rational embedding approximation allow $G=\Theta(1)$ and uniformly bounded positive embeddings of $\beta$ with polynomial bit height, for every mask. This does not make the full ideals or Grams indistinguishable. [Hidden-thinning construction](LEARNED_SPECTRAL_LEVEL_SETS.md#what-the-input-reveals-about-the-starting-word)

For nonnegative integers $s_i$, impose zero-prediction coefficient conditions
\[
 c_j\in\mathfrak a^{-j}
         \prod_i\mathfrak q_i^{\,2(s_i-j)_+}.
 \tag{5}
\]
First suppose $0\le s_i\le k$. The coprime coefficient conditions give exactly
\[
 \log\Delta=\log p\sum_i s_i(s_i+1),\qquad
 \log A=2\log p\sum_{i\in S}s_i,
 \tag{6}
\]
where $A$ is the norm of the certified divisor supported on these sites. At selected sites every term has valuation at least $2s_i$; at unselected sites the coefficient of $T^k$ gives valuation zero. A single coefficient also attains the claimed local minimum.

Write $b_i=s_i/k$ and $\delta^2=\sum_i(b_i-1_S(i))^2$. Direct expansion gives the exact identity
\[
 \frac{\log A-\log\Delta/(k+1)}{k\log p}
 =K_0-\delta^2-\frac1{k+1}\sum_i b_i(1-b_i).
 \tag{7}
\]
Thus soft multiplicities pay for squared mask-prediction error as well as a finite-degree term.

The Mehler expression has the following uniform lower bound, for every $k\ge1$, $c>0$ and $0<r<1$:
\[
                 E_k(c,r)\ge c^k e^{-k/e}.
 \tag{8}
\]
Indeed $(1-r^2)^{-1/2}\ge1$, $r(1+r)\le2$, and $\log(j!)\ge j\log j-j$. Therefore
\[
 \log(E_k/c^k)
 \ge \frac1{k+1}\sum_{j=1}^k j\log(j/k)
 \ge-\frac{k^2}{e(k+1)}\ge-\frac ke,
\]
using $x\log x\ge-1/e$ on $[0,1]$.

Substitute (4), (7) and (8) into (2). A necessary condition for this sufficient whole-module test, using the displayed divisor norm $A$, is
\[
 \boxed{\quad
 \delta^2+\frac1{k+1}\sum_i b_i(1-b_i)
 <
 \frac{m}{2\log p}
       \left(\log\frac G R+\frac1e\right).
 \quad}
 \tag{9}
\]
This does not assert that a polynomial or its first filtration term cannot succeed when (2) fails.

Multiplicities above $k$ do not evade the calculation. Their exact local index exponent is
\[
 d_k(s)=\sum_{j=0}^k2(s-j)_+
 =\begin{cases}s(s+1),&s\le k,\\(k+1)(2s-k),&s\ge k.\end{cases}
\]
For $s>k$, all coefficients have the common factor $\mathfrak q^{2(s-k)}$. Counting this in the evaluation ideal cancels its index contribution at both selected and unselected sites, leaving precisely the payoff at $s=k$. Ignoring its divisibility at an unselected site only makes the original test less favorable.

## 4. What this excludes, and why the shrinking-width decoder survives

If $R/G$ is bounded below by a fixed positive constant, (9) requires
$\delta^2=O(n/\log n)$. Thresholding $b_i$ at $1/2$ gives a binary mask within Hamming distance at most $4\delta^2$ of $S$. Each fixed multiplicity vector therefore covers at most
\[
 \sum_{j\le O(n/\log n)}\binom Nj
       =\exp(O(n\log\log n/\log n))
\]
of the $\binom N{K_0}=\exp(\Theta(n))$ masks. A quasipolynomial menu fixed independently of the mask still satisfies (2) on only an $\exp(-\Omega(n))$ fraction of masks. This is a counting theorem, not a measured experimental failure rate.

The restriction is on a precommitted menu and this whole-module majorant. It does not restrict multiplicities chosen using other arithmetic of the input Gram, centers selected to be much closer to $\beta$, coupled local constraints, or a better estimate of the actual filtration term.

For comparison put $X=p^{2N/m}$. Uniform multiplicity $s_i=l$ yields, directly from (3),
\[
 \frac R G\le\frac54 X^{-a_{k,l}},\qquad
 a_{k,l}=\theta-\frac{2\theta l}{k}
                     +\frac{l(l+1)}{k(k+1)}.
 \tag{10}
\]
Taking $l/k\to\theta$ and then large fixed $k$ gives the exponent $\theta(1-\theta)$. At $\theta=1/4,k=256,l=64$,
\[
 a_{256,64}=\frac18+\frac{65}{1028}<\frac15.
\]
The primary's RMS hypothesis $R/G\le X^{-1/5}$ therefore leaves a positive asymptotic margin, despite completely unknown mask positions. It also exceeds the plain shifted radius, whose relative scale is $X^{-1/4}$. There is no contradiction with (9): the term $\log(G/R)$ now pays a linear mask error.

The subsequent complex-word lift has a separate restriction. The primary removes all doubly occupied pairs revealed by each listed profile and verifies a small residual cofactor before norm completion. Arbitrarily many singly occupied pairs do not automatically have this cost. A listed value alone is not an unrestricted SVP output. Its fixed-radius constant and the actual residual cofactor are checked before every expensive call, so false profile branches are also charged.

## 5. A priced certificate beyond the determinant bound

Let $S_1$ be the computed first nonzero filtration term of the actual module $M$, and set
\[
 \eta=\frac{\operatorname{nd}(S_1)^2}{\operatorname{nd}(M)^2}\le1.
\]
The same proof certifies the complete eligible list whenever
\[
 \eta E_k(R/\kappa,r)\Delta^{2/[m(k+1)]}<A^{2/m}.
 \tag{11}
\]
Computing $S_1$ already occurs in the decoder; its determinant and this comparison have explicit bit cost. Use certified rational upper bounds for the exponential constant in $E_k$, then clear radical comparisons to integer powers. This gives a genuine certified success-or-decline rule. Failure of the sufficient comparison does not certify absence of a root or a short vector.

Relative to (9), (11) permits the additional error budget
$-m\log\eta/(2k\log p)$. For a uniform mask guess and fixed positive $R/G$, closing the gap would require a gain of order
$\eta\le X^{-k\theta(1-\theta)}$, with the finite-degree correction and constant factors also charged. The exponent alone is insufficient, as the following actual-term calculation shows.

### The uniform module has a monomial first term at fixed width

Fix $k,r,l$ with $0\le l\le k$, take $u=1$, and suppose $R/G$ is bounded above and below by positive constants. Assume every embedding of $t/G$ is bounded; a rational center near $G$ satisfies this. Write $X=(N_FQ)^{1/m}$, $Y=G/\kappa$, and assume $Y=X^\theta$ with $\theta$ in a fixed closed subinterval of $(0,1)$.

In scaled monomial coordinates the Hermite metric is uniformly comparable to
\[
                \|f\|_{\rm diag}^2
                    =\operatorname{av}_K\sum_{j=0}^k G^{2j}|c_j|^2.
\]
Indeed the normalized Hermite-to-monomial change and its inverse have bounded entries at every embedding. The comparison constants $c,C>0$ depend on the fixed parameters, but not on $X,n$ or the ideal class:
$c\|f\|_{\rm diag}\le\|f\|_{\rm Hermite}\le C\|f\|_{\rm diag}$.

For the module with coefficient ideals $\mathfrak a^{-j}Q^{(l-j)_+}$, the $j$-th coordinate lattice has diagonal normalized determinant
\[
             w_j=Y^jX^{(l-j)_+}.
\]
The unique least value is $w_l=Y^l$, and every other coordinate has
$w_j/w_l\ge g_{\rm sep}:=\min(Y,X/Y)\to\infty$.

Let $U$ be any $K$-rank-$s$ submodule not contained in $KT^l$. A nonzero coordinate functional with index other than $l$ extends to an injective set of $s$ coordinate functionals on $KU$. Its image is a full-rank submodule of the selected coordinate ideals, with integral index at least one. Coordinate projection cannot increase the diagonal metric. Therefore
\[
              \operatorname{nd}(U)
                    \ge c\,w_l\,g_{\rm sep}^{1/s}.
\]
The saturated $l$-line has normalized determinant at most $Cw_l$. Once
$g_{\rm sep}>(C/c)^{k+1}$, every submodule outside this line has strictly larger normalized determinant. Canonical filtration terms are stable under the scalar isometry, hence are $K$-subspaces after scalar extension. The first term is exactly
\[
                     (\mathfrak a O_K)^{-l}T^l.
\]
Every nonzero polynomial in it is a monomial. Factoring it gives no nonzero field root, so the specified first-term readout misses the positive target $\beta$ for every mask in this asymptotic regime.

In fact its normalized determinant gain has the very power anticipated above:
\[
 \eta\asymp
 X^{\,2\theta l-\theta k-l(l+1)/(k+1)}
       =X^{-k a_{k,l}},
\]
with constants depending only on the fixed metric parameters. That power gain does not supply vanishing at $\beta$: constants and the strict evaluation inequality matter.

This is a proof about the **actual first term**, independently checked by coordinate projection and saturation. The uniform comparison proof just given uses fixed interpolation degree and a uniformly bounded normalized center. The geometric-mean refinement below relaxes these conditions. Neither proof rules out using later filtration terms or other joint operations. The positive shrinking-width application changes the metric comparison and is outside these fixed-width arguments.

## 6. Noisy ideal estimates and nonuniform first terms

The subsequent additions to the [primary note](SHIFTED_REAL_UNKNOWN_DIVISOR.md#correcting-excess-and-missing-factors-in-an-ideal-estimate) also pass independent audit. They provide a positive correction rule and a necessity statement for the actual first slope.

For $0\ne b\in\mathfrak a$, put $D=(b)\mathfrak a^{-1}$ and let $\widehat D$ be an integral estimate. Take $Q=\widehat D$ and $l=k$ in (3), with $u=1$. Since $\mathrm{GM}|b|=\kappa(ND)^{1/m}$, the resulting radius is exactly
\[
 \frac54\frac{\mathrm{GM}|b|}{H(D,\widehat D)},\qquad
 H(D,\widehat D)^m
 =\frac{ND\,N\widehat D}{N(D+\widehat D)^2}
 =\prod_{\mathfrak q}(N\mathfrak q)^{|v_{\mathfrak q}D-v_{\mathfrak q}\widehat D|}.
 \tag{12}
\]
The signs in this denominator are important: both excess and missing factors reduce the radius. The module and its metric require only $\widehat D$, the center and the radius; they do not require $D$ or a candidate-specific lower norm threshold. The vanishing argument applies simultaneously to every $b$ satisfying (12).

For the guarded split family, suppose $v_{\mathfrak q}(\beta)=c$ at all but $t_1$ real primes over $p$. Let $d_{\mathfrak q}=v_{\mathfrak q}(D'\cap F)\in\{0,1,2\}$. The reading from the input ideal $\mathfrak a=V\cap F$ is
$v_{\mathfrak q}(\mathfrak a)=c+\epsilon_{\mathfrak q}-d_{\mathfrak q}$, with at most $t_1$ nonzero errors.
If the **actual** support of $D'\cap F$ together with those exceptional sites occupies less than half the fiber, a strict majority of readings equals $c$. Thus the median is exactly $c$. This is a bound on each actual denominator's support, not on the union of all allowed locations $Q_{\max}$.

Subtract each reading from the median and clamp to the allowed exponent interval. At clean sites this recovers $d_{\mathfrak q}$ exactly; at any bad site the error is at most two, regardless of the numerical valuation error. Hence
\[
 \sum_{\mathfrak q}|d_{\mathfrak q}-\widehat d_{\mathfrak q}|
       \le2t_1,\qquad H\le p^{2t_1/m}.
 \tag{13}
\]
The verified physical family has at most $m/4+O(m/\log n)$ occupied real sites, so $t_1=O(n/\log n)$ leaves the required majority for large $n$.
If $2t_1\log p\le m\log4$, the guaranteed radius is at least $(5/16)G$.
For $1\le\sigma\beta/\lambda\le1.1$, the distance to $G=\mathrm{GM}(\beta)$ is at most $0.1G$. A rational center sufficiently close to $G$ and a radius between $0.15G$ and $0.20G$ therefore have fixed slack. The fixed site count makes $G=\kappa Y$ computable; this known count remains part of the construction.

All generated ideals have polynomial written height after clamping. Each returned profile still undergoes the actual cofactor-budget and global guard checks before physical norm completion. This extends the earlier equal-valuation acquisition argument to boundedly many outliers, while retaining its public-prime and guard requirements. It does not cover the cancellation construction with nonconstant metric valuations at a linear number of sites. [Earlier equal-valuation case](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md#a-fixed-nonconstant-metric-and-recognition-at-the-split-prime)

For the converse calculation, use the mask model (4)--(5) and change variables in the proof to $Z=T/\beta$. The algorithm is not given this change. Its coefficient ideals $J_j$ have local exponents
\[
 \nu_{ij}=2j\,1_S(i)+2(s_i-j)_+.
\]
Each sequence in $j$ is convex. An exact module identity is
\[
 \ker(f\mapsto f(1))
       =(Z-1)\bigoplus_{j<k}(J_j\cap J_{j+1})Z^j.
 \tag{14}
\]
If $f=\sum c_jZ^j$ vanishes at one, the quotient coefficient is both a negative prefix sum and a suffix sum of the $c_j$. For a convex valuation sequence, the maximum of the two minima equals $\max(\nu_{ij},\nu_{i,j+1})$. This proves the required intersection divisibility. Conversely, adjacent differences of coefficients in these intersections lie in the specified $J_j$.

Set $w_j=(N_FJ_j)^{1/m}$, $B_j=\{i:s_i>j\}$ and
$v_j=(N_F(J_j\cap J_{j+1}))^{1/m}$. Then
\[
        v_j=w_jp^{2|S\setminus B_j|/m}
            =w_{j+1}p^{2|B_j\setminus S|/m}.
 \tag{15}
\]
Suppose $\sigma\beta/G$ lies in a fixed compact subinterval of $(0,\infty)$, $R/G$ stays bounded above and below, and the normalized center has bounded RMS. Local Gaussian/Hermite comparisons have norm at most $\exp(O(k))(1+|\sigma t/G|)^k$ in both directions. Their geometric mean is $\exp(O(k))$ by the RMS bound. Marked subspaces have equal dimension at each embedding, so this geometric comparison bounds their normalized determinants. Division by $Z-1$ costs at most $k+1$ in ordinary coefficient norm.

If the entire first canonical term vanishes at $\beta$, (14), coordinate projection and the cheapest monomial competitor give
$\min_{j<k}v_j\le\exp(O(k))\min_jw_j$.
For a minimizing $j$, both ratios in (15) are at most $\exp(O(k))$. Therefore
\[
                    |S\triangle B_j|=O(km/\log p).
 \tag{16}
\]
This necessity uses the actual first slope, rather than the whole-module determinant bound. For fixed $k$ it matches the $n/\log n$ error order in (13). For $k=o(\log n)$, a quasipolynomial precommitted menu of schedules, each with at most $k$ threshold sets, covers only an exponentially small fraction of the fixed-density masks.

The same geometric comparison strengthens the uniform monomial result. Quotient first by the least monomial line; every remaining coordinate has determinant at least $g_{\rm sep}w_l$. Projecting a quotient submodule to independent coordinates then gives this full gap, instead of its $1/s$ power. Covolume multiplicativity excludes any larger first term containing the line. Thus $g_{\rm sep}>\exp(O(k))$ suffices, allowing $k=o(\log n)$ and RMS-bounded centers in the uniform family.

The limitation of (16) is **common-root vanishing on the entire first term**. An individually selected polynomial in a higher-rank term can have additional roots. Gram-adaptive accurate weights, other coupled modules and later filtration terms are not excluded. These results identify the required prediction quality; they do not supply it on arbitrary marked input.

## 7. Prior, validation and scope

Unknown-divisor small-root recovery over number fields is already explicit in Cohn--Heninger. Their translated-ideal treatment also permits denominators. Biasse--Quintin use products of local polynomial ideals, weighted agreement and bounded-degree module interpolation without enumerating the matching set. Their polynomial-time statements are for their specified decoding bounds. These are direct precedents for the local mechanism; neither mask avoidance nor variable-degree interpolation is a novelty claim here. [Cohn--Heninger, Theorem 1.3 and §5.4](https://arxiv.org/pdf/1008.1284#page=4) · [Biasse--Quintin, §§V--VIII and Algorithm 2](https://arxiv.org/pdf/1107.2321#page=3)

The current estimate substitutes the shifted, embedding-weighted RMS Hermite bound and the priced dyadic canonical filtration. The repository also already uses weighted local lists for finite-field tower readings; those predicted residues and their coverage are separate input requirements. [Coded tower readings](../../CODED_AFFINE_TOWER_READINGS.md)

The determinant exponents, exact identity (7), uniform bound (8), large-multiplicity cancellation and mask count were independently checked. A separate read-only audit checked the unknown-divisor theorem, its finite-degree exponent, rational center approximation and false physical branches. The uniform-module monomial result, noisy ideal correction and nonuniform kernel calculation were also checked independently. This audit introduces no numerical trials and does not run the quantum filtration. The unknown-divisor operation is a verified gain under its radius and physical-lift conditions. The unrestricted minimum-bearing selection problem remains open; neither the new decoder nor these scoped obstructions resolve it. Published manuscripts are unchanged.
