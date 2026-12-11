# Recovering a conjugate monomial ratio from exceptional prime powers

A finite span of field equations determines exactly where reduction produces an equation supported on a prescribed arithmetic progression of exponent vectors. At all of those prime powers one can use the *entire local polynomial*, without knowing a root. A single binary homogeneous interpolation then yields field values for the corresponding ratio of conjugate monomials. The precision lost at nonunit coordinates is bounded by the original cap and by a common monomial in the support. This works on weighted fractional ideals, including at primes dividing the written ideal. Whether the acquired precision suffices is an explicit input test.

The dense modular ratio method already interpolates projective point lists at split places. The refinements here are the exact acquisition of a modulus from a projected lattice of equations, local polynomial divisibility over prime-power rings, and the cap bound on cancellation of the common monomial. Related number-field list-decoding results provide a broader interpolation framework. [Dense projective pricing](../../DENSE_PROJECTIVE_PRICING.md) · [Clearing ideals and finite-module annihilators](../global-unconditional-audit-2026-12-06/SCHUR_CLEARING_IDEAL_ACQUISITION.md) · [Biasse and Quintin, number field codes](https://arxiv.org/abs/1107.2321)

## 1. The largest modulus for a fixed formal support

Let $K=\mathbb Q(\zeta_{2n})$, $n$ dyadic, $R=O_K$, and let $I$ be a nonzero fractional ideal with $q(x)=n^{-1}\operatorname{Tr}(\alpha x\bar x)$, $\alpha$ totally positive in the real subfield. Use distinct taps $X_i=\sigma_i x$, $1\le i\le s$, and set $I_\beta=\prod_i(\sigma_i I)^{\beta_i}$. Supply a finite set of actual field equations vanishing on the protected original words. Their written monomial multiples and Galois translates may be used. The dictionary $\mathcal D$ contains all retained monomials; $V\subset K^{\mathcal D}$ is their coefficient row span. All coordinates here are formal monomial coordinates. Collisions between different residue-field characters require their own reduction.

Fix a nonzero primitive exponent difference $w\in\mathbb Z^s$, with positive and negative parts $w^+,w^-$. Choose a support $S\subset\mathcal D$ of the form
\[
 \{\gamma+jw^++(d-j)w^-:0\le j\le d\}\cap\mathcal D,
 \qquad \gamma\ge0,\quad d\ge1 .
\]
Missing slots have zero coefficient. Write $u=X^{w^+},v=X^{w^-}$. All nonzero original $x$ have $u,v\ne0$. If the projection $\pi$ away from $S$ has a kernel on $V$, an actual global row immediately gives a polynomial of degree $\le d$ for $u/v$. A nonzero monomial equation excludes every protected nonzero word. One can scan all exponent lines in a written dictionary by taking pairs, reducing their difference to a primitive step and finding the extremal indices. The number of lines is at most quadratic in dictionary size. A requested support segment can also be used directly.

Suppose $\pi|_V$ is injective. Set
\[
 A=\bigoplus_{\beta\in\mathcal D}I_\beta^{-1},\quad
 Q=V\cap A,\quad N=\pi Q,\quad
 N_{\rm sat}=(K N)\cap \pi A,\quad T=N_{\rm sat}/N .
\]
These are computed in ordinary integer coordinates by saturation, projection and HNF. Multiplication by $R$ preserves them. Compute $\mathfrak m=\operatorname{Ann}_R(T)$ by imposing $aN_{\rm sat}\subseteq N$ on $a\in R$. For $T=0$ this gives the unit ideal. For every prime ideal $\mathfrak p$, the integer $e_{\mathfrak p}=v_{\mathfrak p}(\mathfrak m)$ is precisely the greatest depth admitting a row of $Q_{\mathfrak p}$ that is primitive in $A_{\mathfrak p}$ and supported on $S$ modulo $\mathfrak p^e$. Indeed $Q_{\mathfrak p}$ is saturated in the free module $A_{\mathfrak p}$, and projection identifies it with $N_{\mathfrak p}$. In bases for the inclusion $N_{\mathfrak p}\subset(N_{\rm sat})_{\mathfrak p}$ the largest Smith exponent is $e_{\mathfrak p}$. Its basis vector supplies the row. For larger depths the congruence forces every input coordinate divisible by $\mathfrak p$. Primitivity therefore has its claimed meaning in the actual ambient coefficient lattice. The zero rank case supplies no primitive row.

One may factor the norm of $\mathfrak m$ with a quantum integer factoring call and use cyclotomic prime decomposition, or use any already factored divisor. All claims for a supplied factorization and the subsequent interpolation are classical. Local module bases and witnesses modulo $\mathfrak p^e$ can be obtained by integer linear algebra or Smith elimination over the finite chain ring. A witness is a local linear combination of exact field equations. Clearing denominators that are local units preserves its vanishing on protected words. Local generators $g_i$ of $\sigma_i I$ identify $Y_i=X_i/g_i$ with integral local coordinates. One can choose an element of a written basis attaining the least local valuation. The primitive row in these coordinates has the congruence
\[
             Y^\gamma G_{\mathfrak p}(Y^{w^+},Y^{w^-})=0
                           \pmod{\mathfrak p^{e_{\mathfrak p}}}.
\]
Here $G_{\mathfrak p}$ is homogeneous of degree $d$ and has a unit coefficient, including in singular or inseparable reductions.

There is a direct height check in the canonical unitary case $I\bar I=R$. Suppose the written rows are $X^\nu F_j$ and $a f_{j,\lambda}\in I_\lambda^{-1}$ for the original coefficients, with a nonzero rational integer $a$. Let $H\ge1$ bound the absolute values of every conjugate of $a f_{j,\lambda}$. Use a nonzero maximal-rank off-support minor $\Delta$ of the matrix with cleared coefficients, row indices $U$, column indices $J$, size $k>0$. The ideal
\[
             (\Delta)\prod_{\beta\in J} I_\beta
                        \prod_{\nu\in U} I_\nu^{-1}
\]
is integral and divisible by $\mathfrak m$. Locally normalize row $\nu$ by $g^{-\nu}$ and column $\beta$ by $g^\beta$. The chosen rows belong to the saturated coefficient lattice after this local scaling. In an integral basis of $Q_{\mathfrak p}$ their off-support determinant factors through the projection of $Q_{\mathfrak p}$. Every maximal minor of the latter projection is divisible by the largest Smith elementary divisor. This proves the ideal assertion, with repeated row indices $\nu$ counted with multiplicity. All monomial ideals have absolute norm one here. Hadamard's inequality gives $N\mathfrak m\le(\sqrt{k}H)^{nk}$. A single tall prime above this bound cannot create a new formal support in this span. Unitary scalar recharting $x\mapsto c x$ with $c\bar c=1$ and transport of all equations preserve both the bound and the actual quotient $T$ up to isomorphism. Relations independently acquired in the new chart can change $V$.

## 2. Using the local polynomials before factoring

Write $b_*=B/g$ with $g=(NI)^{2/n}(N\alpha)^{1/n}$, using absolute field norm $N$. A nonempty nonzero cap has $b_*\ge1$. For $\Delta_x=(x)I^{-1}$, AM–GM gives $N\Delta_x\le b_*^{n/2}$. The $i$th relative coordinate of $\sigma_i x$ has valuation $v_{\mathfrak p}(\sigma_i\Delta_x)$. Consequently the local equation forces divisibility of its binary polynomial value through depth at least
\[
 e_{\mathfrak p}-\sum_i\gamma_i v_{\mathfrak p}(\sigma_i\Delta_x).
\]
The lower bound can be negative and then the usable depth is zero. In particular *one unit-digit loss per valuation of the common monomial* suffices across all depths. The total norm lost over distinct places is at most $E=b_*^{n|\gamma|_1/2}$. For differing supports with the same $u,v$, use $E=b_*^{n\sum_i\max_{\mathfrak p}\gamma_{\mathfrak p,i}/2}$ and use each local polynomial's own degree $d_{\mathfrak p}$. If $\gamma=0$, the full modulus is usable at every word. More generally a priori local lower bounds, or direct local equations, may improve $E$.

Choose any set of places and certified depths, let $M=\prod (N\mathfrak p)^{e_{\mathfrak p}}$ and take $h\ge\max d_{\mathfrak p}$. Form a global polynomial
\[
                 P(U,V)=\sum_{j=0}^h c_jU^jV^{h-j},
 \qquad c_j\in I_{w^+}^{-j}I_{w^-}^{-(h-j)} .
\]
In the local coordinates $U/g^{w^+},V/g^{w^-}$ require that the normalized $P$ be a multiple of $G_{\mathfrak p}$ modulo $\mathfrak p^{e_{\mathfrak p}}$ in homogeneous degree $h$. These are linear lattice conditions. Modulo $\mathfrak p$ the multiplication map on forms of degree $h-d_{\mathfrak p}$ is injective, since the residue polynomial ring is a domain. A maximal minor is a unit, so the map over the chain ring is a split injection with free cokernel of rank $d_{\mathfrak p}$. Each index is precisely $(N\mathfrak p)^{e_{\mathfrak p}d_{\mathfrak p}}$; finite CRT gives joint index $W=\prod(N\mathfrak p)^{e_{\mathfrak p}d_{\mathfrak p}}$. For every protected $x$, $P(u,v)$ is globally integral, and when nonzero its absolute norm is at least $M/E$. This argument includes repeated local roots and values with both local coordinates nonunits.

Use a rational $0<g_0\le g$ with $g/g_0\le2$ and set $b=B/g_0$. Dyadic comparison with the exact rational $g^n$ suffices. Put $\omega_i=\sigma_i\alpha/g_0$ and $\omega_\lambda=\prod_i\omega_i^{\lambda_i}$. Give coefficient $c_j$ the positive rational trace metric with weight $\omega_{w^+}^{-j}\omega_{w^-}^{-(h-j)}$. An ideal $J$ with weight $\theta$ has ordinary covolume $NJ\sqrt{N\theta}$, since the coefficient basis of $R$ is orthonormal in the unweighted normalized trace metric. Each tap has normalized covolume $(g/g_0)^{n/2}\ge1$, hence each reciprocal coefficient ideal has covolume at most one. The full constrained coefficient lattice has covolume at most $W$.

Let $l=\max(1,|w^+|_1,|w^-|_1)$. For an embedding $\sigma$ put $U_\sigma=\sqrt{\sigma\omega_{w^+}}|\sigma u|$, and define $V_\sigma$ likewise. For each tap the average squared weighted magnitude is at most $b$. Hölder, padding products by ones, gives $\operatorname{av} U_\sigma^{2/l}\le b^{|w^+|_1/l}$ and the analogous inequality for $v$. Since $(a+b)^{1/l}\le a^{1/l}+b^{1/l}$ and $b\ge1$, AM–GM gives
\[
             \prod_\sigma (U_\sigma^2+V_\sigma^2)^{1/2}
                         \le (2b)^{nl/2}.
\]
Pointwise Cauchy, the binomial expansion, and AM–GM on the coefficient squared lengths imply
\[
                |N P(u,v)|\le \|c\|^n(2b)^{nlh/2}.
\]
The squared norm is the sum of the weighted normalized trace forms. It is known exactly for every computed row. An ordinary LLL first vector in dimension $D=n(h+1)$ satisfies $\|c\|\le 2^{(D-1)/4}W^{1/D}$. Thus a sufficient test, or its sharper version using the actual returned vector, is
\[
      \boxed{\quad M/E >
             2^{n(D-1)/4}\,W^{1/(h+1)}(2b)^{nlh/2}.\quad}       \tag{1}
\]
Under (1), $P(u,v)=0$ for every protected nonzero word. The global nonzero polynomial $P(Z,1)$ has degree at most $h$. Factor it over $K$ once, retaining its field roots. No finite-field root lists or local patch combinations enter the algorithm. A constant interpolant is a valid empty-branch certificate. The same construction accepts supplied projective root lists by taking products of their homogeneous linear factors at depth one. Exact global polynomial factoring here uses the standard number-field algorithm. [A. K. Lenstra, factoring polynomials over algebraic number fields](https://ir.cwi.nl/pub/2541/2541D.pdf)

For a common local degree $d$ take $h=2d$. At fixed $d,l,|\gamma|_1$ a sufficiently large $\log M=O(n^2+n\log(2b))$ threshold (with a suitable constant depending on those parameters) suffices, with logarithms of the cap and grade charged. In particular this covers growing $B/g$ on a measured span. It does not ensure that span's annihilator has such norm. All field, ideal, matrix and local-ring calculations have polynomial bit cost in the written matrices, expanded monomial exponents, $n,h$, and the binary input and modulus heights. Trace weights use exact field operations; product heights grow at most linearly in expanded degree times polynomial input height. Rational Gram LLL uses the exact inner product. If matrix sizes, numerical exponents and $h$ are $2^{O(\log^2 n)}$ times a fixed polynomial in original input height, a fixed polynomial in these sizes retains the same time class. Conjugate closure or high-degree multiplication must fit this budget on its actual expanded size.

For $w$ representing $1-\sigma$ with fixed field of degree $e$, each recovered $z$ gives the original equation $x=z\sigma x$. Its nonzero solutions form one $K^\sigma$-line. Intersect with $I$ by rational linear algebra and solve original SVP on that intersection. For regular signed exponent operators use the existing dyadic character inverse. More general signed operators need the corresponding low-degree ratio-cover premise. When the protected set contains an original minimum, taking a shortest original output over all sections is sufficient. This last step distinguishes recovery of a monomial value from recovery of an original word. [Classical inverse for regular Galois characters](../global-unconditional-audit-2026-12-06/CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md) · [Classical fixed-field line covers](../global-unconditional-audit-2026-12-06/CLASSICAL_DYADIC_RATIO_COVERS_FOR_SINGULAR_CHARACTERS.md)

## 3. A measured example at a growing first grade

The modulus can come from the original grade equation even when its global row span contains no row on the selected support. Take $n=2^k\ge4$ and the integral weight
\[
       \alpha_0=\prod_{j<k}(3+\zeta^{2^j}+\zeta^{-2^j}).
\]
With the index starting at zero, the established trinomial tower calculation gives $\mu_0=3^k$ on $R$, attained exactly by signed roots. The remaining integral grades are at least $\mu_0+1$. Every conjugate of $\alpha_0$ is at least one, and $\mu_0/(N\alpha_0)^{1/n}=\Theta(n^{\log_2(3/\lambda)})$ for $\lambda=(3+\sqrt5)/2$. [Trinomial tower and first-shell proof](../../TOWER_PANEL_TRANSFER.md)

Use $D_0=2^n+1$, $e=10n^2$, $C=D_0^e$. Every prime divisor of $D_0$ is odd and the order of 2 modulo that prime is exactly $2n$. Lift 2 modulo $D_0$ to a root $r$ of $r^n=-1$ modulo $C$ by Newton lifting with the unit derivative $n r^{n-1}$. The $n$ odd powers of $r$ differ pairwise by units. In $R/CR$ form the idempotent with value one at $r,r^{-1}$ and zero at the other roots. It has power-basis coefficients $(r^j+r^{-j})/n\bmod C$ for $0\le j<n$. Their centered integer lifts define $\delta\in R^+$, since the coefficients at $j,n-j$ are opposite for $j>0$ and the middle one is zero. Take an integer $A>0$ such that $\sum|\delta_j|\le AC/(4\mu_0)$ and put
\[
           \alpha=AC\alpha_0+\delta,\qquad B=\operatorname{av}(\alpha).
\]
These bounds are computed from the written data. The weight lies pointwise between $AC(1\pm1/(4\mu_0))\alpha_0$. The signed roots have grade $B\le AC(\mu_0+1/4)$; all other nonzero words have grade at least $AC(1-1/(4\mu_0))(\mu_0+1)>B$. The normalized minimum still grows at the same power of $n$. This conclusion also holds on any written principal unitary $I=cR$, $c\bar c=1$, without $c$ supplied.

Let $m=n/2$ and take the single grade equation on formal conjugate taps
\[
        \sum_{\sigma\bmod\mathrm{bar}}\sigma(\alpha)
                    X_\sigma X_{\mathrm{bar}\,\sigma}-mB=0.
\]
It annihilates every first and is Galois invariant. Its $K$-row span contains no nonzero equation supported on the constant and $X_1 X_{\mathrm{bar}}$ because $m\ge2$ and every coefficient is nonzero. Every pair's coefficient ideal is $R$, as $I\bar I=R$. On the two selected sets of primes over $D_0$ the intrinsic raw product $x\bar x$ is integral; one may trivialize its coefficient ideal by one. The original trace row there gives $x\bar x-1=0$ to depth $v_p(C)$, since $mB=\operatorname{Tr}_{K^+/\mathbb Q}\alpha\equiv1\bmod C$. Thus $M=C^2$, $W=M$, $\gamma=0$, $d=1$, $l=h=2$. Direct computations over $\mathbb Z/C$ at the two selected evaluations suffice even without a factorization. With $b\le4\mu_0\le4n^2$, (1) reduces to $M^{2/3}>2^{n(3n-1)/4}(2b)^{2n}$. The choice of $e$ satisfies it for $n\ge4$, since $\log_2D_0>n$ and $\log_2(8n^2)\le 3+2n$. The recovered list therefore contains $z=1$. On the original ideal use the prescribed-generator algorithm at $z=1$ and include the generator's $2n$ root multiples. The shell calculation proves these are precisely the original firsts. This example also has an independent tower proof and algorithm. The prime-power calculation demonstrates a genuine change of support on an actual retained grade; the unrestricted canonical class problem requires a source of successful precision on other inputs. [Prescribed generators, Theorem 1.3](https://arxiv.org/pdf/1706.07373)

## 4. Multiplicity and sharper local losses

At each local place let $d=d_{\mathfrak p}$, $e=e_{\mathfrak p}$, choose a lift $G$ of the primitive form and an integer $a\ge1$ with $ad\le h$. Instead require the local degree-$h$ form to lie in the homogeneous degree-$h$ part of $(\varpi^e,G)^a$, with $\varpi$ a uniformizer. In each degree $j\ge d$ the image $G S_{j-d}$ splits in the module $S_j$ of degree-$j$ forms, with free complement of rank $d$. Iterating the split gives layers $G^i H_{h-id}$ for $0\le i<a$ and the final summand $G^a S_{h-ad}$. In the first $a$ layers the required coefficient divisibilities are respectively $\varpi^{e(a-i)}$. The index is therefore exactly $(N\mathfrak p)^{ed a(a+1)/2}$. Evaluating on a protected point contributes valuation at least $a\max(0,e-\sum_i\gamma_i v_{\mathfrak p}(\sigma_i\Delta_x))$. Uniform multiplicity $a$ replaces $M/E$ in (1) by $(M/E)^a$ and $W$ by $W^{a(a+1)/2}$. The coefficients of $G$ need only be lifted to working depth $ea$. Residue roots and their derivatives need never be computed.

For different places one may sum the losses against the original cofactor before applying AM–GM. Specifically, $E=b_*^{n\kappa/2}$ suffices for unit multiplicity, with $\kappa=\max_Q\sum_{i:\,\sigma_i Q\ \mathrm{selected}}\gamma_{\sigma_i Q,i}$. This follows by writing the sum of local losses as a sum against $v_Q(\Delta_x)\log NQ$. If $h_0=x\bar x$ is supplied, the stronger constraints $\Delta_x\bar\Delta_x=(h_0)/(I\bar I)$ bound each local loss directly from the valuations at the selected primes and their conjugate tap preimages. No unknown factorization of the remaining cofactor is needed. At any place one can instead multiply $G$ by $U^cV^f$ before interpolation and replace $\gamma_i$ in the loss bound by $\max(0,\gamma_i-cw_i^+-fw_i^-)$. The extra degree is paid in the lattice index and in $h$. Whether this improves the gate is measured on the actual input.
