# Contracting a shared-window state over all balanced histories

An integer word $f\in\mathbb Z^n$ has energy $q(f)=\sum_i f_i^2$. Fix an input grade $B$, a complete binary tree of depth $h$, $m=2^h$ leaves, and a linear syndrome $\sigma(f)=\sum_i c_i f_i\bmod p$ at an odd prime. At each internal vertex a word $w$ splits into $u,w-u$ by taking $u_i$ equal to either integer rounding of $w_i/2$, counting one choice when $w_i$ is even. A history specifies every split in the tree. Fix a multiplier $A\ne0\bmod p$. The window at vertex $v$ tests $A\sigma(u)+U_v\in I_v\bmod p$, where $I_v$ is a written cyclic interval of positive length $\ell_v$ and $\rho_v=\ell_v/p$. The same $A$ is used throughout. Let $H_f(U)$ count histories of $f$ passing all windows.

The following preparation averages over the shifts $U$, and can correlate them across all vertices. It returns a physical root word before applying the original syndrome check. It does not solve a specified fixed list of shifts. [Shared-window coverage and its explicit upper-merge cost](NESTED_SHARED_WINDOW_COVERAGE.md) · [Rarity of a uniform one-sided half](DILUTE_ONE_SIDED_NATIVE.md)

## The physical state and its all-history contraction

Write $\zeta=e^{2\pi i/p}$. Supply $K$ distinct joint frequency patterns $k_s\in\mathbb F_p^{m-1}$ and complex rational coefficients $c'_s$, and put $C=\sum_s|c'_s|^2>0$. The patterns can have nonzero frequencies at every vertex. Use the normalized nonnegative tag weight
$$
 W(U)=C^{-1}\left|\sum_{s=1}^K c'_s\zeta^{k_s\cdot U}\right|^2,\qquad
 \mathbb E_U W(U)=1,\qquad 0\le W(U)\le K .
$$
The expectation is over independent uniform shifts. On the specified grade, and optionally after physical digit pins, assign a full word the weight
$$
       M(f)=\frac{\mathbb E_U[W(U)H_f(U)]}{\prod_v\rho_v}.
$$
Dividing by the window densities is common to all physical words. For any supplied family of patterns this state can be prepared to specified precision by pricing each physical prefix, including those with rare positive mass. No upper child residue lists or common-key prefix queries enter this preparation.

For any joint pattern $k$ define $g_v(k_v)=\ell_v^{-1}\sum_{s\in I_v}\zeta^{k_vs}$. Conditional on a physical history, its admissible shifts form independent translated intervals. Their normalized Fourier average is
$$
       \left(\prod_v g_v(k_v)\right)
                   \zeta^{-A\sum_v k_v\sigma(u_v)} .
$$
For fixed history the exponent is additive across physical coordinates. At each coordinate $i$ compute a separate tree recursion. Put $D_{v,i}(a)=1$ at a leaf for each allowed inherited integer $a$, zero if a written coordinatewise leaf guard excludes it. At an internal node use
$$
 D_{v,i}(a)=\sum_{b\in\{\lfloor a/2\rfloor,\lceil a/2\rceil\}}
        \zeta^{-A k_v c_i b}D_{vL,i}(b)D_{vR,i}(a-b)
$$
with a set of distinct values for $b$. The choices across physical coordinates are independent at every vertex. Consequently the normalized Fourier average of $H_f(U)$ equals $\prod_v g_v(k_v)\prod_iD_{\mathrm{root},i}(f_i)$. This identity includes both children at every internal node. Expand $W$ into at most $K^2$ differences $k_s-k_t$, with coefficients $c'_s\overline{c'_t}/C$. For each difference the remaining word sum is a one-dimensional energy transfer over the physical coordinates, choosing each allowed $a=f_i$ with factor $D_{\mathrm{root},i}(a)$ and grade increment $a^2$. A pin just restricts that digit's choices. Summing the resulting contributions gives the nonnegative total of $M$ on the prefix. An extra character $\zeta^{t\sigma(f)}$ costs one factor $\zeta^{t c_i a}$ per digit, so the same calculation provides any one requested syndrome Fourier coefficient of the prepared law.

The recursion takes $O(nm(1+\sqrt B))$ local entries and $O(n(B+1)(1+\sqrt B))$ energy updates per frequency difference per prefix, apart from interval Fourier factors and arithmetic bit costs. For the usual $m\ge\sqrt B$ every leaf digit has magnitude at most one. A separate bound on the **total** energy of every leaf couples different coordinates. It is not enforced by the scalar recursion. One can omit those leaf caps in this construction of a root-grade state. For a prescribed collection of additional additive integer statistics of the entire history, one can keep each in a bounded counter, using convolutions of their joint arrays in the tree and the physical transfer. The product of the counter ranges and the corresponding arithmetic work must be charged; $m$ separate small leaf caps generally exceed the scalar price. Likewise, named modular conditions on the root or on actual subtree words require their own operation.

## Absolute precision on an exponentially wide tag box

When every $\ell_v\ge K$, the denominator needed for conditional sampling has an input bound on every nonempty prefix. For each history $H$, write $\mathcal B_H$ for its Cartesian box of passing shifts. Normalize the coefficients of the Fourier amplitude to have squared norm one and call the amplitude $L$. Choose a largest coefficient at index $s$, of magnitude at least $1/\sqrt K$. For each $t\ne s$, choose a coordinate $i_t$ at which $k_t$ differs from $k_s$. If $T_i$ advances $U_i$ by one, apply the commuting difference operator
$$
             \prod_{t\ne s}\bigl(T_{i_t}-\zeta^{k_{t,i_t}}\bigr).
$$
It kills all terms except the $s$ term. Two distinct $p$th roots have distance at least $4/p$. Thus the absolute output is at least $K^{-1/2}(4/p)^{K-1}$ for every starting shift. The sum of absolute coefficients of the operator is at most $2^{K-1}$. Start each used coordinate at the first point of its cyclic interval in $\mathcal B_H$; all offsets up to $K-1$ remain in that interval. For every fixed assignment of the unused coordinates, at least one stack of the used coordinates has $|L|\ge K^{-1/2}(2/p)^{K-1}$. There are at most $K-1$ used coordinates. It follows that
$$
 \frac{1}{|\mathcal B_H|}\sum_{U\in\mathcal B_H}W(U)
    \ \ge\ \beta=K^{-1}(2/p)^{2(K-1)}p^{-(K-1)} .
$$
For $K=1$ this gives one. On the standard hard native interval $p\ge2^{n/4}$ with $B\le .067310n+O(1)$, the shared windows have $\ell_v\ge p/2^B$, so $\ell_v\ge K$ eventually for every fixed quasipolynomial budget $K$. Narrower windows may annihilate the entire Fourier amplitude on a history box. In that case a separate precision and nonzero-mass certificate is needed for this sampling bound.

Let $H_\pi$ be the unwindowed number of histories on a physical prefix. It is computed exactly by the zero-frequency recurrence. Every window-passing *mass* in this construction is averaged over the shifts, so for this prefix its total lies between $\beta H_\pi$ and $K H_\pi$. Zero occurs exactly when $H_\pi=0$. For numerical work divide each intermediate complex history sum by its unwindowed count, skipping zero counts. The resulting local recursions and grade merges are convex combinations of products of numbers of modulus at most one. Interval Fourier means can be computed in polynomial time in $\log p$ and requested precision, by binary geometric summation or by averages of consecutive dyadic blocks. Compute all exponents modulo $p$ before evaluating their phases.

For example, if $m\ge\sqrt B$, a given $f$ has at most $m^{\|f\|_1}$ histories by assigning its unit digits to leaves. Hence $H_\pi\le(2\lfloor\sqrt B\rfloor+1)^n m^B$; alternatively $2^{n(m-1)}$ bounds histories per word at any depth. These exact counts have polynomial bit lengths in the stated numerical parameters. Convex combinations do not amplify past the sum of the errors in their factors when those factors are projected onto the complex unit disk. A monomial of a normalized root contraction has at most $O(nm)$ local phase or recursion operations along its expanded coordinate trees, plus the $m-1$ interval factors. Summing the $K^2$ terms amplifies uniform error by at most $(\sum_s|c'_s|)^2/C\le K$. It therefore suffices to charge $O(K\log p+\log(nmK(B+1))+\log(1/\epsilon))$ fractional bits, up to absolute constants and the written coefficient bit costs, for relative accuracy $O(\epsilon/n)$ in positive prefix masses. Precision for individual conditional rotations adds only logarithmically in the physical circuit size and the inverse requested error. Ratios of child masses give the distribution; reversible positive-amplitude sampling yields its coherent square-root state to error $O(\epsilon)$. The argument concerns approximation of amplitudes. It does not invoke exact arithmetic in a cyclotomic field of degree $p-1$ or infer exact native counts from numerical cancellation.

A sharper deterministic normalization can be read directly from the tag intervals. The $K$-character Gram matrix $J$ on the uniform product of the untranslated intervals has entries $\prod_v g_v(k_t-k_s)$. A particular history only translates each interval, conjugating $J$ by a diagonal unitary. Consequently
$$
       \lambda_{\min}(J) H(f)\le M(f)\le\lambda_{\max}(J) H(f)
$$
for every $A$ and every $f$, with $H(f)$ computed using the same guards. The difference-operator proof bounds $\lambda_{\min}(J)$; its actual numerical value can be much larger. In particular no amplitude choice on this bank can boost the baseline mass of a given subset by more than the condition number of $J$. For example, if each distinct pair of patterns differs on some vertex by $d$ with $\ell_v\|d/p\|_{\mathbb R/\mathbb Z}\ge K$, then $|g_v(d)|\le 1/(2\ell_v\|d/p\|)\le1/(2K)$. All other interval factors have magnitude at most one, so Gershgorin places the spectrum in $[1/2,3/2]$. This check is independent of the unknown root words.

## Choosing the amplitudes from the native input

The frequency patterns can be supplied without their amplitudes. On a positive root grade let $H_0$ be the exact unwindowed history count. Form the Hermitian Gram matrix $G$ of the tag characters, summing over the physical grade and admissible histories and dividing by $H_0\prod_v\rho_v$. Use the convention that $z^*Gz$ is the contraction for $|\sum_s z_s\zeta^{k_s\cdot U}|^2$. For a real function $b$ on the root syndrome let $G_b$ denote the same matrix with root weight $b(\sigma(f))$. The actual native probability for nonzero $z$ is
$$
             \frac{z^*G_{\bf1_{\{\sigma=0\}}}z}{z^*Gz}.
$$
The box proof gives $G\succeq\beta I$ under the wide-window condition, while $G\preceq K I$. Each entry of $G_b$ for a written sum of root characters uses the same tree contraction with the corresponding single-digit factors. A specified nonzero syndrome target just shifts that character by its known phase.

One deterministic test uses $b(g)=1-|1-\zeta^g|^2/|1-\zeta|^2$. This is at most zero at every foreign residue and equals one at zero. It needs only the root frequencies $0,1,-1$, and the coefficients have magnitude $O(p^2)$. A lower interval bound on a Rayleigh quotient for $(G_b,G)$ therefore gives a certified lower bound on actual native mass. The bound may be negative.

There is also a randomized additive-accuracy optimization with no minorant assumption on the original spectrum. For $0<\delta<1$ and error probability $\eta$, draw $L=O(\delta^{-2}(\log p+\log(1/\eta)))$ independent uniform $t\in\mathbb F_p$ and use
$$
        b(g)=\frac1L\sum_t\cos(2\pi tg/p).
$$
At zero this is one. At each nonzero residue the expectation is zero and each summand is bounded in $[-1,1]$. Hoeffding's inequality and a union bound over the $p-1$ foreign residues imply $\|b-\mathbf1_{\{0\}}\|_\infty\le\delta$ with probability at least $1-\eta$. This event simultaneously applies to all physical records and amplitude vectors. Integrating the pointwise bound against the nonnegative squared tag amplitude gives
$$
     -\delta G\ \preceq\ G_b-G_{\bf1_{\{\sigma=0\}}}\ \preceq\ \delta G .
$$
Hence a vector within $\delta$ of the largest generalized Rayleigh quotient of $(G_b,G)$ has actual native mass within $3\delta$ of the optimum over the full $K$-pattern span. This chooses physical source amplitudes before any lucky root word or tag is supplied.

There are $O(LK^2)$ root-character contractions for this optimization. Normalize their intermediate terms by the unwindowed count as above. Entrywise errors $O(\delta\beta/K)$ give spectral errors $O(\delta\beta)$. Since $G\succeq\beta I$ and $|b|\le1$, they change all Rayleigh quotients by $O(\delta)$; reduce constants for the desired final tolerance. One concrete way to recover a vector uses rational Hermitian approximations, followed by bisection on $[-2,2]$ for a test value $\lambda$ at which $\widehat G_b-\lambda\widehat G$ has a positive direction. Exact rational elimination on the real form supplies a witness direction at the last positive test. Its rational entries have polynomially many bits in the matrix size and tested input precision by determinant bounds. The deterministic three-character minorant allows the same procedure with precision increased by $O(\log p)$ to account for its range. The randomized optimizer costs quasipolynomially when $K$, $1/\delta$, the tree and the other displayed costs do. An additive-accuracy result at inverse-quasipolynomial scale cannot decide an empty grade against arbitrarily smaller positive masses. The guarantee selects all amplitudes within the tested pattern span. Covering a native minimum with an adequate pattern span remains an acquisition requirement.

## What the representation entropy buys

Without extra subtree guards, uniform balanced splitting gives exactly equal probability to every history of a fixed $f$. At depth $j$ the $2^j$ descendants of one integer digit differ by at most one and sum to that digit. The number of odd descendants is consequently $\operatorname{dist}(f_i,2^{j+1}\mathbb Z)$, deterministic even though their positions vary. Thus the unwindowed number $H(f)$ obeys
$$
             \log_2 H(f)=\sum_{i,j<h}\operatorname{dist}(f_i,2^{j+1}\mathbb Z).
$$
For a fair single chain down the tree the expected sum of the log counts of balanced choices actually made on that chain is instead $\sum_{i,j<h}2^{-j}\operatorname{dist}(f_i,2^{j+1}\mathbb Z)\le 2\|f\|_1$. One can use the first count only for a generator that exposes all the relevant histories. With $W=1$, annealing cancels the factors $\prod_v\rho_v$ exactly and $M(f)=H(f)$; on a fixed signed-permutation profile there is no preference for native words.

There is a quantitative version for sparse Fourier weights. Consider a fixed word or profile for which the shared-window planting argument applies, with no extra guards. All histories of that word are equally likely under the fair splits. The density of the planted tag marginal, relative to the uniform tag marginal on $(A,U)$, is precisely $X_f=H_f(U)/(H(f)\prod_v\rho_v)$. The existing planted-versus-uniform sequential comparison gives $\mathbb E_{A,U}|X_f-1|\le2\delta$ when its TV error is $\delta$. This statement uses the comparison **before** excluding any over-cap leaves and a balanced-choice rule that samples the histories uniformly. A root-only restriction with equal probability on a specified subset of first splits also has constant history weights because the product of the unconditioned descendant counts is the same for every first split of a fixed word. For general additional guards with unfiltered lost probability $\eta$, the unnormalized restricted density differs in $L^1$ from the unrestricted density by exactly $\eta$; renormalizing surviving histories costs at most a further $\eta$ in $L^1$. All such errors have to be uniform on the profile being used.

The patterns and coefficients can depend on $A$ in this comparison if at every $A$ the normalized weight is bounded by $K$ and has mean one over $U$. The annealed mass of $f$, now averaging over both $A,U$, satisfies
$$
        \left|\frac{\mathbb E_{A,U}[W_A(U)H_f(U)]}
                           {H(f)\prod_v\rho_v}-1\right|\le 2K\delta .
$$
In particular when $2K\delta<1$, a subset occupying a fraction $\alpha$ of a fixed profile of constant $H(f)$ has mass fraction at most $\alpha(1+2K\delta)/(1-2K\delta)$ in this doubly annealed measure. The fixed-$A$ contraction above is inexpensive; exact averaging of an arbitrary input-dependent family over all $p-1$ multipliers is a separate cost. Choosing a multiplier uniformly and then normalizing its physical state uses yet another law. No pointwise estimate at a handpicked $A$ follows from the averaged comparison.

A related bound applies directly to a uniform draw from one root interval. Let a deterministic half-domain have $V$ records, at most $H$ at any one syndrome, and let $J$ be its useful records. For a uniformly affinely permuted interval of density $\rho$, its occupancy $X$ has mean $\rho V$ and variance at most $H\rho V$ by pairwise sampling without replacement on distinct syndromes. Its expected number of useful records is $\rho|J|$. With an empty interval recorded as failure, the chance that a uniform record from the admitted half is useful is at most $2|J|/V+4H/(\rho V)$, by splitting at $X=\rho V/2$. For the full physical half-ball of cap $\lceil B/2\rceil$ at a native minimum, $H\le2n+1$ by the obtuse-fiber bound. If $B\in[cn,.067310n+O(1)]$, $\rho\ge2^{-B}$ and $c>0$ is fixed, the ternary slice gives $\rho V\ge 2^{-B}2^{\lfloor B/2\rfloor}\binom n{\lfloor B/2\rfloor}=\exp(\Omega_c(n))$. The dilution estimate for this one-sided source can therefore persist even in an exponentially narrow random root window. A domain already chosen using the same $(A,U)$ requires a separate correlation analysis.

The Fourier contraction prices the complete physical source for a specified tag bias, independently of the number of admitted residues at an upper junction. Its original native mass is a further question. A separate verifiable root test, or a proof that an input-selected bias gives an inverse-quasipolynomial fraction of minimum words, is still required for arbitrary dense prime inputs.
