# Shifted real decoding and spectral profile selection

Alexander Kolpakov

The [shifted real-ideal decoder](SHIFTED_REAL_IDEAL_DECODING.md) passes the determinant, evaluation and bit-cost audit. Its gain is arbitrary translates at a radius greater than the ideal scale, with constant output size. The separate [mixed-power obstruction](MIXED_SPECTRAL_POWER_PROFILE_OBSTRUCTION.md) passes for exact representation. It does not exclude approximation within the new radius. No numerical replay was repeated.

## Decoder calculation

Write $K=\mathbb Q(\zeta_{2n})$, $F=K^+$, $m=n/2$. For a fractional real ideal $\mathfrak a$ and totally positive $\beta$, set
\[
 q_\beta(y)=\operatorname{av}_F(\beta y^2),\qquad
 \kappa=(N_F\mathfrak a)^{1/m}(N_F\beta)^{1/(2m)}.
\]
The real lattice's normalized determinant is $2^{(m-1)/(2m)}\kappa$, not $\kappa$.

Fix rational $c<e^{1/4}$ and $0<R^2\le c^2\kappa^2$. With fixed $0<r<1$ and integer $k$, put
\[
 \lambda=\frac{k(1+r)}{2rR^2},\qquad
 M=\bigoplus_{j=0}^k(\mathfrak a O_K)^{-j}T^j.
\]
These polynomials evaluate integrally on $\mathfrak a$. The monic Hermite recurrence
$H_0=1$, $H_1=T-t$, $H_{j+1}=(T-t)H_j-jH_{j-1}/(\lambda\beta)$ is defined over $F$. Its change from monomials is unitriangular, even for a fractional center.

Giving coordinate $j$ local squared norm $j!(\lambda\beta)^{-j}$, and using $N_K(\mathfrak a O_K)=(N_F\mathfrak a)^2$, gives
\[
 \operatorname{nd}(M)^2=(\sqrt\lambda\,\kappa)^{-k}
             \left(\prod_{j=0}^k j!\right)^{1/(k+1)}.
\]
Thus the center changes the written height but not the determinant or radius.

For $z_\sigma=\sqrt{\lambda\sigma\beta}\,\sigma(x-t)$, squared evaluation norm is $\sum_{j=0}^k\mathrm{He}_j(z_\sigma)^2/j!$. The probabilists' rescaling of Mehler's identity gives
\[
 \sum_{j=0}^k\frac{\mathrm{He}_j(z)^2}{j!}
 \le r^{-k}(1-r^2)^{-1/2}\exp\!\left(\frac{rz^2}{1+r}\right).
\]
[DLMF 18.18.28](https://dlmf.nist.gov/18.18.E28)

Since $\operatorname{av}(z_\sigma^2)\le\lambda R^2$, the determinant times the geometric mean of squared evaluation norms is at most
\[
 E_k=(1-r^2)^{-1/2}
 \left(c\sqrt{\frac{2e}{k r(1+r)}}\right)^k
 \left(\prod_{j=0}^k j!\right)^{1/(k+1)}.
\]
Stirling summation gives $\log(E_k)/k=\log c-1/4+\frac12\log(2/[r(1+r)])+O_r(\log(k+1)/k)$. Fixed $c<e^{1/4}$ permits fixed $r$ near one and fixed $k$ with $E_k<1$. This is not a uniform fixed-rank bound when $c$ approaches the endpoint with the input size.

## Completeness and error model

The first nonzero canonical term $S$ is semistable and has normalized determinant at most that of $M$. If evaluation at an eligible point is nonzero on $S$, quotient by its saturated kernel. Semistability bounds this rank-one quotient's normalized determinant **above** by $\operatorname{nd}(S)$, by covolume multiplicativity and the lower bound on the kernel's normalized determinant. Evaluation would give a nonzero integral ideal of normalized determinant at most $\sqrt{E_k}<1$.

Thus the same term vanishes at every requested point. Any nonzero polynomial from it has at most $k$ field roots. Factoring and checking the real field, ideal and exact ball yield the entire list.

For fixed $k$, the ideal powers, translated Gram, roots and membership tests have polynomial bit cost. Corollary 9.9 returns a correct, certified filtration or a recognized failure, with success probability at least one half. Retrying gives zero-error expected quasipolynomial time. This is a complete-list guarantee, not merely verification of returned words. [Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L385) · [Zero-error convention](../../research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean#L136)

The finite certificate source was inspected without execution. Its series tail proves $e<27183/10000$, and its integer inequality is the resulting upper bound for $E_{256}^{2\cdot257}<1$ at $c=5/4,r=999/1000$. The six-point example exhausts the possible coordinates.

## Prior and the actual gain

Cohn--Heninger already use auxiliary polynomials for translated number-field ideals, including centers with denominators. Their per-embedding bounds and exponential dependence on growing degree at the full norm-product threshold do not give this weighted RMS quasipolynomial theorem. [Theorem 1.3 and §5.4](https://arxiv.org/pdf/1008.1284#page=20)

The ideal-power module and simultaneous evaluation-vanishing argument already occur in the repository's positive-trace decoder. Hermite--Mehler replaces its positivity and centering conditions by an arbitrary shifted RMS condition. The Hermite characterization of the sphere's Vandermonde extremizers is also classical; its use here is an independent list-size check. No priority or sharpness claim is needed. [Earlier filtration argument](../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration) · [Vandermonde extremizers, Theorem 2.3](https://arxiv.org/pdf/1312.6193#page=11)

## Profile neighborhoods do not solve arbitrary real children

For $P=hI\bar I$, the real ideal $\mathfrak a=P\cap F$ extends back to $P$, by the relative ideal norm. With $\beta=1$ its decoder scale is $\kappa=(N_KP)^{1/n}=g$, the original line's **squared** determinant scale.

A conservative rational grid on a written affine $s$-plane, with fixed mesh proportional to $\kappa/\sqrt s$, covers all projected positive profiles through energy $B$: their RMS magnitude is at most $\sqrt m B$. For fixed $c_0<c_1<e^{1/4}$ the grid uses
\[
       \left(1+O_{c_0,c_1}(\sqrt{sm}\,B/\kappa)\right)^{O(s)}
\]
centers. Shifted decoding and exact filtering list every profile within distance $c_0\kappa$ of the plane. This is quasipolynomial for $s=O(\log n)$ and $B/\kappa=\operatorname{poly}(n)$, including empty calls. It removes exact plane membership, but not center selection or complex-word realization. [Affine search audit](AFFINE_PROFILE_SEARCH_AUDIT.md)

For a phase-menu real child, $\kappa_{\rm child}^2=e_c=g_{\rm parent}(2^\epsilon T)^{1/m}$. The new centered cutoff is $B<\sqrt e\,e_c$. The earlier centered positive-trace method already reaches fixed constants below $1.733458\ldots$ times $e_c$, greater than $\sqrt e=1.648721\ldots$. The cofactor-preserving amplifier has $T=1$ and growing $\mu/g$, putting even its actual child minimum outside both ranges. The gain is arbitrary centers, not an unrestricted child optimizer. [Child scales and amplifier](REFLECTION_CHILD_PRICING.md) · [Phase reduction](SMALL_PHASE_FIELD_LIST.md)

## Exact mixed powers and approximate coverage

The mixed construction excludes sparse marked-coefficient ratios $\sum_\ell\alpha^{i_\ell}A_\ell/\sum_\ell\alpha^{i_\ell}D_\ell$, with supports, coefficients and signed integer exponents chosen after reading the full Gram.

Its main steps check. Galois transitivity and the matroid-union criterion give disjoint row bases for independent exponent blocks with total rank at most $m$. Split-prime determinant terms have valuations $v(C_A)+\sum_j e_j i_{A(j)}$. The coefficient intercepts are polynomially bounded by field norms. For fixed distinct exponents, lower-envelope breakpoint counting gives a unique least-valuation term with probability at least $3/4$ per prime.

The arrangement of all bounded-coefficient comparison hyperplanes, **including lower-dimensional faces**, has $\exp(O(n^2\log n))$ patterns. Independent choices at $n^4$ primes cover all patterns and all bounded profiles by a union bound, with no enumeration of unbounded exponents. Linnik supplies polynomial-size primes using an auxiliary modulus; no near-linear prime assumption is used. CRT and rational approximation preserve the assigned valuations with physical perturbation at most $n^{-10}$. The constructor has expected polynomial bit cost and high-probability exclusion, not an individual-output exclusion certificate.

On a separate guarded band family, the spectrum-only response proof gives a quantitative RMS gap: disjoint alternating eigenvalue pairs force a positive fraction of embeddings to have error at least one for $o(n)$ real-power terms. The multiplier is bounded below while the decoder scale is $\Theta(\log n/n)$, so the miss is $\Omega(n/\log n)$ decoder radii. Three marked lags recover that profile exactly. [Spectral response proof](SHARP_SPECTRAL_PROFILE_RESPONSE.md#even-sparse-arbitrary-powers-have-a-cost)

The mixed-power argument supplies determinant nonvanishing, not a distance bound. It therefore does not exclude the neighborhoods made affordable by the shifted decoder. Choosing those neighborhoods with uniform minimum coverage remains open, as does unrestricted exact SVP.

## Learning projections, cuts and levels

The later [learned spectral-level operation](LEARNED_SPECTRAL_LEVEL_SETS.md) removes additional advice from a specified feature model. Given $d$ written real-field features, it searches every linear projection of their embedding values, every partition by $k-1$ thresholds and every set of bin heights. Projection directions and thresholds are not supplied.

The arrangement enumeration is finite and priced. Put $D=d+k-1$. Every strict realizable partition admits a positive common margin after scaling its projection and threshold parameters into a box. Maximizing that margin gives a vertex in $D+1$ variables. Enumerating active sets among the signed score boundaries, threshold gaps and box faces covers every partition in $(2+mk+D)^{O(D+1)}$ operations, including dependent systems and duplicates. Exact arithmetic in the distinguished ordered copy of $F$ handles nearly coincident scores; no separation promise is needed.

For a fixed partition the directions $h1_C$ are orthogonal. The projection of an affordable positive profile onto their span has physical coordinates bounded by $\sqrt m B$. Grid this projection, rather than the unbounded heights of an arbitrary initial prediction. This gives $(1+O(\sqrt{km}B/g))^k$ centers at fixed accuracy. The indicators need not be field elements. Inverse Fourier coefficients followed by rational dyadic rounding convert each embedding prescription into a legal field target, with the claimed Parseval error. Exact ordered-field least-squares tests filter the decoded profiles. The construction is quasipolynomial for $d,k=O(\log n)$ and polynomial $B/g$.

This is a complete search for **value profiles near the model**. General complex realization still has the earlier allocation cost, up to
\[
        2^{\,n\log_2(B/g)/(4\log_2(2n+1))}
          \operatorname{poly}(S)
\]
per profile by square-root search. Testing squares and inexpensive class branches alone does not establish unrestricted physical coverage.

The positive control passes. On its guarded overideal,
$g=\Theta((\log n/n)^{1/4})$, while a real integral anchor has two embedding heights $M,3M$ up to error $E=O(\sqrt{n\log n})$, with $M=\lceil n^{4/5}\rceil$. Its rotations satisfy the approximate-frame contract since $q(w)/g=O(n^{37/20}/(\log n)^{1/4})=o(\Phi_n^2)$. The single feature $h_w$ separates the two groups without a supplied mask. Two heights give error $O(E/M)=o(g)$, and the winning profile has ratio $b/h_w=1/w^2$. An exact real square root and membership test therefore recover a true shortest word. One ray instead has residual at least $4/\sqrt{41}-o(1)$. The public cap $B=q(w)$ also works, so a separately supplied native cutoff of two is unnecessary.

This control constructs $w$ using a known native chart, then gives it in written coordinates to the selector. After that, the selector needs only $G,J,w$. It does not prove that the actual approximate-frame algorithm returns this or another suitable anchor.

The separate constant-level lower bound also passes: on the band control, $\Omega(n)$ relative-profile samples are separated by $\Omega(1/n)$. Any $k$ levels leave a positive fraction at error $\Omega(1/k)$, even with arbitrary bin assignments. Since $g=\Theta(\log n/n)$ and the physical multiplier is bounded below, fixed-radius decoding requires $k=\Omega(n/\log n)$. This does not apply to feature-valued fits inside bins; three marked lag functions recover that control exactly.

The remaining advice is therefore not the projection, cuts or bin values. It is a feature and anchor acquisition rule, with a proof that its affordable model contains and realizes a minimum. All these checks were read-only; no new trials or success measurements were added.

## Public thinning bypasses the supplied frame on one version

The later refinement gives a different Gram-only solver when the retained bulk factor $H'$ is public and all fine pairs are retained. For $A'=H'C$, unknown fine orientations cancel in $D'=A'\bar A'=H'\bar H'C\bar C$. Hence the input value ideal satisfies $VD'=(\beta)$ even with unequal valuations above the split prime. A positive-generator list at a fixed mean-to-norm ratio contains the true $\beta$.

For every verified generator $b$ of this ideal and $J=H'I$,
\[
                         (b)/(\alpha J\bar J)=C\bar C.
\]
False generator candidates therefore retain the same affordable norm-completion budget, with normalized cofactor at most $2^{1/32}<2$. This uses existing positive-generator and norm-completion algorithms, rather than learned bins.

Acceptance is exact. In the returned word's chart, check the cofactor support and guard excluding fractional words through coefficient energy two. The inequality $\operatorname{av}(b)<2\min_\sigma\sigma b$ forces every competitor through its cost to be integral of coefficient energy one. Thus the word and its signed rotations are the shortest shell. The true branch succeeds with constant probability in a bounded round; certified acceptance and retries give the zero-error expected QP bound.

The prime and retained bulk schedule must be public, regenerated, or covered by a separately priced search. They cannot be inferred from canceled valuations of $V$. This removes the supplied-frame requirement on that version, not on arbitrary hidden thinning.

## Symmetrization correction for hidden thinning

For an arbitrary integral divisor $J\mid D_{\max}$, membership $\beta\in VJ$ is equivalent to $J\mid D'$. A real decoder, however, uses the scale of $(VJ)\cap F$. At the odd split support set $J_{\rm eff}=J\cap\bar J$. Since $V$ is extended from $F$,
\[
 ((VJ)\cap F)O_K=VJ_{\rm eff},\qquad
 N_K(D'/J_{\rm eff})\le c^n
\]
is the necessary norm-budget condition. The earlier formula with $J$ was too strong unless $J=\bar J$. For example, choose $D'=P^2\bar P^2$ and $J=P^2$ on each selected pair. Then $J_{\rm eff}=D'$ and the real contraction is already $(\beta)$, although $N(D'/J)$ may be large. Restricting to conjugation-stable correcting divisors is without loss for this real search.

The counting conclusion survives. A fraction tending to $1/4$ of $\Theta(n)$ bulk pairs is selected. Every untouched pair loses $p^4$ in the corrected norm budget. A successful divisor must touch all but $O(n/\log n)$ selected pairs and no unselected pair. A fixed divisor touching $s=\Theta(n)$ specified pairs succeeds with probability at most $(K/N)^s=\exp(-\Omega(n))$, by sampling without replacement. A quasipolynomial precommitted list still misses almost all thinnings.

CRT residues $b_0\equiv p^e\bmod\mathfrak q^3$, $e=0,1,2$, impose the required valuations. A sufficiently large denominator congruent to one modulo $p^3$ and a translation put all embeddings of $\beta$ in $[1,1.1]$ with polynomial bit height. The uniform bound $|\sigma b_0|\le2mp^3$ permits common choices independent of the mask. Thus the $p$-valuations of $V$ can all vanish. This is not indistinguishability of the full Gram: arithmetic away from $p$ and other Gram information remain available for adaptive correction selection.
