# Affine-orbit orientation preserves whole-source polynomial values

Research audit, 2026-12-09. Socratic peer derived the recession/Newton equality and the bounded-offset formula test. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. No mathematical execution accompanies this proof.

## 1. The actual affine source and all rotation comparisons

Let n>=4 be dyadic, R=Z[X]/(X^n+1), and let p be an odd prime with a supplied primitive 2n-th root a in F_p. Put P={z in R:z(a)=0} and

    C={z in R:(1-a)z(a)=1}, q0(z)=sum_(i=0)^(n-1) z_i^2.

The source is nonempty: an integer representative of (1-a)^(-1) is a word. Define Tz=Xz+1 and W0=1+X+...+X^(n-1). The map T permutes C, because a/(1-a)+1=1/(1-a). It has order 2n. For 1<=j<=n, direct expansion gives

    q0(T^j z)-q0(z)=j-2 sum_(i=n-j)^(n-1) z_i,
    q0(T^(-j)z)-q0(z)=j-2 sum_(i=0)^(j-1) z_i.          (1)

These forward and inverse comparisons cover the entire orbit. Thus C_or={z in C:q0(z)<=q0(T^jz) for every j} consists exactly of the words satisfying all prefix and suffix bounds in(1). It contains a least element of each supplied orbit and all global minimum words. Neither membership in C_or nor computing a minimum of a SUPPLIED orbit acquires a minimum-bearing orbit.

## 2. Exact ordinary value-module equality

Supply any finite vector Phi of polynomials in the ordinary rational coordinates z_i, with coefficients in K=Q(zeta_(2n)) and numerical total degree at most D. Fractional coefficients, Galois readings, and written polynomial tensor outputs are allowed. Define ordinary Z-spans of actual values. Then

    span_Z Phi(C_or)=span_Z Phi(C).                      (2)

Indeed fix any z in C, set H=max_i |z_i|, and choose the integer K0=1+ceil(H/p). Since pW0 belongs to P, all z-t pW0 remain in C. For every integer t>=K0 each coordinate is strictly negative. Every prefix and suffix sum is then negative, so these words satisfy ALL inequalities(1) strictly. The vector-valued polynomial f(t)=Phi(z-t pW0) has degree at most D. Ordinary Newton interpolation gives

    f(0)=sum_(j=0)^D binom(-K0,j) Delta^j f(K0).         (3)

Every coefficient is an integer, and every forward difference in(3) is an integer combination of f(K0),...,f(K0+D). Hence Phi(z) lies in the left side of(2). Reverse inclusion is immediate. If Phi has a constant-one coordinate, the combination coefficients sum to one, also proving equality of the ordinary integer affine hulls of the two value sets.

Consequently the R-spans and every integer-valued coefficient dual are also unchanged. This includes identities and rank-deficient output spaces: equality of the actual ordinary value modules is proved before taking any span, dual, quotient or output map. The assertion holds at each finite numerical degree, not only for a chosen low-degree bank.

The transformation is effective on any supplied finite actual-point generating list for the whole-source module. Replace each point by its D+1 displayed oriented words; their values generate the SAME module. The translated coordinates have absolute value at most 2H+(D+2)p. Their bit heights and the interpolation coefficients' bit heights are polynomial in D, original point height and log p. There is no iteration through numerical K0. Known whole-source acquisition retains its written feature-size/downward-closure costs; this lemma does not make an implicitly huge feature bank small.

This is expressly an UNCAPPED equality. The translation by pW0 can raise energy far beyond the original minimum or a proposed cap. It proves no equality of capped values, no nonemptiness of a short oriented class, and no limitation on geometric processing of the orientation inequalities. Applying only a subset of the comparisons cannot improve the whole-source value module either, because its source lies between C_or and C.

## 3. A concrete sparse-offset invariant bank

Put m=n/2, xi=X^2, R'=Z[xi], and P'={v in R':v(a^2)=0}. Write z=u(xi)+Xv(xi). If s=v(a^2) and t0=(1-a^2)^(-1), the other child label is (1-a)^(-1)-as=t0-a(s-t0). The rotation T sends delta=s-t0 to -a delta. Since -a generates the order-2n group, delta^(2n) is a complete orbit invariant for these FINITE-FIELD LABELS, not for the original physical words.

For a finite explicitly generated bank B of eta in R' with coefficient norm ||eta||<=H0, acquire the values beta_eta=eta(a^2)^(2n) and ALL roots delta of delta^(2n)=beta_eta. They are simply a^j eta(a^2), 0<=j<2n, or zero; no supplied root or factorization is hidden. For even j the v-child label is t0 plus the evaluation of xi^(j/2)eta. For odd j the u-child label is t0 plus the evaluation of -xi^((j+1)/2)eta. At least one child therefore has the form t0+eta'(a^2), with ||eta'||<=H0.

Let U=p^(1/n). Every original representative v' of that child satisfies

    r=(1-xi)(v'-eta')-1 in P', r!=0,
    ||v'|| >= (U^2-1)/2-H0.                             (4)

Nonzero follows because 1-xi is a nonunit of R', so its inverse is not integral. The nonzero integer norm of r is divisible by p. Norm/AM--GM in degree m gives ||r||>=p^(1/m)=U^2, while ||r||<=2||v'-eta'||+1, proving(4).

The actual parent affine minimum has length at most nU/2. To see this without assuming a supplied short word, Minkowski's cube theorem gives some nonzero g in P with ||g||<=sqrt(n)U. Its n rotations are a rational basis and lie in P. Their Gram--Schmidt lengths are at most ||g||, so nearest-plane rounding in their integral span gives covering radius at most sqrt(n)||g||/2<=nU/2. Round any feasible affine word by that sublattice. This is an EXISTENCE upper bound used to disprove coverage; acquiring g is not smuggled into a claimed algorithm.

Thus no candidate pair in the bank can attain the parent minimum whenever

    U^2-nU-1-2H0>0.                                     (5)

The conclusion holds even if exact unrestricted child optimizers are granted. Without such an oracle, their actual costs remain additional; a small candidate menu does not itself price the child solves. The exclusion does not use or contradict the promise that the affine minimum is strictly below the homogeneous minimum. It applies to every promised input satisfying(5), as well as other inputs.

One fully acquired sparse formula family consists of all binary arithmetic formulas with at most k>=1 leaves from {0,+/-1,+/-xi^j:0<=j<m} and operations +,-,multiplication. There are exp(O(k log(n+k))) syntactic candidates. Their coefficient l1 norms are at most 2^k by induction, hence H0=2^k is valid. Ring reduction, modular evaluation, the power 2n and all rotation roots have polynomial cost per candidate in n,k,log p. Therefore k polylogarithmic gives a QP acquired bank, yet it has ZERO minimum hits when U^2-nU-1-2^(k+1)>0. This charges the bank's acquisition rather than assuming its useful invariant values are supplied.

## 4. Prior credit and the changed supplier question

The separate unpublished workspace manuscript `research-audits/dyadic-single-row/FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md` supplied the fixed-pole problem, orientation formulas, half-degree orbit invariant and the eta=0 failure example. The residual-optimization section was read at SHA242ee7b2290be20748f8f2c497749b189f78b49f335c34ab4c28229eac584a51 and reread after the independent dual-price additions at SHAc16696746c05ff2bf0abf0d3cc3dbaec94f4ef5552a9387fa949b910478ed58b. It is unbundled attribution; Sections1--3 reproduce every argument used here, without importing its compiler, sampler or hardness claims.

The tracked [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), especially its final Newton/finite-graph alternative, already prices integral polynomial translation and whole-affine-source value generation. The use of consecutive Newton nodes is inherited. The additional scoped observation is that this particular all-orbit orientation source has a common recession ray, so its polynomial value module is unchanged. No new general closure algorithm is asserted.

The sparse-offset exclusion permits high-height input-dependent offsets, divisions, and other invariant constructions. In particular an actual short child v leads to the FRACTIONAL offset v-(1-xi)^(-1); it is not an integral small-house offset of Section3. Acquiring such offsets at the parent radius is a different question. The unrestricted fractional source has all F_p residues, so merely listing every attained invariant would have 1+(p-1)/(2n) values. A cap-sensitive or correlated selector is still needed. Neither(2) nor(5) is a lower bound against that selector, arbitrary tensors, or exact SVP.

Author FULL final repository-copy readback through(5), Sections1--4: PASS. All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
