# A root-closed short Hom basis with no sparse minimum hit

Analytical note, 9 December 2026. The Socratic peer proposed the unit-multiplied basis after testing a triangular basis; the proof auditor independently checked the inverse coefficients and every-place scope. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. The particular basis and the coverage question

Let n>=8 be a power of two, K=Q(zeta_(2n)), R=O_K, sigma=sigma_5, E=Q(i), and f=n/2. Thus zeta^f=i and sigma has order f. Use the original lattice L=R with squared coefficient norm q0. Its minimum is one and its complete first shell is {zeta^h:0<=h<2n}. The integral sigma-semilinear Hom module consists of the maps d sigma with d in R. Its normalized physical Hilbert norm is sqrt(q0(d)), since sigma is a q0-isometry. Its ordinary successive minima all equal one.

Set

    u=1-zeta+zeta^2=(1+zeta^3)/(1+zeta),
    B_j=u zeta^j sigma,             0<=j<f.                 (1)

The element u is integral and has absolute norm one: the numerator and denominator in (1) both have norm two, since zeta -> zeta^3 is a Galois automorphism. Hence u is a unit. The maps B_j form a Gaussian integral basis of the Hom module, and {B_j,iB_j:0<=j<f} is an ordinary integral Z-basis. All its maps are integral automorphisms of R. Its maximum Hilbert norm is sqrt(3), and every physical operator norm is at most three, because every conjugate of u has absolute value at most three. Multiplying the whole basis by any root of unity merely permutes its Gaussian basis lines. Thus adding all root twists introduces no new lines. The entire basis is constructed from the original mark by polynomial bit operations, without supplying any minimum.

Consider the precise sparse-Hom relation

    (sum_(j in S) lambda_j B_j)x=x mod P^v R,
    lambda_j in O_E/p^v,            p=P intersect O_E,      (2)

at any odd sigma-stable prime P and any v>=1. Ordinary supports using the iB_j as additional columns are also allowed; their two coefficients on the same Gaussian line combine into one lambda_j. We prove that no minimum x satisfies (2) when fewer than f Gaussian directions are used. In particular an ordinary support of size k<f cannot work. This is a statement about the displayed acquired basis and equation (2), not about every choice of a short basis or every recurrence/pencil bank.

## 2. The inverse has no vanishing odd-local coordinate

Write u^(-1)=sum_(j=0)^(f-1) c_j zeta^j in the Gaussian power basis. Comparing coefficients in (1-zeta+zeta^2) sum c_j zeta^j=1, with zeta^f=i, gives

    c_j=c_(j-1)-c_(j-2) for 2<=j<f,
    c_0+i c_(f-2)-i c_(f-1)=1,
    c_1-c_0+i c_(f-1)=0.                                  (3)

For a=c_0,b=c_1 the recurrence repeats the six-term cycle (a,b,b-a,-a,-b,a-b). A power of two f>=4 is congruent to either two or four modulo six. Substitution in the two boundary equations gives

    (a,b)=(-i,1-i) if f=4 mod 6;
    (a,b)=(1-i,-i) if f=2 mod 6.                            (4)

Consequently every c_j is a Gaussian unit or a unit times 1-i. None vanishes at ANY odd Gaussian prime. Multiplication by a root zeta^h permutes Gaussian power-basis positions and multiplies their coefficients by powers of i, so the same assertion holds for the coefficients of zeta^h/u.

At an odd sigma-stable P the unramified decomposition group contains <sigma>. For this dyadic field its exponent is f and <sigma> has order f, so the decomposition group equals <sigma>; in particular P is inert over its Gaussian prime p, and the local fixed ring is O_E/p^v. The powers 1,zeta,...,zeta^(f-1) are a basis of R/P^v over O_E/p^v. This also follows by localizing the global free Gaussian power basis and using pR=P. Multiplication by the unit u preserves that basis. Therefore these coordinates remain unique at every depth, and all f coordinates of every zeta^h/u remain nonzero, indeed units.

## 3. Every minimum fails every smaller support

For a first word x=zeta^h the required multiplier x/sigma(x) is zeta^(-4h). It is a unit, so (2) is equivalent, with no precision loss, to

    sum_(j in S) lambda_j zeta^j = zeta^(-4h)/u mod P^v.     (5)

The right-hand side has all f coordinates nonzero by Section2. The unique-coordinate comparison in (5) requires every Gaussian direction. Ordinary i-pairs do not lower that requirement. This holds for every first word, every eligible odd P, and every positive v. No product of such places and depths supplies a hit for a support k<f, whether that support is common across places or chosen separately at each place. All individual basis maps remain locally invertible throughout; invertibility is not the failing condition.

For contrast, the ordinary Gaussian power basis {zeta^j sigma} represents every target zeta^(-4h) on one Gaussian line, including at every odd place and depth. The SAME original easy lattice thus has a successful support-one basis and the displayed uniformly short root-closed basis requiring linear support.

## 4. Exact conclusion and prior credit

The published [canonical-flag Hom-map construction](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/SHORT_INTEGRAL_SEMILINEAR_MAPS_FROM_THE_CANONICAL_FLAG.md), SHA256 `c3a365f0fcb46eb24ce7f4e44f474cc160b41c65708f40af8c00faa5556a8448`, supplies input-generated short integral Hom maps and locally invertible sparse combinations, while explicitly separating recurrence coverage. The published [sparse-Hom support corollary](SPARSE_HOM_SUPPORT_SEARCH_VIA_SEMILINEAR_PENCILS.md) (SHA256 `1380e1c8524ddf884c4d83cf6bcd542268d0a465f0a9d35bf7ce91f333997d03`) likewise makes its common-support minimum coverage a hypothesis. Neither prior claims that metric shortness alone implies that hypothesis. No result from either is needed to prove (1)--(5).

The example shows that even a sqrt(3)-approximate shortest basis, bounded physical operator norms, source automorphisms, all-odd-place invertibility and closure under root twists do not force sparse coverage for the displayed fixed-field multiplier equation. It does not exclude an input-dependent Gram-adapted rule that selects or normalizes a better basis; the standard basis already does so here. It does not concern higher-degree scalar recurrences, nonlinear parameterized maps, changing the linear side of a pencil, cap-only equations or arbitrary tensor suppliers. No unrestricted runtime lower bound or high-minimum family assertion is made.

Full analytical coverage through (5), Sections 1--4. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS.
