# Metric reduction before polynomial-bank acquisition

Exact ordinary Gram--LLL gives input-derived marked-lattice normalization
with quantitative bounds independent of an arbitrary unimodular input
shear. It is not a canonical basis algorithm and does not guarantee useful
relations in the polynomial bank subsequently chosen from an orbit chart.

The threshold-core operation below refines the existing
[all-child original-chart refresh](ADAPTIVE_NORM_BANK_ACQUISITION.md#refresh-every-child-in-the-original-chart).
That source already proves short-word preservation, invariant cores, rank
decrease, and a final height bound. The largest admissible Gram--Schmidt
prefix and its bounded-height reuse are already proved in
[Isolated affine renewal](../../ISOLATED_AFFINE_RENEWAL.md#keeping-modular-information-between-attempts).
The refinement here applies that existing prefix operation before each
invariant-core computation, thereby sharpening the intermediate cost in
the first source. It is not a new LLL-prefix theorem.

## Ordinary LLL bounds the transported marked input

Let G be a positive definite integral d-by-d Gram matrix and S an integral
isometry with minimal polynomial X^f+1, where f is a power of two and d=fR.
This includes nonfree modules. Exact 3/4-LLL gives an integral unimodular U;
transport both structures as G'=U^T G U and S'=U^-1 S U.

Write d_i for squared Gram--Schmidt pivots. Size reduction and Lovasz give
|mu_ij|<=1/2 and d_i<=2d_(i+1). If d_k<=B, then for i<=k,

    q(b_i) <= 2^(k-i)B + (B/4) sum_(j<i) 2^(k-j)
           <= 2^(k-1)B.                               (1)

Let lambda_d be the last ordinary successive minimum. Among any d
independent words one has nonzero last basis coefficient, so
d_d<=lambda_d^2. Bare LLL therefore gives

    max_i G'_ii <= M := 2^(d-1) lambda_d^2.             (2)

The right side is intrinsic to the metric lattice; its acquisition is not
needed to run LLL. Cauchy gives |G'_ij|<=M. Let Delta=det(G)>=1.
Principal-minor Hadamard gives (G'^-1)_jj<=M^(d-1)/Delta. Since every
power of S' is an integral isometry, the dual-coordinate bound gives

    |(S'^a)_ji| <= M^(d/2)/sqrt(Delta)                 (3)

for every a. These are bit bounds, not polynomial numerical bounds on M.
Intrinsic metric anisotropy can remain large.

For E-rank one, scalar rotations of any nonzero shortest word are f
independent equal-length vectors. Thus lambda_d^2=mu, the squared minimum,
and max_i G'_ii<=2^(d-1)mu. No principality or canonical-metric assumption
is needed for this unary statement.

## Orbit-chart denominators and metric ratios

Choose independent scalar orbits of standard coefficient vectors until
they span Q^d. Their integral column matrix C is acquired by rational
linear algebra. Every column has G'-energy at most M. With H_C=C^T G'C,

    |(H_C)_ij|<=M,
    det(C)^2 Delta=det(H_C)<=M^d.                      (4)

Consequently the common denominator D of C^-1 satisfies

    D divides |det C|,
    1<=D<=M^(d/2)/sqrt(Delta).                         (5)

Applying the metric-coordinate bound to e_i in the C chart also gives

    |(C^-1)_ji|<=M^(d/2)/(|det C| sqrt(Delta)).         (6)

The chart, action, marked Hermitian coefficients, and numerators of
D*C^-1 therefore have bit heights polynomial in d and log M. For example
M^d/Delta is a conservative numerator bound. D need not be one;
nonprincipality or nonfreeness is not normalized away.

The conservative spectral bounds lambda_max(H_C)<=dM and
lambda_min(H_C)>=Delta/(dM)^(d-1) also control metric ratios. Normalized
Fourier coordinates orthogonally identify H_C with the realifications of
the embedding Hermitian blocks, so they obey these same spectral bounds.
The numerical ratios can still be exponential.

## Bounded intermediate lifts at a threshold

Fix original integral coordinates Z^d0, Gram G0, scalar action, and B>0.
Let L=Z^d0 intersect V be any saturated homogeneous E-stable child.
Apply LLL in its integral basis, retaining the physical vectors in the
original coordinates.

Let k be the LARGEST index with d_k<=B. If none exists, every nonzero word
exceeds B, by its last nonzero coefficient. Otherwise every through-B word
lies in the first-k prefix, since all later pivots exceed B. Equation (1)
bounds every retained prefix vector immediately.

If k=d, stop. Otherwise let W be this prefix span and form

    V_new = intersection_(a=0,...,f-1) S^(-a) W.

Every through-B word survives because all its scalar rotations have the
same energy and also lie in W. This core is proper and E-stable. Replace
the child by Z^d0 intersect V_new using integer kernels and saturation.
Zero core certifies exclusion; each nonzero step decreases E-rank, so
there are at most R steps.

Every retained vector has the ORIGINAL-coordinate bound

    |v_j|^2 <= 2^(d-1) B (G0^-1)_jj.                  (7)

Thus each new W is described by integers of polynomial height in the
original input, dimension and cap bits, independently of earlier child
charts. Its core and saturated intersection use these bounded vectors
and the fixed original action. Exact normal forms produce the next basis
at this same polynomial height, without a repeated dimension-power
amplification of the preceding child's height. The first LLL still charges
the incoming written basis; after the first proper cutoff its height
resets. At most R calls give polynomial bit cost in the original data,
incoming basis size, dimension and cap bits.

This refinement assumes saturated homogeneous children. Any additional
finite-index or affine conditions must be retained and charged; replacing
such a child by the original lattice's whole subspace intersection can
enlarge it incorrectly.

## Scope

Different reduced bases can produce different E-charts and integer
polynomial image lattices. These bounds prove neither short dual
polynomials nor line capture, and do not make numerical chart indices
small. A new metric-LLL acquisition experiment is distinct from the
previous frozen experiment and must retain its original outcomes.

Likewise a panel testing only one ordinary LLL normalization does not
execute the threshold-core refinement or resolve every possible child.
