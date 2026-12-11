# Fourier carry sampling and a proper native prefix

**Alexander Kolpakov — Advent 2026**

Analytical note · 11 December 2026

**Later strengthening.** [Collective primitivity suffices](FOURIER_CARRY_SAMPLING_WITH_JOINTLY_PRIMITIVE_COORDINATES.md): the individual unit-coordinate hypothesis in the proof below can be removed with the same probability constants. The deterministic cyclic compiler then suffices in every fixed native rank, without factoring. The detailed stronger-hypothesis proof below is retained.

This gives a source-derived quantum sampler and a constant-rank lattice whose proper canonical prefix contains a nonzero tag of a fixed unknown first with constant probability. No favorable Fourier outcome is postselected. The tag uses centered modular readings, so a proper tag section is not yet an original-word reader. The separate [cap-linearization audit](CAP_LINEARIZATION_AND_ORIGINAL_READOUT_OF_THE_FOURIER_CUTTER.md) identifies this distinction exactly in the unary case. A [classical LLL reader](CLASSICAL_SHORT_PREFIX_READER_FOR_FOURIER_SECTIONS.md) replaces the filtration call at a separately stronger height; the [paired-ideal construction](PAIRED_FOURIER_IDEALS_AND_MEASURED_ORIGINAL_DESCENT.md) supplies an exact unary candidate in the original metric.

## 1. Finite input and explicit gates

Let n>=2 be dyadic, r fixed, N=rn, q odd, t^n=-1 modq, and let u consist of r unit-amplitude geometric strings u_(j,i)=a_j t^i modq. The a_j are units. Give

    V=Z^N+Z u/q,
    x(k)=[ku]_q/q,       k in Z/q,
    S=||u||^2/q in Z.

Here [.]_q is the odd-modulus centered representative, and u is any written integral lift. The geometric sum proves S integral. The block negacyclic isometry J acts on labels by t^-1. All primes dividing q are 1 mod2n; in particular every nonzero additive label has order at least2n+1.

Individual unit taps are not automatic for a general cyclic presentation. For this stronger-hypothesis version, one all-input implementation takes [the rough cyclic compiler](../dyadic-single-row/ROUGH_CYCLIC_CUBE_QUOTIENT.md), final equation (3) at k=1, with its verified quantum factoring and expected polynomial-bit cost. The deterministic compiler alone does not guarantee a unit coordinate.

The dual is V*={z in Z^N:u.z=0 modq}. We require the certified inequality

    lambda_1(V*)>2sqrt(N).                                (1)

This is a cheap compiler condition, not an SVP oracle. Clear the original coefficient lattice to an integral L subset Z^N of index d, so L* subset d^-1 Z^N. If its rough pencil is F=W+q_0 T I, then lambda_1(V*)>=(q_0 T-||W||)/d. Here q_0 is the rough compiler's known scalar and T its adjustable integer parameter; neither is the residue modulus q or residue root t. A written upper bound on ||W|| proves (1) by increasing T. The deterministic pencil has q_0=d, but its weaker unit-coordinate guarantee is not substituted for the rough compiler.

Set m=r+1. Compute a dyadic eta with

    q^(-1/N)<=eta<2q^(-1/N),
    tau=64(m+1)nN eta,
    B=4mn q^2 tau^2.

For example eta=2^-floor(floor(log2q)/N) works using integer bit length. Require the finite, exactly checkable gates

    tau<1/4,       B^(nm)<q^(2nm-2).                      (2)

No numerical loop to q is involved in these tests. The cutter alone imposes a polynomial numerical lower bound on q^(1/N), apart from the compiler's own requirements: since eta<2q^-1/N,

    B/q^(2-2/(nm))
      <65536 m(m+1)^2 n^3 N^2 q^(-2/(Nm)).                (3)

Thus (2) holds once q^(1/(Nm)) is larger than a suitable explicit polynomial in N. This is a sufficient lower bound, not an upper bound on the modulus produced from arbitrary written input. The rough same-rank cyclic compiler permits increasing its pencil parameter above any written bound, while preserving its source-minimum readout and polynomial original-bit height. Its determinant grows as that parameter to the N-th power, so (1)--(2) can be imposed at fixed r. Its arithmetic progression may already force a larger modulus. The theorem also applies directly to any supplied cyclic cube with these certificates.

Minkowski's cube argument gives mu(V)<=N q^-2/N, since det(V)=1/q. Therefore every first w has

    ||w||_1<=N q^-1/N<=N eta.                             (4)

The gates imply mu(V)<1. A first is consequently a centered representative x(l) with nonzero l.

## 2. The exact hyperbolic discriminant coordinates

For w in V, let l be its residue label modulo Z^N. Define

    d(w)=S l/2-u.w modq,       Phi(w)=(l,d(w)).             (5)

Division by2 means inversion modulo odd q. The dot product u.w is integral, because ||u||^2=qS. Formula (5) is independent of the representative of l and is additive on V. Its kernel is V*, and it is onto (Z/q)^2: the first coordinate is onto and an integral coordinate vector with unit u-entry makes the second coordinate onto on Z^N. For w=l u/q+z,

    ||w||^2 = -2l d(w)/q mod Z.                           (6)

The mark acts exactly by

    Phi(Jw)=(t^-1 l,t d(w)).                              (7)

One way to verify (7), including nonunit l, is to use the induced additive map on V/V*. Its first coordinate is t^-1 l, and preservation of (6), on every pair in (Z/q)^2, forces its second coordinate to be t d. No division by l is used.

Put D(k)=d(x(k)). If r_i(k)=round(ku_i/q), the previously computed aggregate carry is R(k)=sum_i u_i r_i(k); hence D(k)=R(k)-Sk/2 modq. Computing D uses only O(N) exact modular operations. The graph is a transversal of the isotropic subgroup Z^N/V* in this explicitly known hyperbolic discriminant module.

## 3. Actual conditional Fourier states

For a written b in Z/q prepare

    |f_b>=q^-1/2 sum_k exp(2pi i bD(k)/q)|k>,

and apply the plus-sign q-point Fourier transform. Its output law is

    p_b(a)=q^-2 |sum_k exp(2pi i(ak+bD(k))/q)|^2.          (8)

The uniform range, phase computation, QFT and finite-precision approximation have polynomial cost in N, logq and the accuracy bits. Classical choice of b followed by this direct phase circuit does not condition on a 1/q-probability branch. Equivalently, the two-register graph state has amplitude q^-3/2 sum_k exp(2pi i(ak+bD(k))/q), and its b-marginal is exactly uniform.

The algorithm chooses b uniformly and obtains m+1 independent samples a_0,...,a_m from (8), conditional on that same b. It then puts A_s=a_s-a_0 modq, for 1<=s<=m. Every sample and every difference is retained.

## 4. A Cauchy-scale phase bound, uniformly in b

Fix any centered w=x(l), and write epsilon=||w||_1. For uniform k, addition by w wraps coordinate i with probability exactly |w_i|. This follows from the uniform centered q-grid at a unit tap. A union bound gives total wrap probability at most epsilon. If no coordinate wraps, x(k+l)=x(k)+w, so D(k+l)-D(k)=d(w).

The Fourier characteristic identity from (8) is

    E_(a~p_b) exp(2pi i a l/q)
      =q^-1 sum_k exp(2pi i b(D(k)-D(k+l))/q).

For any positive integer j, telescoping through j additions has exceptional probability at most j epsilon. Consequently, with

    Z=(a l+b d(w))/q mod Z,

one has, for EVERY fixed b,

    1-Re E exp(2pi i jZ)<=2j epsilon.                     (9)

This is stronger for the present purpose than using only the j=1 second-moment bound. If 0<tau<=1/2 and H=ceil(1/tau), then for dist(Z,Z)>=tau the mean of 1-cos(2pi jZ), 1<=j<=H, is at least1/2: the geometric-series bound is at most 1/(H|sin(pi Z)|)<=1/2. Averaging (9) therefore gives

    Pr[dist(Z,Z)>=tau]<=4epsilon/tau.                    (10)

All signs in (9) follow the plus-sign Fourier convention in (8). The estimate concerns the actual conditional distribution, not a presumed mixture of physical dual lifts.

Apply (10) to every J^j w, 0<=j<n, and every a_s, 0<=s<=m. Their l1 norms agree. By (4) and the definition of tau, with probability at least15/16,

    |[a_s t^-j l+b t^j d(w)]_q|<q tau
                  for all s,j.                           (11)

Subtract the s=0 readings. Because 2tau<1/2, no new centering ambiguity occurs. Define the ACTUAL tags

    Y_s(w)=sum_(j<n)[A_s t^-j l]_q zeta^-j,
    Y(w)=(Y_1(w),...,Y_m(w)).                             (12)

On (11),

    q0(Y(w))<=4mn q^2 tau^2=B.                            (13)

The common b has cancelled exactly. Root rotation gives Y(Jw)=zeta Y(w).

## 5. A nonzero tag with constant probability

Smallness alone would not suffice, because all differences could vanish on l. We now price that event.

Let d be the additive order of nonzero l in Z/q. For fixed b, the probability that two independent samples have (a_1-a_0)l=0 is the collision probability of the pushforward of p_b under a->al. Parseval on its cyclic group of order d gives

    P_b[(a_1-a_0)l=0]
       =d^-1 sum_(j<d) |rho_b(jl)|^2,
    rho_b(s)=q^-1 sum_k exp(2pi i b(D(k)-D(k+s))).          (14)

Averaging b uniformly turns |rho_b(s)|^2 into the probability, for independent uniform k,k', that the two differences D(k+s)-D(k) and D(k'+s)-D(k') agree moduloq.

For fixed s, write the wrap pattern e(k,s)=x(k)+x(s)-x(k+s). Each coordinate is either0 or the sign of x_i(s). The two D-differences agree precisely when u.(e(k,s)-e(k',s))=0 modq. Their pattern difference is an integral vector of norm at most sqrt(N). Condition (1) therefore makes equality equivalent to equality of the whole patterns. In particular it implies equality of one coordinate's wrap indicator.

At a unit tap that indicator has probability p_s=|x_i(s)|. Its collision probability is (1-p_s)^2+p_s^2. As s runs through jl, 0<=j<d, its coordinate is uniformly the centered d-grid. Direct summation of that one grid gives

    d^-1 sum_j ((1-p_(jl))^2+p_(jl)^2)
         =2/3+1/(3d^2).                                  (15)

Indeed the grid mean of |x| is (d^2-1)/(4d^2), and its square mean is (d^2-1)/(12d^2). Combining (14)--(15),

    Pr_b,a0,a1[(a_1-a_0)l!=0]
         >=(1-d^-2)/3>=8/25,                              (16)

since d>=2n+1>=5. This event makes Y_1(w) nonzero already at its j=0 coefficient. By subtracting the 1/16 failure probability in (11), the tag is simultaneously nonzero and bounded as in (13) with probability at least103/400. No sampled outcome was discarded to obtain this bound.

## 6. The acquired one-idempotent lattice and proper prefix

The primitive roots t^(2j+1) split X^n+1 over Z/q, with unit pairwise differences. The explicit idempotent

    e_-=n^-1 sum_(j<n)t^-j zeta^-j modq

is one at zeta=t^-1 and zero at the other sites. Its coefficients use inversion of n modulo odd q. Choose any integral lift and construct

    M=qR^m+R e_- (A_1,...,A_m).                            (17)

This is an actual full R-lattice given by ordinary HNF, not a q-state table. Its reduction moduloq has cardinal at mostq. Therefore

    [R^m:M]>=q^(nm-1),
    g(M):=nd(M)^2>=q^(2-2/(nm)).                          (18)

Equality is not needed; a nonprimitive A-vector only raises the determinant. By (12), Y(w) modq=n l e_- A, so Y(w) belongs to M exactly.

Use the ordinary coefficient Euclidean metric on M and acquire its complete canonical prefix through squared cutoff B. Its native rank is m=r+1, so the previously proved certified fixed-rank algorithm has strict quasipolynomial cost in n times a fixed polynomial in written input height. The strict gate (2) says g(M)>B. Hence this prefix is proper and has native rank at most r.

The prefix contains every vector of squared length at most B. For completeness, the scalar orbit of any such vector spans a K-line whose normalized determinant is at most its length by Hadamard. Projection to any later canonical quotient only decreases that bound. A quotient whose canonical slopes all exceed sqrt(B) cannot contain its nonzero image. This proves retention of the whole vector, including when M is nonfree.

Consequently the actual random output is a proper saturated K-section S of M which, with probability at least103/400 in the ideal sampling model, contains a NONZERO Y(w) for any fixed unknown first w. One may output S and any nonzero K-linear row annihilating its span. That row gives a genuine equation on the centered modular readings of this same first.

The lattice (17) is a containing target for the tags. No claim is needed that it equals the exact R-span of all centered tag values. Its explicit determinant and actual containment are the premises used above.

## 7. Bit cost, failure handling and exact scope

There are only m+1 quantum Fourier samples, each with O(logq) output bits, and an HNF lattice of ordinary dimension nm with polynomial-bit entries. All idempotents, labels, ideal constraints, cutoffs and sample-dependent matrices are computed from the original input. No numerical scan over q or an energy shell occurs. The output section and annihilating rows have the proved polynomial written-height bounds of the canonical algorithm.

Implement all Fourier samples with joint total-variation error at most1/100. Repeat the certified canonical computation within its bounded recognized-failure clock until its failure probability is at most1/100. Then the overall probability of a proper prefix containing a nonzero tag of the fixed first is greater than1/5. Every successful filtration output is correct for the actual M; an unsuccessful capture is not confused with a verified original minimum. All miss branches have the same bounded cost. Repetition gives a bank containing a good branch with high probability, but equations from distinct branches must not be conjoined without a common-capture proof.

This is a new forward section operation on every sufficiently tall cyclic compiler output. It is NOT yet an exact-SVP algorithm: membership in S is a condition on centered modular tags, and the residue image of S may still contain every original label. A finite original-word reader or a measured useful induced metric is an additional task. In particular a unary rank-one tag section must not automatically be read as a Gaussian original line; the tag map need not have the semilinear form used by those earlier readers.

Sources: the same-rank compiler is [SAME_RANK_CYCLIC_CUBE.md](../dyadic-single-row/SAME_RANK_CYCLIC_CUBE.md), SHA4f5ccf2a5666a23dc91a81eb742859828f41d7c49e625ebfc091b697b690c130, in research-audits/dyadic-single-row. The preceding exact graph and phase conventions are in the published COHERENT_PERIODIC_CARRY_TRANSFERS_AND_ORBIT_MIXING.md at commit bfa2337, current file SHA864c8a5fb8274fbd7a59f9d9d414c28bf2089e6806e5ae62a4a8f9113dce130c. The certified filtration implementation is the fully proved manuscript chapter [Exact canonical filtrations](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md), SHA13487e9a698871b4e7e47af377b7a24eae8bb9b007a8d76e2f2b9be55c579d7d. The arbitrary-modulus QFT interface is Cleve--Watrous, Fast parallel circuits for the quantum Fourier transform, conference Theorem5. This proof uses no independent-dual-lift mixture assumption. The derivation and review used no mathematical programs, numerical experiments, tests or builds.
