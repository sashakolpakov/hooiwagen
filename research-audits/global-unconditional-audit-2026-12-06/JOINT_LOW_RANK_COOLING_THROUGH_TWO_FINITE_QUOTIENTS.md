# Joint low-rank cooling through two finite quotients

Constructive note, 10 December 2026. A single final proposal handles several acquired cooling directions. It combines the exact two-quotient original-lattice processor with the published finite-denominator correction. The proposal is normalized by a finite weighted dynamic program, not by recursively reflecting about previously prepared states. All finite quotient sizes are charged. No mathematical programs, experiments, tests, builds or publication edits are used.

## 1. Written input and the Gaussian target

Let L and E be full commensurable lattices in the same rational positive metric space, with an acquired orthogonal decomposition

    E=E_1 perpendicular-sum ... perpendicular-sum E_k perpendicular-sum M,

where each E_i has rank one and M has rank r>=0. Put C=L intersect E, a=[L:C], b=[E:C], H=E/C and rho:E->H. Integer normal forms acquire these actual lattices and finite groups. Enumeration of their a and b elements below is a numerical cost, not a polynomial-logarithmic index claim.

Write K_i=E_i intersect C, H_i=rho(E_i), K_M=M intersect C and H_M=rho(M). Supply a written K_M basis whose original Gram--Schmidt lengths are at most R. When r=0, K_M=0 and the broad conditional and its correction are omitted.

Choose arbitrary positive rational precisions lambda_i on the rank-one factors and a positive rational squared width w^2 on M. For a written rational target t, the desired positive state on ALL original words x in L has squared amplitudes proportional to

    exp[-pi F(x-t)],
    F(v)=sum_i lambda_i q(pi_i v)+q(pi_M v)/w^2.             (1)

The line widths may be arbitrarily small in binary notation. For r>=1 assume only

    w>=a0 R,  2.01 exp(-pi a0^2)<=1/(100r), a0^2>=1.       (2)

This guard does not depend on the requested output accuracy. The original support and metric used to interpret returned words remain explicit; F is the specified anisotropic preparation metric.

A written affine support a_shift+L is handled by translating the target by -a_shift, projecting it to the real span of L, and adding a_shift back to the output. The discarded perpendicular target component contributes only a constant to the exponent. Thus the theorem applies directly to an actual origin-free slice B+kz after its written affine representative and difference lattice are acquired; it never inserts the origin into that support.

For 0<epsilon<=1/4, the theorem is that(1) has a clean finite preparation to vector error epsilon at cost polynomial in numerical a,b,k,r,a0^2, the complete written input length beta, and log(1/epsilon), with an absolute exponent on beta. The supplied decomposition and broad K_M basis are part of the acquired input. There is no assertion that every original lattice admits such a chart with affordable a,b and a cold remaining factor.

## 2. Exactly computable one-dimensional weights

Choose outer representatives ell_j of L/C, j=1,...,a. For alpha in H_i choose a lift z_i(alpha) in E_i; for beta0 in H_M choose z_M(beta0) in M. The respective affine component targets are

    t_i(j)=pi_i(t-ell_j),  t_M(j)=pi_M(t-ell_j).

For every line and residue define

    Z_i(j,alpha)=sum_(x in z_i(alpha)+K_i)
                    exp[-pi lambda_i q(x-t_i(j))].           (3)

These are one-dimensional theta masses, not unknown high-dimensional normalizers. In a written generator of K_i, they are rho_nu(Z-c), with rational nu^2>0 and rational c. Their logarithms can be computed to arbitrary absolute precision in polynomial written-bit and precision cost:

* If nu>=1, Poisson summation gives nu times a Fourier series whose nonzero absolute mass is at most 2.01 exp(-pi nu^2)<1. Truncate this rapidly convergent series and compute its phases; its positive sum stays bounded away from zero, so relative precision and log precision are paid.
* If nu<1, let d=dist(c,Z). Factor out exp(-pi d^2/nu^2), and sum exp[-pi((n-c)^2-d^2)/nu^2]. The nearest term is one, half-integer ties are retained, and a translated O(sqrt(log(1/delta))) interval gives relative error delta. Exponent differences above the certified precision cutoff may be discarded. The large term -pi d^2/nu^2 is stored in binary in log Z; it is not exponentiated or enumerated.

Rational exponent comparisons and sufficient precision for pi have polynomial cost even when nu is binary-small. Logarithmic sum-exp arithmetic therefore handles exponentially tiny masses without a relative-error oracle for tiny probabilities. Normalized positive one-dimensional coset states at these widths are supplied by elementary finite sums for every width below the fixed rank-one threshold a1, and the published corrected rank-one Gaussian circuit when nu>=a1. The bounded interval 1<=nu<a1 uses the same finite tail bound with its constant upper width; it is not omitted.

## 3. A finite weighted dynamic program

For fixed j, an allowed line-residue tuple (alpha_1,...,alpha_k) satisfies

    -sum_i alpha_i belongs to H_M.

The corresponding M residue beta0 is then determined. Give the tuple weight prod_i Z_i(j,alpha_i), and put

    W_j=sum_(allowed tuples) prod_i Z_i(j,alpha_i),
    W_total=sum_j W_j.                                    (4)

All W_j are positive, since the all-zero line tuple is allowed. A dynamic program on H computes these quantities with at most O(a k b^2) additions and multiplications of positive weights. Explicitly F_0(0)=1, and

    F_i(h)=sum_(alpha in H_i) Z_i(j,alpha) F_(i-1)(h-alpha),
    W_j=sum_(h in H_M) F_k(h).

Exact unreachable states are identified by the corresponding Boolean group dynamic program. Positive entries are stored logarithmically. The logarithms of a sum are evaluated after subtracting the largest term; no small global partition function is divided out numerically.

Prepare j with probabilities W_j/W_total, then a final h in H_M with probabilities F_k(h)/W_j, and recover the line residues backward using the displayed conditional ratios. The resulting positive amplitudes have squared probabilities

    Pr[j,alpha_1,...,alpha_k]=prod_i Z_i(j,alpha_i)/W_total. (5)

This is an explicit finite weighted-path preparation. Finite tables may be read by reversible scans, with their polynomial numerical size charged; no quantum random-access memory is assumed. A uniform absolute error delta in each log Z changes every path weight by a factor in exp([-k delta,k delta]); choosing polynomially small delta in epsilon/(k+1) and assigning gate errors gives the desired state accuracy. Zero table entries are treated exactly. The bit sizes of log entries include the binary magnitude of the input energies, plus k and log b, with a fixed polynomial exponent on beta.

## 4. One final correction, with a constant envelope

Conditional on the path, prepare the NORMALIZED line Gaussians in z_i(alpha_i)+K_i. In the M factor prepare the RAW finite sequential proposal on z_M(beta0)+K_M, centered at t_M(j), at width w. The published corrected-Gaussian proof gives an explicit finite denominator D_fin(j,beta0,y) and a rational envelope K_hat, independent of j and beta0, such that

    Q_M(y)=exp[-pi q(y-t_M(j))/w^2]/D_fin(j,beta0,y),
    1/2<=D_fin(j,beta0,y)/K_hat<=1.                        (6)

The denominator is a product of finite one-dimensional conditional sums, with all low-bit width factors retained. The broad metric and basis are the same in every branch, which is why K_hat is common. The finite perpendicular tails have the uniform bounds from that proof.

Multiplying(5), the normalized line amplitudes and the raw M amplitude cancels EVERY Z_i. Before correction, the amplitude of the original word

    x=ell_j+sum_i x_i+y

is exactly

    exp[-pi F(x-t)/2]/sqrt(W_total D_fin(j,beta0,y)).        (7)

The constraint beta0=-sum_i alpha_i says precisely that sum_i x_i+y lies in C, so x belongs to L. Conversely each x in L has one outer coset j and unique orthogonal components in E, and hence one path. The coordinate assembly is injective; its exact inverse recovers j, the residues and all component coordinates. All those construction registers can therefore be erased reversibly.

Accept with the explicitly computable probability D_fin/K_hat. Equation(7) becomes the desired Gaussian amplitude divided by the SAME global constant sqrt(W_total K_hat). By(6), this success probability is at least 1/2 on every path and word, independently of a,b,k. Apply the published elementary positive polar circuit once. It produces the normalized corrected state with a common positive phase and polynomial-logarithmic precision cost. No earlier cooled-state preparer is recursively invoked.

One-dimensional state and table approximations are allocated before this correction. Constant success bounds their effect on the normalized good state by a constant factor; the polar lemma is applied to the actual finite proposal circuit. Uniform perpendicular truncation gives omitted mass O(epsilon^2). The ideal line masses in(3) are full theta masses; their finite circuit approximations are compared to those reference states with charged error, rather than substituted into an unproved truncated identity. Thus all remaining finite-register, rotation and arithmetic errors fit the stated vector-norm budget.

If r=0, H_M={0}, D_fin=K_hat=1 and no final polar correction is needed: the finite weighted-path construction itself prepares the full cold Gaussian. In that case the numerical quotient cost remains part of the theorem. If k=0, the construction reduces to the uniformly corrected broad proposal on the outer original cosets.

## 5. Acquisition and sequential-cooling scope

Including the outer weights and the k=0 case, the tables require O(a(k+1)b) stored entries and O(a(k+1)b^2) transitions, together with polynomially many one-dimensional mass and state computations. Exact HNF, intersections, rational projections, residue representatives and inverse coordinate maps have polynomial written-bit height. All output words lie in the original lattice, regardless of whether the chart contains any original minimum in a preferred component.

For the square-line neighbor E=Z(u/s) perpendicular-sum M, this theorem gives the already proved one-direction construction using both actual finite quotients. More generally it handles a written collection of simultaneously orthogonal rank-one directions in one final commensurable chart. It can replace a sequence of filtering/reflection calls by ONE fresh proposal whenever the final quotient sizes and the remaining broad basis satisfy the displayed price. It therefore does not multiply the intermediate acceptance ratios.

The theorem does not bound a or b after many neighbor changes. It does not assume that a previously cooled quadratic form stays diagonal after a new original-orthogonal change, nor that the last large component is cold. In particular no unrestricted first-vector extraction follows solely from this preparation theorem. Its positive conclusion is a proved total acceptance envelope and an additive fresh-preparation cost for the explicitly acquired multi-direction class.

The operative predecessors are the published [square-line all-coset processor](SQUARE_LINE_NEIGHBOR_BANKS_AND_EXACT_CYCLIC_RESIDUE_MINIMIZATION.md) and the [fixed-width finite-denominator/polar theorem](FIXED_WIDTH_GAUSSIAN_CORRECTION_AND_ELEMENTARY_POSITIVE_POLAR_PREPARATION.md). Their mathematical source versions were independently FULL reviewed, and their exact promotion deltas were checked in the 5afef8f2 publication packet. The fixed-width promoted note has SHA256 3d983898b8a7fdf7d8687e60ad9f5e42e8847ebe4a948a7c7dd4a8d9026d99ab. Gaussian mass, one-dimensional Poisson and finite positive circuit facts use the published [GAUSSIAN_CLASS_STATE.md](../../manuscript/advent-2026-working/GAUSSIAN_CLASS_STATE.md), SHA256 f8b536304273aac77aa72a2893e0b81249a316bbd402d4eafc29c208b9d53d31, Sections1--3, freshly FULL read for the preceding review. No classical random sampler is silently converted into a clean coherent state.
