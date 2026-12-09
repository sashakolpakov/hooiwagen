# Uniform fixed-place operator sampling and minimum recurrence hits

Analytical note, 2026-12-09. Root requested the fixed-place operator-sampling scope and the parity-shell strengthening at fixed 5; the Socratic peer supplied the invariant-subspace counting proof. This is a sampler-specific first-shell bound, not a restriction on arbitrary input-dependent maps or unknown-prime discovery. All four FULL private saved-copy reviews through (5), Sections 1–4: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. A concrete source and sampling interface

Let K=Q(zeta_(2n)) have dyadic degree n>=8, R=O_K, E=Q(i), and L be any projective R-lattice of rank r with a positive invariant rational Gram q. Write D=nr and m=D/2. Invariance means that multiplication by a scalar in K has its usual embeddingwise Hermitian action. In particular q((3+2i)x)=13q(x).

The Gaussian prime 3+2i lies above 13. Since 13=5 modulo 8, its Frobenius has order n/2 in Gal(K/E); hence

    P=(3+2i)R,     R/P=F_(13^(n/2)),     V=L/PL=F_13^m.    (1)

Every nonzero original minimum has NONZERO residue in V. Otherwise x=(3+2i)y for y in L and q(y)=q(x)/13 contradicts minimality. This observation uses the original invariant metric; no distributional hypothesis on minimizing words is made.

Consider a trial producing an integral E-linear map T:L->L whose reduction on V, conditional on the complete prior history and original input, is UNIFORM in GL_m(F_13). Its entries and height may otherwise depend on that history. A literal such bank is available: choose a Gaussian basis of the free O_E-module L, sample a uniform invertible m-by-m matrix over F_13, and lift its entries to integers 0,...,12. Gaussian Hermite normal forms give the basis with polynomial original-height cost; rejection of singular finite matrices has constant expected cost. The lifted T is integral and globally invertible because its determinant is nonzero modulo the Gaussian prime. These preparation facts do not give a hitting guarantee.

Input-based or history-dependent conjugation by any fixed invertible residual matrix preserves this conditional uniform law. More generally allow each conditional residue law to have pointwise density at most rho>=1 relative to uniform GL_m(F_13). Every probability bound below then acquires a factor rho. Nonuniform conditioning or selective sampling without this density bound is outside the statement. Every raw trial and rejection must be counted if a procedure filters samples.

## 2. The exact finite-field subspace count

Fix a nonzero x in F_q^m, where here q=13. A monic recurrence h(T)x=0 of degree at most k is equivalent to the cyclic subspace span{x,Tx,T^2x,...} having dimension at most k. Because T is invertible, this is a nonzero T-invariant subspace. Assume 1<=k<m; for k>=m the elementary bound below can simply be capped by one.

For a fixed d-dimensional subspace U, a uniform T in GL_m(F_q) preserves U with probability 1/[m choose d]_q: its image TU is uniform among all d-subspaces. There are [m-1 choose d-1]_q such U containing x. Therefore the union bound over these subspaces gives

    Pr[x belongs to some invariant d-subspace]
       <= [m-1 choose d-1]_q/[m choose d]_q
        = (q^d-1)/(q^m-1).                                 (2)

The ratio identity also follows by double-counting incidences of nonzero vectors and d-subspaces. Summing (2) over 1<=d<=k yields

    Pr[cyclic degree of x is <=k]
       <= sum_(d=1)^k (q^d-1)/(q^m-1)
       <= 2q^(k-m),       q=13.                             (3)

For example, sum q^d<q^(k+1)/(q-1) and q^m-1>=q^m(1-1/q) give a constant q^2/(q-1)^2<2. This proof permits every characteristic polynomial and every eigenspace multiplicity; it does not assume simple spectrum or bounded kernels.

## 3. Union over the entire first shell, at every depth

Let M be the set of nonzero source minima. Its cardinality is at most 3^D. Indeed the disjoint open balls of radius sqrt(mu)/2 centered at M lie in the ball of radius 3sqrt(mu)/2 about zero; compare volumes. Every member has a nonzero reduction by Section 1, even if different members have the same residue.

Any monic recurrence over the E-fixed local ring at P^a, for ANY a>=1, reduces to a monic recurrence of the same degree on V. Thus a single first-layer union bound covers all choices of a simultaneously; there is no extra factor for an infinite depth range. Combining this with (3) gives, for conditional density bound rho,

    Pr[some original minimum has degree<=k recurrence
       at P^a for some a>=1]
       <= min(1, 2*rho*3^D*13^(k-m))
        = min(1, 2*rho*13^k*(9/13)^(D/2)).                 (4)

For R_trials trials satisfying the same conditional density bound, including adaptive input-based conjugations, the probability of at least one such minimum hit is at most R_trials times the uncapped right side of (4). This follows by conditioning on the full history before each trial and applying the same bound to the unchanged original first shell. When r is fixed, k=O(log n), and rho and R_trials are exp(polylog n), the bound is exp(-Omega(D)) as n grows. Thus this concrete sampling law does not yield an inverse-quasipolynomial hit probability at the named place. The strict inequality 13>9 makes this conclusion survive the union over ALL minima.

**Strengthening at the fixed5 reader place.** The elementary parity-class bound is |M|<=2(2^D-1). No minimum lies in 2L, since dividing by two lowers its energy by a factor of four. If x,y are minima in one nonzero class modulo 2L and x is not plus or minus y, both (x+y)/2 and (x-y)/2 are nonzero source words. Their squared energies sum to mu by the parallelogram identity, contradicting that each is at least mu. Thus each of the 2^D-1 nonzero parity classes contains at most one antipodal pair.

Now replace P by P5=(2+i)R. It is prime because 5 has order n/2 over Q(i), and q((2+i)x)=5q(x) makes every minimum nonzero modulo P5. Assume the same conditional density bound rho relative to UNIFORM GL_m(F_5), rather than GL_m(F_13). The proof of (3) works with q=5, since q^2/(q-1)^2=25/16<2. The all-depth homogeneous recurrence probability is therefore

    Pr[some minimum has order<=k at P5^a for some a>=1]
       <= min(1,4*rho*(2^D-1)*5^(k-m))
       <= min(1,4*rho*5^k*(4/5)^(D/2)).                    (5)

The identical adaptive union bound applies. At fixed r and k=O(log n), quasipolynomial rho and trial counts again give exp(-Omega(D)). This is a separate sampling law at P5; uniformity at P alone does not imply uniformity at P5. A literal uniform GL_m(F_5) bank is acquired by the same Gaussian-basis construction with entries 0,...,4. No source minimum has been named or assumed to have random coordinates.

## 4. Exact limits and prior credit

These are ONLY fixed-place HOMOGENEOUS recurrence-hit bounds, under their respective residue laws. A sampled map may have useful recurrence content at OTHER primes, or across a product not involving the named place. Equations (4) and (5) make no claim about those possibilities. They also do not cover a nonuniform input-geometric sampler without the stated density bound, an acquired short support, cap-specific relations, a compressed family with a different search rule, canonical-flag semilinear banks, or general tensor constructions. Uniformity is on the operator reduction, not an assumption that a minimum has random coordinates.

Affine offsets require a separate analysis. For example, after seeing T, choosing b=Tv-cv makes a known vector v satisfy Tv=cv+b identically. The homogeneous invariant-subspace count is not an affine-fiber count and cannot be transferred to such selected offsets. This example is only a scope check, not an unknown-minimum supplier.

The elementary shell count and the principle of charging an actual sampler's hit mass already appear in [HN_DECODING_INDEX.md](../dyadic-single-row/HN_DECODING_INDEX.md) and the existing label/direction sampling audits. The additional calculation here is the exact finite-field invariant-subspace ratio (2), applied to full E-linear operator sampling rather than to uniform coset labels. It does not strengthen those scoped observations to a general lower bound. The positive unknown-prime recurrence algorithms and the dyadic power-collapse operation remain compatible with this result: they process a witnessed hit and do not assert that this uniform sampler supplies one.

All four FULL private saved-copy reviews through (5), Sections 1–4: PASS. All four FULL final repository-copy and exact README reviews: PASS.
