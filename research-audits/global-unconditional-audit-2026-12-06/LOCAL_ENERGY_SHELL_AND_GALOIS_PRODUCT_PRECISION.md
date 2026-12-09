# Local energy shells and an exact finite-precision Galois product filter

Analytical note, 2026-12-09. Root proposed the common-prime shell test; proof auditor derived the opposite component and finite-precision product-image inversion. Root independently proposed integral linear inversion for the folded-rank extension. All four FULL private saved-copy reviews through (3), Sections 1–4: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Every nonzero first residue occurs on every local energy shell

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, tau(zeta)=zeta^5, and I bar(I)=R with canonical q(x)=Tr(x bar(x))/n. Supply an odd prime ell congruent to5 modulo2n. It has two conjugate primes Q,bar(Q), each of residue degree f=n/2. Tau fixes both and acts as unramified Frobenius sigma at Q. Let O be the unramified degree-f local integer ring and k=F_(ell^f).

Choose a generator e of I at Q and its inverse conjugate at bar(Q). Identifying the factors by conjugation gives a norm-one semilocal chart: a point is (e u,e^(-1)v), u,v in O, and

    q(u,v)=Tr_(O/Z_ell)(u v)/f.                            (1)

For ANY unit u in O and ANY exact B in Z_ell, set v=B/u. Then q=B exactly because Tr(B)=f B. Thus every unit lift at Q occurs at every precision and energy B. If B is a unit, both components are units. No global word or global shell density is asserted.

Normalize x tau(x) at Q by e tau(e). Its local value is w=u sigma(u), with residue xi^(ell+1). Frobenius is NOT u->u^ell at higher precision. Since f is even, ell+1 divides ell^f-1 and the nonzero residue image has exactly

    H=(ell^f-1)/(ell+1)                                    (2)

elements, all realized on every local energy shell. A nonzero univariate polynomial over k vanishing on the WHOLE local shell therefore has degree at least H. Extra zero residues when B is divisible by ell are unnecessary for this bound.

Fix H unit lifts u_i whose w_i=u_i sigma(u_i) have distinct residues. For every B all w_i are locally realized by(1). Hence a K_Q-coefficient polynomial F(W) integral on that shell and of degree <H has coefficients in O, by a unit Vandermonde. More generally, if P(Z,W) is integral on a source whose Q-adic closure contains these exact q=B points, its FINAL specialization P(B,W) has integral coefficients when its W-degree is <H, regardless of the original Z-degree. This is a local restriction only: no other-prime integrality, global image equality, capped density or continuous margin follows.

## 2. Exact unit image and preimage at any precision

For a>=1 write O_a=O/ell^a O and let O_2 be the sigma^2-fixed quadratic subring. For a unit w put N_2(w)=product_(j=0)^(f/2-1) sigma^(2j)(w). Then w=u sigma(u) for a unit u if and only if

    N_2(w)=sigma(N_2(w)), or chi_T(w)=1,
    T=sum_(j=0)^(f-1) (-1)^j sigma^j.                      (3)

Here chi denotes the multiplicative character of an integral group-ring element, allowing inverse powers of units. Necessity telescopes: both alternating products of u sigma(u) are the full norm of u. At precision one, condition(3) is w^H=1, exactly the finite-field image.

For sufficiency factor X^(ell+1)-bar(w) over k and choose one of its ell+1 roots. Lift it to its Teichmuller unit u0 modulo ell^a, and set w1=w/(u0 sigma(u0)). Then w1 is in 1+ell O_a and still satisfies(3). Teichmuller lifting uses the simple equation X^(ell^f-1)=1 with binary powering, not factorization of that exponential-degree polynomial.

Put C=sum_(j=0)^(f-1) (-1)^j(f-1-j)sigma^j. Coefficient addition in the cyclic group ring gives (1+sigma)C=f-T. Thus z=chi_C(w1) satisfies z sigma(z)=w1^f. Since f is an ell-unit, t->t^f is bijective on principal units. Its unique root u1 of z is found by simple-root Hensel lifting. Both u1 sigma(u1) and w1 are principal units with the same f-th power, hence equal. This proves(3) and returns u=u0u1 without enumerating the principal-unit kernel.

Given one candidate, testing and construction cost polynomial in n, numerical ell, written precision a log ell and original chart heights. Finite-field factoring has verified zero-error expected polynomial cost; no general deterministic factoring claim is made here. All inverses, norms, character products and Hensel steps are exact. Return one preimage or ell+1 representatives covering all residue preimages. False candidates are rejected by exact tests at the same bounded expected cost.

## 3. Filter versus energy selection

Every admitted unit u can still be paired with v=B/u. Thus(3) is a tensor-image test, independent of the energy condition. It filters impossible proposed values but does not choose a minimum-bearing value. At precision a the unit image has cardinality H*ell^((f-1)(a-1)): the Teichmuller kernel has size ell+1 and the principal-unit kernel has size ell^(a-1). The latter count also follows from the integral linear description in Section4. Higher precision is additional written data, not a free reduction of the candidate set.

A supplied residue w gives at most ell+1 roots xi and hence at most ell+1 original QI-cosets. The tracked [determinant-radius decoder](../dyadic-single-row/HN_DECODING_INDEX.md#searching-for-one-shortest-vector) prices every such coset, including false candidates: here g(I)=1 and g(QI)=ell, so for fixed rational gamma>1 the sufficient squared-cap threshold is ell>=gamma^2 B. At its shifted target, a call returns a verified complete list or a recognized failure, with success probability at least one half; repetitions charge every call and give the stated completeness confidence, or expected zero-error completion. Each fixed-gamma unary call costs n^{O(log n)} times a fixed polynomial in original height; numerical ell and all root calls remain charged. Without that threshold no residue-only completion is inferred. The [fixed-5 high-precision MATRIX reader](HIGH_PRECISION_GALOIS_PRODUCT_MATRIX_READOUT.md) instead uses a sufficiently precise supplied product and ordinary LLL to obtain a small global section; it does not enumerate all principal-unit preimages. Neither reader supplies a good residue or matrix.

Finite congruence conditions on q alone do not evade(1): every unit first component can be completed to any exact admissible local energy, and therefore to every requested finite energy congruence. On an actual global cap, q may lie in a short integer interval, so an energy congruence can lock an exact grade. That archimedean fact does not make the capped source dense in the local shell. A new supplier must use this actual cap/reading information or other arithmetic beyond whole-local-shell interpolation.

## 4. Fixed-rank scope and antecedents

At fixed ring rank r, assume the paired local metric is UNIMODULAR: in local source bases its expression is q(u,v)=Tr(u^t H v)/f with H in GL_r(O). Every nonzero residue vector u is primitive, so u^t H has a unit coordinate. Choose v with u^t H v=B. This proves the same exact energy freedom for every nonzero residue vector. Without local unimodularity the argument is not valid.

An integral basis of the unramified degree-r extension identifies O^r with a ring O' of degree F=fr over Z_ell. A nonzero residue vector becomes t in F_(ell^F)^*, and the folded scalar is t^(ell+1) modulo ell, with image size (ell^F-1)/(ell+1). At higher precision the fold is t sigma(t), using Frobenius on O'; its matrix expression has known coefficients b_i sigma(b_j). Frobenius restricts correctly to O. Energy freedom is unchanged because every unit t corresponds to a primitive source vector.

For this extension F is even but may be divisible by ell. Formula C/F is then NOT a valid principal-unit inverse. The exact criterion(3), with f replaced by F, nevertheless has a polynomial-precision construction as follows. An unramified ring has an integral normal basis: lift a normal basis generator of its residue field; the Frobenius conjugates remain a basis modulo ell and hence integrally. In that basis sigma is a cyclic shift. For even F, the integral image of 1+sigma is exactly the kernel of the alternating operator T: the equations z_i+z_(i-1)=h_i are solved successively with z_0=0, and the last equation is precisely the alternating-sum condition. Its Smith factors are F-1 units and one zero. This also proves the principal kernel rank is one, without dividing by F.

For odd ell the convergent logarithm and exponential identify 1+ell O' with ell O'. At written precision a, use truncated series with O(a) terms and O(a) guard digits; term valuations are at least half their indices, so this is polynomial work. Apply log to w1, solve (1+sigma)z=log(w1) by unit-pivot linear algebra on the actual written ring, with z in ell O', and exponentiate. The criterion guarantees consistency. No algorithm finding an integral normal basis is required: its existence proves the unit Smith factors, and the unit pivots can be found directly. Teichmuller factoring/lifting is as in Section2. Thus the exact unit-image filter extends to all fixed r, while the simpler C/f formula is confined to ell coprime to the local degree.

The norm-one local chart and unit-trace mechanism are inherited from [CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE.md](CANONICAL_UNITARY_RADIAL_QUARTIC_JOINT_MODULE.md), [ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES.md](ENERGY_CONGRUENCES_PRESERVE_ANNULAR_MONOMIAL_VALUES.md) and [HIGH_RESIDUE_DEGREE_QUADRATIC_TAG_LOCAL_FACTORIZATION.md](HIGH_RESIDUE_DEGREE_QUADRATIC_TAG_LOCAL_FACTORIZATION.md). Those sources distinguish whole local sources from actual caps. The concurrent, unpublished and unbundled `research-audits/dyadic-single-row/GALOIS_TENSOR_READOUT_WITHOUT_NORM_ALLOCATIONS.md` (reviewed SHA256 `04ebea28fd26693128672312747277d997f848f88a8e63f8016f22577cf35063`) is credited for the folded-residue idea; the algebra is reproduced here and source completion uses the tracked decoder above, not an unbundled theorem. The additions here are the explicit exact opposite component, the full unit-image criterion with a finite-precision inverse, and their precise separation from energy selection. This note neither assumes W is surjective onto its value ideal nor replaces higher-precision Frobenius by ordinary powering.

All four FULL private saved-copy reviews through (3), Sections 1–4: PASS. All four FULL final repository-copy and exact README reviews: PASS. No numerical replay.
