# A calibrated quadratic tensor crosses the raw half-minimum distance

Analytical comparison, 2026-12-09. Root proposed the fixed-coordinate sanity case and independently checked its quadratic congruences; results auditor checked the actual value lattice, minimum and affine-floor qualification. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. No mathematical execution is used. This is an ordinary additive source, not an R-stable coset after imposing its score.

## 1. The source and the linear comparison

Let n>=4, s=n-1, D_s={y in Z^s:sum y_i is even}, and C'={(1,y):y in D_s}. In the standard coefficient metric q0(x)=sum x_i^2, the unique minimum of C' is e_1, of squared length one. For dyadic n this is the exact-score slice x_1=1 of the primitive coefficient-parity class 1+(1-zeta)R. The score is already aligned with the displayed minimum; no unknown center is acquired.

The actual linear difference lattice is Lambda_1=span_Z{x-e_1:x in C'}={0} directsum D_s. Its shortest squared length is two, attained by e_i-e_j in the last s coordinates. The affine coset e_1+Lambda_1 has unique least word e_1 and distance one from zero. Thus its raw distance/minimum ratio is 1/sqrt(2).

## 2. The actual quadratic difference lattice

Use the full symmetric subspace of the ordered tensor square with its inherited Hilbert--Schmidt metric. Thus phi(x)=x x^T has squared norm q0(x)^2; off-diagonal entries are counted twice. Put theta=e_1 e_1^T and

    Lambda_2=span_Z{phi(x)-theta:x in C'}.

For x=(1,y), write its difference as V(y)=[[0,y^T],[y,yy^T]]. Every element of Lambda_2 has the form [[0,b^T],[b,M]], with M symmetric integral, and squared norm

    2||b||^2+||M||_F^2.                                  (1)

Each generator, and hence every element, satisfies

    b in D_s,       M_ii=b_i mod2,
    M 1=0 mod2,     sum_(i,j) M_ij=0 mod4.               (2)

The last two assertions follow respectively from y_i sum_j y_j being even and (sum_j y_j)^2 being divisible by four. These are necessary conditions only; no claim that they present the entire lattice is needed.

The complete Lambda_2 is acquired in polynomial bit time. Take the explicit D_s basis b_i=e_i-e_s for i<s and b_s=2e_s. The actual rows V(b_i), V(2b_i) and V(b_i+b_j) generate every V(sum z_i b_i): integer Newton expansion uses z_i, binom(z_i,2), and z_i z_j, with first differences V(b_i), second differences V(2b_i)-2V(b_i), and mixed differences V(b_i+b_j)-V(b_i)-V(b_j). This holds for every integer z_i, including negative ones. There are O(s^2) actual rows of polynomial height; ordinary HNF gives the exact value lattice. Its ambient ordinary coordinate count is O(n^2), and no field-rank compression is asserted.

## 3. Exact minimum and distance

Every nonzero element of Lambda_2 has squared norm at least eight. If b is nonzero, ||b||^2>=2. Values at least four already suffice in(1). At ||b||^2=2 there are two odd b-coordinates, hence two odd diagonal entries of M. The even row sums in(2) then force a nonzero off-diagonal entry. Thus ||M||_F^2>=4, proving the bound.

If b=0, all diagonal entries of M are even. Suppose ||M||_F^2<8. Any nonzero even off-diagonal entry alone costs at least eight, so every nonzero off-diagonal entry is +1 or -1 and there are at most three such unordered entries. Their support graph has even degree at every vertex by(2). It is therefore empty or a triangle. A triangle costs six; the norm budget forces every diagonal entry to be zero, but the sum of all entries is then twice an odd signed sum, contrary to divisibility by four. With the graph empty, the only nonzero diagonal possibility below eight is a single +2 or -2, again contradicting that divisibility. This excludes every case below eight.

For y=e_i-e_j with i!=j, the actual generator V(y) has squared norm 2*2+2^2=8. Consequently

    lambda_1(Lambda_2)^2=8.                              (3)

Every member of theta+Lambda_2 has first diagonal entry one. All other entries contribute nonnegative squares, and theta itself belongs to the coset. Its unique least vector is therefore theta, of squared norm one. Equivalently dist(theta,Lambda_2)=1. Hence the raw ratio is

    dist(theta,Lambda_2)/lambda_1(Lambda_2)=1/sqrt(8)<1/2. (4)

The unique closest lattice point to theta is zero; the least coset vector theta is the actual rank-one tensor of e_1. Readout here is exact and supplied by the displayed source, with no rank-one extraction promise for a general tensor optimizer.

## 4. The affine floor and the precise positive conclusion

The raw ratio improves from 1/sqrt(2) at degree one to 1/sqrt(8) at degree two, so a universal claim that faithful additive tensorization can never cross the half-minimum boundary is false. This comparison uses the COMPLETE difference lattice of actual source values, not the tensor power of its direction lattice with missing mixed terms.

There is also a decisive algorithmic qualification. The known target e_1 is orthogonal to the real span of Lambda_1. Likewise theta is orthogonal to the real span of Lambda_2, because every difference has first diagonal entry zero. Orthogonally projecting the target onto either lattice span gives zero. Thus ordinary CVP, after removing its known affine orthogonal floor, is already trivial at BOTH degrees. The raw ratio crossing is an arithmetic/metric improvement, but this example does not create a previously missing effective BDD promise for an unknown minimizer. It supplies no general efficient constant-relative BDD routine.

Nor does it justify solving an arbitrary full-rank fixed-pole problem by moment lifting: the affine value lattice can contain tensors that are not actual rank-one source values. Such a strategy must separately prove that its returned low vector is attained, or give a decoder and a covering argument. Here uniqueness and the fixed first entry prove attainment directly. The comparison says nothing against a different lift that supplies those missing properties.

The integral ordered-tensor convention and the distinction between a tensor norm and a certificate cone are recorded in [TENSOR_CERTIFICATE_ROUTE](../../TENSOR_CERTIFICATE_ROUTE.md). [TENSOR_DIAGONAL_AMPLIFICATION_EXAMPLE](TENSOR_DIAGONAL_AMPLIFICATION_EXAMPLE.md) already demonstrates useful diagonal and same-variable arithmetic corrections without a uniform acquisition claim. The short Newton calculation above reproduces all value-lattice acquisition needed here; no external BDD theorem is an operative dependency.

Author FULL final repository-copy readback through(4), Sections1--4: PASS. All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
