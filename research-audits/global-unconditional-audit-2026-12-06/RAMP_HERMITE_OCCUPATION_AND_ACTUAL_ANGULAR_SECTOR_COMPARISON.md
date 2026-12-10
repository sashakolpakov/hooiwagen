# Ramp coefficients on actual angular sectors

Analytical note, 10 December 2026. Root proposes the angular interpolation and retained-chaos argument; the Socratic peer supplies the complete proof below, with independent preliminary checks from the proof and results auditors. This is a separate successor to the whole-ellipsoid comparison. It concerns the specified ramp bank and actual orthogonal-pair sectors, not arbitrary banks or all equation-generation procedures.

## 1. Actual coefficient image and actual sector

Let n>=8 be dyadic, m=n/2, K=Q(zeta_(2n)), R=Z[zeta], tau(zeta)=zeta^5, and I bar(I)=R. Use q0(x)=Tr(x bar(x))/n and the rational physical power chart, where q0 is the Euclidean norm squared in real dimension n. Put A=sum_(u=0)^(m-1)(u+1)tau^u, Y=chi_A, and f_j=Y^(h-j)(tau Y)^j for 0<=j<=h. Fix integers B>=1 and h>=1 with h<(3^m-1)/(8m). The H=<tau> embedding exponents and common physical degree are

    e_(j,0)=h+j(m-1), e_(j,u)=h(u+1)-j for 1<=u<m,
    ell=m(m+1)/2, T=h ell, max_(j,u) e_(j,u)<=hm.             (1)

Retain exactly the actual coefficient image Gamma_B from the exact-energy/radial companion: a finite radial lift, integer-valued on its UNBOUNDED source specified by finitely many energy congruences containing B, optionally restricted to the two selected5 units, then specialized at q0=B. It is neither the full integer-valued lattice on the finite global shell nor its saturation. The whole-source binary lattice, its proved pure selected5 version, or a sublattice of Gamma_B may also be used. When an acquisition contract does not already supply this actual image, its acquired ordinary basis remains a paid premise.

Write F_c=sum_j c_j f_j and let H_0,B(F_c) be the uniform q0=B sphere mean of q0(F_c). The retained arithmetic theorem says that H_0,B/a0 is positive integral on Gamma_B, where its positive rational bilinear content a0 satisfies

    a0 >= s_B C_h/(D')^2,
    C_h=h! product_(u=1)^(m-1)(hu)!, s_B=(mB)^T/(m)_T,
    nu'=h(log_2 m+2)+v_2(h!)+ceil(2h/n)+ceil(T/n),
    D'=2^(nu') ((2h)!)^2.                                   (2)

Choose k>=1, r=2k<=n, globally orthogonal pairs of rational readings, each of dual length in [1,2), and integer M>=2. Each pair uses one of the actual branch inequalities
Q=(ell_2-a ell_1)^2-M^(-2)(ell_1^2+ell_2^2)<=0, with a=j/M in [-1,1], allowing either order. Let C be their cone intersection. In orthonormal coordinates on each reading plane, its angle lies in an interval I_i and its opposite I_i+pi. The actual-sector processor proves

    1/(37M)<=|I_i|<pi.

The k planes are orthogonal; remaining coordinates are unrestricted. Boundaries have measure zero. Define H_C,B as the normalized q0=B sphere mean conditioned on C. It is positive on this homogeneous bank. No ellipsoid replaces C in this note, and C need not contain the flat phase torus.

For integers j>=0 set R_j=2(2j+1)^2[1024 M(2j+1)]^(4j), and put J=2rhm=4khm. We prove the quadratic-form comparison

    H_C,B >= [2 R_J^k]^(-1) H_0,B.                          (3)

## 2. Elementary angular interpolation

For a complex trigonometric polynomial p of degree at most j, use normalized squared L2 means on both an interval I of width w in [1/(37M),pi) and the full circle. If its interval mean is zero, p is identically zero. Otherwise the subset on which |p|<=sqrt(2) ||p||_I has length at least w/2. Put N=2j and delta=w/[4(N+1)]. Greedily choose N+1 points from this subset with pairwise angular separation at least delta: after N choices the deleted intervals have total length at most 2N delta<w/2.

All node differences are less than pi, so their chord lengths are at least 2 delta/pi>=1/[74 pi M(N+1)]>1/[256 M(N+1)]. For z=exp(i theta), the expression z^j p(theta) is an algebraic polynomial of degree at most N. Its Lagrange numerator factors on the unit circle have absolute value at most two. Summing its N+1 interpolation terms therefore gives

    mean_circle |p|^2 <= R_j mean_I |p|^2.                   (4)

Indeed the preceding bounds give the smaller constant 2(N+1)^2[512 M(N+1)]^(2N); the stated R_j uses safe slack. The argument also covers j=0, for which R_0=2 is conservative. Applying (4) separately to I and I+pi and averaging proves the same inequality for their opposite-interval union, without an extra orientation factor.

Let P be any polynomial of total degree at most j in the local r=2k real coordinates. For fixed pair radii and other angles, P has trigonometric degree at most j in each angle. Iterate (4) over all k angles and then integrate the unchanged independent two-dimensional Gaussian radii. Thus

    E[|P(X_loc)|^2 | C] >= R_j^(-k) E|P(X_loc)|^2.          (5)

This conclusion holds for complex coefficients and for vector-valued polynomials by summing components. It concerns Gaussian means; no approximation of a polynomial by samples is being used algorithmically.

## 3. Pure chaos, local occupation, and retained norm

For a standard real Gaussian X in the physical chart, let z_u=sigma_u(X), with sigma_u in H. The Fourier identities give E[z_u bar(z_v)]=n delta_uv and E[z_u z_v]=0. A homogeneous holomorphic polynomial in these variables has only real Hermite chaos of total degree T. For completeness, its Wick exponential is exp(t^t z-(1/2)t^t E[zz^t]t)=exp(t^t z); hence its degree-T polynomial equals its degree-T Wick component. Conjugate outputs have the same property. Every scalar output embedding of F_c is such a holomorphic polynomial or its conjugate.

In normalized proper-complex coordinates z/sqrt(n), monomials have squared Fock norm alpha!. For nonzero P=sum_j a_j z^(e_j), its normalized one-particle density gamma has trace T. An off-diagonal derivative inner product could be nonzero only if e_j-e_l were a nonzero coordinate-unit difference. Here e_j-e_l=(j-l)(m-1,-1,...,-1), which is not such a difference for m>=4. Consequently gamma is diagonal, its entries are weighted averages of e_(j,u), and 0<=gamma<=hm Id.

This gives an explicit real-direction estimate. For a physical real unit vector w, sum_u |sigma_u(w)|^2=m. The normalized complex directional vector is (sigma_u(w)/sqrt(n))_u, of squared length m/n=1/2. The derivative Fock Gram is gamma times the original squared norm. Hence ||partial_w P||_2^2<=hm ||P||_2^2/2; we retain the looser bound hm ||P||_2^2. These statements also hold for conjugate outputs and their normalized sum q0.

Split the real Gaussian orthogonally into the r local reading coordinates and their n-r complement. For one output expand the pure total-chaos polynomial using normalized real Hermites in the complement:

    F(X)=sum_alpha H_alpha(X_perp) P_alpha(X_loc).

Each P_alpha lies in local Hermite chaos j=T-|alpha|, so in particular has polynomial degree at most j. Complement integration kills all cross-alpha terms both before and after conditioning, because C depends only on X_loc. This remains true although angular conditioning destroys orthogonality of different local Hermites. Thus the full and conditional squared norms are sums of the corresponding norms of P_alpha.

The Hermite derivative identity partial_i H_alpha=sqrt(alpha_i)H_(alpha-e_i) shows that the weighted sum of the local degrees is precisely the sum of local derivative norms. The preceding directional estimate therefore gives

    sum_alpha (T-|alpha|)||P_alpha||_2^2 <= rhm ||F||_2^2.

At least half the unconditional squared norm is consequently in local degrees j<=J=2rhm. The constants R_j increase with j. Apply (5) to these components and discard the remaining nonnegative conditional norms. It follows that E[q0(F(X)) | C]>=(2R_J^k)^(-1)E q0(F(X)). Zero output components cause no difficulty, and the same inequality holds for every coefficient vector.

Finally C is a cone. The Gaussian radius retains its original law after angular conditioning, and F is homogeneous of degree T. Multiplying BOTH Gaussian means by B^T/[n(n+2)...(n+2T-2)] gives (3). Pure total chaos is used before the local decomposition; local pieces need not be homogeneous as ordinary polynomials. The radial conversion is applied only to the original homogeneous F.

## 4. Actual arithmetic, compatible metrics, and a finite criterion

Combining (2) and (3), every nonzero coefficient in Gamma_B obeys

    H_C,B(F_c) >= L_sec:=s_B C_h/[2(D')^2 R_J^k].            (6)

If L_sec>=1, no such coefficient has strict supremum q0(F_c)<1 on the actual sphere sector, or on its homogeneous ball sector C intersect {q0<=B}. If L_sec>1, that supremum exceeds one. This concerns individual coefficients and does not depend on the quality of a common evaluation constant.

There is a scale-invariant consequence for EVERY compatible positive coefficient metric H. Suppose its proved full-reference inequality is q0(F_c(x))<=kappa H(c) for all real coefficient vectors and all x in this sector. Averaging gives kappa H>=H_C,B>=(2R_J^k)^(-1)H_0,B. On an integer basis of any nonzero rank-u sublattice Q of Gamma_B, the Gram of H_0,B/a0 is positive integral and has determinant at least one. Therefore

    kappa det(Gram_H(Q))^(1/u) >= a0/(2R_J^k) >= L_sec.     (7)

In particular kappa nd_min(Gamma_B,H)^2>=L_sec, where squared nd_min is the infimum of these determinant roots. The same lower bound holds when only saturated sublattices or R-submodules are considered. Thus L_sec>=1 excludes the strict semistable zero-prefix gate kappa nd_min^2<1 for any compatible H, including acquired rational marked upper Grams. No assumption kappa>=1 is imposed on an arbitrarily rescaled H. This is a Loewner/determinant argument, not monotonicity of the new bilinear content. It does not identify or price every alternative equation-generation procedure.

The inherited finite factorial estimate gives the sufficient logarithmic test

    E(m,h,B)-log 2-k log R_J>0,
    E=T(log(2B)-1/2)-2hm log(hm)-m log(T+m)-1-2log D'.        (8)

The rational comparison L_sec>=1 is an exact finite test without a transcendental decision oracle. Since log R_J=O(J log(M(J+1))) and J=4khm, the extra loss is O(k^2 hm log(Mkhm)). In particular, if k^2 log(Mkhm)=o(m), then (8)'s left side divided by T tends to log(2B)-1/2, uniformly for integers B>=1, and the finite degree guard is eventually automatic. This includes k=O(log n), polynomial numerical M, and polynomial or quasipolynomial numerical h. For all sufficiently large n in this regime, every branch of the stated portfolio fails this ramp continuous field-zero certificate, including every minimum-bearing branch, without having to identify those branches.

## 5. Cost, limitations, and pinned predecessors

There are at most [2(2M+1)]^k branches, with failures and empty branches included. The actual-sector moment processor uses S=binom(2T+2k,2k) formal states, all coefficient and output entries, and certified rational upper Grams. Its precision and bit bounds are unchanged. The new constants have bit length polynomial in numerical n,h,k and the written heights of M and B; in particular log(R_J^k)=O(kJ log(M(J+1))). Polynomial numerical h,M and k=O(log n) retain strict exp(O(log^2 n)) moment cost. Quasipolynomial h gives general quasipolynomial cost, not a claimed strict log-squared exponent. Original coefficient, chart, B and reading heights retain the fixed-power accounting of the predecessor contracts. There is no small-module-rank B(b) call hidden in the comparison.

The source arithmetic is unchanged by angular restriction in this note. For arbitrary radial specialization, its actual-image acquisition is still a priced premise, and applying its integrality to a minimum requires B to be that exact grade. No integer-valued lattice on the finite actual global shell is acquired for free. The comparison concerns the full actual continuous sector. It says nothing about further affine cuts, a different reference, or a changed cap-specific arithmetic bank. Nonorthogonal overlapping reading pairs and larger k outside the stated asymptotic condition are not asserted to satisfy the same conclusion. A different dense exponent family, or one mixing holomorphic and antiholomorphic factors within a single output, need not have the required pure-chaos and occupation properties. This is not a general tensor, quantum, or exact-SVP impossibility theorem.

Pinned actual-sector processor: [actual angular sector moments and quantum equation gates](ACTUAL_ANGULAR_SECTOR_MOMENTS_AND_QUANTUM_EQUATION_GATES.md), reviewed private-precursor SHA256 14b7cb78afefede953abd235e8c419235b2219e1716b75252faff3c5b9bdfc14, freshly FULL reviewed. Its disjunction geometry, moment acquisition and precision are retained. Pinned whole-ellipsoid/Fock predecessor: [ramp fock comparison on low rank disjunctive ellipsoids](RAMP_FOCK_COMPARISON_ON_LOW_RANK_DISJUNCTIVE_ELLIPSOIDS.md), reviewed private-precursor SHA256 e4ec16d65a011bc08e77977eee064ad69a81b569f6589ac3edd7bc46b54853f9, freshly FULL read back here; the occupation and pure-chaos ingredients are proved again above. Pinned actual arithmetic: [exact energy radial images of the dense binary bank](EXACT_ENERGY_RADIAL_IMAGES_OF_THE_DENSE_BINARY_BANK.md), reviewed private-precursor SHA256 857c03dd0d837c10ff2c691e03034306ef18cc06949a79d2fe4a600d4d80fce2, retained FULL current proof. Pinned finite mean estimate: [ramp binary mean content and nearly flat norm control](RAMP_BINARY_MEAN_CONTENT_AND_NEARLY_FLAT_NORM_CONTROL.md), reviewed private-precursor SHA256 cf2c4e9a2c96b755d24a3540ab7657c18f68e4c9b4db12c8f53199d761391c2e, retained FULL current proof. No imported Remez theorem is needed: Section 2 proves its stated interpolation bound directly.

Reviewed private precursor of this note: SHA256 `2689a18a0bda8640f7725d228ef9cd396b798f8b73c08a8bf1b25be84c68a5c5`. Precursor hashes identify the frozen analytical versions; linked repository copies may have only the declared portable-citation and provenance changes.
