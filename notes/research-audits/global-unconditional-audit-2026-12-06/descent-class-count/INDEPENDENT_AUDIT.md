# Independent audit of the finite descent-class count

All recorded finite values and ratios passed an independent exact replay. At top degree 4096, the covered fraction is at most 2^(-723); the same displayed ratio does not establish 2^(-724). The earlier tested degrees give only trivial fraction bounds. This concerns the specified relative-denominator descent chains ending in degrees 1, 2, 4, 8, or 16, across arbitrary scalar recharts. It identifies no individual excluded class and is not a general SVP lower bound.

## Resultant and class-number formula

For conductor Q=2n and d=n/2, the residues 5^j mod Q list the subgroup complementary to complex conjugation. Pairing each residue a with Q−a in the odd-character generalized Bernoulli formula gives the polynomial g with coefficients Q−2a. The relative class number formula is

    h_minus = Q |Res(X^d−1,g)| / (2Q)^d,

using the prime-power conductor's Hasse unit index one. This agrees with the six stated small relative class numbers.

The frozen cyclic norm routine is correct: write g(X)=E(X²)+X O(X²). Pairing opposite d-th roots gives E(Y)²−Y O(Y)² over Y^(d/2)=1. Its degree is at most d−1, so adding its low and high halves reduces it exactly modulo Y^(d/2)−1. Repeating gives the complete product over all d-th roots, with its sign retained before the class-number absolute value.

[The independent implementation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/descent-class-count/independent_check.py) never imports the frozen routine. It first factors X^d−1 into X−1 and the polynomials X^h+1 for successive dyadic h. It reduces g separately modulo each factor and computes its negacyclic norm, where reduction subtracts rather than adds the high half. Multiplying the resulting integer factors independently reproduces every stored h_minus through degree 4096. Three direct finite-field resultants provide additional exact cross-checks at every degree. The four nonrational base class numbers were independently recomputed and certified with PARI; all five base class numbers are one.

## Exact coverage ratio

The independent code recomputes C=4 sum_m h_m 2^(n/m), then forms the exact rational number C 2^(n/2+1)/h_minus. Repeated rational doubling determines the strongest power-of-two bound, without using the frozen script's bit-length estimate. Every numerator, denominator ratio, and reported saving agrees. The source hashes also match the current frozen files. [Results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/descent-class-count/independent_results.json).

The supporting count applies to all scalar charts because a rank-one chart change contributes only a principal ideal. The correction ideals along a chain multiply after extension, with total log norm at most n/(2m). Counting these integral ideals by ζ_K(2)<4 gives the stated 4·2^(n/m) bound per terminal class. No assumption about finding a favorable chart is used in this upper bound.

## Other scope checks

The separate [linear profile-support corollary](../LINEAR_PROFILE_SUPPORT_BOUND.md) is valid for every positive integral invariant metric and every word of energy at most n in a class. Positivity bounds every Fourier coefficient by n; a profile covers at most exp(O(n)) classes by its integral ideal divisors. Its density estimate is asymptotic and distinct from the finite 4096 computation. The profile is invariant under an isometric scalar rechart, but the count does not give a Boolean-SA degree lower bound.

The replay also independently recomputes all three n=8 graph-chart valuation, annihilator, and Schur-mean rows. The wording in [GRAPH_RELATIVE_DESCENT_SCOPE](../GRAPH_RELATIVE_DESCENT_SCOPE.md) correctly distinguishes H lying in the lower ring modulo Q in the physical chart from literal lower-field membership in the specified free graph basis.

## Separately frozen all-cuts extension

The later all-cuts arithmetic also passed [an independent rational replay](../../../../code/research-audits/global-unconditional-audit-2026-12-06/descent-class-count/independent_all_cuts_check.py), preserving the original records. The strongest verified first-cut fraction bounds are 2^(-43), 2^(-216), 2^(-689), and 2^(-1891) at degrees 512, 1024, 2048, and 4096 respectively. The improved complete-chain bound at degree 4096 is 2^(-2772). [Separate results](../../../../code/research-audits/global-unconditional-audit-2026-12-06/descent-class-count/independent_all_cuts_results.json).

I checked the parity prerequisite directly in the primary source: Yokoi's introduction states Weber's odd-class-number theorem for power-of-two cyclotomic fields, and the class-number divisibility theorem for their nested subfields. This does not assert that their real class numbers equal one. [Yokoi, page 31](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/26F70340E002627B37E8274675B652DF/S0027763000024119a.pdf/div-class-title-on-the-class-number-of-a-relatively-cyclic-number-field-div.pdf).

The group-theoretic calculation is sound. On an odd-order class group, squaring is invertible. Extension from a quadratic child is injective because its kernel is killed by two; every involution-fixed class is extended because its square is the extension of its norm. Applying this to conjugation gives |H_n|=h_minus(n). Applying it to the involution tau fixing K_(n/2), and intersecting with the conjugation-minus subgroup, gives ker(1−tau)|_(H_n)=extended H_(n/2). Hence its image has order h_minus(n)/h_minus(n/2).

For higher module rank r, local elementary divisors verify the determinant correction used by this count. If A L⊂U_n⊂L, the r local quotient exponents are each at most v_P(A). Their sum is v_P(D), where D=det(U_n)det(L)^{-1}. Thus D is integral and N(D)≤N(A)^r. The descent bound yields log_2 N(D)≤n/(4m)≤n/4. A full-field basis change multiplies the determinant module by a principal ideal, so it does not alter the class identity. Every proper standard child is fixed by the same tau; each D selects only one value of (1−tau) on the unitary Steinitz classes. All cuts and charts therefore fit in the single correction universe counted by 4·2^(n/2).

These facts justify the separately frozen interpretation as a coverage bound for any proper first cut using the stated inequalities. They remain specific to that descent test and say nothing about arbitrary exact-SVP algorithms.
