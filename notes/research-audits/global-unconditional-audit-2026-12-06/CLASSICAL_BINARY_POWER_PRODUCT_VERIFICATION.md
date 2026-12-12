# Classical binary power-product verification and regular character readout

Analytical companion, 9 December 2026. Root requested this composition after the regular-character reader had frozen. The proof auditor is the author. The Socratic peer independently challenged the ideal refinement, logarithmic guard and dyadic residue test. All four FULL private saved-copy analytical reviews PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical program, numerical experiment or formal verification is claimed.

## 1. Exact test and charged input

Let K=Q(zeta_(2n)), with n>=2 a power of two, R=Z[zeta], pi=1-zeta and Gamma=Gal(K/Q). Supply nonzero elements alpha_1,...,alpha_l of K by rational power-basis coordinates and signed BINARY integers e_1,...,e_l. Let beta be their total written bit length. There is a deterministic CLASSICAL algorithm deciding

    product_i alpha_i^(e_i)=1                              (1)

in poly(n,l,beta+1) bit operations, with an absolute exponent on beta. No integer or prime-ideal factorization, local discrete logarithm, expanded huge field power, or quantum routine is required. This is an exact equality test, not an approximate comparison of two arbitrary power products. Comparing two nonzero products is reduced to (1) by concatenating their factors with opposite exponents. Zero factors are first handled according to the defined expression; the theorem concerns the multiplicative group K^times.

The proof has three stages: certify that the compact product is a global unit by exact ideal arithmetic; use a fixed-error archimedean test that either rejects or proves it is a root of unity; and separate those finitely many roots modulo 4R. None of the stages constructs the compact product as a field element. Its numerical exponents may be arbitrarily large relative to beta.

## 2. Exact unit certification without prime factorization

Choose positive integers d_i with a_i=d_i alpha_i in R. The principal ideals A_i=(a_i) and D_i=d_i R are integral and explicitly acquired by multiplication matrices and HNF. Their bases and norm bit lengths are polynomial in n and beta. The desired product has principal ideal product_i A_i^(e_i) D_i^(-e_i). Do not form these high powers.

Here is the gcd-free ideal refinement already used in the tracked signed-multiplier prior. Start with the DISTINCT nonunit ideals among all A_i,D_i and retain nonnegative product-exponent rows for every original integral ideal. If two distinct stored ideals U,V are not coprime, acquire their ideal gcd C=U+V and replace U,V by the nonunit members of C,U/C,V/C. These quotients are integral because C divides U and V. Merge duplicates, discard R, and update every original product row. Ideal sums, products, inverses, quotients and equality in this explicit maximal order are exact polynomial-bit integer-normal-form operations; no prime decomposition is involved.

For termination use the potential sum_Q log_2 Norm(Q) over the DISTINCT stored nonunit ideals. Before merging duplicates, replacing U,V changes their contribution from log_2 Norm(U)+log_2 Norm(V) to that quantity minus log_2 Norm(C), a decrease of at least one. Discarding units or merging duplicates can only decrease it further. Its initial value is polynomial in the written ideal data. Thus there are polynomially many replacements, and at any stage only polynomially many factors. Every new factor divides an initial integral ideal, so all norm logarithms and normal-form basis heights stay polynomial. Each tracked nonnegative exponent in an original ideal's factorization is at most that original ideal's log_2 norm. Tracking rows does not introduce a numerical exponent loop.

At termination the remaining Q_1,...,Q_m are pairwise coprime nonunit integral ideals. Subtract the numerator and denominator rows and take their binary weighted sum, obtaining integers b_j such that

    (u)=product_j Q_j^(b_j),   u=product_i alpha_i^(e_i).
    (u)=R  if and only if  b_j=0 for every j.               (2)

The reverse implication is immediate; the forward implication follows because each nonunit Q_j has a prime divisor absent from every other Q_h. This uses prime valuations only to prove correctness, not to compute them. Signed b_j have polynomial bit length. Reject unless every b_j is zero. On every retained branch u is now rigorously a global unit in R, without needing its coordinates. In particular, integrality at primes other than pi has been checked; a dyadic residue test alone would not suffice.

## 3. A fixed logarithmic guard reduces equality to torsion

For each sigma in Gamma form the compact real sum L_sigma=sum_i e_i log|sigma(alpha_i)|. Compute a rational approximation Lhat_sigma with absolute error at most 1/20. This requires only polynomial binary precision: after clearing denominators, the upper house of each written factor is bounded by its coefficient height, and its nonzero integer norm gives a lower bound on each conjugate of the form 2^(-poly(n,beta)). Hence log|sigma(alpha_i)| is computable to P fractional bits in time polynomial in n,beta,P. For example, approximate the known roots of unity and the resulting conjugates to sufficient absolute precision, use the norm lower bound to control relative error, and evaluate the real logarithm by range reduction and its convergent series. Taking P=O(log(2+sum_i |e_i|)) plus these polynomial guard bits suffices. The integer part of each weighted sum also has polynomial binary length.

Reject if any |Lhat_sigma| exceeds 1/10. For a retained unit, |L_sigma|<=3/20 for every sigma. Therefore

    q_0(u)=(1/n) sum_sigma |sigma(u)|^2 <= exp(3/10)<2.
    For u=sum_(j=0)^(n-1) u_j zeta^j in R,
    q_0(u)=sum_j u_j^2 in Z.                              (3)

The second equality is the orthogonality of the dyadic power basis for the normalized trace form. Since u is nonzero, (3) forces q_0(u)=1 and u=+/-zeta^j. Thus EVERY retained branch is a root of unity in mu_(2n), not merely close to one. A genuine u=1, and indeed every root of unity, always passes the guard. No exact comparison at a transcendental boundary, lower bound on a nonzero logarithmic form, or unit-group computation is needed. The constants leave a fixed gap.

## 4. Exact root separation modulo four

Compute t_i=v_pi(alpha_i), normalized by v_pi(pi)=1 and v_pi(2)=n. These individual valuations have polynomial magnitude and are acquired by clearing rational denominators and successively testing/dividing by the one known pi. For a nonzero integral numerator, its valuation is at most log_2 of its absolute norm, which has polynomial bit length. The denominator contribution is n v_2(d_i), found by binary divisibility. Exact powers of pi used in this normalization have polynomial numerical exponent, so their written coordinate heights remain polynomial.

Set beta_i=alpha_i/pi^(t_i). Each beta_i is a unit at pi. In its reduced rational power-basis coordinates all denominators are ODD, because pi is the unique prime above two and R tensor Z_2 is the free Z_2-module on that integral basis. Compute beta_i modulo 4R using odd-denominator inverses. Its residue is a unit; an inverse follows by first inverting modulo 2R and then lifting v to v(2-beta_i v) modulo 4R. Inversion modulo 2R is polynomial linear algebra, or polynomial extended gcd against X^n+1, over F_2.

The exact ideal test (2) implies sum_i e_i t_i=0. Thus signed binary powers give the actual residue of u:

    u mod 4R = product_i (beta_i mod 4R)^(e_i).             (4)

There are O(sum_i log(2+|e_i|)) modular multiplications in a ring of n two-bit coordinates, with polynomial intermediate representations. Reduction modulo 4R is injective on mu_(2n): for any nonidentity root omega of order 2^j, v_pi(1-omega)=n/2^(j-1)<=n, whereas v_pi(4)=2n. This standard valuation also follows by taking the norm in its dyadic cyclotomic subfield and using total ramification. Consequently a retained root is one exactly when (4) is one. Accept precisely in this case. This final test avoids even selecting an odd prime; it has no residue-field factorization or logarithm step.

Combining (2)--(4) proves both directions of (1). Every rejected or retained false input costs the same polynomially bounded work. Ideal refinement has an explicit decreasing potential; the logarithmic precision is chosen before testing; and the residue ring has fixed modulus four. There is no uncharged search, probability of failure or numerical-exponent dependence.

## 5. Consequence for the frozen regular-character reader

The fully reviewed [regular dyadic reader](CLASSICAL_DYADIC_INVERSION_OF_REGULAR_GALOIS_CHARACTERS.md), 81 lines, frozen SHA256 c2e2fbdf9896c669fe6ba0de2a9fb18b1e623d79ab8cfb5c28e51b34b7a34bbe, acquires at most 2n bounded candidates for chi_A(x)=b when A is invertible in Q[Gamma]. Its finite unit presentation, rational regular inverse, valuation normalization, precision loss and bounded coefficient reconstruction all cost polynomial in n, log(2+sum|a_gamma|) and original written source/cap/target height. The sole numerical-degree cost in its statement is the final exact forward test. That complete source was reread for this composition.

Replace that test with (1), using factors gamma(x) with exponents a_gamma and the factor b with exponent -1. Each candidate already has polynomial-bit coordinates, including on false branches. Hence the same algorithm now returns ALL nonzero original capped solutions in deterministic classical time polynomial in n and the TOTAL BINARY INPUT, including A, with a fixed exponent on original height. The at-most-2n output bound and arbitrary positive rational original Gram remain unchanged. The stated affine-lattice/shifted-ellipsoid extension also applies, retaining its separate radius-zero center test. No supplied relation, minimum or useful cap is acquired by this corollary.

This is a separate stronger consequence, not an edit to the frozen 81-line theorem. It does not turn a general nonlinear relation into a regular binomial, force a minimum to satisfy a supplied equation, or solve arbitrary original-lattice CVP. In the singular line-cover setting, exact verification alone does not justify filtering out a shorter original word merely because it is not a relation zero; the original minimum-retention contract must still be respected.

## 6. Exact prior scope and review boundary

The tracked [SIGNED_MULTIPLIER_IDEAL_COMPRESSION.md](SIGNED_MULTIPLIER_IDEAL_COMPRESSION.md), SHA256 e825c182237c843c2f4dfc5d37286bca6090525cc5a22ed90a872522a6315e2d, already proves the exact gcd-free refinement, decreasing norm potential and bounded nonnegative product rows under “A factor-free ideal coordinate system.” That section and its original-coordinate compact-product and logarithmic-precision continuations were directly reread. Its bounded modular reconstruction permits extra verified original words and is explicitly not exact membership testing in the represented product family. Section 2 above reproduces its ideal argument and does not claim it as new.

The external [BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/BINOMIAL_READOUT_OF_CONJUGATE_WORDS.md), immutable b38bf819e05c667348b3c0bf98699c979a5eb679, SHA256 2f3aeddf32d88309397012e830d38a27fca463eac0fa418a22cd95d9df1d9eda, already proves the binary-exponent unit test using the 1/20 and 1/10 logarithmic guard, the integral coefficient norm, and separation at an odd prime above three. Its complete source was read in the prior reader audit and the exact unit-test paragraph was reopened here. The new composition replaces its factorization-dependent unit certification by the tracked gcd-free ideal coordinates; Section 4 gives the simpler known-dyadic modulo-four separator. No exhaustive novelty claim for power-product arithmetic is made.

Review record: all four FULL private analytical reviews through (4), Sections1--6 PASS. All four FULL final repository-copy and exact README reviews PASS. No mathematical execution or formal verification is claimed; the frozen predecessor is unchanged.
