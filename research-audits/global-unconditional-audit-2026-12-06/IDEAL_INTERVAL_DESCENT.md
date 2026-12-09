# Unary scalar-extension recovery inside a hard ideal interval

Self-contained analytical companion, 2026-12-09. This reproduces the previously reviewed UNARY interval argument, rather than claiming a new threshold or importing later multi-track additions. All four full working-copy reviews PASS. Full final-copy reviews by root, proof auditor, Socratic peer and as-of/results auditor PASS; mathematics and citations are frozen.

## 1. Contract and operative inputs

Let K=Q(zeta_(2n)), n>=2 dyadic, R=O_K, and let E be a specified standard subfield containing Q(i), of degree b. Supply fractional ideals P subset V and a totally positive alpha in K^+, all in original rational field coordinates. Fix rational

    1<T<2*3^(8/27),  [V:P]<=T^(2n).                       (1)

The task is to decide whether there exist c in K* and a fractional O_E-ideal A such that P subset c A R subset V and alpha c bar(c) belongs to E, and to return a witness on a positive answer. At fixed T the algorithm below has bounded-error expected quantum cost 2^{O_T(log^2(2n))} beta^C, with absolute C and ORIGINAL written input length beta. Every positive witness is verified exactly; completeness and a negative decision have the stated success probability. No shortest-word acquisition is asserted.

The operative lattice input is the fixed-ring-rank canonical-filtration interface recorded in tracked [ALL_EQUAL_SLOPE_SUBSPACES](../dyadic-single-row/ALL_EQUAL_SLOPE_SUBSPACES.md) and its [pinned canonical-filtration primary, Corollary_9_9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean): at rank r it costs (2t)^{O_r(log(2t))} times a fixed polynomial in written height, and returns the correct saturated first term or reports a recognized failure. Repetition gives expected success; bounded amplification gives the decision guarantee. Tracked [TRACE_BOUND_EXACT_SVP](../../TRACE_BOUND_EXACT_SVP.md) supplies the evaluation convention, reproduced below. Only the exact chart/height facts of tracked [COEFFICIENT_REDUCTION](../../COEFFICIENT_REDUCTION.md) are used, not its approximate square-root reduction: ordinary integer bases, actual fractional ideals and rational invariant Grams are retained. Standard ideal HNF, intersection, inverse, norm and field arithmetic have polynomial bit cost; no factorization of a general input ideal norm is required.

Use squared normalized determinant lambda(M)=covol(M)^(2/rank_Z M), with O_K of scale one in the coefficient metric av(x bar(x)). If an evaluation contracts at every embedding, maps M into a fractional ideal J, and lambda(M)<N(J)^(2/t), it vanishes on the entire first term S. Indeed S is semistable and lambda(S)<=lambda(M). If evaluation is nonzero, its saturated-kernel quotient has field rank one and scale at most lambda(S), by covolume multiplicativity and semistability. Contraction bounds its image scale above by that quotient scale, whereas a nonzero subideal of J has scale at least N(J)^(2/t), a contradiction. The same S works for every admissible evaluation, even when J varies. Scalar clearing of a rational Gram changes neither its canonical term nor this comparison.

## 2. The quotient at one quadratic step

At a node in K'=Q(zeta_(2t)), t>b, write R'=O_(K'), P',V',alpha' for its data and tau(zeta_(2t))=-zeta_(2t). A true scalar c' with base inside the half-field gives

    a=c'/tau(c'), a tau(a)=1, a bar(a)=h=tau(alpha')/alpha',
    P_a=P'/tau(V') subset (a) subset V_a=V'/tau(P').        (2)

The inclusions follow by taking the quotient of P' subset c'B subset V' with its tau-conjugate, since tau(B)=B. Set J=P_a/V_a and w=t^(-1)log N(J). Then P_a=(tau V_a)^(-1), N(P_a)N(V_a)=1, and w is twice the normalized width of P' subset V'. Also |N(a)|=N(h)=1. Initially and at every retained node w<=4log T, by Section8. The known weights h and its conjugates are totally positive.

For t>=8 put sigma(zeta)=zeta^3. The order of3 modulo2t is t/2 and sigma^(t/4)=tau, by v_2(3^(2^r)-1)=r+2 for r>=1. Choose the reading prime ell as in Section6 before constructing the coefficient lattice. At the unique dyadic prime and every prime above3 or ell, tau fixes the prime. Equation a tau(a)=1 forces order zero. Reject if zero is outside an endpoint interval there; otherwise replace BOTH endpoint orders by zero. This preserves P_a=(tau V_a)^(-1) and decreases w. Only these three rational-prime fibres need local arithmetic. Their valuations and adjustment have precision bounded by written heights.

The two possible residues of a modulo2 are r=1 and r=pi/tau(pi), pi=1-zeta. Write c'=pi^v u locally. Tau is the identity on local integers modulo2, so u/tau(u)=1 modulo2. The ratio r_1=pi/tau(pi) is a global unit, and r_1^2-1=-4zeta/(1+zeta)^2 has dyadic valuation 2t-2>=t; thus r_1^2=1 modulo2. This covers negative v too. At primes above3, the now-integral unit a satisfies sigma(a)=a^3 modulo3: sigma is Frobenius and3 is unramified.

## 3. Coefficient ideals and the evaluation-image scale

Fix even k and put m=k/2. Give X^i, 0<=i<=k, coefficient ideal

    L_i=V_a^(-i) J^(-min(i,m)).                           (3)

At a prime write l=v_Q(V_a), u=v_Q(P_a), v=v_Q(a), so l<=v<=u. A coefficient times a^i has order at least i(v-l)-min(i,m)(u-l). This decreases to i=m and increases thereafter; its minimum is m(v-u). All evaluations lie in A_a=(a)^m P_a^(-m). The mean coefficient order, summed against log NQ, minus this minimum is

    (m-(k+1)^(-1)sum_(i=0)^k min(i,m)) log N(J)
       =k(k+2)/(8(k+1))*t w.                             (4)

This uses log|N(a)|=0. It is a difference of the determinant AVERAGE and evaluation MINIMUM. Overlapping prime supports cause no change.

Use s fixed formal variables X_j for sigma^j(a), 0<=j<s, and the full box 0<=i_j<=k, of field rank N=(k+1)^s. Its initial monomial coefficient ideal is product_j sigma^j(L_(i_j)). The module M_0 evaluates into product_j sigma^j(A_a). Give its unshifted coefficients the rational Hermitian metric

    av_K' [N sum_i c_i bar(c_i) product_j sigma^j(h)^(i_j)].

At every qualifying a the squared dual norm of the evaluation row at each embedding is N/N=1. All weights beyond the common N have geometric mean one. The squared determinant/evaluation-scale ratio is N exp(s k(k+2)w/(4(k+1))). The target ideal has norm N(P_a)^(-ms); it need not be acquired to prove the comparison.

## 4. Local corrections at two and three

At2 the initial coefficient ideals are all units. On each residue trial replace the local monomial lattice by the span of product_j (X_j-sigma^j(r))^(i_j)/2^(sum_j i_j). It contains the ordinary monomials by expanding X_j=sigma^j(r)+2[(X_j-sigma^j(r))/2], and evaluates integrally on the matching residue. The triangular coefficient change has index 2^(t N s k/2), multiplying squared normalized determinant by 2^(-sk).

At3 put e_j=min(floor(i_j/3),k-i_(j+1)) for j<s-1 and e_(s-1)=0. Replace monomial i by

    product_j X_j^(i_j-3e_j)
       *product_(j<s-1) ((X_j^3-X_(j+1))/3)^(e_j).

It evaluates integrally by Frobenius. Every term stays in the box: its exponent at j is at most i_j+e_(j-1)<=k. Its leading monomial is X^i; every replacement is lexicographically smaller, so triangular induction shows that the new lattice contains the old one. The diagonal entries are 3^(-sum e_j). Put S_k=sum_(u,v=0)^k min(floor(u/3),k-v). The index is 3^[t(s-1)(k+1)^(s-2)S_k], giving squared determinant factor 3^[-2(s-1)S_k/(k+1)^2].

These are LOCAL prescriptions. Assemble M by HNF/CRT between M_0 and 2^(-sk)3^(-(s-1)k)M_0, enlarging only the2- and3-primary quotients. Elsewhere the coefficient ideals remain (3). The target ideal is a unit at2 and3, so all values remain in product_j sigma^j(A_a). The metric is still the UNSHIFTED metric of Section3: translated/corrected bases change determinant and integrality, not contraction.

## 5. Fixed parameters and a nonzero equation

The squared scale ratio is at most

    R(w)=N exp[s k(k+2)w/(4(k+1))-sk log2
                       -2(s-1)S_k log3/(k+1)^2].          (5)

One has S_k/(k+1)^2=(4/27)k+O(1). The integral of min(x/3,1-y) on the unit square is 1/6-1/54=4/27, and mesh/floor errors after rescaling contribute O(1). Choose fixed s>=2 with T<2*3^[8(s-1)/(27s)], then sufficiently large fixed even k with R(4log T)<1, or with fixed slack such as1/2. The coefficient of sk in its logarithm tends to log T-log2-(8/27)(1-1/s)log3<0, whereas log N=O_s(log k). Both choices use exact integer-power comparisons: clear rational exponents in the first inequality, and raise the second to (k+1)^2, clearing the numerator/denominator of T. The search depends only on fixed T.

The evaluation lemma forces the first term of M to vanish at every qualifying tuple in the residue trial. Choose a nonzero polynomial F in its saturated basis. The field rank N is fixed as n grows. A polynomial-bit nonzero vector is obtained from the compact rational/Hermite term description and the determinant/minor bounds in the tracked filtration interface. Repeated Galois coordinates if s exceeds sigma's order do not invalidate this formal module; Section6 explicitly charges that case.

## 6. A finite reading prime and exact linear completion

Choose a power of two M_1>=max(2t,k+1,T^4,16), at most twice this maximum, and scan the progression ell=M_1+3 modulo2M_1 for a prime. Its residue is odd and coprime to2M_1, lies strictly below2M_1, and every candidate exceeds M_1. The effective least-prime theorem therefore gives ell=poly_T(t), ell>k,T^4, and ell=3 modulo2t. This is the primary theorem of Xylouris, Acta Arithmetica150 (2011), Theorem1.1, with effective absolute constants: [primary PDF](https://www.impan.pl/shop/en/publication/transaction/download/product/83078). A polynomial numerical scan with deterministic primality tests suffices; no prime in a progression is assumed supplied.

Factor Z^t+1 modulo ell and choose a prime mathfrak_l above ell. Its residue degree is t/2 and its Frobenius is sigma. This is also why Section2 could tighten all primes above ell. Divide the nonzero F by a coefficient of least mathfrak_l-valuation and reduce. The reduction is nonzero, and substitution X_j=X^(ell^j) keeps it formally nonzero: the box exponents are distinct base-ell integers. Its degree is at most

    D_read=k sum_(j=0)^(s-1) ell^j=poly_T(t).             (6)

Every qualifying a reduces to a root by Frobenius. Finite-field factorization lists all linear roots with expected polynomial bit cost in D_read and log|R/mathfrak_l|=O(t log ell), and checks the factors exactly. It does not enumerate that field. If s exceeds the Frobenius order the reduced polynomial may be zero as a FUNCTION on the field, but it remains formally nonzero; then the field cardinality itself is at most its degree, so all its roots are still charged by (6). Discard a zero residue, since a is locally a unit.

For each root residue and the current dyadic residue, exact ideal CRT supplies r' in V_a with both residues. This is possible because V_a is the unit ideal at those sites; HNF in the corresponding finite module supplies a polynomial-bit lift even for false residues. Form the rank-two module

    M_lin=R'+(2 mathfrak_l V_a)^(-1)(X-r'),
    coefficient metric av(2|c_0|^2+2h|c_1|^2).            (7)

Every matching evaluation is integral. Away from2,mathfrak_l, use a,r' in V_a; at the two matching sites their difference has the additional factor2 or mathfrak_l. Evaluation contracts because |a|^2=h. Translation has determinant one, N(mathfrak_l)=ell^(t/2), GM(h)=1, and hence

    lambda(M_lin)=2/N(2 mathfrak_l V_a)^(1/t)
                   =exp(w/2)/sqrt(ell)<=T^2/sqrt(ell)<1.

The first term therefore supplies a nonzero degree-at-most-one polynomial vanishing at every matching true a. A nonzero constant rejects this residue. Otherwise take its exact field root and verify a!=0, (2), both matching residues, a bar(a)=h and a tau(a)=1. All false roots and failed tests have polynomial written bit cost. This proves complete quotient listing at the node; it does not invoke a generic multivariate zero-set solver.

## 7. Small degree and the semilinear cut

For t<=4 no Frobenius interpolation is used. In the rational metric av(h^(-1)x bar(x)), every qualifying a has squared grade one. Every nonzero x in V_a has squared grade at least N(V_a)^(2/t)=exp(-w)>=T^(-4), by AM--GM and the ideal norm. Choose fixed integer m_0>2T^2. In each of the m_0^t classes modulo m_0 V_a, compute a closest representative to zero and retain it only at squared grade at most one. Two such points would differ by a nonzero vector of length at least m_0 T^(-2)>2, impossible. Thus each occupied cap class has exactly its closest representative. The zero class contains no nonzero cap point; discard zero and test all retained points against (2). The dimension and class count are constants depending only on T. Exact CVP has deterministic single-exponential dimension dependence and polynomial written bit cost; see Micciancio--Voulgaris, SIAM J. Comput., [primary article](https://doi.org/10.1137/100811970). No numerical condition number or coordinate-box enumeration is used.

For each candidate a, solve z'=a tau(z') by rational linear algebra. Discard a zero solution space. If z'_0 is nonzero, every other solution is z'_0 times an element fixed by tau, since their quotient is fixed; all such multiples also solve the equation. The solution space is therefore one line over the half-field. On a true node it contains c', preserving a true scalar-extension witness. Multiply by the current original-coordinate frame to obtain the proposed child subspace, then apply Section9's height guard before retaining it.

## 8. Recompute endpoints from the original input

Maintain a subspace zK' inside original K. Always recompute its endpoints and weight directly:

    V'=(V/z) intersect K',
    P'=((P/z)^(-1) intersect K')^(-1),
    alpha'=alpha z bar(z).                               (8)

Reject unless alpha' belongs to K' and P' subset V'. Total positivity is preserved. These endpoints express exactly the ideals B in K' whose extension z B R lies between original P,V. At a prime q of K' their valuation endpoints are

    L_q=max_(Q|q) ceil(v_Q(V/z)/e(Q/q)),
    U_q=min_(Q|q) floor(v_Q(P/z)/e(Q/q)).

For a nonempty interval, e(Q/q)(U_q-L_q)<=v_Q(P)-v_Q(V) at EVERY Q above q. Multiply by residue degrees and log Nq and sum, using sum_(Q|q)e(Q/q)f(Q/q)=[K:K'], to obtain

    [K':Q]^(-1) log[V':P']<=n^(-1)log[V:P]<=2log T.       (9)

This holds on every retained branch, proving the w-bound used earlier. Intersection/inverse formulas are implemented by exact module arithmetic; the valuation formulas prove correctness and width, not a requirement to factor every original endpoint norm.

At K'=E put A=V' and verify P subset z A R subset V and alpha z bar(z) in E in original coordinates. If a true scalar line survived, the maximal upper endpoint contains the true base ideal and still extends inside V/z, while P' subset V' supplies the other inclusion. When E=K this terminal test applies immediately. Only one witness is requested; enumerating every possible base ideal is unnecessary.

## 9. Fixed ORIGINAL-height guard

Let C=c A R be any true witness. In normalized dyadic coefficient coordinates, extension preserves squared determinant scale: g(A,alpha c bar(c))=g(C,alpha)<=g(P,alpha), where g is determinant to the reciprocal ordinary rank. Minkowski's bound in base dimension b supplies nonzero y in cA subset V with q(y)<=b g(P,alpha).

Acquire an integer D_0 clearing V into O_K, a positive rational lower bound m_alpha for all embeddings of alpha, and a rational upper bound G_P>=g(P,alpha). They have polynomial ORIGINAL bit size. If alpha=A_0/q_0 is integral after clearing and all conjugates of A_0 are at most M, take m_alpha=(q_0 M^(n-1))^(-1), using its nonzero integer norm. Take G_P as the largest diagonal of the original Gram on P, by Hadamard. Choose integer B_0>=max(1,D_0 sqrt(b G_P/m_alpha)), rounding upward by powers of two. Its logarithm is polynomial in n,beta.

Every true intermediate space is cK'. The t independent vectors D_0 y zeta_(2t)^i, 0<=i<t, are integral in this space and each has ordinary coefficient length at most B_0. The q-bound and m_alpha give this coefficient bound, and root multiplication preserves q. Hadamard bounds the covolume of O_K intersect cK' by B_0^t.

For each proposed child compute that saturated intersection and its squared ordinary covolume exactly. Discard it if this squared covolume exceeds B_0^(2t); otherwise choose a nonzero reduced lattice vector as refreshed frame z. LLL gives length at most 2^{O(n)}B_0, hence polynomial ORIGINAL coefficient bits. Any nonzero vector in the accepted one-dimensional K'-space generates the same space over K'. Compact saturated bases and rational subspace calculations have polynomial bit size by minors. Recompute (8) from original P,V,alpha, never a recursively accumulated ideal basis.

Thus every retained frame, including a false branch, has a uniform original-data bound. Between refreshes there are only polynomially many field/ideal operations with fixed auxiliary ring ranks and degrees. Temporary rejected candidates, local lifts, filtration vectors and linear roots therefore have polynomial original bit height too. This is fixed beta^C, not beta^(C^log n). No field compositum, unknown generator height or numerical inverse eigenvalue is a loop length.

## 10. Complete cost, error and attribution

At t>=8 there are two dyadic trials, rank-N interpolation calls, at most D_read roots per trial and a rank-two completion per root. The reading prime and D_read are poly_T(t). Small-degree terminals have constant size at fixed T. Each candidate gives at most one half-field line, and depth is at most log_2 n. Thus the whole attempted tree has exp(O_T(log^2(2n))) nodes and fixed-rank calls, INCLUDING failures. Section9 bounds all their input heights by a fixed polynomial in original beta. This proves the total cost using the stated filtration interface.

Every returned witness passes exact original checks. For a negative decision, cap retries of each recognized filtration failure so that its probability is at most eta divided by an explicit tree-size bound. O_T(log^2(2n)+log(1/eta)) repetitions suffice, and a union bound preserves a true branch with probability at least1-eta. Verified finite-field factorization is Las Vegas with expected polynomial bit cost; exact CVP and ideal checks add no correctness error. One may retain expected runtime or truncate total Las Vegas work with an additional stated failure probability. The theorem does not call an unverified negative decision zero-error. Successful calls cover all actual quotients even among false residue proposals and empty intervals.

The unary theorem and coefficient ideals are reproduced from the concurrent unpublished, unbundled manuscript `research-audits/dyadic-single-row/DESCENT_BETWEEN_TWO_IDEAL_BOUNDS.md`, reviewed at SHA256 2697eb1c62b68a82f47ac91945f9b6de121fab3cfc554eba371c83500dc4ca15. Later multi-track/flag additions are NOT used. The local changes and finite-prime decoder were credited there to two other unpublished, unbundled manuscripts by Alexander Kolpakov: `FOUR_PLACE_INTERPOLATION_FOR_HIDDEN_TOWER_DEFECTS.md`, SHA256 7ce48e1674a281d5fca48f70b60e5e374fc4f0970c76a8eac9c66b8c613dcf60, and `FROBENIUS_INTERPOLATION_FOR_NORM_ONE_PHASES.md`, SHA256 b0a24b65ab54b026a5d5ca20261a2ed4d3b9107decaac3cf30a6f59f6011b844, both in the same directory. Sections2--9 reproduce what is needed; those files are attribution, not omitted operative proof dependencies.

Operative tracked inputs are [TRACE_BOUND_EXACT_SVP](../../TRACE_BOUND_EXACT_SVP.md), [ALL_EQUAL_SLOPE_SUBSPACES](../dyadic-single-row/ALL_EQUAL_SLOPE_SUBSPACES.md) and the exact-coordinate/height portions of [COEFFICIENT_REDUCTION](../../COEFFICIENT_REDUCTION.md), together with standard exact ideal/field arithmetic and the two primary algorithmic bounds linked above. Xylouris Theorem1.1 and the Micciancio--Voulgaris exact SVP/CVP statement were directly reopened for this companion. This closes a dependency for separate robust tower recognition; it neither supplies a narrow interval on every lattice nor proves unrestricted SVP.

All four full working-copy and full final-copy reviews PASS. Mathematical body and citations are frozen; mathematical execution is not part of this proof.
