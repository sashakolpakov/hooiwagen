# Ordinary dyadic Galois-character modules with binary exponents

Analytical repository companion, 9 December 2026. Root proposed the dyadic binary-conductor extension; the proof auditor supplies the ordinary fixed-field descent and complete local algorithm. This note concerns the actual dyadic completion, not a global binary-height ideal-product bound or a capped source. No mathematical execution or publication edit is used. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.

## 1. Local statement and ordinary graph span

Let n>=2 be a power of two, K=Q_2(zeta_(2n)), R=Z_2[zeta], pi=1-zeta, and Gamma=Gal(K/Q_2). Use the standard integral power basis and the explicit cyclotomic action. Give P written signed integer vectors E_j on Gamma, and define v(u)_j=chi_(E_j)(u)=product_sigma sigma(u)^(E_(j,sigma)) for u in R^*. Let Emax=max|E_(j,sigma)|. Empty and all-constant banks are immediate; repeated columns may be removed and restored. The algorithm acquires

    M_unit=span_(Z_2){v(u):u in R^*} subset R^P          (1)

and its ordinary Z_2-linear integrality dual in deterministic bit time polynomial in n,P,log(2+Emax). Additional written rational output maps and requested precision are charged separately and polynomially. The result is an exact finite congruence description inside an explicitly acquired saturated rational span C, retaining ORDINARY Z_2 scalars rather than replacing them by R scalars. No primitive root, integer factorization, discrete logarithm or expansion to numerical physical degree is required.

Expand the vectors E_j under Gamma and remove duplicates; write S for this set and r=|S|<=nP. For an orbit representative E, its stabilizer H fixes F=K^H and chi_E(u) belongs to F. Its original output columns are the indicated Galois conjugates of one free coordinate y in O_F. Define C as the product of these graph blocks. Then C is saturated in R^P and has rank r. Distinct Laurent monomials in the independent conjugate coordinates are linearly independent on the open set R^*. Consequently these graph equations are exactly the rational identities among (1).

The block O_F is acquired as the common integer kernel of sigma-1, sigma in H, in the integral cyclotomic power basis. The same fixed field and its ring of integers occur globally, so ordinary integer normal forms give a basis whose tensor with Z_2 is O_F; no local field-recognition problem is hidden here. The matrices of Gamma are signed permutation matrices in this basis. Their simultaneous saturated kernels, graph bases and coordinate maps have polynomial binary height in n,P. Equivalently the fixed-field equations themselves, together with finite precision bases, are an exact description. Saturation supplies a unit minor for coordinates inside C at every finite dyadic precision.

## 2. A binary-exponent conductor despite ramification

Normalize v_2 by v_2(2)=1; values in K may have denominator n. For E!=F in S put Delta=E-F and d=min_sigma v_2(Delta_sigma). With e_j=zeta^j, 0<=j<n, put s_j=sum_sigma Delta_sigma sigma(e_j). Fourier inversion gives

    Delta_sigma=(1/n) sum_(j=0)^(n-1) s_j sigma(zeta)^(-j).

Thus some j has v_2(s_j)<=d+log_2 n; otherwise all Delta_sigma would have valuation>d. Also v_2(s_j)>=d and d<=floor(log_2(2Emax)). Set g_j=exp(4 e_j). The deep exponential/logarithm isometry gives

    v_2(chi_E(g_j)-chi_F(g_j))=2+v_2(s_j)
       <= B0=2+log_2 n+floor(log_2(2Emax)).             (2)

Here exp(4e_j) is a unit, and every argument lies in the strict convergence disk v_2>1. The g_j are used only to prove the conductor; they need not generate all dyadic units. The analytic contracts are [Conrad, Infinite series in p-adic fields](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf), Theorems8.5,8.7,8.13, directly reopened in the unramified companion review.

Define A=(r-1)B0. Then

    2^A C subset M_unit subset C.                    (3)

Indeed an ordinary Q_2-linear functional integral on M_unit has an expansion sum_(E in S)c_E chi_E(u), obtained by expressing each graph-block functional as Tr_(F/Q_2)(c y). Fix E, and for every F!=E apply the commuting operator S_(g_(E,F))-chi_F(g_(E,F)) using a choice from (2). Original functional values are in Z_2 and operator scalars in R, so evaluation at u=1 proves c_E times the product of all separating differences is in R. Equation (2) bounds that product valuation by A. Hence 2^A c_E is integral in K, and the scaled representative coefficient lies in O_F.

An integral coefficient c makes Tr_(F/Q_2)(c O_F) integral. This suffices to show 2^A times the functional belongs to C^*, and ordinary lattice biduality proves (3). The trace pairing of a ramified O_F is NOT asserted to be perfect: its dual is the inverse different, which contains O_F. No division by the different is needed for this sufficient bound. Constant banks are handled directly without evaluating log(2Emax).

## 3. All local units by deterministic finite closure

Take a=max(1,A+1) and N=n a. Since pi^N R=2^a R, it is enough to work modulo pi^N. The residue field is F_2, and the complete unit group modulo pi^N is generated by

    h_j=1+pi^j,   1<=j<N.                            (4)

To see this, every successive quotient (1+pi^j R)/(1+pi^(j+1)R) is its one-dimensional F_2 residue layer. Multiplying by h_j or its inverse removes the first nonzero digit of a unit in that layer. Induction reaches precision N; the first residue unit is necessarily1. This proves generation without enumerating the exponentially large unit group. It is the principal-unit-layer mechanism in the prior cited below.

In C/2^a C start with v(1), and close under coordinatewise multiplication by every v(h_j), compressing by ordinary Z/2^a normal forms after each addition. These are invertible endomorphisms preserving C. Forward closure is enough for inverses because the finite transformations have finite order. Multiplicativity and (4) show that the stable submodule is exactly M_unit modulo2^a. There are at most a*r strict enlargements; scanning all N-1 transformations after each enlargement, and once at the end, charges every unsuccessful test. The inverse image in C is exactly M_unit by (3).

All h_j, character values, graph maps and module generators are maintained modulo2^a in the original power basis. Signed powers are computed by binary powering; the input h_j is a unit, so inverses exist. Powers of pi and field multiplication likewise remain reduced at each step. There are polynomially many generators and closure tests, and every entry has O(poly(n,P,a)) bits. Since A=O(nP(log n+log(2+Emax))), the original binary exponent height has an absolute polynomial exponent. The graph dual and exact finite inverse image use ordinary normal forms only. No actual source-word witness for every module basis row is claimed.

## 4. Nonnegative characters include every valuation stratum

If all E_j are nonnegative, close additionally under coordinatewise multiplication by v(pi) and include v(0), using0^0=1. Every nonzero x in R is pi^v u with v>=0 and u a unit. Thus this extra finite closure gives the exact ordinary value module on ALL of R. Its rational span remains C, it contains the unit module, and (3) is still a conductor. Multiplication by v(pi) is integral and preserves the graph equations, although it need not be invertible. At finite precision its powers account for all valuations; no scan over unbounded v is performed. Signed exponents are not extended across nonunit strata without a separate domain and denominator contract.

This nonunit closure, as well as the generators in (4), already appears for ring-valued coefficient modules in the fully read external [DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md), SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b, at immutable revision b38bf819e05c667348b3c0bf98699c979a5eb679. The present additions are the ordinary graph/trace descent and binary local conductor (2)--(3), not a new finite-monoid method. The [unramified companion](ORDINARY_UNRAMIFIED_UNIT_CHARACTER_MODULES_WITH_BINARY_EXPONENTS.md), whose FULL-reviewed private precursor has SHA25692b97b11633dc7c5f1b9f31568861d42571b3dc830e23391fb669f787ff6b811, gives the odd unramified ordinary operation and its deterministic Teichmuller graph construction.

The theorem is LOCAL. Computing arbitrary global fractional column ideals chi_E(I) may require numerical-E output height, and no global binary-height bound is inferred. Dense energy powers are sums of many characters and require a separately priced compressed coupling; their expansion is not free. No cap-valid relation, minimum-covering branch, geometric contraction or global exact-SVP algorithm is supplied by this module operation.

Author FULL saved-copy review is recorded after reading every line through(4), Sections1--4. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. No mathematical execution.
