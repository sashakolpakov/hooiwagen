# Paired divided-power transfer for complete mixed conditional banks

Analytical repository companion, 9 December 2026. Root proposed coupling the two local unit components to truncated profile parameters and the exact Fermat-mask module identity. The proof auditor supplies the integral divided-power implementation and full cost accounting below; Socratic peer independently challenges the construction. The FULL-reviewed private precursor is preserved unchanged. No mathematical program or experiment is used. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.

## 1. Local data and the exact module to acquire

Let n>=8 be dyadic, m=n/2, K=Q(zeta_(2n)), R=Z[zeta], and sigma(zeta)=zeta^5. At either prime of K above5 the completion L/Q_5 is unramified of degree m; write B=O_L. Identify the conjugate completion with L, so the local source has two independent coordinates z,w in B. Supply k profile coefficients alpha_l in K^+, integral at5, and define q_l(z,w)=Tr_(L/Q_5)(alpha_l zw)/m. In the canonical application the alpha_l are distinct members of the integral real basis 1,zeta^j+zeta^(-j), 1<=j<m. All field coefficients, Frobenius maps and finite-precision integral bases are acquired input data. Exact module output uses their actual algebraic descriptions, not an oracle for arbitrary infinite p-adic constants.

Supply P nonnegative paired Galois characters chi_j(z,w)=product_(a<m) sigma^a(z)^(e_(j,a)) sigma^a(w)^(f_(j,a)). Put K0=max_(j,a)(e_(j,a)+f_(j,a)), T0=max_j sum_a(e_(j,a)+f_(j,a)). Known fractional column scalars and subsequent written linear maps are retained and restored with their required precision. The task, for an integer H>=0, is the exact B-value module of the joint vector

    v_H(z,w)=(chi_j(z,w) q(z,w)^alpha)_(j, |alpha|<=H),
    (z,w) in B^* times B^*, Q_H=binom(H+k,k), T_H=T0+2H.       (1)

A declared subdictionary is obtained by projection. Relations, zero columns, constant characters and proper rational spans are retained. The theorem first computes any requested finite-precision module, and then gives a finite conductor and an acquired coefficient lattice determining the exact module. It neither enumerates the 5^(2ma) input grid nor expands the (2m)-variable physical monomial dictionary.

## 2. An integral truncated-exponential algebra

Use the finite free B-algebra A_H with basis e_alpha for |alpha|<=H and multiplication e_beta e_gamma=binom(beta+gamma,beta)e_(beta+gamma) if |beta+gamma|<=H, and zero otherwise. Here the multi-index binomial is the product of coordinate binomials. This is the divided-power basis T^alpha/alpha! of the characteristic-zero polynomial algebra, truncated by total degree. Its multiplication constants are integers, so the definition makes sense over every finite quotient B/5^A. For c in B^k put E_H(c)=sum_(|alpha|<=H)c^alpha e_alpha. The binomial theorem gives E_H(c)E_H(d)=E_H(c+d), including after truncation.

For each column j and layer a use the A_H-valued polynomial

    F_(j,a)(Z,W)=Z^(e_(j,a)) W^(f_(j,a))
                    E_H((alpha_l ZW/m)_l).
    product_(a<m) sigma^a(F_(j,a))(z,w)
          =chi_j(z,w) E_H(q(z,w)).                           (2)

Frobenius acts on coefficients and z,w and fixes every e_alpha. Thus its final e_alpha coordinate is exactly chi_j q^alpha, with no factorial division. The per-layer physical degree is at most d=K0+2H. More importantly, AFTER parameter truncation the full physical degree is T_H, not T0+2mH: each surviving product has total parameter degree at most H and adds precisely twice that degree in the physical variables. This is the degree used for the representative grid and conductor.

All compression below is over B, on the P Q_H ordinary coefficient slots. It is NEVER an A_H-span: multiplying a generated row by arbitrary parameter elements would insert rows not justified by source evaluation. Multiplication in A_H is merely a known B-bilinear operation. Its structure constants have bit length O(H log(H+2)), and a direct multiplication costs polynomially many operations in Q_H. As a cross-check, ordinary truncated exponentials would instead produce q^alpha/alpha!, could be cleared by H! in every layer, and would require up to m v_5(H!) extra output digits before restoring alpha!/(H!)^m. The divided-power implementation avoids those denominators altogether; m is a5-unit and written column denominators remain separately charged.

## 3. Exact carry transfer with coefficient-vector compression

Take a=1+ceil(log_5(T_H+1)). Each unit is represented by z=sum_(b<a)5^b X_b, where X_0 is a nonzero Teichmuller representative and the remaining X_b range over all Teichmuller representatives; do the same independently for w. On each fixed nonzero first-digit pair, the representative-grid lemma applies to the affine source coset and to all coordinates of (1). There are a-1 further digits, with 5^(a-1)>T_H. Taking the union proves that this grid spans the ENTIRE unit value module at every output precision, even for fractional output mixtures. The grid is used only through the compact transfer.

Substitute these two a-digit expansions into (2). Apply the cyclic Frobenius-carry construction to the 2a Teichmuller variables, with unequal polynomial layers of degree at most d. Require the two first variables to be nonzero; retain all zero/nonzero strata of the other variables. Carry bounds, exponent reduction modulo5^m-1 and nonmaximal-digit masks are unchanged. The scalar Teichmuller Vandermonde determinant is a unit of B, hence remains a unit over A_H. Its coefficient/evaluation equality therefore holds simultaneously in all P Q_H slots.

For clarity, the finite transfer can be implemented entirely as B-linear algebra. A carry-transition entry is an element of A_H, represented by Q_H B-coordinates; multiplication by that entry is its explicit B-linear multiplication matrix. Store both carry endpoints and all parameter coordinates, and compress their reachable B-submodule by finite-DVR normal forms after every layer. Multiplication by each next transition tuple is B-linear and preserves exactly the reachable module, including torsion. At cyclic closure first sum the appropriate carry-diagonal entries in A_H and then extract their B-coordinates. One must not replace this partial carry trace by a trace of the regular representation of A_H. This is precisely the inherited finite-ring carry proof with a finite free coefficient vector attached, so no domain assumption on A_H and no parameter-field oracle is used.

For requested output precision A, this operation costs

    (d+1)^O(a) poly(n,P,Q_H,A,beta),
    d=K0+2H, a=1+ceil(log_5(T_H+1)),                         (3)

with an absolute polynomial exponent on original written height beta. Expanding each individual two-variable layer after digit substitution, all zero strata, all masks, failed membership tests and finite normal forms are included. The original carry theorem supplies the singly exponential dependence in the number 2a of Teichmuller variables; the finite free algebra adds only polynomial dependence on Q_H. No large-residue-field enumeration, discrete logarithm, integer factoring or quantum subroutine is used.

## 4. Coefficient lattice, finite conductor and original-height reset

The coefficient lattice required to turn (3) into an exact infinite B-module can also be acquired compactly. Temporarily give layer a two independent physical variables Z_a,W_a. Its coefficient rows are vectors in A_H^P; combine all terms with the same Z_a,W_a monomial before taking their B-span. There are at most (d+1)^2 such exponent pairs per layer. Because the physical variables of different layers are disjoint, a full monomial specifies exactly one pair from each layer. Its coefficient vector is their componentwise-in-j product in A_H. Therefore iterative bilinear multiplication of the layer coefficient modules, followed by B-module compression, gives exactly the full coefficient-row module C of (1) in the independent embedding variables. This calculation costs polynomially in n,P,Q_H,d and written height. It is not a product Newton grid and does not take an A_H-module closure.

In the present cyclotomic input these coefficient rows are exact K-vectors. The same computation can first be done as fractional R-modules using ordinary integral normal forms and ideal arithmetic, then localized at the selected prime5. The embedding matrix from an integral Z_5-basis of B to its m Frobenius conjugates has unit determinant, so this independent-embedding coefficient lattice is exactly the physical coefficient B-lattice. Choose independent coordinates and acquire a local basis of C, preserving every rational relation. A nonsingular minor of exact algebraic generators bounds the finite precision needed for that normalization; its valuation is computed at the known prime5, not by factoring its norm. Proper rank and the zero module are handled before inversion.

Every value belongs to C. Translation to the unit coset (z,w)=(1+5u,1+5v) produces a coefficient lattice containing5^(T_H) C: the inverse substitution has denominator at most5^(T_H) in total degree. Multivariate Newton differences of degree at most T_H put T_H! times this translated coefficient lattice in the unit-value module. Consequently

    5^rho C subset V_H subset C,
    rho=T_H+v_5(T_H!).                                     (4)

This is a proof-only ordinary Newton argument. After normalizing C, (3) at precision rho+1 and taking the inverse image determines V_H exactly. Every known fractional mixture or basis transition adds its actual denominator precision before projection; it does not increase a. Duals and intersections are then ordinary finite normal-form operations. No full-rank or coefficient-box hypothesis is hidden here.

There is a uniform original-height bound. All uncompressed coefficient entries come from products of at most m layer coefficients, total profile degree at most H, and the explicit integral binomial structure constants. Their bit heights are polynomial in n,K0,H,log(P Q_H+2),beta; the number of summed terms has logarithm polynomial in these parameters. Normal-form basis heights are bounded by minors of these ORIGINAL coefficient matrices, whose rank is at most nP Q_H. The same bound applies after each prefix, so one does not iterate an uncontrolled exponent on beta. Determinants, local normalizations, written chart scalars and conductor precision therefore contribute poly(n,P,Q_H,K0,H,beta) digits and bit operations outside the structural factor in (3).

## 5. Exact residue-conditioned modules by a noncircular mask

Now use the standard trace-basis coefficients and k<m. Every t in F_5^k occurs on B^* times B^*: prescribe the selected trace coordinates of h=zw and set one unused full trace coordinate to1, making h a unit; take any unit z and put w=h/z. Thus even the zero tuple defines a nonempty open source. Let v=v_D be the ORIGINAL requested bank, T=T0+2D, V the module of its values on the full local source B^2, and V_t its module on paired units with q congruent t modulo5. An allowed source point has an entire residue coset modulo5B^2 inside this conditioned source. The ordinary degree-T Newton argument on that coset gives

    5^nu V subset V_t, nu=T+v_5(T!).
    eta_t(q)=product_(l<k)(1-(q_l-t_l)^4),
    V_t=span_B{eta_t(q(z,w))^nu v(z,w):z,w in B^*}.           (5)

The first inclusion uses the ORIGINAL degree T and is valid for fractional coefficient vectors as well: evaluate the binomial expansion on an affine5-coset and bound the denominator of binom((x-x0)/5,alpha) by5^(T+v_5(T!)); no expanded grid is executed. On the allowed source eta_t is a Z_5-unit, so multiplying each row by eta_t^nu preserves its B-span. On its complement eta_t is divisible by5, so every masked row lies in5^nu V and hence in V_t. These two facts prove the equality, not merely soundness of a masked coefficient row.

Set H=D+4k nu. Acquire (1) at this enlarged energy degree and apply the explicit coefficient map for multiplication by eta_t^nu and projection back to the original declared columns. This yields exactly V_t. The output polynomial eta_t^nu has at most binom(4k nu+k,k) energy monomials, its coefficients have polynomial bit height in k,nu, and it is constructed within the charged Q_H slots. There is no circular conductor: nu is computed from T0+2D BEFORE masking, while T_H and rho price the enlarged acquisition. All5^k tuples, including zero and all false/unused branches, may be acquired within an additional5^k factor. No witness enumeration or p-state join is assumed.

## 6. Global conditional arithmetic and ordinary descent

Let I be an actual fractional ideal with I bar(I)=R and q0(x)=Tr(x bar(x))/n. The input-testable source S^times={x in I:x notin(2+i)I and x notin(2-i)I} contains EVERY original minimum and all its ties: either forbidden divisibility would allow division by2+i or2-i and reduce energy by5. An acquired semilocal chart b=c/bar(c), with c generating J=I intersect R at both primes above5, maps I_5 to B^2 and S^times locally to B^* times B^*. It preserves every profile q_l and retains all known factors chi_j(b); for normalized relative norms the known factor N(b)/beta is retained too. Direct residue-unit sampling has success (1-5^(-m))^2>1/2; all failed attempts and their polynomial representative heights are charged. No norm-prescribed chart or hidden minimum is used.

For a tuple t, define S_t={x in S^times:q_l(x) congruent t_l modulo5 for all l}. Every tuple is nonempty by the local construction and CRT in I, and S_t is dense in the whole source at every rational prime other than5. At5 it is dense in the stated paired-unit conditioned source. Rational profile denominators are5-units; the congruences and their lifts are taken after their exact cancellation in an actual I-basis. Hence (5) applies to the actual chart-normalized vector with all its known factors restored.

Suppose first that the COMPLETE whole-source R-value module W of the requested joint mixed vector is acquired. The degree-T coset proof also gives5^nu W subset W_t globally: at5 use the nonempty conditioned residue coset, and away5 use density. At the two primes over5 compute the JOINT local R-value modules by Sections1--5, including all character columns at the SAME source pair. Intersect their congruence preimages inside W; adjoining5^nu W gives the exact global R-module W_t by localization. Transition from the written W basis to the acquired local coefficient bases can require extra polynomial-height precision, which is charged. This patch only uses the known rational prime5.

For a fully priced whole-source input, let D=O(log n). Expand the ORIGINAL q-degree-D bank into at most P Q_D n^D raw nonnegative Galois characters, retain all written scalars, and close the vector under all output Galois conjugates. The pinned deterministic character theorem acquires its complete raw R-module at numerical physical degree T, then the known linear map gives W for the conjugate-expanded MIXED vector. Apply the compressed paired mask operation directly to this mixed vector; do not physically expand q-degree H. Conjugate closure costs at most a factor n in the character list and keeps the same rational profile readings.

For this joint vector Phi_hat, every actual row is fixed by the semilinear action (T_tau v)_(sigma,j)=tau(v_(tau^(-1)sigma,j)). The normalized-trace identity Tr(R)/n=Z gives

    span_Z Phi_hat(S_t)=W_t intersect Fix(T_tau:tau in Gal(K/Q))
                      =Pi(W_t), Pi=(1/n)sum_tau T_tau.       (6)

Indeed Pi(sum a_i Phi_hat(x_i))=sum(Tr(a_i)/n)Phi_hat(x_i), an integer combination. Ordinary HNF computes this image/intersection, and the retained Q-linear output map returns the COMPLETE ordinary value module and its scalar-integrality dual for the original bank. R-coefficient integrality is likewise obtained from the ring span. This step needs the joint conjugate-expanded W_t, not separate marginal place or character modules. No actual source witness for every module basis vector is promised.

## 7. Exact cost, inherited interfaces and remaining scope

Combining (3)--(5), a sufficient structural condition for strict exp(O(log^2 n)) poly(beta), with an absolute beta exponent, is

    log(K0+H+2) log(n(K0+H+2)) + k log(H+k+2)=O(log^2 n),
    log P=O(log^2 n),

with all numerical degree and output-size factors included. In particular polynomial K0,T0,D and k=O(log n) give polynomial nu and H and satisfy this local condition. Allowing K0 or H to be merely exp(O(log^2 n)) does NOT by itself satisfy (3): the two logarithms can produce log^4 n. For the complete GLOBAL ordinary corollary also require D=O(log n), so the unconditioned raw expansion is priced. Thus polynomial physical tag degree, logarithmically many energy readings, low ORIGINAL energy degree and a quasipolynomial written bank give a complete classical residue-conditioned ordinary bank. The local paired theorem separately permits larger H within its displayed cost; no all-prime compressed high-D theorem is inferred.

The finite-ring carry and arbitrary-representative-grid interfaces are inherited from [TEICHMULLER_DIGIT_VALUE_MODULES](TEICHMULLER_DIGIT_VALUE_MODULES.md), SHA256 45833776e45cfb79701511c220ae0683e33d0768b741a630b48fbdd18f864cbd, and the unequal-layer extension [ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION](ODD_NONHOLOMORPHIC_NORM_VALUE_SATURATION.md) in the same directory, SHA256 bd43c17c03943590639942508d2675c6953534f99f81114c45552e132e6c54ea. Both complete texts were reread for this composition. Their carry algorithm, not any generic tensor-rank oracle, is operative. Sections2--4 justify its finite-free divided-power coefficient extension explicitly.

The direct source/chart/paired-character predecessor is [the direct two-unit-source companion](TWO_UNIT_SOURCE_MIXED_CHARACTER_BANKS_AND_FIRST_SHELL_COVERAGE.md) (FULL-reviewed private precursor SHA256 823908c6cf128c1fd15866e35fa2cb07d10b816136cbfb925b9b351fa264f1f4), fully reviewed. The degree-only coset conductor is reproduced in (5); its reviewed predecessor is [LAG_PROFILE_PHASE_RANK_AND_UNIFORM_FERMAT_CONDUCTORS](LAG_PROFILE_PHASE_RANK_AND_UNIFORM_FERMAT_CONDUCTORS.md) in the audit directory, SHA256 feb2108b1687ee30042acff9d162f255806df4f0c8cb00b0f5ae809b83a3f434. Ordinary descent is [normalized-trace descent](NORMALIZED_TRACE_DESCENT_FOR_ORDINARY_CHARACTER_VALUES.md) (FULL-reviewed private precursor SHA256 6e3c7c75799cecdd21a630c40819793e23ee94ef40e240ca31b4b5834c36cae2), reproduced in (6).

The operative global numerical-degree acquisition is external [DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) at immutable commit b38bf819e05c667348b3c0bf98699c979a5eb679, SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b; the exact prior was fully read and independently pinned. Its residue-character partitions, principal-unit closure and global character theorem are credited rather than claimed new. The present composition acquires mixed arithmetic on an input-derived source covering the entire first shell, and on every profile-residue branch. It proves no occupied exact-grade selection, small or passing relation, geometric contraction, cap sampler or unrestricted exact-SVP algorithm.

Author FULL saved-copy readback is recorded after reading every line of the complete text. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. No mathematical execution.
