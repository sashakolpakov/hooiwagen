# Exact large-shell modules for every ordinary unimodular lattice

Analytical scope corollary, 10 December 2026. This composes primary Theorem 1.4(a), the published primitive-prefix basis conversion, and the published higher-degree and local-to-global shell-module theorems. It removes the marked-input qualification from their polynomial short-basis preprocessing. No new short-vector primitive or first-shell algorithm is asserted.

## 1. A true polynomial-length basis without a mark

Let G be a written positive integral unimodular Gram matrix of ordinary dimension D. Let beta bound the original input length. No number field, module structure or isometry is supplied or needed. Primary Theorem 1.4(a) computes D independent vectors v_i in L# of lengths at most 12D by a Las Vegas quantum algorithm, with expected cost and qubit bound

    T(D,beta)=D^(4 log_2 D+4 log_2 log_2(4D)) beta^C.             (1)

Since L=L#, these are ACTUAL primal words. If represented by their integral dual labels ell_i=G v_i, convert by G^-1, which is integral. The bound |(ell_i)_a|<=12D sqrt(G_aa) gives polynomial original bit height; adjugate bounds for G^-1 give the same for the primal coordinates. The output is not assumed to generate all of L.

Here is the inherited conversion from this independent list to an actual basis. Put L_j=L intersect span_Q(v_1,...,v_j), with L_0=0. These are saturated prefix lattices, acquired by integer kernels/HNF. The coefficient of v_j identifies L_j/L_(j-1) with a discrete subgroup of Q containing 1, hence with (1/e_j)Z for a positive integer e_j. Acquire a lift y_j of its positive generator. Subtract integer multiples of v_1,...,v_(j-1) to put each of its earlier coefficients in [-1/2,1/2]. This preserves its generator class and gives

    ||y_j|| <= 12D/e_j + 6D(j-1) <= 6D(j+1).

The y_j form a true basis of L by induction on the saturated prefixes. Thus their original-coordinate matrix U lies in GL_D(Z), and one may take

    B0=6D(D+1)<=12D^2,    G'=U^t G U,    |G'_ab|<=144D^4.       (2)

No index of the independent-vector sublattice is enumerated. All operations after the primary call are rational linear systems, primitive integer kernels and HNF of polynomial original bit size. In particular U and U^-1 have polynomial original bit length with an absolute exponent. The complete new Gram has O(D^2 log(2+D)) bits, even when the submitted Gram has large entries. This is one quantum preprocessing stage; it is not a coherent change-of-basis operation on a superposition of unknown input lattices.

## 2. Uniform acquired threshold and complete shell modules

Let d>=1 be a numerical integer and D>=max(16,2d+12). Retain the full ordinary monomial convention of the higher-degree theorem, with feature width K=binomial(D+d,d). Write

    N_j=j! product_(l=1)^j product_(a=0)^(2(j-l))(D-l+1+2a),
    m_d=product_(j=1)^d [4^j (j^2)! N_j],
    log m_d=O(d^3 log(D+d)).

Apply the published theorem to the ACTUAL basis (2). Its deterministic threshold preprocessing acquires a number G_d, independent of the requested grade, with

    G_d <= (24D^3 d)^O(d^2) m_d^O(1).                            (3)

For every even integer g>=G_d it acquires the exact integer module

    V'_(g,d)=span_Z{Phi_d(z):z in Z^D, z^t G' z=g}.              (4)

The threshold is numerical in D,d and has no dependence on the magnitude of the original coefficients. Its actual value may depend on the acquired short Gram and the measured construction. It is computed using the finite frame/local searches and all-terminal-state residue data of the existing theorem, not supplied as an unknown absolute threshold or an actual-point oracle.

For precision about output and randomness, the local-to-global corollary computes (4) by its exact moment-kernel/residue-preimage intersection. After U has been acquired, this threshold and MODULE-ONLY computation are deterministic. They require no grade-g physical word construction. If actual grade-g word generators are requested, the separate lifting and cube routines supply them with their inherited expected-time final four-square cost. Both types of output have the bound

    A(D,d) poly(beta,log(2+g)),
    A(D,d)=(24D^3 d)^O(d^2) m_d^O(1) K^O(1),                   (5)

deterministically for module-only work after preprocessing, and in expectation for physical witnesses. The full algorithm from the submitted Gram has expected cost T(D,beta)+A(D,d) poly(beta,log(2+g)). The exponent on original beta is absolute throughout. Las Vegas preprocessing is not silently converted into deterministic preprocessing, and its cost is paid once and reused for subsequent grades.

For d=O(log D), (3) and (5) are at most exp(O(log^4 D)) times the indicated fixed polynomial in original bits and log-grade. For any fixed d the post-basis numerical bounds are polynomial in D. Other polylogarithmic d retain general quasipolynomial costs through the displayed formulas and the dimension condition. No numerical modulus, degree or feature width is charged only by its bit length.

## 3. Original coordinates and deterministic grade arithmetic

The output need not remain in the newly acquired coordinates. Write x=Uz. There is an exact integer feature matrix T_U with

    Phi_d(Uz)=T_U Phi_d(z),
    T_U T_(U^-1)=Id,          V_(g,d)=T_U V'_(g,d).              (6)

The feature coordinates are ordinary monomials. Expansion of linear substitutions gives integer coefficients, and the integer inverse substitution proves T_U in GL_K(Z), with no divided-power convention or saturation. Its K^2 entries and their computation are charged; their bit lengths are O(d(log(2+D)+bits(U))) plus the elementary multinomial bound, hence polynomial in K,D,d and the original bits. The same applies to T_(U^-1). Consequently original-coordinate module HNF, rational identities, and written rational output/coefficient-dual maps preserve the fixed original-height exponent. Physical witnesses are returned as the actual words x=Uz and verified in G.

For a fixed classically acquired U and preprocessing data, the deterministic module-only algorithm can also be compiled reversibly on a bounded grade register exactly as in the local-to-global corollary. The grade-bit bound, full table sizes, canonical output padding, integer arithmetic and inverse computation are paid. Invalid or too-small grades carry a specified flag. This is a function evaluation of exact module data; no shell counts, uniform shell state, theta ratio or useful vanishing equation is supplied by it.

## 4. Prior credit and exact scope

The primary statement is [Theorem 1.4(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), reviewed in the extracted text at SHA256 `bf9ab4e627ab14acbbdc19a1b67fed12251549a4df33df71af1dbc09a6f23729`. Its ordinary integral-lattice hypotheses, Las Vegas bound and complexity convention at lines 704-801 were freshly read for the immediately preceding endpoint audit and retained here. No mark or bound on a number-field module rank occurs in that theorem.

The prefix conversion is already explicit in the short-basis paragraph of the public [actual-word constructor](https://github.com/sashakolpakov/hooiwagen/blob/967cbfe34469cdaf27f0fe2b568d2f45d8c36937/research-audits/dyadic-single-row/CONSTRUCTING_AN_ACTUAL_WORD_AT_LARGE_GRADES_IN_EVERY_GAUSSIAN_ADDRESS.md), reviewed at SHA256 `353bea28e88ebfd8d687ce6708ae8d8539633d6b8e9439d836175d29f6c941aa`; that paragraph was freshly read here. Its previously used supplier was marked. Replacing that supplier by primary 1.4(a) on a unimodular lattice is the scope observation in this note.

The direct published theorems were freshly read in full: [higher-degree shell modules](HIGHER_DEGREE_HARMONIC_CUBES_AND_EXACT_LARGE_EVEN_SHELL_VALUE_MODULES.md), publication SHA256 `fb0c37049e5db05b821098f53ebec251d0f9b9f4203dba10730c7d26ca23e185`; and [deterministic local-to-global arithmetic](LOCAL_GLOBAL_LARGE_SHELL_VALUE_MODULES_AND_DETERMINISTIC_GRADE_ARITHMETIC.md), publication SHA256 `f2fcbbed4599e0c5605f029870b3a31594b69cb07f523ccb0c22123857831402`. Their full mathematical statements already concern ordinary unimodular lattices with a given short basis; only the preprocessing examples had been restricted to marked inputs. Their completion, finite-residue, fixed-dimensional isotropy and four-square contracts retain their existing full-review scope and are not new primitives here.

Thus the large-even-shell conclusion and its quasipolynomial bound now have an explicit all-input ordinary-unimodular preprocessing composition, under the stated degree/dimension condition. It remains a sufficiently-large-grade value-module result. It neither forces the threshold below the first minimum nor yields unrestricted exact SVP, arbitrary affine-shell modules, or normalized physical-state preparation.

Reviewed private precursor: SHA256 `004398c569927bf127bb65ba0f44c1f48ef8e98190342bcc8f87f251a9364192`. This repository copy changes only publication metadata and citations. The linked published predecessors retain their recorded proof and dependency scope.
