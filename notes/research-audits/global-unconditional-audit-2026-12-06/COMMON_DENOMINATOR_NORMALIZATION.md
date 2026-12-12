# Common-denominator normalization from rational circuits

Analytical companion, 9 December 2026. Root proposed the evaluation/LCM repair; the proof auditor records it here. The closed normalization lemma is separate from the fast-elimination application discussed below. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Input and precise height promise

Let F in Q[X_1,...,X_N] have total degree at most Delta, where Delta>=1. A written rational arithmetic CIRCUIT of length S evaluates F wherever its divisions are defined. Its gates use +,-,*,/; every divisor is a nonzero rational function. All constants and the circuit have written size beta. We allow F=0. The circuit itself has no branch depending on the evaluation point; zero tests used to evaluate its divisions are allowed.

Let C be the least positive integer for which P=CF has integer coefficients. Suppose an explicit integer H>=2 satisfies

    1 <= C < 2^H,       max_alpha |coefficient_alpha(P)| < 2^H.       (1)

For F=0 set C=1. This bounds the primitive COMMON numerator/denominator pair. Bounding only the individual reduced fractions does not replace (1): their least common denominator can have much larger height.

There is a randomized algorithm returning exact C with probability at least 1-epsilon, in time polynomial in S,N,Delta,H,beta,log(1/epsilon), with an absolute exponent. It does not expand F, factor C, or scan Delta^N points. All failures obey the same budgets. This is bounded-error computation, not a verification that an arbitrary returned integer is correct.

## 2. Rational-output modular simulation

Use the reviewed [small integer-output simulation lemma](MODULAR_SIMULATION_FOR_SMALL_INTEGER_OUTPUTS.md), reviewed private-source SHA256 `984ee5d6a30115b662fe37baa6097bd7214fa54616b0ea6e88b6646e54a039da`. Its rational-operation and independent-tape hypotheses remain operative. For outputs a_j/b_j in lowest terms with |a_j|,b_j<2^K, choose the independent simulation prime p>2^(2K+2), and also satisfy that lemma's bad-prime avoidance bound. Two such fractions agreeing modulo p have difference numerator of absolute value below 2^(2K+1), hence are equal. Euclidean rational reconstruction finds the fraction in polynomial time in log p; reject if its bounds or residue check fail. This prices bounded rational outputs without reconstructing enormous intermediates. Gcd/reconstruction operations are only on controlled-size modular outputs, not unpriced oracles inside the simulated branch.

Over a supplied degree-e number field Q[alpha], expand multiplication in its written power basis and inversion by rational matrix elimination. This uses poly(S,e) rational operations. Away from the actual pivot-determinant bad primes, simulation remains valid even when the defining polynomial reduces reducibly; no factorization of that reduction is needed.

## 3. Capturing every denominator prime power

Put Q_0=ceil(4Delta). For every p|C, some coefficient of P is a p-unit, since otherwise C/p clears F. Thus P mod p is nonzero. At any integral point of a monic power-basis order, all rational coordinate denominators of F(value) divide C. If P(value) is nonzero in its residue field, some coordinate denominator contains the full p^v_p(C).

First sample ordinary integer tuples uniformly from {0,...,M-1}^N, where M is a large power of two with M>=16Delta. For every unknown prime p>=Q_0, the largest atom of one reduced coordinate is at most 1/p+1/M. The variable-by-variable polynomial-root bound gives

    Pr[P(value)=0 mod p] <= Delta(1/p+1/M) <= 5/16.       (2)

There are fewer than H distinct prime divisors of C. These evaluations can capture all their large-prime parts simultaneously without knowing their factors.

For each small prime p<Q_0, take the least e>=1 with p^e>=4Delta. A monic irreducible g_p over F_p can be found by enumerating its p^e<4pDelta=O(Delta^2) candidates and the elementary Frobenius/gcd irreducibility test. Lift its coefficients to {0,...,p-1}; the resulting Q-polynomial is irreducible, and Z[alpha] has residue field F_(p^e) and p-unit discriminant.

Choose each residue coordinate uniformly in that field, represented in 1,alpha,...,alpha^(e-1). Nonvanishing of P has probability at least 3/4. Independently add p times a random ordinary integer from {0,...,M-1} to each coordinate. This preserves the residue. Conditional on the residue tuple, the shifts form a Cartesian set of M distinct characteristic-zero elements in each variable.

A length-S circuit has unreduced numerator/denominator degrees at most 2^(S+1); the sum of degrees of all nonzero divisor/denominator numerators is at most (S+1)2^(S+2). Taking log M=O(S+log(Delta+1)+log((H+Delta+1)/epsilon)), with a sufficiently large absolute constant, makes circuit singularity probability at most 1/16 per attempt. This applies both to the ordinary samples and to each fixed small-prime residue tuple with its shifts. Hence each prime's full denominator power is captured with probability at least 1/2 per attempt, allowing singular attempts to be rejected.

Use T=O(log((H+Delta+1)/epsilon)) independent attempts of each type. Union-bounding over fewer than H large prime divisors and O(Delta) small primes gives probability at least 1-epsilon/2 that every prime-power factor is captured. All correct evaluation denominators divide C; their LCM is therefore exactly C on this event. Independent arithmetic-simulation errors get the remaining error budget.

## 4. Output heights and total price

There are O(Delta T) evaluations, each over a field of degree e=O(log(Delta+1)); the monic defining coefficients are bounded by p=O(Delta). Evaluated coordinates have bits O(log M+log(p+1)). Power-basis reduction bounds every coordinate of P(value) by

    K = O(H + N log(Delta+1)
            + Delta[log M + e log(2e(p+1))]) bits.       (3)

There are at most (Delta+1)^N monomials, and each product of at most Delta point coordinates has coefficient norm bounded by the repeated monic reduction estimate. Dividing these integer coordinates by C and reducing fractions preserves (3), after a constant enlargement. For ordinary evaluations take e=1 and omit the field-reduction term. Notice that the NUMERICAL grid M is large but only log M enters this bound.

Apply Section 2 with error epsilon divided by a constant times the total number of attempted evaluations and output coordinates. All reconstructed numbers have polynomially bounded bits K. Their gcds and LCMs have polynomial cost; reject if the LCM reaches 2^H. Even incorrect simulations have bounded work. The union bound proves Section 1 with a fixed original-input-height exponent. This recovers the least common denominator of the actual rational polynomial, regardless of scalar content in the circuit representation.

Primitive-content corollary. Suppose instead that a nonzero rational polynomial F is an unknown nonzero scalar multiple of a primitive integer polynomial P of degree at most Delta and coefficient bits at most H. No bound is imposed on that scalar. Choose an integer point u from a sufficiently large grid so F(u) is defined and nonzero; the preceding degree bounds give success with constant probability using coordinate bits O(S+log(Delta+1)+log(1/error)). Form the rational circuit G(X)=F(X)/F(u)=P(X)/P(u), preserving its circuit representation rather than explicitly evaluating the possibly huge F(u). Since the coefficients of P have gcd one, G's least positive common denominator is exactly |P(u)|. Its primitive common-pair height is O(H+Delta log(2+||u||_infinity)+N log(Delta+1)). The lemma therefore computes C and the compact circuit C G=+/-P, up to harmless sign, with the same polynomial price. Reject zero/singular samples under the stated budgets. Thus primitive scalar content can also be removed without an integer gcd on enormous coefficient values or dense coefficient expansion. This corollary concerns one supplied rational polynomial circuit; applying it inside an iterative geometric solver still requires identifying and pricing every relevant circuit and primitive-height bound.

## 5. Conditional fast-elimination interface

The intended primary is [Haegele--Morais--Pardo--Sombra, On the Intrinsic Complexity of the Arithmetic Nullstellensatz](https://www.maia.ub.es/~sombra/publications/intrinseco/arn.pdf), Sections 3.4--3.6, 5--7, Theorem 2 and Proposition 54. Its normalized elimination polynomial is C_U times the monic rational characteristic polynomial, with C_U the least positive integer clearing all coefficients. Proposition 54 allows a geometric presentation with noncanonical scalar alpha_i. Raw Berkowitz gives the monic RATIONAL polynomial, not automatically this normalized integer polynomial. Sections 1--4 close exactly that normalization step once its rational circuit and the primitive degree/height bounds are supplied.

Here is a conditional composition with no hidden normalization oracle. Suppose arbitrary inconsistent systems of s integer polynomials of degree d in N variables have: (i) bounded integer generic combinations giving the radical regular intermediates of the primary's Section 5; (ii) rational-operation construction of their monic elimination circuits in S=(s d N)^O(N) operations, with only arithmetic/zero/PIT operations covered by Section 2; and (iii) bounds Delta=(s d N)^O(N) and H=(s d N)^O(N) poly(beta) of the precise common-pair form (1), with fixed exponent of the ORIGINAL written height beta. The explicit original input admits shallow evaluation circuits, whose full written size is charged.

Normalize each elimination circuit by this lemma. Lemma 40 of the primary converts it into the height-controlled geometric presentation by arithmetic of polynomial size; Theorem 2 then constructs a nonzero INTEGER c with an identity c=sum g_i f_i over integer polynomials, and height (s d N)^O(N) poly(beta). This is the designated small integer output for the modular-simulation lemma. Small generic choices, normalization and simulation are amplified across the explicitly bounded adaptive search. On a successful branch every characteristic in which the original system has a solution divides c. The integer c can be factored within its bit budget using the separately available quantum factoring interface; the polynomial certificate need not be expanded.

One also needs algebraic-closure feasibility at EVERY finite characteristic, not just generic characteristic or prime-field solutions. The separate primary is [Giusti--Heintz--Sabia, On the efficiency of effective Nullstellensaetze](https://doi.org/10.1007/BF01200407), Sections 1.2 and 2--3. Its perfect-field arithmetic interface is implemented over sufficiently large finite extensions, containing the randomized constants and closed under inverse Frobenius. Extension degree, prime bit size, field construction/factoring and all adaptive error allowances are charged. This finite-field arithmetic interface is not by itself a characteristic-zero bit theorem.

If both complete interfaces have cost (s d N)^O(N) poly(beta), the prefix reader's Macaulay d^O(N^2) bottleneck becomes singly exponential in dimension. For model degrees d=D^O(1) and N=k+O(1), k=O(log D) then costs 2^O(log^2 D) poly(beta), with fixed original-beta exponent and the SAME conditional coverage and cheaper-original-word contract. This is an interface implication, not an unconditional upgrade asserted by the normalization lemma alone. At the standalone normalization stage, the detailed rational-operation construction in (ii), including its geometric-solving subroutines, remained to be independently pinned. The separate [singly exponential elimination companion](SINGLY_EXPONENTIAL_BIT_ELIMINATION_AND_LOGARITHMIC_MODEL_READERS.md) supplies that construction and its full cost proof; it uses only Sections 1–4 here. Neither normalized-height existence nor a finite-field arithmetic bound substitutes for that construction. Existing reviewed old-range manuscripts remain unchanged.

## 6. Review status

Full analytical coverage through (3), Sections 1--6. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. Sections 1--4 give the standalone normalization lemma. Section 5 states the separate application requirements and does not acquire a model covering every input.
