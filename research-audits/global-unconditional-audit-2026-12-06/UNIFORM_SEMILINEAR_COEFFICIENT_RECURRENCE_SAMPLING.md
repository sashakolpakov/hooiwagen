# Uniform semilinear coefficient sampling at the fixed5 place

Analytical companion, 9 December 2026. This note tests the actual fixed-rank semilinear coefficient law using twisted conjugation, separately from full-E-linear operator sampling. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Actual source, fixed place and a priced sampler

Let K=Q(zeta_(2n)) have dyadic degree n>=8, R=O_K, sigma(zeta)=zeta^5, E=Q(i), and f=n/2. Give a projective R-lattice L of fixed rank r with its written positive invariant rational Gram q. Put D=nr=2rf, m=rf, and P=(2+i)R. The extension K/E is inert at this Gaussian prime: kappa=R/P=F_(5^f), and sigma acts on kappa as the generator z->z^5. A local basis of L_P identifies L/PL with kappa^r.

Consider integral invertible sigma-semilinear maps A:L->L. In the chosen local basis their reductions have form

    A_C(x)=C sigma(x),             C in GL_r(kappa).          (1)

The sampling hypothesis is that, conditional on the original input and complete preceding history, C is uniform in GL_r(kappa), or more generally has pointwise density at most rho>=1 relative to that uniform law. This is a distribution on semilinear COEFFICIENT matrices, not on all F5-linear maps of dimension m.

A literal uniform sampler can be acquired from the original input. Form the full integral module Hom_R(sigma L,L) by writing K-linear matrices and imposing integral images on the original ordinary source basis; rational linear equations and integer normal forms compute its ordinary basis with polynomial written height. Projectivity gives the base-change isomorphism

    Hom_R(sigma L,L)/P Hom_R(sigma L,L)
       = Hom_kappa((sigma L)/P(sigma L), L/PL).

Choose the local source frame as sigma of the target frame. Thus the displayed reduction is onto M_r(kappa). Sample a uniform C by finite-field rejection of singular matrices, solve the resulting F5-linear reduction system in the written Hom generators, and lift its coefficients to integers 0,...,4. The output is globally integral; its nonzero residual determinant ensures full field rank. Local frames, quotient actions and these normal forms have polynomial bit cost in n,r and the original written input. Sampling uses O(r^2 f) random base5 digits with constant expected rejection overhead. Every rejected draw is charged. No shortest word is supplied.

Input-dependent local frame changes preserve the uniform law: they send C to B^(-1) C sigma(B), with B invertible. Under the density hypothesis the same bound rho is preserved. A short-Hom sampler or a selected subgrid need not have this law or bounded density; no assertion about its distribution is made.

## 2. Uniform bound on low-order vectors for EVERY coefficient matrix

Fix C in GL_r(kappa), and regard A_C as an F5-linear operator on the m-dimensional space V=kappa^r. After extending scalars to an algebraic closure of F5, the f embeddings of kappa give f blocks of dimension r, and A_C moves them cyclically by invertible matrices. For any eigenvalue lambda, an eigenvector is determined by its component in one block: when lambda is nonzero the successive block equations determine the remaining components; when lambda is zero invertibility leaves no eigenvector. Hence every geometric eigenspace has dimension at most r.

For a monic h in F5[T] of degree j, factor it into j linear factors over the algebraic closure, including repetitions. For square matrices U,V, dim ker(UV)<=dim ker U+dim ker V. Iterating this inequality and using invariance of nullity under scalar extension gives

    dim_F5 ker h(A_C)<=rj,          |ker h(A_C)|<=5^(rj).    (2)

There are exactly 5^j monic degree-j polynomials over F5. A nonzero vector has cyclic degree at most k exactly when some such polynomial of degree 1<=j<=k annihilates it. Therefore, for EVERY C, the number b(C) of those nonzero vectors satisfies

    b(C)<=sum_(j=1)^k 5^j(5^(rj)-1)
         <=2*5^((r+1)k).                                   (3)

No characteristic polynomial is assumed squarefree. Formula (2) uses the invertible cyclic semilinear blocks, not an unproved generic-spectrum property.

## 3. From the per-operator count to a first-shell hit probability

For every B in GL_r(kappa), ordinary conjugation of operators satisfies

    B^(-1) A_C B=A_(B^(-1) C sigma(B)).                     (4)

The map on C is a permutation of GL_r(kappa), so the uniform law is invariant under this operation. The same group is transitive on V minus zero. Also B is F5-linear, hence preserves the degree of a polynomial recurrence when the operator and vector are conjugated together. The probability that a fixed nonzero x has cyclic degree at most k is therefore CONSTANT over all such x. Averaging this probability over V minus zero and using (3) gives

    Pr_C[degree(x,A_C)<=k]
        <=2*5^((r+1)k)/(5^m-1).                            (5)

This step does not regard x as a randomly distributed lattice minimum. It uses symmetry of the operator law for each fixed residue vector. A law dominated pointwise by rho times uniform multiplies (5) by rho.

Every original minimum has nonzero residue modulo P: if x=(2+i)y with y in L, then q(x)=5q(y), which contradicts minimality. The source first shell has at most 2(2^D-1) elements. No minimum lies in 2L. If two same-parity minima x,y are not antipodal or equal, their nonzero half-sum and half-difference both belong to L and their squared energies sum to mu; this contradicts the lower bound mu for each. Thus each nonzero parity class contains at most one antipodal pair.

Since D=2m, a union bound over ALL original minima yields

    Pr[some original minimum has degree<=k recurrence at P]
       <=min(1,4*rho*5^((r+1)k)*(4^m-1)/(5^m-1))
       <=min(1,4*rho*5^((r+1)k)*(4/5)^m).                  (6)

The last inequality uses (4^m-1)/(5^m-1)<=(4/5)^m. Any monic recurrence over the sigma-fixed ring modulo P^a, at ANY a>=1, reduces to a recurrence over F5 of the same degree. Thus (6) also bounds the event of a hit at any positive depth at this SAME place, simultaneously. There is no extra union factor for the depth.

For R_trials adaptive trials satisfying the conditional density hypothesis, multiply the uncapped right side of (6) by R_trials. Conditioning on the history makes the original first shell fixed and leaves the proved per-trial bound applicable. For fixed r, k=O(log n), and rho,R_trials=exp(polylog n), the result is exp(-Omega(n)). The statement excludes this sampling law as an inverse-quasipolynomial first-word hitting rule at fixed P; it does not constrain distributions outside the stated domination condition.

## 4. Powering preserves the relevant symmetry, not coefficient uniformity

Let a positive integer ell divide f, and put U_C=A_C^ell. This is sigma^ell-semilinear of rank r, hence F_(5^ell)-linear. The pushforward law of U_C from UNIFORM C is generally not a uniform coefficient-matrix law. Nevertheless (4) implies U_(B^(-1) C sigma(B))=B^(-1) U_C B. Its law is invariant under the transitive GL_r(kappa) action on nonzero vectors.

Over an algebraic closure of F_(5^ell), the f/ell cyclic blocks give the same geometric eigenspace bound r. Counting monic polynomials now over F_(5^ell), the number of vectors of cyclic degree at most j is at most 2*5^(ell(r+1)j) for each U_C. The transitivity and parity arguments above therefore give

    Pr[some original minimum has order<=j for A^ell
       over the sigma^ell-fixed ring at some P^a, a>=1]
       <=min(1,4*rho*5^(ell(r+1)j)*(4/5)^(rf)).            (7)

Here rho bounds the ORIGINAL C law. Density domination passes to every event under the power map; no assertion that the powered coefficients have bounded density relative to uniform is used. Conditional adaptive trials have the same multiplicative trial bound. For ell=O(log n) and fixed j,r, quasipolynomial bias and trial counts still leave an exponentially small probability. Forming a written integral power A^ell increases its entry bit height by at most a polynomial factor in ell and the original input height. The result applies to the powers used in the dyadic recurrence-collapse operation, but does not contradict that operation's conditional completion theorem.

## 5. Prior credit and exact exclusions

The finite-field kernel bound in Section 2 is the same cyclic-block or semilinear-kernel argument used in [SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/SMALL_ADDITIVE_RESIDUE_FAMILIES_IN_ANY_MARKED_LATTICE.md) and the pinned [DISCOVERING_UNKNOWN_EIGENVALUE_PRIMES_FROM_SHORT_READINGS.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DISCOVERING_UNKNOWN_EIGENVALUE_PRIMES_FROM_SHORT_READINGS.md). It is reproduced here, so neither published external proof is an operative proof dependency of this sampler bound. Projective-Hom reduction is also the local lifting mechanism used in [SHORT_INTEGRAL_SEMILINEAR_MAPS_FROM_THE_CANONICAL_FLAG.md](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/SHORT_INTEGRAL_SEMILINEAR_MAPS_FROM_THE_CANONICAL_FLAG.md). This note does not infer that that manuscript's short-map bank has the uniform law. The exact parity-shell argument and the earlier [full-E-linear fixed-place sampler comparison](UNIFORM_FIXED_PLACE_RECURRENCE_SAMPLING_SCOPE.md) are reproduced rather than assumed.

The bound is only for HOMOGENEOUS recurrence hits at the named fixed5 place under the stated coefficient distribution, or its explicitly described power pushforward. It does not cover selected affine offsets; b=A v-cv can deliberately make a known word v satisfy an affine equation. It does not cover sharply input-geometric coefficient laws without the density bound, a deterministic short-Hom bank, capped value acquisition, or a different compressed search. Other-prime and aggregate-prime recurrence content remain outside the statement. No assumption about equidistributed phases, uniform minimum residues or a general tensor lower bound is made.

Full analytical coverage through (7), Sections 1–5. All four FULL private saved-copy analytical reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.
