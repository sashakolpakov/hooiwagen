# Dyadic orbit representatives and the standard-sphere joint-label test

Analytical corollary, 10 December 2026. Root proposed comparing the newly acquired dyadic orbit slice with the frozen dense-character theorem; Socratic peer independently reads the complete external source and supplies the proof below.

## 1. Exact source and inherited comparison

Use the notation and hypotheses of [DENSE_CHARACTER_BANKS_AND_CLASS_INDEPENDENT_SPHERICAL_CONTENT](DENSE_CHARACTER_BANKS_AND_CLASS_INDEPENDENT_SPHERICAL_CONTENT.md), reviewed private precursor SHA256 da240c40216ed1059cff7b52062dd0a5c6afaa9738a6c37a739a49205d329483. Thus I is canonical unitary, n>=8 is dyadic, q=Tr(x bar(x))/n, U contains constants and the complete raw W=x^3 tau_(−3)(x), and U is stable under the norm-one multipliers used at odd primes. The reference remains the FULL real sphere q=B with its standard moment form. Fix an ODD integer 1<=B<=n.

The external [ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT](https://github.com/sashakolpakov/hooiwagen/blob/facde817915f4687ee230c9fe7b70f0aa83e33b8/research-audits/dyadic-single-row/ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md) supplies, on each valuation/pivot stratum, a computable affine ordinary coset selecting exactly one member of every2n-element root orbit. Here use only the unary unit stratum v_pi=0. Fix ANY one of its input-acquired local unit charts and ANY prescribed selector tuple. Let C_I be that affine unit slice. Its definition is a finite dyadic condition, including the actual chosen chart, not a real angular fundamental domain. Intersect the source from the dense theorem with C_I, and acquire its COMPLETE ordinary coefficient lattice and ACTUAL image at q=B if applying a decoder.

Canonical unitarity implies I tensor Z_2=R tensor Z_2: the unique dyadic prime is fixed by conjugation, so its ideal valuation must be zero. Consequently the chosen chart for I_2 is also a chart for R_2. Define C_R using precisely the SAME local chart and prescribed bits. In the local-isometry comparison choose b_2=1. At every odd prime choose the norm-one chart b_p as before; the finite dyadic restriction is invisible there by CRT. Thus these charts carry the complete local source closures, ordinary integer-valued lattices, actual exact-grade images and standard-sphere Schur forms exactly. Both source sets are nonempty by CRT and the free witnesses below. The exact bilinear content equality c_I=c_R and identical intrinsic centered radius R0 therefore still hold. This is a new checked hypothesis of the frozen comparison, not a claim that it holds for every word-dependent affine cut.

## 2. Exact surviving count at odd grade

Let T_B be the free ternary grade-B words. Its cardinality is2^B binom(n,B). Since zeta=1 modulo pi and every nonzero ternary coefficient is1 modulo2, q(x)=B odd implies x=1 modulo pi. Thus EVERY member of T_B is in the unit stratum. Multiplication by a root of unity acts by a signed negacyclic permutation of the power-basis coefficients, so preserves T_B. Every nonzero root orbit has exactly2n members. The external selector therefore puts exactly

    |T_B intersect C_R|=2^B binom(n,B)/(2n)                         (1)

of them in the chosen slice, independently of the chosen chart or selector tuple. Each is still a unit at both5 places by the coefficient-pair proof in the dense theorem, and every energy congruence with label B is retained.

For this particular W, ALL roots of unity lie in its kernel because tau_(−3)(zeta)=zeta^(−3). Conversely the valuation/archimedean argument in the dense theorem proves that its kernel on K^* contains only roots of unity. Thus W is injective on the selected representatives. There is NO second factor2n loss in (1). Complete ordinary labels distinguish these W values. The integral radius-one list bound now gives exactly the same necessary condition as before:

    R0<=c_I  implies  2^B binom(n,B)/(2n)<=binom(d+5,4).              (2)

For polynomial ordinary rank d, this prevents the COMPLETE joint-label standard-sphere gate from passing at any unbounded sequence of odd grades. It does not invalidate the orbit selector: its acquired affine coset contains exactly one word from each minimum orbit on the covered stratum, with no sampling bias; acquiring that coset does not itself recover those words. Nor does it exclude one useful zero equation, a selected smaller coefficient space, a smaller real reference, an input-dependent noninvariant metric or a different coherent processor. Even grades and nonunit valuation strata require their own witness count and are not included here.

## 3. Source/version and cost boundary

The complete external source read is [ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT](https://github.com/sashakolpakov/hooiwagen/blob/facde817915f4687ee230c9fe7b70f0aa83e33b8/research-audits/dyadic-single-row/ONE_AFFINE_REPRESENTATIVE_PER_ROOT_ORBIT.md) at immutable commit facde817915f4687ee230c9fe7b70f0aa83e33b8, SHA256 8ead4dd29756eeffa21f233423bb1559a37b3b89e352af6bacd40f603c565c4d. Its dyadic digit proof, affine-coset construction and polynomial-bit HNF chart acquisition were read analytically; no reported finite experiment was used as evidence. It proves one representative per orbit on each primitive valuation/pivot stratum, not that the remaining optimization in a selected coset is solved.

The condition (2) is mathematical once the COMPLETE sliced coefficient image is specified. This corollary does not assert a new quasipolynomial acquisition algorithm for that sliced high-degree bank: the paired5 theorem alone does not acquire arbitrary additional dyadic word conditions. Neither the classical acquisition of the slice nor its exact root-orbit count silently supplies that additional arithmetic. The conclusion therefore covers any paid exact acquisition of this bank, and identifies its standard-sphere full-label limitation without overstating its computational prerequisites.
