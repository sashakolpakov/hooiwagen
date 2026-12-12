# Ordinary unramified unit-character modules with binary exponents

Analytical repository note, 9 December 2026. Root proposed principal-unit closure with a binary-exponent conductor; the proof auditor checked the ordinary trace/Frobenius descent and gives the deterministic construction below. Socratic peer independently checked the Teichmuller saturation and optional sampling argument. This is an exact LOCAL arithmetic operation, not a source-cap or minimum-cover theorem. No mathematical program, experiment or publication edit is used. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS.

## 1. Input and exact output

Let p be an odd prime, L/Q_p an acquired unramified extension of degree m, O its valuation ring, and sigma its p-Frobenius. Supply an integral Z_p-basis e_1,...,e_m, field operations and sigma to arbitrary finite precision, with bit cost polynomial in m, the requested precision, log p and the original written field data beta. A monic integral polynomial irreducible modulo p with its power basis is one such presentation. This operation does not acquire the field by factoring an unrelated integer. Put q=p^m.

Give P written integer exponent vectors E_j=(E_(j,0),...,E_(j,m-1)); signed entries are allowed. The source is O^*, so all characters

    v(u)_j=chi_(E_j)(u)=product_(i=0)^(m-1) sigma^i(u)^(E_(j,i))
    belong to O^*.  M=span_(Z_p){v(u):u in O^*} subset O^P.       (1)

Repeated columns can be removed and restored by an explicit diagonal embedding. The empty bank is direct. Write Emax=max_(j,i)|E_(j,i)| and charge log(2+Emax), not its numerical value. The theorem acquires M, its actual saturated rational span C, and the ordinary Z_p-linear integrality dual on that span in deterministic bit time polynomial in m,P,log(2+Emax),log p,beta. A further requested output precision T is charged numerically and polynomially. In a general p-adic presentation, an exact output means explicit Frobenius equations for C and a finite congruence submodule whose inverse image in C is M; it does not mean writing infinitely many p-adic digits.

The output is the ORDINARY Z_p-span of simultaneous O-valued columns. It is not obtained by silently replacing it with the larger O-span. No primitive generator of F_q^*, factorization of q-1, discrete logarithm, or numerical-degree expansion is used. Actual input units realizing every returned basis row are not part of the deterministic output contract.

## 2. Frobenius graph lattices and exact saturation

Define rotation R of exponent vectors by chi_(R E)(u)=sigma(chi_E(u)). Expand the bank to the set S of DISTINCT vectors R^a E_j, 0<=a<m, and put r=|S|<=mP. For each rotation orbit choose one original representative E_j. If its orbit has length t, then chi_E takes values in the degree-t unramified subfield L_t=Fix(sigma^t). Every original column in this orbit equals sigma^a of the representative column, with a known a. Define C to be the product of these graph blocks: in that orbit the free coordinate y ranges over O_(L_t), and its original-column coordinates are sigma^a(y).

This C is a saturated Z_p-submodule of O^P of rank sum_orbits t=r. The defining equalities and fixed-field conditions show saturation directly. It is the saturated rational span of (1). Indeed, under the separable coordinate change z -> (sigma^i(z))_i, the characters indexed by S are distinct Laurent monomials. The image of any open p-adic source set is Zariski dense, so these monomials are linearly independent. More explicitly, a rational linear functional on a graph block is Tr_(L_t/Q_p)(c y). Evaluating it on (1) expands into the t distinct orbit characters with coefficients sigma^a(c). Different orbits do not collide, and all coefficients must vanish if that functional vanishes on O^*. Thus no further rational identity was omitted.

The graph blocks are effectively acquired without searching for a subfield primitive element. In F_q, solve the F_p-linear equations x^(p^t)=x and choose a residue basis of their t-dimensional kernel. Lift its elements to their Teichmuller representatives; these are fixed by sigma^t and form an integral basis of O_(L_t), because their residues form a basis. All lifts and graph entries are computable to any requested precision by Hensel lifting and binary powering. Frobenius linear algebra, root lifting and finite normal forms have polynomial cost. A selected unit minor of the graph basis gives coordinates inside C at the working precision.

For later dual arguments, the trace pairing of an unramified O_(L_t)/Z_p is integral-perfect. Thus C^* is the product of integral trace-coefficient lattices O_(L_t), in the displayed graph coordinates. The ordinary character expansion has at most r terms, not mP unrelated free coefficients.

## 3. A conductor depending only on binary exponent height

For E!=F in S put Delta=E-F and d=min_i v_p(Delta_i). The matrix (sigma^i(e_j))_(i,j) has unit determinant over O: its squared determinant is the discriminant of an unramified integral basis. Consequently at least one j satisfies

    v_p(sum_i Delta_i sigma^i(e_j))=d,
    d<=floor(log_p(2Emax)).                              (2)

Take g_j=exp(p e_j). For odd p, exp and log are inverse homomorphisms between pO and 1+pO and preserve the valuation of a difference from1. Hence

    v_p(chi_E(g_j)-chi_F(g_j))=1+d.
    A=(r-1)(1+floor(log_p(2Emax))) gives p^A C subset M subset C. (3)

When Emax=0 the bank is constant and M=C directly; no logarithm in (3) is evaluated. To prove the inclusion, let f be any Q_p-linear functional integral on M. Its expansion on v(u) is sum_(E in S) c_E chi_E(u), with the Frobenius-compatible trace coefficients from Section2. Fix E. For each F!=E choose g_j as in (2), and apply the commuting operator S_(g_j)-chi_F(g_j), where S_g sends a function of u to its value at gu. Every initial value f(v(u)) is in Z_p, and every operator scalar is in O. Thus the resulting function is O-valued. All terms except E vanish, and evaluating at u=1 shows

    c_E product_(F!=E)(chi_E(g_(E,F))-chi_F(g_(E,F))) in O.

Equation (2) bounds the product valuation by A, so p^A c_E is integral for every E. The trace description then gives p^A f in C^*. Biduality of full lattices in the actual rational span proves (3). This proof does not compute an exponentially large character value or expand its monomials. The bound A is O(mP log(2+Emax)); all differences and rotations have polynomial binary length.

The local analytic facts used here are [Conrad, Infinite series in p-adic fields](https://kconrad.math.uconn.edu/blurbs/gradnumthy/infseriespadic.pdf), Theorems8.5,8.7,8.13 (homomorphism, valuation/isometry and inverse statements). Their statements were directly reopened. They concern the deep exponential/logarithm disks; no logarithm-integrality claim on arbitrary ramified principal units is made here.

## 4. The exact Teichmuller starting module

For each original column compute the residue-character exponent

    a_j=sum_i E_(j,i) p^i modulo(q-1).                  (4)

The modulus has O(m log p) bits. On a Teichmuller unit t, the exact value is t^(a_j), not just a mod-p approximation. Partition the a_j into orbits under multiplication by p modulo q-1. Each orbit of length t contributes the same sort of graph block as Section2: a free O_(L_t) coordinate and its indicated Frobenius conjugates. Call this graph lattice C_T. The zero residue exponent has orbit length1 and contributes the constant-coordinate block. Residue orbits may merge distinct full exponent-vector orbits; this is why C_T and C are constructed separately.

The Z_p-span of ALL Teichmuller value rows is exactly C_T. To prove saturation, base-change to O. The integral embedding map O tensor_(Z_p) O -> product_(a<m) O is an isomorphism because the extension is unramified. In these coordinates the expanded row at t has coordinates t^(a_j p^a). The Fourier inverse on the cyclic group of q-1 Teichmuller roots uses the unit denominator q-1, and isolates the indicator row of every distinct residue exponent. Its row module is exactly the saturated coordinate lattice defined by the equality of those keys. Faithful flat descent gives precisely the graph lattice C_T. The algorithm inserts its graph basis directly using (4); the Fourier proof does not enumerate the group or acquire any root of primitive order q-1.

Optional actual-unit sampling has an elementary expected polynomial bound, but is unnecessary for this output. A nonzero ordinary dual mod p gives a function on F_q^* with at most r_T distinct Fourier keys, where r_T=rank C_T<=mP. Its circulant has rank equal to the number of nonzero Fourier coefficients. Choose that many spanning columns; their supports cover every row because the function is nonzero. Therefore its nonzero support has size at least (q-1)/r_T. Uniform residue-unit sampling gains rank with probability at least1/r_T until the known rank is met. Teichmuller lifts of such rows then generate C_T by saturation and Nakayama. This is zero-error expected polynomial sampling, without a primitive generator or factorization of q-1; the deterministic graph output avoids even this randomness.

## 5. Finite closure and bit cost

Set a=max(1,A+1), and work in C/p^a C. For j=1,...,m let D_j be coordinatewise multiplication by v(g_j). The graph identities show that D_j preserves C, and it is invertible. Compute these matrices from exp(p e_j) and signed binary powers modulo p^a. Start with C_T modulo p^a and repeatedly adjoin D_j times every current module generator, compressing by ordinary Z/p^a normal forms. Stop only when every j preserves the current module. There are at most a*r strict enlargements, and a full pass over the m generators detects either stability or an enlargement. All unsuccessful tests are included in this polynomial bound.

These operators give exactly M modulo p^a. The units g_j topologically generate 1+pO: their logarithms are p times an integral basis. Their images generate the finite quotient relevant at precision a, while every unit is a Teichmuller unit times a principal unit. Forward closure suffices for inverses because each D_j has finite order on this finite quotient. Multiplicativity proves that all inserted rows lie in the actual unit value module, and conversely the stable module contains every unit value. Return its inverse image inside C. Equation (3) makes this inverse image exactly M, not merely an approximation. Ordinary duals follow by finite normal forms and the trace-dual description.

All ring elements are reduced modulo the working precision after each operation. The integral basis, Frobenius matrices, Teichmuller lifts, graph blocks and normal forms have O(poly(m,P,a,log p,beta)) bits. The exponential can be truncated with polynomially many terms: for odd p, v_p(p^l/l!)>=l/2; denominator cancellations and inverses of p-units are exact. Signed exponentiation is binary, and the multiplicative inverses exist because every input is a unit. Thus the exponent of the ORIGINAL height beta is absolute; it is not iterated through closure steps. Additional known fractional column scalings or rational linear output maps can be transported with their stated denominator precision after the raw module is acquired. Their actual written heights remain charged.

For nonnegative E_j, the same unramified LOCAL operation also acquires the values on all O: close the unit module additionally under D_p=diag(p^(sum_i E_(j,i))) and add v(0), using 0^0=1. This is the finite-monoid operation already present in the prior below. It works modulo p^a within the same C because every nonzero source is p^v u; binary exponents exceeding a can simply be treated as zero in that coordinate. The unit conductor remains a valid conductor for the larger module. Signed characters remain confined to units, unless a separate domain and denominator contract is given.

## 6. Prior credit and scope

The fully read external [DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES](https://github.com/sashakolpakov/hooiwagen/blob/b38bf819e05c667348b3c0bf98699c979a5eb679/research-audits/dyadic-single-row/DETERMINISTIC_GALOIS_CHARACTER_VALUE_MODULES.md) was read at immutable revision b38bf819e05c667348b3c0bf98699c979a5eb679, SHA256 b28d085f83fcb669c3e14dc1079b8e57b46e989be55c978aaa9821c874746c1b. It already supplies deterministic ring-valued character modules by residue-character partitions, principal-unit layers, partial uniformizers, finite closure and a numerical-degree conductor m!n^m. No novelty is claimed for those mechanisms. The additions proved here are the ordinary Z_p graph descent and the local binary-exponent conductor (3), with deterministic graph construction of the Teichmuller module. The proofs above reproduce the exact needed finite-closure and descent arguments; no mutable extension of that source is imported.

This theorem does not bound global fractional column-ideal heights by binary exponent size: forming chi_E(I) globally can have numerical-E output length. Nor does it give ramified-dyadic input, an all-prime source bank, a capped module, a small certificate, or a shortest-word supplier. A selected-place Cartesian energy/word-tag image may use this local module only after its own source and output-scope proof. Ordinary simultaneous output is retained here; replacing it by a separate-place ring span is a different operation.

Author FULL saved-copy review is recorded after reading every line. All-four FULL current private saved-copy analytical reviews PASS. All-four FULL final repository-copy and exact README analytical reviews PASS. No mathematical execution.
