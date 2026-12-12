# Classical search for a sparse numerator and a binomial denominator

Alexander Kolpakov

Given a positive rational Gram G, an integral isometry J with Jⁿ = −I for dyadic n, and a nonzero integer word v of squared energy B, there is a deterministic classical algorithm with two possible outputs. It returns a nonzero word of squared energy at most B/2, or the exact least squared energy and a witness among all nonzero lattice words

    x = f(J)(a+bJᵏ)⁻¹v,    |supp f| ≤ s.

The numerator and denominator coefficients are arbitrary rationals, and the sites and step are unknown. The denominator must act invertibly. Rotating it can be absorbed in the numerator. For s ≥ 1 the family includes v. The bit cost is n^{O(s)} 2^{O(s²)} poly(β) in written input length β, including failed candidates. For s = O(log n) this is the strict quasipolynomial bound. A half-cost intervention can return a word outside the family. In higher module rank the fractions live on the field line of v.

## Volume and the single-site case

If v is nonprimitive in the written lattice, divide by its content for an immediate half-cost result. Compute full integral sections in rational subspaces by saturation. For d independent rotations of v, let U be their integer span and T its saturation. Their column lengths give covol(U) ≤ B^{d/2}. Gram-LLL with parameter 3/4 returns a word of squared length at most 2^{(d−1)/2} covol(T)^{2/d}. We can therefore return a half-cost word or assume

    [T:U] ≤ B^{d/2}/covol(T) ≤ 2^{d(d+1)/4}.                  (1)

In rank d = O(s), exact ordinary SVP can find a half-cost word if one exists. Otherwise enumerate the whole ball through B by exact CVP in every residue modulo 3T. Each residue contains at most one word in the ball since 3λ₁(T) > 2√B. This takes 2^{O(d)} poly(β) including empty residues. Rational Grams admit a rational Euclidean realization in polynomial dimension by diagonalization and binary squares. [Exact CVP](https://doi.org/10.1137/100811970)

For a single numerator site ignore its root rotation. Put Y = Jᵏ, t = ζᵏ, E = ℚ(t), m = [E:ℚ], and O = ℤ[t]. For m ≥ 2, tᵐ = −1. Clear scalars to take coprime integers a,b of height H = max(|a|,|b|). Scalar steps and monomial denominators are direct. The quotient O/(a+bt) is ℤ/N for N = aᵐ+bᵐ. Evaluation sends t to −a/b modulo N, since b is invertible there and the multiplication determinant equals N. Let C be the inverse of the ideal {z in E : zv in L}, and d the ideal norm of C+(a+bt). The image of C modulo N is dℤ/N. The least positive rational c with cv/(a+bt) integral is N/d: c is integral by primitivity of v, and cC is contained in (a+bt) exactly when N/d divides c. If the ray contains an affordable word, c ≤ 2H since Y is an isometry. In particular d ≥ H^{m−1}/2.

The coefficient lattice of integer polynomials P of degree ≤ l satisfying P(−t) in C has index at most Norm(C), by evaluation modulo C. LLL constructs a nonzero polynomial with

    ||P||₁ ≤ √(l+1) 2^{l/4} Norm(C)^{1/(l+1)}.               (2)

Now d divides bˡP(a/b). For m ≥ 4 and l = m/2, (1) and Norm(C) = [T:vO] give ||P||₁ < √(m/2+1) 2^{5m/8}. For H ≥ 32 this implies ||P||₁ Hˡ < H^{m−1}/2. Thus every such slope is an exact rational root of P. Enumerate the small slopes and factor P over ℚ. Degree two is a two-dimensional section. The small divisible evaluation argument has established precedents in auxiliary-polynomial methods. [Coppersmith](https://doi.org/10.1007/s001459900030) · [Cohn and Heninger](https://arxiv.org/abs/1008.1284)

## Several numerator sites

Fix the numerator support S, with at most s elements. Write U for the integer span of the named rotations of v, T for its saturation, and δ = [T:U]. If x costs at most B in the named family, then p = (a+bY)x belongs to T with length at most 2H√B. Thus

    δp = Σ AᵢJⁱv,       Aᵢ integral,       |Aᵢ| ≤ Kₛ H,
    Kₛ = 2^{1+s(s+1)/4}.                                         (3)

Indeed Cramer's rule replaces one volume column by p. Multiplication by δ cancels the original orbit covolume in the denominator, leaving the reciprocal covolume of T. Apply (1).

The powers of ζ in Kv separate into independent E-lines with representatives ζʲv for 0 ≤ j < n/m. Partition S by these lines. In a line with u sites, the largest circular gap between consecutive sites is at least ceil(m/u). Multiplication of its polynomial by a signed power of t puts its sites in the interval from 0 to m−ceil(m/u), using tᵐ = −1. Denote the resulting ordinary polynomial by Fⱼ. This rotation is undone before reconstructing physical coordinates.

For the proof, call a line active when Fⱼ(−a/b) ≠ 0. The algorithm tries every active subset. On an inactive line, Gauss's lemma gives Fⱼ = (a+bT)Dⱼ over ℤ[T]. When H > sKₛ, Dⱼ is supported on sites of Fⱼ. To see this, solve the coefficient recurrence from its low end if |a| = H and from its high end if |b| = H. In either case every coefficient of Dⱼ has magnitude ≤ ||Fⱼ||₁/H ≤ sKₛ. At a missing site the adjacent coefficients satisfy a dᵢ = −b dᵢ₋₁. Coprimality and the strict bound below H force both to vanish. This also covers Fⱼ = 0. Undoing the root rotation preserves support inclusion.

Subtract all these inactive contributions from **δx**. They are integral polynomials in J applied to v. What remains belongs to the original lattice on just the active E-lines. Only its integrality is used, so its length may be arbitrarily large. For h active lines put Uₐ = ⊕ ℤ[t]ζʲv on these lines, take its saturation Tₐ, and compute the integral ideal Cₐ = Ann(Tₐ/Uₐ) in O. Its norm is at most [Tₐ:Uₐ], since locally the largest elementary divisor exponent is at most the sum. Compute the ideal by imposing zTₐ ⊂ Uₐ on the written bases using rational linear constraints and integer normal form. Neither ideal factorization nor finding a principal generator is needed. Equation (1) now applies with d = hm. From the active projection of δx we have

    Cₐ Fⱼ(t) ⊂ (a+bt)O    on each active line.                 (4)

The empty active set uses the direct section T. Otherwise choose an active line with the fewest sites u. Then hu ≤ s. If m ≤ 8u, the full active lines together with the original sites of the inactive lines span at most hm+s ≤ 9s dimensions. The original x is in that rational space when H > sKₛ. Search its complete affordable ball or return the half-cost intervention. Filter the enumerated words by the exact relation test below.

For m > 8u choose l = floor(m/(2u)). Use (2) with Cₐ to obtain P. By (4), P(−t)Fⱼ(t) vanishes modulo (a+bt). Therefore N divides the integer

    [bˡP(a/b)] · [b^{deg Fⱼ}Fⱼ(−a/b)].

The second factor is nonzero on the chosen line. The product has absolute value at most ||P||₁ uKₛ H^{l+m−ceil(m/u)+1}. The exponent saves at least 3m/(8u) compared with m. By (1) and (2) the logarithm of the prefactor is O(h²mu+s²+log(m+1)). Dividing by the exponent saving gives O(s²), using hu ≤ s and m > 8u. Thus H above an explicitly computable cutoff 2^{O(s²)} forces P(a/b) = 0. One can double the cutoff until the displayed strict inequality with Hᵐ holds, using the actual P and integer exponents. In every branch also test all H ≤ sKₛ. The use of just the active lines in (4) keeps the bound uniform over all nonprimitive steps k.

## Output and cost

Each fixed slope gives an explicit s-dimensional rational space, the inverse of a+bY applied to the original numerator space. Its saturation is priced by ordinary exact SVP. For the enlarged small sections, the test for a candidate nonzero x is rational linear dependence of the numerator columns Jⁱv together with x and Yx. The two blocks are separately independent when m ≥ 2, so every dependence supplies a valid nonzero numerator and denominator. Scalar steps are the direct numerator space. Zero coefficients on permitted sites are allowed.

There are at most n^{O(s)}2ˢ choices of supports, steps and active subsets. Per choice test 2^{O(s²)} small integer pairs, at most m rational roots, and any required low-rank sections. Membership, HNF, Gram-LLL, rational root finding, and repricing all have polynomial bit cost in the charged input and construction sizes. Incorrect active subsets incur the same cost. Maintain v as an incumbent over the union, so ignoring words above B loses no optimum.

Repeating only half-cost interventions costs at most polynomially many restarts by the bit length of the starting integer grade after clearing Gram denominators. A relation at the initial reference need not hold at the new one. The quantum method in the companion note acquires a short dual row and handles sparse products on both sides through a universal first-minimum cap. Here all operations are classical and the comparison is to the actual incumbent. Both methods still require a reference whose search reaches an unrestricted minimum. [Marked sparse quotient reconstruction](MARKED_SPARSE_QUOTIENTS.md) · [Reference coverage checks](SPARSE_INCUMBENT_FRACTIONS.md)

## Why chains of binomial quotients need not reach the first shell

On the coefficient cube Oₙ, take n ≥ 4 and an odd prime p ≡ −1 mod 2n. Each prime over p has residue field of order p², where Frobenius sends ζ to its inverse. Any nonreal root power ζᵏ has order greater than two, and its reduction has the same order. Thus it lies outside the prime field. A rational binomial a+bζᵏ with coprime integer coefficients has valuation zero at every prime above p in this case. For real root powers the expression is rational. Restoring arbitrary rational scalings shifts all p-valuations equally. Every finite product of binomials and their inverses consequently has uniform valuations above p, regardless of its coefficients or any intermediate energy.

Choose a trace residue c of ζ+ζ⁻¹ at one of these primes and use the integer polynomial v = ζ²−cζ+1 as incumbent. Its valuation is positive there and zero at the other primes, since the finite-field factors correspond to distinct inverse pairs of primitive roots. Every cube minimum is a signed root with zero valuations everywhere. No finite chain of binomial fractions starting from this v reaches any minimum. At n=8 and p=31 the four trace residues are 5, 14, 17 and 26. Taking c=5 gives a primitive incumbent of energy 27. An exact finite-field check repriced all 26,880 combinations of prime site, nonreal step and nonzero coefficient pair modulo 31. All binomial readings were nonzero.

Trinomials do escape this obstruction. Put F₀(T)=T²−cT+1 and c₀=c. Set cⱼ₊₁=cⱼ²−2 and Fⱼ(T)=T²−cⱼT+1. Then Fⱼ(T)Fⱼ(−T)=Fⱼ₊₁(T²). After log₂ n steps the remaining factor evaluated at −1 is the nonzero integer 2+c_last. Thus v⁻¹ is a product of log₂ n trinomials divided by this integer. The coefficient bit lengths are O(n log(2+|c|)). In particular the sparse-product search can cover this known cube from v when it counts total sites across factors and does not impose an intermediate energy cap. The prime localization and quadratic norm identities have antecedents in this workspace. [Reciprocal split sites](../../UNIMODULAR_SHORTEST_ORBIT_OBSTRUCTION.md) · [Binomial norms](../../ODD_PRIME_TOWER_MOVES.md)

## Executed finite checks

Run `gp -q research-audits/dyadic-single-row/check_classical_binomial_pivot.gp` from the workspace root. The four sieve cases each exhausted 1,232 small projective slopes and checked every larger rational root supplied by their polynomial. The finite implementation uses the supplied support and step, a data-dependent coefficient bound and exact low-dimensional boxes; it does not implement the outer asymptotic search across all supports. All candidate selection uses the scrambled Gram, marking and pivot. Native coordinates serve as independent final checks. [PARI/GP replay](../../../code/research-audits/dyadic-single-row/check_classical_binomial_pivot.gp)

| Test | Reported result |
|---|---|
| Degree 32, v=37+2ζ | Recovered slope 37/2; squared energy 1373 to 1 |
| Degree 32 even-sum ideal, v=37+3ζ | Recovered 37/3; a two-site numerator gives squared energy 2 from 1378 |
| Degree 32, numerator cancels a large denominator | At height 2⁸⁰+1, cancellation gives 1+ζ of cost 6 from cost 7 |
| Degree 64 even-sum ideal, step 2 and two relative lines | Recovered 37/3 and squared energy 2; the section index and annihilator norm differ |
| Degree 8, large section index | The ordinary LLL intervention reduced 66,050 to 1 |
