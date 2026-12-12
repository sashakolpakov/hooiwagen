# Searching binomial divisors of a short original word

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), let \(L\) be a positive definite marked \(R\)-lattice, and write \(q\) for its squared norm and \(J\) for the action of \(\zeta_{2n}\). The action preserves \(q\). Write \(\mu=\min_{0\ne x\in L}q(x)\). Given an actual nonzero \(u\in L\), set \(U=q(u)\) and choose a numerical search budget \(T\ge1\). The bounds below cover the stated divisors whenever \(U/\mu\le T\). An approximation guarantee for the acquisition of \(u\), or a certified lower bound for \(\mu\), suffices to set this budget. An arbitrary trial budget still gives verified candidates. The search uses the original rational metric throughout.

## All two-term divisors

Take any nonreal rotation \(\theta=\zeta_{2n}^j\) and nonzero integers \(a,b\). Test division by solving \((a+bJ^j)y=u\) over the rationals and checking membership in the original lattice. The solution is unique. If it is integral, put \(\epsilon=\operatorname{sgn}(ab)\). Expanding the invariant quadratic form gives

\[
 U=(|a|-|b|)^2q(y)+|ab|q(y+\epsilon J^j y)
   \ \ge\ (a^2-|ab|+b^2)\mu .
\]

Both words on the right of the identity are original nonzero words, since \(1+\epsilon\theta\ne0\). Completing the square gives \(a^2-|ab|+b^2\ge 3\max(|a|,|b|)^2/4\). Thus \(O(nT)\) integer trials list all divisors of this form under the budget, with fixed polynomial bit work per trial. This includes nonprimitive coefficient pairs. For unequal absolute coefficients the integral quotient has strictly smaller squared norm. A scalar divisor can be tested separately by ordinary coordinate content. In a product enumeration it suffices to allow one signed scalar of magnitude at most \(\sqrt T\), since division by the entire scalar then gives an original nonzero word. An overall root of unity costs at most \(2n\) rotations.

## Products with unknown factorization

Suppose \(g\ne0\) is a product of integral factors and \(y=u/g\in L\). Every individual factor divides \(u\) inside \(L\). The \(n\) rotations of \(u\) form a rational basis of its field line, with Gram determinant at most \(U^n\) by Hadamard. Multiplication by \(g\) from the rotation basis of \(y\) to the rotation basis of \(u\) has determinant \(N_{K/\mathbb Q}(g)\), where \(K=\mathbb Q(\zeta_{2n})\). The lattice \(Ry\subseteq L\) therefore has squared covolume at most \(U^n/|N(g)|^2\) and squared minimum at least \(\mu\). The elementary Hermite bound \(\gamma_n\le n\) gives

\[
                  |N(g)|^{2/n}\le nU/\mu .
\]

For a nonreal dyadic rotation of degree \(s\) the minimal polynomial is \(X^s+1\), so a factor \(a+b\theta\) contributes \((a^s+b^s)^{2/s}\) to the left side. If \(\max(|a|,|b|)\ge2\), this is at least four. If both absolute coefficients are one, the contribution is \(2^{2/s}\). Consequently the entire product contains at most \(\lfloor\log_4(nT)\rfloor\) factors of the former type, counted with multiplicity. Each individual type of the latter kind has multiplicity at most \(\lfloor (n/2)\log_2(nT)\rfloor\). These bounds concern the product as given, regardless of whether some intermediate divisions increase its energy.

Enumerate strings from the two-term divisor list to the former length bound. Independently choose at most \(k\) signed rotation types of the latter kind and an exponent up to the latter bound for each. Include the empty choices. Test each full product by original division and keep the integral quotients with their exact energies. For \(T=n^{O(1)}\) and \(k=O(\log(2n))\), all trials together cost \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\), where \(\beta\) is the written input length including \(u\). The bound includes unsuccessful strings. The logarithm of the coefficient one-norm of a trial product is at most the sum, over its factors, of \(\log_2(|a|+|b|)\). This sum is polynomial in \(n\) under the stated budgets, including the repeated factors of type \(1\pm\theta\). Computation in the degree-\(n\) power basis followed by one exact original-coordinate solve keeps the input-height exponent fixed.

One case where the distinct-type budget follows from the input is a small valuation of \(u\). For \(\pi=1-\zeta_{2n}\), compute the largest \(e\) with \(u\in\pi^e L\), or stop the exact membership tests as soon as the chosen budget is exceeded. Each \(1\pm\theta\) lies in \(\pi R\). Hence any product dividing \(u\) has at most \(e\) such factors counted with multiplicity. This test uses no factorization or shortest word.

## Original-word readout

If \(u=gx\) for a first \(x\) and a product as above, comparison of the verified candidates returns an original first. For example, a product of \(h\le c\log(2n)\) factors \(2+\zeta^{j_i}\) times any first satisfies \(U/\mu\le9^h\) by the triangle inequality. None of the strides or their order is an input to the decoder. The same search includes one-step division of \((1\pm\zeta)x\), even when a search confined to the rational line through that supplied word returns a nonfirst.

More generally, fix an actual subfield \(E\subseteq K\) of degree \(f\). For each retained \(y=u/g\), compute the rational span \(Ey\), intersect it with \(L\) by saturation, and solve ordinary SVP there in the original metric. This recovers a first whenever any retained \(Ey\) contains one. It allows an arbitrary nonzero residual factor in \(E\) subject to the stated integrality of \(u/g\). A fixed-field basis is obtained by rational linear algebra from a subgroup of \(\mathrm{Gal}(K/\mathbb Q)\). That group is a product of at most two cyclic groups of 2-power order. All subgroups can be enumerated by trying all pairs of generators, hence all subfields of degree at most a chosen \(f\) cost only polynomially many trials. Standard deterministic ordinary SVP in dimension \(f\) costs \(2^{O(f)}\operatorname{poly}(\beta,n)\) per saturated section. Thus \(f=O(\log^2(2n))\) preserves the same clock. Without a coverage proof, the output is the shortest verified candidate reached by the search. General acquisition of a suitable \(u\) remains open.

The subfield covolume comparison is related to [small-field cofactor cuts](../../SMALL_FIELD_COFACTOR_CUTS.md). The [sparse quotient search](MARKED_SPARSE_QUOTIENTS.md) handles ratios specified by sparse expanded numerators and denominators. The bounds here price the binomial factorization before expansion. The [ordinary one-row section](ALL_SCORE_FIBERS_OF_ONE_SHORT_ORDINARY_ROW_AT_A_LINEAR_MINIMUM.md) gives a separate way to search for a first on a supplied row.
