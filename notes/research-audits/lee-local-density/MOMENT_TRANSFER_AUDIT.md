# Independent audit of odd-prime moment transfer to dyadic modules

Alexander Kolpakov

6 December 2026

The two frozen proofs pass independent audits:

* [ARBITRARY_TABLE_MOMENT_TRANSFER.md](ARBITRARY_TABLE_MOMENT_TRANSFER.md), SHA-256 `dcd012ed887952a459f4163c3389b5834d1b77d751a2dc520299948edff8198a`.
* [DYADIC_MATRIX_MOMENT_TRANSFER.md](DYADIC_MATRIX_MOMENT_TRANSFER.md), SHA-256 `a76fb02770b98e493513eff40546bfb9a417334aa606b377ed11ed6a4083a2eb`.

They concern the actual module obtained by taking the R-span of transferred moment-zero words. They do not establish hardness or an algorithm for unrestricted dyadic SVP. The two mechanisms have different scopes: arbitrary integral tables with a native coefficient bound, and fixed-rank matrix progressions with unrestricted coefficient heights.

## Arbitrary tables: the finite-index proof

Let q be prime, R the dyadic ring of degree N, and let the table have r tracks. With the source's definitions, put \(D=\max_a\|w_a-w_0\|_1\) and \(M=\max(1,\lceil8D\rceil)\). For \(1\le k\le\sqrt q/2\), the bound
\[
 [L_1:L_k]\le M^{rN}
\]
is valid, including deficient-rank and nonsaturated \(L_1\). If D=0 the module is zero and the claim is immediate.

The character extensions need not form a compatible group of choices. Pick any extension of each character of the finite quotient to the ambient coefficient torus. Smith form, or divisibility of the circle group, supplies such extensions. Two extensions in one grid box have a difference character with small native coordinates and nonzero restriction to \(L_1\). Its ambient order need not be q; only its readings on \(L_1\) must be q-torsion, which follows from \(qL_1\subseteq L_k\).

Every finite-field moment-kernel vector has an exact sum-zero integral lift: adjust the zeroth coordinate by a multiple of q. Hence for each scalar rotation the character readings are a polynomial function in the symbol of degree below k, vanishing at zero. The small coordinate bound places all readings in the arc of radius 1/8, so the real part of their exponential average is at least \(\cos(\pi/4)\). A nonconstant polynomial would instead have absolute mean below 1/2 by the complete additive Weil bound. Here its degree is less than the prime characteristic, so the exceptional Artin–Schreier form cannot occur. See [Wan–Wang, introduction, equation (1)](https://escholarship.org/content/qt3n62k9w3/qt3n62k9w3.pdf#page=2) for this standard bound. All readings therefore vanish, contradicting the chosen nontrivial character. The character is a proof device; the algorithm need not find it.

The quotient is an R/qR-module. Since q is unramified, a nonzero quotient has cardinality at least \(q^f\), where \(f=\operatorname{ord}_{2N}(q)\). Thus \(q^f>M^{rN}\) forces equality. For N at least four and q congruent to 3 or 5 modulo eight, \(f=N/2\), giving the stated dimension-independent criterion \(q>M^{2r}\).

For native integral squared coefficient energies at most B, \(\|w_a\|_1\le q_0(w_a)\le B\), since each integer satisfies \(|z|\le z^2\). There is no square-root-of-dimension loss. In particular the convenient sufficient condition \(q>(16B+1)^{2r}\) forces equality in this residue-degree regime and the stated range of k.

The split control is exact. At q=257 and N=128 the signed monomials evaluate bijectively to the nonzero residue field. The table prescribed in the source has \(w_0=w_1=0,w_2=1\). The second difference \((1,-2,1)\) maps to one and passes two checks, proving \(L_1=L_2=R\). Three checks force its evaluation polynomial \(a(a-1)/2\) to vanish, so \(L_3\) is contained in the proper split-prime ideal. This demonstrates the importance of residue degree, not optimality of every numerical constant.

## Constructive and metric qualifications

For an explicit table, compute an integer basis of the exact sum-zero moment-congruence lattice, map it through the table, adjoin the N scalar rotations, and use HNF or Smith data. This constructs \(L_k\) and membership witnesses in polynomial written-table bit complexity. The word \(w_a-w_0\) itself is directly available whenever the table is nonconstant. The witness expresses it as an **R-linear combination** of valid integer-relation images. It need not be one integer source word, much less one preserving a source alphabet or support constraint.

The cost charges the numerical table length q. It is not automatically polynomial in log(q) for a succinct or oracle-given table. With an already supplied basis of the target module, ordinary membership has its usual polynomial written-basis cost. The index condition is checked with integer powers; the Weil proof does not introduce a numerical-precision oracle.

For any positive coupled physical metric, the resulting nonzero difference has squared energy at most four times the maximum squared symbol energy. Its existence in \(L_k\), however, still requires the **native coefficient** condition. Replacing that condition by physical energy is false, even when the target is integral. Take
\[
 N=4,\quad r=1,\quad q=293,\quad k=2,\quad w_a=a,
 \qquad q_H=q^{-2}q_0.
\]
Then \(L_1=R\), \(L_2=qR\), and \(\max_a q_H(w_a)=(292/293)^2<1\), although \(293>(16\max_a q_H(w_a)+1)^2\). The target qR has an integral identity Gram in this metric. The actual native D=292 correctly prevents application of the theorem.

Logarithmically many tracks give another exact scope check. Put \(r=\lceil\log_2q\rceil\) and let \(w_a\) be the binary digit vector of a. Then \(L_1=R^r\), since the symbols at powers of two are coordinate units, but
\[
 L_2=\{y\in R^r:\ \sum_{i=0}^{r-1}2^i y_i\in qR\}.
\]
Both inclusions follow directly by placing source coefficients at zero and the powers of two, then expanding arbitrary R coefficients in the native basis. This is proper. Its coefficient metric is a direct sum of the repository's already solved [parity-check power gadgets](https://github.com/sashakolpakov/hooiwagen/blob/fd21bd4d8becc184331d0fffb01c8f15d99cb305/manuscripts/power-gadgets/main.tex); it is an escape from collapse, not a hardness construction. The rank dependence cannot be suppressed when discussing polylogarithmic module rank.

## Matrix progressions: poles and the endpoints

For \(w_a=T^av\), the exact generator identity is
\[
 L_k=q(T-I)D_{q-2}+(T-I)^kD_{q-1-k},
 \qquad D_m=\sum_{a=0}^m RT^av.
\]
The integer polynomial expansion at one proves this identity. At primes away from q the first term already contains the second.

Above q, the projective linear form in the source can avoid all reduced eigenpoints and the point one. This makes its matrix \(L_T\) invertible and the eigenvalues of \(Z=(T-I)L_T^{-1}\) integral, even when T has poles or Jordan blocks. Its characteristic polynomial is therefore integral. The homogeneous change of two variables is in GL2 of the local ring: no division by factorials is used. This proves \(D_m=L_T^mD\) for \(m\ge r-1\), with D a Z-stable local lattice.

The upper endpoint \(k=q-r\) gives precisely \(q-1-k=r-1\), so this substitution remains valid there. The lower endpoint \(k=r+1\) gives exponent r, when images of Z on \(D/qD\) have stabilized. Therefore \(L_k=L_{r+1}\) throughout the stated interval. Equality at every finite place gives equality of the original fractional modules.

The finite-difference vector \((T-I)^{r+1}v\) is an actual member throughout the interval. If nonzero, its physical squared energy is bounded by \(4^{r+1}\) times the maximum relevant symbol energy. Its vanishing exception is essential: on the cyclic span it then forces nilpotence of index at most r, and the surviving module is \(qL_1\) for \(r\le k<q\). No nonzero witness is asserted in that case. A subsequent common linear map preserves the module equality, but can also kill a particular witness.

The explicit generator/HNF procedure has polynomial cost in N, r, written heights and **numerical q**. The local coordinate choices prove equality; computing them or factoring ideals is unnecessary for that procedure. Fractional entries can accumulate O(q) times their input denominator height, which is polynomial under this explicit-length accounting.

## Research consequence

These results audit two proposed ways of importing odd-conductor moment constraints. They identify when the actual R-span loses the intended additional constraints, and can supply a cheap nonzero target word. A proposed reduction must still compare that word's energy with its actual threshold; an extra word is not automatically fatal at every threshold. The results do not exclude other encodings, large native amplitudes hidden by a metric, logarithmic-rank placements, small-residue-degree primes, or a different feasible kernel.

No new numerical experiment was run for these audits. The small examples above are exact symbolic controls, and the frozen sources and published manuscripts were left unchanged. The unrestricted dyadic SVP target remains open.
