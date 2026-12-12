# Polynomial search for products of binomial divisors with a large coefficient

Use the original word \(u\), energy \(U\), squared minimum \(\mu\), numerical budget \(T\ge1\) and dyadic field \(K=\mathbb Q(\zeta_{2n})\) from the [two-term divisor search](SEARCHING_BINOMIAL_DIVISORS_OF_A_SHORT_ORIGINAL_WORD.md). After an original word with \(U/\mu\le T\) is supplied, the following search is deterministic and classical. It lists every integral quotient of \(u\) by a product of primitive factors \(a+b\zeta^j\) with nonzero coefficients, nonreal \(\zeta^j\), and \(M=\max(|a|,|b|)\ge2\). The number of bit operations is polynomial in \(n,T\) and the written input size at fixed native rank. All rejected products are charged. The condition \(U/\mu\le T\) can come from the approximation guarantee for the supplied word.

Let \(S=L\cap Ku\), identify the line with \(K\) by sending \(u\) to \(1\), and write \(S'\) for the resulting fractional ideal containing \(R=\mathbb Z[\zeta_{2n}]\). Its inverse is an integral ideal of norm \(H=[S:Ru]\). The rotation basis of \(Ru\) has Gram determinant at most \(U^n\), and \(S\) has squared minimum at least \(\mu\). Hence

\[
              H\le(nU/\mu)^{n/2}\le(nT)^{n/2}.
\]

A field element \(f\in R\setminus\{0\}\) divides the word precisely when \(1/f\in S'\), or equivalently \((S')^{-1}\subseteq(f)\). The search tests this by original lattice membership. No ideal factorization is needed.

Fix one signed primitive coefficient pair \((a,b)\) with maximum \(M\). For two different strides \(j,j'\bmod 2n\), no odd prime ideal can divide both \(a+b\zeta^j\) and \(a+b\zeta^{j'}\). At such a common divisor, \(b\) would be a unit by primitivity and the residue of \(\zeta\) would satisfy \(\zeta^{j-j'}=1\). Its order is exactly \(2n\), because it is a power of two dividing \(2n\) and \(\zeta^n=-1\ne1\) in odd characteristic.

For a nonreal stride let \(s=[\mathbb Q(\zeta^j):\mathbb Q]\ge2\). Its factor has norm \((a^s+b^s)^{n/s}\). If both coefficients are odd, their even powers sum to two modulo four. Otherwise the sum is odd. The odd part of this norm is consequently at least \(M^n/2^{n/s}\ge M^{n/2}\). The odd ideal parts of all the passing strides for the fixed pair are pairwise coprime divisors of \((S')^{-1}\). Multiplying their norms gives, for the number \(A_{a,b}\) of passing strides,

\[
              A_{a,b}\log M\le \log(nT).
\]

Build the library of individual factors by the \(O(nT)\) trials of the two-term search. A guard enforces \(M^{A_{a,b}}\le nT\) for every pair, by integer arithmetic after rounding \(T\) up to an integer. If the guard fails, this budget cannot cover the input and gives no completeness statement. There are at most \(8M\) signed coefficient pairs with maximum \(M\).

For a word divisor \(g\), the covolume comparison on \(R(u/g)\) from the preceding note gives \(|N(g)|^{2/n}\le nT\). Each individual factor contributes at least \(M^2\). Thus the exhaustive product search may stop at \(\prod M\le\sqrt{nT}\). To count even the products failing the final divisibility test, give a library member weight \(M^{-4}\). Summing over all multisets with repetition gives

\[
 Z=\prod_{f\ {\rm in\ the\ library}}(1-M_f^{-4})^{-1},
 \qquad
 \log Z\le 16\log(nT)\sum_{M\ge2}\frac{1}{M^3\log M}.
\]

Here \(-\log(1-M^{-4})\le2M^{-4}\). Every multiset through the cutoff contributes weight at least \((nT)^{-2}\), so even counting different descriptions of the same product the total is at most \((nT)^2 Z=(nT)^{O(1)}\). Generate only nondecreasing library strings and test the integer product cutoff before recursion. Each visited prefix is itself an admitted multiset, and scanning the entire library per prefix still has polynomial cost. A string has at most \(\log_2(\sqrt{nT})\) factors. Its field coefficients have polynomial bit height, by multiplication in the power basis and the bound on the sum of the logarithms of the coefficient one-norms. Test \(u/g\in L\) by one exact original-coordinate solve per product. An additional common scalar and overall rotation have only polynomially many possibilities.

This replaces the quasipolynomial product enumeration for these primitive shapes by a polynomial enumeration. For an arbitrary factorization, extract the ordinary gcd of each coefficient pair into the common scalar. Primitive shapes with both coefficients of absolute value one still use the separate dyadic budget in the preceding note. If \(u\notin(1-\zeta)L\), no such shape divides it. In that measurable case every product of genuine two-term integer factors is covered in polynomial time. Comparison in the original metric returns a global first when any enumerated product takes \(u\) to one. There is no general proof that a short source word admits such a division to a first.

## Why listing all products with coefficients of magnitude one costs more

Even a primitive input word of squared length twice the minimum can have more than quasipolynomially many integral quotients of the omitted kind. Take the standard coefficient cube on \(R\) and \(u=1+i=1+\zeta^{n/2}\), with \(n\ge4\). Its ordinary coordinates have gcd one and its squared length is two. Put \(l=\lfloor\sqrt n/2\rfloor\), and for any subset \(A\) of the first \(l\) positive odd integers put \(g_A=\prod_{j\in A}(1-\zeta^j)\). Each factor generates the unique dyadic prime \((1-\zeta)\), since an odd stride is a Galois conjugate and the norm is two. The valuation of \(1+i\) there is \(n/2\), since \((1+i)^2=2i\). Hence every \(g_A\) divides \(u\) in \(R\).

The products before evaluation have degree at most \(l^2<n\). Distinct subsets give distinct polynomials: cancel common factors, then compare the coefficient at the least remaining stride. Evaluation at \(\zeta\) stays injective below degree \(n\). The \(2^l\) resulting quotients are distinct. This output bound concerns a request to list every divisor quotient. The cube's shortest word is immediate.
