# Local denominators of integer-valued sparse Galois polynomials

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\ge2\) a power of two, and let \(R=O_K\). Choose any distinct automorphisms \(\gamma_1,\ldots,\gamma_t\) of \(K\), including complex conjugation if desired. For a multi-index \(a\ge0\), put \(\chi_a(x)=\prod_i\gamma_i(x)^{a_i}\) and \(I_a=\prod_i\gamma_i(I)^{a_i}\), where \(I\) is a nonzero fractional ideal. Consider a set \(A\) of \(P\) distinct multi-indices with \(|a|_1\le m\), \(m\ge1\). Suppose
\[
                  \sum_{a\in A} F_a\chi_a(x)\in R\qquad(x\in I).        \tag{1}
\]
The coefficients belong to \(K\). All logarithms below are natural. For each \(a\) there is an integral ideal \(\Delta_a\) such that \(F_a I_a\Delta_a\subseteq R\) for every polynomial satisfying (1), and
\[
 \frac{\log N\Delta_a}{n}\le \sum_{b\in A\setminus\{a\}} C(m,n,r_{ab}),\qquad r_{ab}=\#\{i:a_i\ne b_i\},                              \tag{2}
\]
where one explicit bound is
\[
 C(m,n,r)=\big[2\sqrt m+4r(1+\lfloor2m/n\rfloor)\big]\log(4m)
                  +(r+2)\log(2m)+2\log 2 .                            \tag{3}
\]
There is a stronger bound independent of the number of positions. Each summand in (2) can be replaced by the smaller of (3) and
\[
             C_*(m,n)=(8\sqrt m+8m/n+2)\log(4m+1)+2\log2 .           \tag{3a}
\]
Thus the loss at a coefficient is \(O((P-1)(1+\sqrt m+m/n)\log(2m+2))\) with an absolute constant. The result allows mixed degrees, arbitrary positions and arbitrary gaps between the automorphisms. The constant polynomial and single-monomial cases are included. Coincident automorphisms or terms are combined before defining the support. [Consecutive binary quartic values](BINARY_QUARTIC_LOCAL_INTERPOLATION_CEILING.md) · [Mixed total degrees in that construction](MIXED_DEGREE_RADIUS_OF_BINARY_QUARTIC_BANKS.md)

## Separate coefficients with independent local choices

Fix a rational prime \(\ell\) and a target place \(\mathfrak p\mid\ell\). A semilocal generator \(c\) of \(I\otimes\mathbb Z_\ell\) exists by choosing a generator at each place. Density and continuity extend (1) to the entire semilocal input. For a semilocal unit \(u\), define \((S_uF)(x)=F(ux)\). At the chosen target, \(S_u\chi_a=\chi_a(u)\chi_a\). For each \(b\ne a\) choose its own unit \(u_b\), apply the product of commuting operators \(S_{u_b}-\chi_b(u_b)\), and evaluate at \(c\). The result is the integral local value
\[
      F_a\chi_a(c)\prod_{b\ne a}\big(\chi_a(u_b)-\chi_b(u_b)\big).
\]
Here \(\chi_a(c)\) generates \(I_a\) at the target. Write \(E=\sum_i(a_i-b_i)\gamma_i\) and \(u^E=\prod_i\gamma_i(u)^{a_i-b_i}\). The valuation charged to a pair is exactly \(v_{\mathfrak p}(u_b^E-1)\). We normalize \(v_{\mathfrak p}(\mathfrak p)=1\). Both the unit and its active source place may vary with the target and the competitor. The proof uses local units, which are accessible by approximation from the full domain in (1).

## Odd places

Write \(e_i=a_i-b_i\) and discard zero coefficients. There are \(r\) remaining terms and \(\sum_i|e_i|\le2m\). At an odd rational prime the residue fields have cardinality \(q=\ell^f\), with \(f=\operatorname{ord}_{2n}\ell\). Group the terms by the source place \(\gamma_i^{-1}\mathfrak p\). After identifying one occupied source residue field with the target, the maps from this source are distinct Frobenius powers, say \(z\mapsto z^{\ell^j}\) for distinct \(j\bmod f\). This follows from unramifiedness and the cyclic decomposition group. On this source the residue-unit character is trivial exactly when
\[
                      q-1\ \mid\ \sum_{i\text{ at source}} e_i\ell^{j_i}.       \tag{4}
\]
One nontrivial source character gives valuation zero by setting the other source components equal to one. Consider primes for which every occupied source character is trivial. The exponents in (4) may all be rotated by an arbitrary common offset modulo \(f\), since \(\ell\) is invertible modulo \(q-1\).

* Every such prime satisfies \(\ell\le4m\). Rotate an occupied exponent to zero. The integer sum then has absolute value at most \(2m\ell^{f-1}<q-1\) for \(\ell>4m\). If (4) held, the sum would vanish as an integer, forcing \(\ell\) to divide its nonzero constant coefficient of magnitude at most \(2m\).
* If \(f\ge2r\), choose a largest circular gap between the exponents at one occupied source and rotate the first exponent after that gap to zero. A single occupied exponent has gap \(f\). In general the gap is at least \(f/r\ge2\). The greatest exponent is consequently at most \(f-2\). For \(\ell>2\sqrt m\) the same integer argument applies since \(2m\ell^{f-2}<q-1\). Thus any remaining prime divides at least one of the nonzero \(e_i\). Over all such rational primes the sum of their logs is at most \(r\log(2m)\). The primes \(\ell\le2\sqrt m\) contribute at most \(2\sqrt m\log(4m)\).
* For \(f<2r\), let \(h\) be the largest power of two strictly below \(2r\). The possible classes of \(\ell\bmod 2n\) lie in the kernel of the \(h\)-power map, of size at most \(2h<4r\) in \((\mathbb Z/2n)^\times\simeq C_2\times C_{n/2}\). Each class contains at most \(1+\lfloor2m/n\rfloor\) positive integers up to \(4m\). This gives the remaining base log contribution in (3).

These prime sets depend only on \(n\) and the difference \(E\). To bound the possible extra valuation, put \(v=\min_i v_\ell(e_i)\) and activate a source containing an index achieving this minimum. On that source take \(u=\exp(\ell z)\) and set the other components equal to one. Modulo the target prime the additive map
\[
             z\longmapsto\sum_{i\text{ at source}}(e_i/\ell^v)\gamma_i(z)
\]
is nonzero. In residue coordinates it is a nonzero polynomial formed from distinct powers \(Z^{\ell^j}\), of degree less than \(q\). Choose a residue on which it is nonzero and lift it. The odd unramified exponential preserves the valuation of its argument after subtracting one, so \(v_{\mathfrak p}(u^E-1)=1+v\). In the normalized absolute log norm the residue degrees at all targets above \(\ell\) sum to \(n\). Their total cost is at most \((1+v)\log\ell\) for each exceptional prime. Over all odd primes the excess terms \(v\log\ell\) sum to at most \(\log\gcd_i|e_i|\le\log(2m)\).

## The dyadic place

Let \(\pi=1-\zeta_{2n}\), so \(v_\pi(2)=n\). Distinct Galois automorphisms are linearly independent as maps on \(K\). Equivalently their values on the power basis give distinct rows of an invertible Vandermonde matrix. Hence for some \(0\le j<n\) we have \(w=\sum_i e_i\gamma_i(\zeta_{2n}^j)\ne0\). This algebraic integer has every archimedean absolute value at most \(2m\), giving \(v_\pi(w)\log2\le\log|Nw|\le n\log(2m)\). The local unit \(u=\exp(4\zeta_{2n}^j)\) satisfies \(u^E=\exp(4w)\) and \(v_\pi(u^E-1)=2n+v_\pi(w)\). The normalized dyadic charge is consequently at most \(2\log2+\log(2m)\). Together with the odd charges this proves (2)–(3). An explicit upper denominator ideal may use the stated upper depths on every possible exceptional prime. The norm bound is independent of coefficient and fractional-ideal heights.

## A bound independent of the number of positions

Let \(S\) be the permutation on the \(n\) group-ring positions induced by multiplying by arithmetic Frobenius \(\zeta\mapsto\zeta^\ell\). Its cycles are precisely the source blocks, each of length \(f\). Within a block take the cyclic coordinate \(T\) in the Frobenius direction. The map
\[
      \mathbb Z[T]/(T^f-1)\longrightarrow\mathbb Z/(\ell^f-1),
      \qquad E(T)\longmapsto E(\ell)
\]
is onto and kills the image of multiplication by \(\ell-T\). That image has index \(\ell^f-1\), the absolute determinant of \(\ell-T\), so it is the entire kernel. Apply this to every cycle, including empty ones. Simultaneous triviality of the residue characters is equivalent to \(E=(\ell-S)C\) for an integral group-ring vector \(C\). Changing the initial position of a block makes a common cyclic shift and preserves its kernel.

For nonzero \(E\), the triangle inequality gives \(\|E\|_1\ge(\ell-1)\|C\|_1\). Moreover \(r=|\operatorname{supp}E|\le2|\operatorname{supp}C|\le2\|C\|_1\). Every exceptional odd prime therefore satisfies \(\ell\le1+4m/r\).

If \(r>\sqrt m\), the sum of the exceptional base prime logs is at most \((1+4\sqrt m)\log(4m+1)\). If \(r\le\sqrt m\), orders \(f<2r\) now yield fewer than \(4r(1+(1+4m/r)/(2n))\le5\sqrt m+8m/n\) possible primes. The large-gap proof for \(f\ge2r\) contributes at most \(2\sqrt m\log(4m+1)+r\log(2m)\). Hence the total odd base charge is at most \((8\sqrt m+8m/n)\log(4m+1)\) in both cases. Adding the odd excess and the dyadic charge gives (3a).

At small \(r\) there is a further option. If \(\ell\) divides none of the nonzero \(e_i\), (4) and the largest-gap rotation force \(\ell^{f/r}\le4m\). Thus \(f\le r\log(4m)/\log3\), giving at most \(2r\log(4m)/\log3\) possible residue classes. One may replace the first term of (3) by \(2r(1+\lfloor2m/n\rfloor)(\log(4m))^2/\log3\).

The bounds are effective in numerical \(m\). Sieve rational primes through \(4m\), compute the Frobenius cycles from their residues modulo \(2n\), and test (4) by modular powering for each block. The targets have the same block criterion because the Galois group is abelian. At every exceptional odd prime use the rational factor \(\ell^{1+v_\ell(\gcd_i|e_i|)}\). At two use \((\pi)^{2n+v_\pi(w)}\) from the preceding section. Products over competitors give suitable \(\Delta_a\) in deterministic time polynomial in \(n,m,P\) and the written data, with fixed exponent. The local exponentials only enter the proof.

The earlier value-module algorithm computes the full lattice of integral combinations on the given support by multiplying local evaluation vectors coordinatewise. The bounds above also give it a finite set of rational primes and sufficient local precisions independently of the height of the input ideal. [Complete value modules for sparse nonnegative multiplicative characters](../global-unconditional-audit-2026-12-06/NONNEGATIVE_MULTIPLICATIVE_CHARACTER_VALUE_ACQUISITION.md)

## A second bound from ordinary finite differences

Put \(z_i=\gamma_i(\zeta_{2n})\) and \(\delta_i=\prod_{h\ne i}(z_i-z_h)\), with the empty product one. Independently of (2),
\[
                   m!\,\Big(\prod_i\delta_i^{a_i}\Big) F_a I_a\subseteq R .   \tag{5}
\]
At each rational prime use the same local generator \(c\) and substitute \(x=c\sum_{j=0}^{t-1}v_j\zeta_{2n}^j\) with ordinary integral variables \(v_j\). The resulting polynomial of total degree at most \(m\) takes integral local values on all integer tuples. Its coefficients in the basis \(\prod_j\binom{v_j}{s_j}\) are integral by finite differences. The product of factorials \(\prod_j s_j!\) divides \(m!\), so multiplying by \(m!\) makes its power-basis coefficients integral. The substitution on Galois coordinates is the matrix \((z_i^j)_{ij}\). Its inverse has column \(i\) in \(\delta_i^{-1}R^t\) by Lagrange interpolation. Substituting the inverse yields (5) for the coefficient of each monomial, including a lower-degree monomial in mixed support.

Only the dyadic prime divides the \(\delta_i\). If \(z_i=\zeta_{2n}^{b_i}\), each factor has valuation \(2^{v_2(b_i-b_h)}\). In the whole set of \(n\) conjugates, the other positions contribute the sequence of valuations \(n\) once, \(n/2\) twice, \(n/4\) four times, and so forth. The largest \(t-1\) entries divided by \(n\) sum to at most \(\log_2 t\), by linear interpolation between successive powers of two and concavity of the logarithm. Thus (5) gives the alternative bound \(\log(m!)+|a|_1\log t\) on the normalized log denominator, with the individual \(\delta_i\) available exactly. It can be combined place by place with (2).

## Prime counts near and above the conductor

Here is an independent estimate using only primes in two progressions and the integral carries above. Put \(L_a=n^{-1}\log N\Delta_a\), and write \(\log^+x=\max(0,\log x)\). Uniformly for \(m\ge1\),
\[
 L_a\ \ll\ (P-1)\left[\sqrt{m\log(2m)}
   +\frac{(1+m/n)\log(2m)}{1+\log^+(m/n)}\right].                     \tag{6}
\]
The constant is absolute. For \(m\ge n^2\) the direct estimate with the original conductor also gives
\[
 \frac{L_a}{m}\ll(P-1)\left[\frac1{\sqrt m}
   +\frac{n\log(2m)}m
   +\frac{\log(2m)}{n[1+\log(m/n^2)]}\right].                         \tag{7}
\]

Fix a difference with \(r\) nonzero coefficients and put \(Y=1+4m/r\). For (7), at most \(4r\) residue classes modulo \(2n\) have \(f<2r\). Since \(r\le n\), \(Y/(2n)\ge2m/n^2\ge2\). The Brun–Titchmarsh inequality bounds their combined prime log mass by
\[
 \frac{8rY\log Y}{n\log(Y/(2n))}
 \ll \frac{m\log(2m)}{n[1+\log(m/n^2)]}.
\]
Here \(r\le2m\), so \(rY\le6m\). For \(f\ge2r\) the preceding largest-gap argument leaves only primes at most \(2\sqrt m\) and primes dividing some nonzero \(e_i\). Their log mass is \(O(\sqrt m+n\log(2m))\) by Chebyshev's estimate \(\sum_{\ell\le x}\log\ell=O(x)\). Add the \(O(\log(2m))\) excess and dyadic charges and sum over competitors. The inequality used for a single reduced class modulo \(M\) is \(\pi(Y;M,c)\le2Y/(\varphi(M)\log(Y/M))\) for \(Y>M\). [Montgomery and Vaughan, Theorem 2, equation (1.10)](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=3)

For the sharper (6), take \(h\) to be the smaller of \(n/2\) and the largest power of two strictly below \(2r\). Then \(r/2\le h<2r\). All odd primes with \(f<2r\) lie in the two classes \(1,-1\bmod M\), where \(M=2n/h\ge4\) and \(\varphi(M)=n/h\). Indeed for \(n\ge4\) the exponent of the dyadic unit group is \(n/2\), so \(f\mid h\). For \(h=1\) this forces the positive class. For even \(h\), the identity
\[
 v_2(\ell^h-1)=v_2(\ell-1)+v_2(\ell+1)+v_2(h)-1
\]
and \(\min(v_2(\ell-1),v_2(\ell+1))=1\) give the claimed two classes. When \(n=2\), these are simply the two odd classes modulo 4. If \(m\ge2n\), \(Y/M\ge m/n\ge2\) and \(hY=O(m)\). Brun–Titchmarsh at modulus \(M\) bounds the low-order log mass by \(O((m/n)\log(2m)/(1+\log(m/n)))\). At \(m<2n\) counting integers in these same two classes gives \(O((1+m/n)\log(2m))\).

For the remaining divisors of the nonzero \(e_i\), the sum of the distinct primes in their union is at most \(\sum_i|e_i|\le2m\). This follows because the sum of the distinct prime divisors of a positive integer is at most their product if nonempty. Set \(y=\sqrt{m\log(2m)}\). The primes up to \(y\) contribute \(O(y)\) to their log mass, and there are at most \(2m/y\) above \(y\), each at most \(2m\). Thus all these divisors contribute \(O(\sqrt{m\log(2m)})\), including the bounded case \(m=1\) by adjusting the absolute constant. The other high-order primes up to \(2\sqrt m\) and the earlier excess terms fit in the same bound. This proves (6).

As \(n\) tends to infinity, suppose \(P=O(n)\) and \(m\log n/P^2\to\infty\). Then (6) implies \(L_a/m=o(\log n)\) uniformly in the positions and the coefficient. Indeed its first normalized term is \(P\sqrt{\log(2m)/m}=o(\log n)\) for \(m\le n^3\). Above \(n^3\) the same follows by monotonicity. The contribution \(P\log(2m)/m\) fits in that term. For the remaining contribution, \(\log(2m)/(1+\log^+(m/n))=O(\log n)\) for every \(m\). On subsequences where \(P/n\to0\) this suffices. On subsequences bounded away from zero the hypothesis forces \(m/n\to\infty\), and the same quotient is \(o(\log n)\). This includes \(m/(nP)\to\infty\) and even \(m\ge c nP\) for a fixed \(c>0\). No upper bound on the mathematical degree is used.

For the continuous-ball certificate with \(P\) active monomials and maximum active degree \(m\), the exposed-coefficient inequality gives \(B/g<4\exp(2L_a/m)=n^{o(1)}\) in this regime. In particular this certificate cannot reach \(B/g\ge cn\) there. The bound on denominators itself does not find a polynomial equation on an unknown first shell. A separately acquired equation in consecutive Frobenius positions does give a priced word recovery. The sharper shifted-floor prime estimate and the scope of the ordinary LLL guarantee are proved in the companion note. [Exposed-coefficient inequality and shifted-floor estimate](PHYSICAL_TAPS_AND_CONTINUOUS_COEFFICIENT_METRICS.md) · [Readout from an acquired equation](FROBENIUS_READOUT_ON_THE_QUARTIC_VALUE_IDEAL.md)
