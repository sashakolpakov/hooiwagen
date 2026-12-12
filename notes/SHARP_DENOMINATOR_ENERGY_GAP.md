# A sharp energy bound for dyadic cyclotomic denominators

Write \(R_n=\mathbb Z[\zeta_{2n}]\), \(K_n=\mathbb Q(\zeta_{2n})\), with \(n\) a power of two, including \(K_1=\mathbb Q\). Give \(K_n^r\) the sum \(q_n\) of the squared coefficient norms of its \(r\) coordinates. For any \(x\in K_n^r\), let
\[
 D(x)=\{a\in R_n: ax\in R_n^r\},\qquad H(x)=|R_n/D(x)|.
\]

**Denominator theorem.** If \(1<H(x)\le2^n\), then
\[
                       q_n(x)\log_2 H(x)\ \ge\ n/4 .
\]
The constant is optimal even in rank one. Every denominator ideal is allowed, including arbitrary powers and combinations of ramified and unramified primes. For any \(E\ge1/4\), it follows without imposing an upper bound on \(H(x)\) that a nonintegral \(x\) of squared length at most \(E\) has \(H(x)\ge 2^{n/(4E)}\).

In particular, integral and fractional coefficient lattices can have exactly the same short shell even when their index of intersection is exponential. The bound concerns energy in the specified coefficient metric. The earlier denominator theorem gives a sharper strictly-odd restriction at energy one and classifies the first exceptional shell. [Earlier sharp threshold at energy one](SMALL_DENOMINATOR_SVP.md) · [Odd-denominator refinement](DENOMINATOR_SHELL_REFINEMENT.md)

## One counting inequality on the subfield tower

The counting inequality (1) below is also the fractional-packing entropy inequality of Madiman and Tetali. For \(Z\) uniform on \(M\), the conditional entropy \(H(Z_T\mid Z_{T^c})\) equals \(\log_2 |M(T)|\), since every nonempty fiber of the projection onto \(T^c\) is a coset of \(M(T)\). Giving each cyclic translate of \(S\) weight \(1/s\) gives (1) from the lower bound in their equation (8). We give the elementary group proof to show how this inequality enters the tower argument for odd and mixed denominators. [Madiman and Tetali, *Information Inequalities for Joint Distributions*, equation (8)](https://doi.org/10.1109/TIT.2010.2046253)

For a dyadic divisor \(h\mid n\), write \(e=n/h\), \(\eta=\zeta_{2n}^e\), and express \(x=\sum_{i=0}^{e-1}\zeta_{2n}^i x_i\), \(x_i\in K_h^r\). The corresponding integral decomposition uses \(R_h^r\) in each block, and \(q_n(x)=\sum_i q_h(x_i)\). Put
\[
 M=(R_nx+R_n^r)/R_n^r,\qquad
 M_h=(R_hx+R_n^r)/R_n^r,\qquad
 W=\log_2|M|,\quad W_h=\log_2|M_h|.
\]
Thus \(W=\log_2 H(x)\), and \(W_h=\log_2 N_h(D(x)\cap R_h)\) by the annihilator of the map from \(R_h\) to \(M_h\). In the product \((K_h^r/R_h^r)^e\), let \(S\) be the set of nonintegral blocks of \(x\), and \(s=|S|\). Every element of \(M_h\) is supported in \(S\). The action of \(\zeta_{2n}\) cycles the blocks, with multiplication by the unit \(\eta\) on wrap, and preserves \(M\).

We claim
\[
                             e W_h\le sW.                         \tag{1}
\]
For a set \(T\) of block positions, let \(M(T)\) be the subgroup of \(M\) supported in \(T\), and \(u(T)=\log_2|M(T)|\). Since \(M(T)\cap M(V)=M(T\cap V)\) and \(M(T)+M(V)\subseteq M(T\cup V)\),
\[
              u(T)+u(V)\le u(T\cap V)+u(T\cup V).
\]
Thus adding a coordinate to a larger set has at least the marginal increase of adding it to a smaller set. Fix an ordering of the coordinates with prefixes \(P_i\), \(P_0=\varnothing\). Telescoping along the elements of \(T\) gives \(u(T)\le\sum_{i\in T}(u(P_i)-u(P_{i-1}))\), using positions \(1,\ldots,e\) in this ordering. Sum over the \(e\) cyclic translates of \(S\). Each translated support contains a translate of \(M_h\) of the same cardinality and each position occurs \(s\) times. This proves (1).

Let \(C=D(x)\cap R_h\). Every scalar coordinate \(y\) of every block satisfies \(Cy\subseteq R_h\). If \(y\ne0\), then \(N_h(C)|N_{K_h/\mathbb Q}y|\ge1\); AM–GM on the squared absolute conjugates gives \(q_h(y)\ge2^{-2W_h/h}\). Each of the \(s\) nonintegral blocks has at least one nonzero coordinate. Together with (1) this gives the simultaneous bound
\[
        q_n(x)\ \ge\ \frac{n}{W}\,\frac{W_h}{h}\,2^{-2W_h/h}
                        \qquad\text{for every dyadic }h\mid n.       \tag{2}
\]
Now \(W_1\ge1\), since the class of \(x\) in \(K_n^r/R_n^r\) has nontrivial finite additive order. Also \(W_h\le W_{2h}\le2W_h\): \(M_{2h}\) is the sum of \(M_h\) and its translate under multiplication by \(\zeta_{4h}\). It follows that \(W_h/h\) is nonincreasing and drops by at most a factor of two at each doubling. Since \(W_n/n=W/n\le1\), some ratio lies in \([1/2,1]\). The minimum of \(y2^{-2y}\) on that interval is \(1/4\), attained at both endpoints. Equation (2) now proves the theorem.

For each dyadic \(d\mid n\), take \(x=(1-\zeta_{2n}^d)^{-1}\) in rank one. With \(b=n/d\), its coefficient vector is \((1+\zeta^d+\cdots+\zeta^{(b-1)d})/2\). Hence \(q_n(x)=b/4\). Its denominator is \((1-\zeta_{2n}^d)\), of norm \(2^d\), since \(1-\zeta_{2b}\) has norm two in degree \(b\), including \(b=1\). Equality follows even for fixed \(H=2\) in arbitrarily large dimensions.

## All equality cases

If \(D(x)\) has an odd prime factor, its contraction to each \(R_h\) has an odd prime factor as well. Hence \(2^{W_h}\) cannot be \(2^{h/2}\) or \(2^h\) (for \(h=1\), \(2^{1/2}\) is not an integer). The chosen tower ratio in (2) is strictly interior, giving \(q_n(x)\log_2 H(x)>n/4\). Thus equality requires \(D(x)=(1-\zeta_{2n})^a R_n\) with \(1\le a\le n\). In particular \(2x\) has integer coefficients. In \(\mathbb F_2[X]/((1+X)^n)\), some coordinate of \(2x\bmod2\) has exact \((1+X)\)-valuation \(n-a\), because \(2R_n=(1-\zeta_{2n})^n R_n\). The cyclic shifts of that coordinate span a space of dimension \(a\). Choose \(a\) shifts forming a basis. Their supports must cover all \(n\) sites, since their span contains every shift. Thus its Hamming weight is at least \(n/a\).

Equality in \(4q_n(x)\ge \operatorname{wt}((2x)_j\bmod2)\ge n/a\) forces \(a\mid n\), one active coordinate \(j\), and exactly \(n/a\) coefficients in that coordinate, each equal to \(1/2\) or \(-1/2\). Now \(a\) is a power of two, so the selected binary coordinate is killed by \((1+X)^a=1+X^a\). Its support is periodic modulo \(a\), and its weight makes it exactly one residue class. Conversely the indicator of any one such class is \(X^b(1+X^a+\cdots+X^{n-a})\bmod2\), of valuation exactly \(n-a\). Arbitrary signs on the occupied half-coefficients preserve that valuation, the denominator and the energy. This lists all extremizers in every rank.

For a prescribed purely dyadic denominator \(D(x)=(1-\zeta_{2n})^aR_n\), \(1\le a\le n\), an exact minimum follows from the classical weight-retaining theorem of Massey, Costello and Justesen. A component of \(2x\bmod 2\) of exact valuation \(n-a\) has Hamming weight at least that of \((1+X)^{n-a}\), namely \(2^{\operatorname{popcount}(n-a)}\). The latter formula follows by multiplying the factors \(1+X^{2^i}\) at the binary digits of \(n-a\). Lifting its occupied coefficients to \(1/2\) in one lane of \(x\) attains the bound, so the minimum is exactly \(2^{\operatorname{popcount}(n-a)}/4\). The tower argument also treats denominator ideals with odd factors, where this binary weight formula does not apply. [Massey, Costello and Justesen, *Polynomial Weights and Code Constructions*, Theorem 1.1](https://backend.orbit.dtu.dk/ws/files/4637283/J%C3%B8rn.pdf#page=3)

## Exact consequences for numerator and denominator ideals

Let \(A,B\subseteq R_n\) be integral coprime ideals and \(U=AB^{-1}\). Then \(U\cap R_n=A\), and any \(x\in U\) has \(B\subseteq D(x)\), hence \(H(x)\le NB\). For every \(E\ge1/4\) satisfying
\[
                         4E\log_2 NB<n,                             \tag{3}
\]
the words of \(U\) through squared length \(E\) are exactly those of \(A\). In particular, if (3) holds at \(E=\mu(A)\), both ideals have identical shortest shells. A verified upper bound for \(\mu(A)\) suffices for this conclusion, since \(A\subseteq U\). The non-strict version of (3) also suffices whenever \(B\) has an odd prime factor: an exceptional point at equality would have \(H(x)=NB\), hence \(D(x)=B\), contradicting the equality classification. The strict inequality is essential for arbitrary dyadic denominators.

These statements yield public algorithms given ordinary fractional coefficient bases. Compute \(A=U\cap R_n\) by HNF, and \(B=U^{-1}\cap R_n\) in the coprime numerator/denominator presentation. For a requested short radius satisfying (3), enumerate integer coefficient words through that radius and test membership in \(A\), in time \(n^{O(1+E)}\operatorname{poly}(S)\) for written length \(S\). Alternatively apply any available solver to \(A\). For an input-only bound on its minimum, if \(\binom nk>NA\) then two sums of \(k\) distinct basis monomials agree modulo \(A\); their nonzero difference has squared length at most \(2k\). Thus
\[
              \binom nk>NA,\qquad 8k\log_2 NB<n                    \tag{4}
\]
certifies the complete minimum reduction before any minimizer has been found.

For \(NA\le n^C\), fix \(k>C\). Then (4) gives deterministic polynomial-time exact SVP for every \(NB<2^{n/(8k)}\) and large \(n\), independently of how many denominator primes occur or where they lie. For \(\log NA\le C\log^2 n\), one may use \(k=\lceil(2C+2)\log n\rceil\) for natural logarithms and large \(n\); the same result costs \(n^{O_C(\log n)}\operatorname{poly}(S)\) for \(\log_2 NB<n/(8k)\). Arbitrarily placed positive and negative checks are permitted. Applied to a known coefficient inclusion in rank \(r\), the same bounded-radius integrality test works with any common upper bound for \(H(x)\), for instance the index of the input module modulo its intersection with \(R_n^r\).

A rational target works as well. For \(y\in K_n\) put \(C=B\cap D(y)\), so \(C(x-y)\subseteq R_n\) for \(x\in U\). If \(E\ge1/4\) and \(4E\log_2 NC<n\), every point in the radius-\(\sqrt E\) ball about \(y\) has \(x-y\in R_n\). Enumerate the integer offsets through that cap, testing \(x=y+v\in U\), or compute the intersection \(U\cap(y+R_n)\), empty or an affine coset of \(A\), by integer linear algebra. For \(y\in R_n\), the relevant points are exactly those of \(A\) in this ball. A witnessed point under the stated cap thus gives exact CVP and all ties. The criterion depends on the target only through the common denominator bound.

## Arbitrary conjugate switches at half rate

Let \(p\equiv1\bmod 2n\) be prime. In the designated half-set of consecutive odd checks, replace \(t\) arbitrary checks by their inverse-root partners. Dividing by the Jacobi generator \(a\), \(a\bar a=p\), identifies the new check ideal with \(U=A/\bar A\), where \(A\) is the product of the \(t\) **added** prime checks. In particular \(A\) and \(\bar A\) are coprime and \(NA=N\bar A=p^t\). The top root labels need not share any lower-field fibers. The complete shell through raw squared length \(pE\) is the Jacobi image of the shell of the ordinary positive-check ideal \(A\) through \(E\), provided \(4Et\log_2 p<n\). [Jacobi generator and transport](JACOBI_HALF_SYNDROME_SVP.md)

For \(p\le n^L\) and all sufficiently large \(n\), take \(K_L=\lceil4(L+1)\rceil\) and \(k=K_Lt\) for \(t\ge1\). Whenever \(t\le c_L\sqrt{n/\log_2 p}\) for \(c_L=1/(4\sqrt{K_L})\), we have \(k\le n^{2/3}\) and \(\binom nk\ge(n/k)^k\ge n^{k/3}>p^t\). Also \(8kt\log_2 p\le n/2<n\). Thus, without any restrictions on the \(t\) positions,
\[
                 \mu(J)=p\,\mu(A),\qquad
                 \operatorname{Min}(J)=a\,\operatorname{Min}(A).
\]
At \(t=0\) the original Jacobi shell applies. This equality reduces the entire signed shortest-vector problem to the positive-check problem. Direct public enumeration through the collision bound costs \(n^{O_L(1+t)}\), which is quasipolynomial for polylogarithmic \(t\). At \(t\) of order \(\sqrt{n/\log p}\), the equality does not by itself give a quasipolynomial algorithm for the positive-check minimum. If an individual \(A\) has a found word at a smaller cap, (3) applies immediately at that cap regardless of how it was found. For comparison the lower-fiber switch theorem gives polynomial time in a different regime using a common sparse lower-field word. [Independent fiber switches](HALF_RATE_CONJUGATE_SWITCHES.md)

## Finite arithmetic checks

The replay computes \(|M_h|\) by directly generating finite additive groups in the rational coordinate quotient, and tests (1) in integer arithmetic. For each word in range it tests the energy theorem by raising integers to powers. Exhaustive centered residue vectors in degree four for denominators \(2,3,4,5,6\) give respectively \(15,16,15,0,31\) nonintegral words with \(H\le16\). In degree eight all 255 nonzero half-integral residue vectors lie in range and 15 attain equality. A separate two-track search checks all 255 nonzero half-residues at degree four. The sharp monomial-denominator family is checked through degree 128. The finite search does not replace the group-counting proof.

At \(n=1024,\ p=12289,\ \omega=1945\), add the checks with exponents \(1025,1253\) and remove their inverses. The integer word \(f=1-X^{153}-X^{422}\) vanishes at both added roots. At any primitive \(2n\)-th root all \(2n\) signed coordinate evaluations are distinct, so no integral word of squared length one or two vanishes there. Since \(p^{24}<2^{1024}\), the denominator theorem excludes all nonintegral words through three. The normalized lattice has exactly 2,048 shortest words, obtained by exhaustive oriented ternary checking. The raw check lattice has squared minimum 36,867; the replay multiplies \(f\) by the Jacobi sum and tests its energy and all 512 checks. [Exact Python replay](../code/experiments/sharp_denominator_energy_gap.py)
