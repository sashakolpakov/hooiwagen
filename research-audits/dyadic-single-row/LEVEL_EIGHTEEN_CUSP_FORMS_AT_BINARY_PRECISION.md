# Binary precision on the cusp space of level eighteen

Alexander Kolpakov

Let \(q=e^{2\pi iz}\), let \(U(\sum a_jq^j)=\sum a_{2j}q^j\), and take even weight \(w\ge4\). Write \(S_w(18)_{(2)}\) for the rational cusp forms of trivial character on \(\Gamma_0(18)\) whose coefficients at infinity are 2-integral. Set
\[
K_w=\lceil\log_2(3w-6)\rceil .
\]
Then \(U^{K_w} S_w(18)_{(2)}\subset 2S_w(18)_{(2)}\), with the indicated exponent **sharp modulo two**. In particular, for \(f\in S_w(36)_{(2)}\), \(h\ge1\), and \(2^{1+hK_w}\mid g\), the coefficient \([q^g]f\) is divisible by \(2^h\). In a comparison of two affine theta series this last conclusion applies as soon as their difference is an integral cusp form. It does not require Fourier coefficients of either input as advice. The weight used for lattices of ordinary dimension \(D\) is \(w=D/2\).

## An integral basis

For an exponent vector indexed by \(d=1,2,3,6,9,18\), write \(\eta[r]=\prod_{d\mid18}\eta(dz)^{r_d}\). Use the following integral Laurent expansions with leading coefficient one.

| Name | Exponents \(r\) | Weight | Orders at cusp denominators \(1,2,3,6,9,18\) |
| --- | --- | --- | --- |
| \(A\) | \((12,-6,-4,2,0,0)\) | 2 | \((6,0,0,0,0,0)\) |
| \(X\) | \((-2,1,1,-1,-1,2)\) | 0 | \((-1,0,0,0,0,1)\) |
| \(G\) | \((0,0,4,0,-4,8)\) | 4 | \((1,1,1,1,1,5)\) |

The eta-quotient test gives trivial character in each row. The two exponent sums \(\sum dr_d\) and \(\sum (18/d)r_d\) are multiples of 24, and \(\prod d^{r_d}\) is a rational square. The listed orders follow from \(\frac{18}{24}\sum_{d\mid18}\frac{\gcd(c,d)^2r_d}{c\gcd(c,18/c)d}\). The respective cusp multiplicities are \(1,1,2,2,1,1\), and denominator 18 represents infinity. [Rouse and Webb, eta-quotient transformation and cusp order](https://educ.jmu.edu/~webbjj/papers/onspacesetaQ.pdf#page=2)

Put \(C=GX^{-4}\). It has orders 5 at denominator 1, 1 at infinity, and 1 at every other cusp. Writing \(t=w/2\), the following forms are cusp forms with initial terms \(q^{j+1}\):
\[
C A^{t-2}X^j,\qquad 0\le j\le 3w-8 .
\]
The index of \(\Gamma_0(18)\) in \(\mathrm{SL}_2(\mathbb Z)\) is 36. The valence formula allows total order \(3w\). Seven other cusps use at least seven orders, so a cusp form vanishing beyond \(q^{3w-7}\) is zero. Subtracting the displayed unit-leading forms successively proves they span the full integral-at-infinity lattice. This argument uses only the input coefficients at infinity for integrality.

## Action of \(U\)

In the following identities coefficients are reduced modulo two. Put \(E_d=\prod_{l\ge1}(1-q^{dl})\). Frobenius gives
\[
A=1,\qquad X=qE_9^3/E_3,\qquad C=H=qE_3^8=qE_{24}.
\]
In particular \(UH=0\). Also \(U(HX)=H\). For the latter identity, compare the two weight-six cusp forms \(U(CAX)\) and \(CA\). Through exponent 22 the odd coefficients of
\(HX=q^2 E_3^7 E_9^3\) occur exactly at \(2,5,17\), by multiplying the factors of index at most 22. Hence the two forms agree modulo two through exponent 11. The preceding unit-leading basis in weight six proves equality of the entire reduced series. The operator \(U\) preserves cuspidality and 2-integrality at level 18. [Diamond and Im, Hecke operators at primes dividing the level](https://wstein.org/msri06/refs/Diamond-Im-Modular_forms_and_modular_curves.pdf#page=14)

For integral formal series over \(\mathbb F_2\), \(U(b^2a)=bU(a)\). The complete action on the reduced basis is therefore
\[
U(HX^{2i})=0,\qquad U(HX^{2i+1})=HX^i.
\]
After \(s\) steps a basis element survives precisely when \(2^s\mid j+1\). Its new exponent of \(X\) is \((j+1)/2^s-1\). Since \(1\le j+1\le3w-7\), this gives the stated bound and sharpness. Division by two after each block of \(K_w\) steps stays in \(S_w(18)_{(2)}\). This proves the arbitrary-precision statement by iteration.

To lower from 36, write \(M_j=\left(\begin{smallmatrix}1&j\\0&2\end{smallmatrix}\right)\), \(j=0,1\). For \(\gamma=\left(\begin{smallmatrix}a&b\\c&d\end{smallmatrix}\right)\in\Gamma_0(18)\), the unique \(j'\equiv b+jd\pmod2\) makes \(M_j\gamma M_{j'}^{-1}\) integral with lower-left entry \(2c\equiv0\pmod{36}\). These two \(j'\) form a permutation. The average defining \(U\) thus carries a level-36 cusp form to a level-18 cusp form, with exactly the displayed action on its coefficients at infinity. Given \(D,g,h\), testing the resulting divisibility criterion costs polynomial time in their bit lengths. For a supplied first \(3w-7\) cusp coefficients, the whole reduced basis and its \(U\)-action can also be computed in \(\operatorname{poly}(w)\) bit operations by truncated products and triangular elimination.
