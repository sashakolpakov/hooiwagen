# Recovering a level-one lattice theta series from one fixed interior value

Alexander Kolpakov

There is an explicitly computable constant \(y_*>1\) with the following property. For every even positive definite unimodular lattice of ordinary rank \(D\), its theta value at \(iy_*\), supplied to a specified polynomial number of bits after the binary point, determines its entire theta series. Extraction takes deterministic polynomial bit time using only the rank and this single approximate value. The temperature and Gram stay fixed. Computing the value at that precision from a marked Gram is NP-hard under a deterministic one-query reduction, even on free dyadic lattices of field rank four with a supplied complete first shell. The reduction concerns later grades. [Hard level-one prefixes](LEVEL_ONE_THETA_PREFIX_HARDNESS.md)

## Integer coordinates

Use \(q=e^{2\pi i\tau}\) and \(\Theta_L(q)=\sum_{v\in L}q^{\|v\|^2/2}\). Write \(D=8a>0\), \(k=\lfloor a/3\rfloor\), and normalize \(E_4=1+240q+\cdots\), \(\Delta=q+\cdots\). The theta series has weight \(4a\) and level one. A basis is \(B_j=E_4^{a-3j}\Delta^j\), \(0\le j\le k\), by the dimension formula and the distinct leading terms \(q^j\). The integral unitriangular coefficient matrix gives
\[
       \Theta_L=E_4^a P(S),\qquad S=\Delta/E_4^3=1/j(\tau),
       \qquad P(T)=\sum_{j=0}^k c_j T^j\in\mathbb Z[T].
\]
Here \(j(\tau)\) denotes the modular invariant with leading term \(q^{-1}\). [Stein, *Modular Forms, A Computational Approach*, chapter 2](https://www.wstein.org/books/modform/modform/level_one.html)

Compute \(B_j\bmod q^{k+1}\) using \(E_4=1+240\sum_{m\ge1}\sigma_3(m)q^m\) and \(\Delta=q\prod_{m\ge1}(1-q^m)^{24}\). Take \(M\ge1\) to be the maximum absolute coefficient in these truncations, including 1. Packing disjoint balls of radius \(1/\sqrt2\) around the lattice points of length at most \(\sqrt{2k}\) bounds their count by \((1+2\sqrt k)^D\). Put \(U=(2k+3)^D\) and \(H=U(1+M)^{k+1}\). Triangular subtraction gives \(|c_j|\le U(1+M)^j\le H\). Computing this bound costs polynomial time in \(D\). For example, the sums of absolute coefficients of the truncated \(E_4,\Delta\) are bounded by \(1+240(k+1)^5\) and \(2^{24k}\) respectively. The first bound uses \(\sigma_3(m)\le m^4\), and both bounds multiply under the required truncated powers.

## A fixed point

Set \(b_0=32,\ b_{i+1}=b_i^2\), and \(s_*=2^{-12}+\sum_{i\ge0}2^{-b_i}\). Choose \(q_*\in[1/4096,1/2048]\) with \(S(q_*)=s_*\), and put \(y_*=-\log(q_*)/(2\pi)\). The interval specifies a unique root. Indeed \(S(q)<q\), and on this interval
\[
 \frac{S(q)}q\ge\frac{1-24q/(1-q)}{(1+240q/(1-16q))^3}>0.7 .
\]
These comparisons bracket \(s_*\). Logarithmic differentiation gives
\[
    \frac{qS'(q)}{S(q)}\ge1-\frac{24q}{(1-q)^3}-\frac{720q}{1-32q}>0.62 .
\]
For the product estimate use \(\prod_m(1-q^m)^{24}\ge1-24\sum_m q^m\). For the derivative estimates use \(m^u\le 2^{u(m-1)}\) and \(\sum_{m\ge1}m q^m=q/(1-q)^2\). Thus \(S'\) is bounded away from zero. The sparse binary sum, modular series with geometric tail bounds and interval bisection compute \(q_*,E_4(q_*)\) to \(t\) bits in polynomial time in \(t\). If a bisection comparison is ambiguous, its function-error interval and the derivative bound give an interval for the root. Numerically \(y_*\approx1.2889460834\).

## Signed-coefficient recovery

Take the first \(b=b_i\ge4(k+\lceil\log_2(H+1)\rceil+2)\) and write the truncation of \(s_*\) through bit \(b\) as \(p/2^b\). The numerator \(p\) is odd and \(0<s_*-p/2^b<2^{1-b^2}\). The successive-squares rule makes \(b\) at most the larger of 32 and the square of the required threshold. Thus \(t=bk+3\) is polynomial in \(D\). On \([0,1/2]\), \(|P'|\le4H\). Multiply the approximation to \(P(s_*)\) of absolute error at most \(2^{-t}\) by \(2^{bk}\) and round. The scaled error from truncating \(s_*\) is less than \(8H2^{bk-b^2}<1/8\), and the supplied numerical error adds at most \(1/8\). The resulting integer is exactly
\[
                         Z_k=2^{bk}P(p/2^b).
\]
Recover \(c_i\) as the centered residue of \(Z_i p^{-i}\bmod 2^b\), using \(2^b>2H\). Replace \(Z_i\) with \((Z_i-c_i p^i)/2^b\) and proceed downward. Every modular inverse exists. The degree-zero case also follows by rounding.

For an evaluator supplying the raw \(\Theta_L(iy_*)\), request absolute error at most \(2^{-(t+2)}\). The divisor \(E_4(q_*)^a\ge1\) is public. Since \(|P(s_*)|\le2H\), a certified approximation to the divisor of relative error at most \(2^{-(t+4)}/(H+1)\) suffices to meet the required normalized accuracy by interval division. Its integer part has \(O(D)\) bits. This accounts for all auxiliary precision.

## Consequences for the first minimum

The recovered polynomial gives the first occupied positive grade of any even unimodular lattice by expanding through \(D/2\). Minkowski's theorem applied to cubes of radius \(1+\epsilon\) in the supremum norm gives a nonzero vector of squared Euclidean length at most \(D\) by letting \(\epsilon\downarrow0\). This computation yields the minimum length. Finding a particular shortest vector in the written basis requires additional input-dependent information. The bounded-minimum search-to-decision reduction supplies such a search with adaptive level-one queries, including for even unimodular sources. [Bounded-minimum search reduction](../../BOUNDED_MINIMUM_FREE_EVEN_DECISION.md)

On the hard rank-four output \(\Gamma_L\), expansion through the polynomial cutoff \(E\) gives \(F_L^{2t_0}\bmod q^{E+1}\), where \(t_0\) is the public conductor multiplier and \(F_L=\sum_{x\in L}q^{\|x\|^2}\) uses the source coefficient norm. Its constant term is 1. Triangular extraction of its formal \(2t_0\)-th root gives \(F_L\bmod q^{E+1}\), and the designated source annulus in this prefix decides Independent Set. The reduction uses **one fixed-point query on one Gram**. Its shortest vectors are supplied independently of the answer. A polynomial-precision evaluator with quasipolynomial running time would put NP in quasipolynomial time in the corresponding computational model. [Level-one transfer, equation (1)](LEVEL_ONE_THETA_PREFIX_HARDNESS.md) · [Source annulus and its endpoints](HOMOGENEOUS_ANNULUS_THETA_HARDNESS.md)

The level-one hypothesis matters if the decoder receives only the rank and the scalar. In degree four let \(J\) be the negacyclic signed shift and \(G_h=2hI+J+J^\top\) for integers \(h\ge3\). These primitive even marked Grams have squared minimum \(2h\). The axes attain it and every integer vector of coefficient norm squared at least two costs at least \(4(h-1)>2h\). At the same \(y_*\), comparison with the product Gaussian for \(2(h-1)I\) gives \(0<\Theta_{G_h}(iy_*)-1=O(\exp(-2\pi y_*(h-1)))\). For consecutive exponentially large \(h\), the minima differ while the two values admit the same approximation to any prescribed polynomial number of bits in the written height. The written Grams themselves distinguish these examples. A uniform algorithm for the original task may use that information directly. [Scale-dependent theta readout](FIXED_NOME_RADIX_AUDIT.md) · [The weaker logarithmic observable](LEADING_THETA_EXPONENT.md)

A finite decoding check used the theta series of three copies of the Leech lattice. At \(b=1024\), 3,075 bits of normalized absolute precision recovered \((1,-2160,1555200,-373248000)\), the coefficients of \((1-720S)^3\). This checks extraction for a known form. The cost of evaluating the form of an arbitrary input Gram remains part of the supplier problem.
