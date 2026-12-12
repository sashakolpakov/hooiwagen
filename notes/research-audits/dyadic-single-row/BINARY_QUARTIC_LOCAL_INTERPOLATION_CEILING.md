# Local interpolation bounds the radius of binary quartic-tag certificates

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta)\), with \(\zeta\) of order \(2n\), \(n\ge16\) a power of two. Put \(R=\mathbb Z[\zeta]\) and \(H=\operatorname{Gal}(K/\mathbb Q(i))\). The automorphism \(\tau(\zeta)=\zeta^{-3}\) generates \(H\) of order \(n/2\). Choose any other generator or the same generator \(\sigma\). For a fractional ideal \(I\) and totally positive \(\alpha\in K^+\), put \(q(x)=\operatorname{av}_\eta\eta(\alpha x\bar x)\), with squared determinant scale \(g=\operatorname{GM}_\eta\eta(\alpha)(NI)^{2/n}\). All logarithms are natural unless a base is displayed.

For \(W(x)=x^3\tau(x)\), take any nonempty support \(A\subseteq\{0,\ldots,d\}\), \(d\ge1\). A vector \(F\in K^A\) belongs to \(M_A\) exactly when
\[
      \sum_{a\in A} F_a W(x)^a(\sigma W(x))^{d-a}\in R\qquad(x\in I).
\]
This includes all simultaneous integer-valued divisions on the actual ideal. The sparse homogeneous construction equips column \(a\) at embedding \(\eta\) with squared weight \(h_{\eta,a}=(4a)!(4(d-a))!/\bigl(\eta(\gamma)^a\eta(\sigma\gamma)^{d-a}\bigr)\), where \(\gamma=\alpha^3\tau(\alpha)\). Its test at squared radius \(B\) is \(\lambda_A(2B)^{4d}<(4d)!\), where \(\lambda_A\) is the minimum normalized squared determinant scale of a positive-rank submodule of \(M_A\). When the test passes, a first-term equation and the quartic inverse give subfield lines to optimize. [Quartic tag and its inverse](../../ROTATION_INVARIANT_QUARTIC_TAG.md) · [Exact subfield-line readout](QUARTIC_TAGS_ON_SUBFIELD_LINES.md)

**Theorem.** Put \(j_0=\lceil\log_2(n/10)\rceil\), \(J=\lfloor d/(2n)\rfloor\), and \(H_J=\sum_{k=1}^J1/k\), with \(H_0=0\). If \(d<3^{n/4-2}/8\), every passing test satisfies
\[
  \log(B/g)<\frac{(20+5j_0)\log 2}{2n}
                  +\frac{3\log(d+1)H_J}{8n}.                         \tag{1}
\]
The certified radius is at most \((1+o(1))g\) when \(\log(d+2)=o(\sqrt n)\), uniformly over all supports, fractional ideals, metrics of the stated form and choices of generator. Passing at \(B\ge Cg\), for any fixed \(C>1\), requires numerical degree at least \(\exp(\Omega_C(\sqrt n))\). At \(B/g\ge c n\) it requires \(\exp(\Omega_c(\sqrt{n\log n}))\). Degrees outside the explicit hypothesis already exceed these lower bounds for sufficiently large \(n\). There are polynomial-bit canonical unimodular examples with \(\mu/g\ge c n\). On these inputs the test cannot certify the first minimum at quasipolynomial numerical degree, even with full support. [High-minimum unary ideals](../../IDEAL_CLASS_MINIMUM.md)

## Interpolation on the original fractional ideal

Write \(D_0=I^3\tau(I)\) and \(T_a=D_0^a(\sigma D_0)^{d-a}\). At a rational prime \(\ell\) choose \(c\) generating \(I\otimes\mathbb Z_\ell\) on every local factor. For a unit \(u\in(R\otimes\mathbb Z_\ell)^\times\) set \(t=W(u)/\sigma W(u)\). Evaluations at \(cu^j\), \(0\le j<|A|\), are integral at each place by density and continuity. The proof may choose a different \(u\) for each target place.

Divide the \(j\)-th evaluation by the unit \((\sigma W(u))^{jd}\). The result is \(\sum_a C_a(t^a)^j\) where \(C_a=F_aW(c)^a(\sigma W(c))^{d-a}\); the multiplier of \(F_a\) generates \(T_a\) locally. Apply the coefficients of \(\prod_{b\ne a}(X-t^b)\) to these rows. This gives an integral \(C_a\prod_{b\ne a}(t^a-t^b)\). For distinct nodes a local denominator exponent for \(F_aT_a\) is therefore at most
\[
                 \sum_{b\in A\setminus\{a\}} v_{\mathfrak p}(t^{|a-b|}-1).
                                                                        \tag{2}
\]
Normalize \(v_{\mathfrak p}(\mathfrak p)=1\). The resulting integral denominator ideals \(\Delta_a\) give \(M_A\subseteq\bigoplus_a T_a^{-1}\Delta_a^{-1}\). Write \(L_a=n^{-1}\log N\Delta_a\).

## Odd places

Let \(q_\ell=\ell^f\) be the residue cardinality and \(f_0\in\{1,2\}\) the residue degree of the Gaussian prime below it. For an \(H\)-orbit of \(b\) places, \(bf/f_0=n/2\). All odd places are unramified. Write \(\tau=\sigma^h\) for an odd \(h\). The multiplicative exponent operator giving \(t\) is \((3+\tau)(1-\sigma)\).

* If \(b\ge4\), the local coordinates entering \(t\) have positions \(0,1,h,h+1\bmod b\) and coefficients \(3,-3,1,-1\). A position with coefficient \(1\) or \(-1\) occurs just once. For \(h=1\bmod b\) use \(h+1\), for \(h=-1\bmod b\) use \(h\), and in the other cases both work. Vary that coordinate and set the others to one. A field isomorphism and exponent \(1\) or \(-1\) give every target local unit.
* If \(b=1\), the residue image of \(1-\sigma\) is the norm-one group over \(\mathbb F_{\ell^{f_0}}\), of order \(M=(\ell^f-1)/(\ell^{f_0}-1)\), by cyclicity of finite field units. The next exponent is \(3+\ell^j\) for \(0\le j<f\). Its gcd with \(\ell^f-1\) is at most \(\min(3+\ell^j,1+3\ell^{f-j})\le4\ell^{f/2}\), by multiplying by \(\ell^{f-j}\) modulo \(\ell^f-1\). The cyclic image therefore has order at least \(\ell^{f/2-f_0}/4\).
* If \(b=2\), prescribe the residues of \((1-\sigma)u\) to be \(v\) of relative norm one at the target and one at the other place. This tuple is in the product-ring norm kernel. The image is this kernel: the fixed units have cardinality \(\ell^{f_0}-1\), and the norm onto these units is surjective by varying a single residue. Since \(\tau\) exchanges the places, the values of \(t\) include all \(v^3\) at the target. Its cyclic residue image has order at least \(M/3\).

For \(b=1,2\) the order is greater than \(d\) under (1), using \(f=(n/2)f_0/b\). Choose an element of that order in the image, and lift its input unit. Then (2) costs zero. For \(b\ge4\) choose \(t\) to be a Teichmüller lift of a residue generator times \(1+\ell\). Its contribution at difference \(l>0\) vanishes unless \(q_\ell-1\mid l\), and otherwise equals \(1+v_\ell(l)\), by the binomial theorem.

For fixed \(a\) include every difference on either side, through lengths \(a\) and \(d-a\). Among \(1,\ldots,m\), multiples of \(q_\ell-1\) contribute at most \(\lfloor m/(q_\ell-1)\rfloor\ell/(\ell-1)\) by the factorial valuation formula and \(\ell\nmid q_\ell-1\). The normalized cost at this rational prime is at most \(d\log(\ell)\ell/[(q_\ell-1)(\ell-1)]\), as the residue degrees sum to \(n\). Each odd residue field contains a primitive \(2n\)-th root, so \(q_\ell=1+2nj\). Distinct rational primes give distinct prime powers. Summing through \(q_\ell-1\le d\) gives
\[
                  L_{a,\mathrm{odd}}/d\le3\log(d+1)H_J/(4n).        \tag{3}
\]

## A dyadic unit with controlled powers

At the unique dyadic place let \(\pi=1-\zeta\), so \(v_\pi(2)=n\), and take \(u=1+\pi^3\). For \(\sigma=\tau\) we have \(t=u^3/[(\tau u)^2\tau^2u]\). Modulo \(\pi^{11}\) work in \(\mathbb F_2[T]/(T^{11})\), \(T=\pi\). The exponents \(-3\) and \(9\) on \(1+T\) give
\[
       \tau T=T+T^4+T^5+T^8+T^9,\qquad \tau^2T=T+T^8+T^9.
\]
The numerator expands to \(1+T^3+T^6+T^9\), and the denominator adds precisely \(T^{10}\). Thus \(v_\pi(t-1)=10\). For any generator \(\sigma=\tau^r\) with \(r>0\) odd, the required ratio is the product of the first \(r\) conjugates of \(W(u)/\tau W(u)\). Their first nonzero coefficients after subtraction of one agree, since the residue field is \(\mathbb F_2\). The depth remains ten.

Write \(m_j=v_\pi(t^{2^j}-1)\). Expanding the square gives \(m_j=10\cdot2^j\) through \(j=j_0\) and \(m_j=m_{j_0}+(j-j_0)n\) thereafter. Equality \(10\cdot2^j=n\) cannot occur. An odd extra exponent preserves valuation. For every \(M\ge0\),
\[
 \sum_{l=1}^M v_\pi(t^l-1)
 \le M\left(m_0+\sum_{j\ge1}2^{-j}(m_j-m_{j-1})\right)
 \le (20+5j_0)M .
\]
The first \(j_0\) increments each contribute five and the remaining tail contributes \(n/2^{j_0}<10\). Apply the bound to both sides of \(a\) in (2). The dyadic residue field has order two, giving
\[
                 L_{a,2}/d\le(20+5j_0)\log(2)/n.                     \tag{4}
\]

## The Hermitian comparison

Give the coefficient-ideal supermodule the same diagonal norm as \(M_A\). The squared scale of coordinate \(a\) is
\[
           (4a)!(4(d-a))!\,g^{-4d}\exp(-2L_a).
\]
For each rank-\(j\) submodule project onto a nonzero \(j\)-column minor over \(K\). This projection decreases archimedean volume, while its image is contained in the product of the corresponding coordinate ideals. The normalized squared determinant scale is at least the smallest coordinate scale. This argument includes nonfree submodules. The inequality \(\binom{4d}{4a}\le2^{4d}\) now makes \(\log(B/g)<\max_a L_a/(2d)\) necessary for the strict factorial test. Equations (3) and (4) prove (1).

A certificate using additional information about the actual affordable words, different Galois columns or a different shortest-word criterion needs a separate evaluation analysis. The result bounds this selection rule and its stated numerical degree budget. It gives no runtime lower bound for unrestricted SVP.
