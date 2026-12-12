# A prescribed dyadic shell on every canonical unitary ideal

Let \(L\) have positive integral unimodular Gram, ordinary dimension \(D=rn\), and an isometric mark \(J\) with \(J^n=-1\) for a power of two \(n\ge2\). Write \(B_L(g)\) for the parity of the number of \(\langle J\rangle\)-orbits of words of squared grade \(g>0\). For \(s\ge1\), \(2^s>D/12\), and every positive odd \(m\),
\[
                    B_L(2^s m)=(r\bmod2)\,\boldsymbol 1_{\{m\text{ is a square}\}} .\tag{1}
\]
For an odd lattice the same assertion holds at \(s=0\) under the same strict inequality. Reading the bit requires only integer comparisons, extracting powers of two and testing for a square. In particular on **every** canonical unitary ideal of dyadic degree \(n\ge8\) there is an odd number of physical root orbits at the prescribed squared grade \(n/8\). At \(n=8\) this grade is one. For \(n\ge16\) it is even.

## Odd and even unimodular lattices

Put \(Z=\sum_{a\ge1}q^{a^2}\) and \(\delta=\sum_{a>0,\ a\ {\rm odd}}q^{a^2}\). For odd \(L\), the theta and shadow calculation gives the following full series in \(\mathbb F_2[[q]]\), taking every positive grade before any restriction to odd exponents:
\[
 \frac{\Theta_L-1}{2n}=(r\bmod2)(Z+Z^2)+\sum_{1\le j\le\lfloor D/12\rfloor} c_j\delta^j .\tag{2}
\]
Indeed in the integral expansion in \(\theta_3,\Delta_8\) the coefficients \(A_j\) for \(j>0\) are multiples of \(2n\) by orbit freeness and triangularity. Every shadow shell is also a union of free root orbits. In decreasing \(j\), its successive leading factors give \(2^{D-12j}A_j\in 2n\mathbb Z\). Thus \(c_j=A_j/(2n)\bmod2\) vanishes above the indicated bound, including for even \(j\). Reduction gives \(\Delta_8=\delta\bmod2\). The terms of orders one and two in \(((1+2Z)^D-1)/(2n)\) both have parity \(r\). All higher orders vanish by \(v_2\binom Dk\ge v_2(D)-v_2(k)\). [Full shadow calculation and normalizations](HECKE_ARITHMETIC_OF_UNIMODULAR_ODD_ORBIT_BITS.md#a-short-initial-segment-using-the-shadow) · [Gaborit, equations (3) and (4)](https://link.springer.com/content/pdf/10.1007/s00013-006-1164-5.pdf#page=2)

For \(j=2^u j'\) with \(j'\) odd, every exponent in \(\delta^{j'}\) is odd. Frobenius makes \(\delta^j=\delta^{j'}(q^{2^u})\), supported entirely at indices of *exact* two-adic valuation \(u\). Meanwhile \(Z+Z^2=\sum_{v\ge0}\delta(q^{2^v})\), by separating each positive integer in the square series into its odd part and a power of two. Thus the subsequence at grades \(2^s m\) with \(m\) odd is the odd series of the polynomial
\[
 (r\bmod2)\delta+
       \sum_{\substack{\ell\ {\rm odd}\\ 2^s\ell\le D/12}}c_{2^s\ell}\delta^\ell . \tag{3}
\]
When \(2^s>D/12\) the sum is empty. At smaller \(s\) only the odd seed indices through \(D/(12\cdot 2^s)\) in this subsequence can be required.

For an even unimodular \(L\), put \(t=q^2\), let \(a=D/8\), and use the triangular level-one basis
\[
 \Theta_L=E_4(t)^a+\sum_{j=1}^{\lfloor a/3\rfloor}
                   A_j E_4(t)^{a-3j}\Delta(t)^j .
\]
Write \(E_4=1+240S\) where \(S=\sum_{m\ge1}\sigma_3(m)t^m\). The positive coefficients of \(E_4^a\) are multiples of \(2n\). After division by \(2n\), only the first binomial term survives modulo two, with coefficient \(240a/(2n)=15r\). For \(k\ge2\) the coefficient \(240^k\binom ak/(2n)\) has valuation at least \(4k+v_2(r)-4-v_2(k)\ge1\). The leading terms \(t^j\) now give \(A_j\in2n\mathbb Z\). Modulo two the cusp terms are powers of \(\delta(t)\) of degree at most \(D/24\). In the original \(q\) variable each term is supported at valuation \(1+v_2(j)\), so none contributes when \(2^s>D/12\). At \(q^{2^s m}\), \(s\ge1\), the remaining \(\sigma_3(2^{s-1}m)\) is odd precisely when \(m\) is square, by counting odd divisors. This proves (1) in the even case. [Nebe, level-one theta basis and Eisenstein expansion](https://www.math.rwth-aachen.de/~Gabriele.Nebe/talks/lat1op.pdf#page=27)

## A short list containing a primitive occupied grade

For a canonical unary \(I\bar I=R\), the unique dyadic place is conjugation invariant, so \(I_2=R_2\). A lift in \(I\) of \(1\bmod 2R_2\) has odd coefficient grade. The metric is integral unimodular and \(r=1\). Since \(n/8>n/12\), (1) gives \(B_I(n/8)=1\) for \(n\ge8\). On any family satisfying \(\mu(I)\ge c n\), this particular occupied grade is within the factor \(1/(8c)\) of the minimum. In particular the statement applies to the exponentially predominant high-minimum classes without recognizing a special split-prime presentation. [Integral metrics and the high-minimum class count](../../IDEAL_CLASS_MINIMUM.md)

There is also a primitive-word statement. Let \(i=J^{n/2}\). Multiplication by \(1+i\) commutes with \(J\), doubles squared grade, and bijects \(L\) with its image. The orbit parity at \(2^j\) outside \((1+i)L\) is therefore \(B_L(2^j)+B_L(2^{j-1})\), using zero for the nonintegral predecessor of grade one. Summing from \(j=0\) through a forced positive dyadic grade telescopes to one. In the unary case an explicitly named list of dyadic grades between one and \(n/8\) thus contains a shell with an odd number of Gaussian-primitive orbits. If a bound \(\mu(I)\ge cn\) is supplied, one may discard the grades below \(cn\), leaving \(O(1+\log(1/c))\) entries. A primitive word here lies outside \((1+i)L\).

## A known residue for some words of the prescribed grade

On every canonical unary input with \(n\ge16\), the orbit count at \(g_*=n/8\) is odd even inside \(\pi^{n/4-1}I\), where \(\pi=1-\zeta_{2n}\). This specifies the first \(n/4-1\) zero dyadic digits of some word at this grade. The sublattice has index \(2^{n/4-1}\).

Let \(M_k=\pi^k I\) for \(1\le k<n/2\). This lattice is even, has Gram determinant \(2^{2k}\), and satisfies \((1+i)M_k^\#=M_{n/2-k}\) as fractional ideals. Since this last lattice is even, twice the squared grade of each dual word is even. Hence the level divides two. Write \(t=\exp(2\pi i z)\) and use exponents \(q_0(x)/2\). The theta series has weight \(n/2\) and trivial character on \(\Gamma_0(2)\) by the square determinant and \(8\mid n\). Poisson summation for the weight-normalized Fricke involution \(W_2:z\mapsto-1/(2z)\) gives
\[
                \Theta_{M_k}|W_2=2^{n/4-k}\Theta_{M_{n/2-k}} .
\]
Indeed multiplying the dual by \(\sqrt 2\) is isometrically equivalent to multiplying by \(1+i\), and the covolume of \(M_k\) is \(2^k\). [Theta modularity and its level](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_40) · [Poisson transformation for lattice theta series](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/706405466608AF9B501BCCD7A5A09452/9781009401586c2_104-175.pdf/modular_stuff.pdf#page=32)

Use the integral weight-four forms
\[
 B(t)=\frac{E_4(t)-E_4(t^2)}{240},\qquad F(t)=\frac{16E_4(t^2)-E_4(t)}{15}.
\]
They start with \(t\) and \(1\), respectively. The transformations of \(E_4(z)\) and \(E_4(2z)\) give \(B|W_2=F/64\) and \(F|W_2=64B\). For \(a=n/8\), the \(a+1\) forms \(F^{a-j}B^j\) give a basis in the required weight. Their leading powers are \(t^j\), and the valence bound at infinity is \((n/2)[\mathrm{SL}_2(\mathbb Z):\Gamma_0(2)]/12=n/8\). In the corresponding expansion of \(\Theta_{M_k}\) the coefficients \(A_j(k)\) are therefore integral and \(A_0(k)=1\). [Finite-index valence formula](https://www.sas.rochester.edu/mth/sites/doug-ravenel/otherpapers/fritz2.pdf#page=142)

With \(S=\sum_{v\ge1}\sigma_3(v)t^v\), one has \(F=1-16S(t)+256S(t^2)\). The positive coefficients of \(F^a\) are divisible by \(2n\), and after division their series reduces to \(S(t)\bmod 2\). For \(k'\ge2\), the binomial terms vanish after division and reduction since \(4k'+v_2(a)-v_2(k')>v_2(2n)\). Root freeness and triangularity give \(2n\mid A_j(k)\) for every \(j>0\). Comparing the basis expansions after Fricke gives
\[
                64^{a-2j}A_j(k)=2^{n/4-k}A_{a-j}(n/2-k).
\]
At \(j=a/2=n/16\) the factor on the left is one. For \(k<n/4\), the coefficient \(A_{a/2}(k)/(2n)\) is therefore even. Also \(B=S(t)-S(t^2)\equiv\delta(t)\bmod 2\), since the odd coefficients are detected by an odd-square test and every even coefficient vanishes modulo two. The only \(j>0\) that can contribute to the normalized coefficient of \(t^{(n/16)m}\) for odd \(m\) is \(j=a/2\), by its two-adic valuation and the bound \(j\le a\). Thus for \(1\le k<n/4\) only the \(F^a\) term contributes, with parity \(\sigma_3((n/16)m)\equiv\boldsymbol1_{\{m\text{ square}\}}\). The case \(m=1\) proves the stated restriction of the prescribed shell.

## Odd grades on a polynomial list of lattices of the original ring rank

Fix \(g_*=n/8\). A word of this grade has a unique valuation \(v_\pi(x)=k+hn/2\) with \(0\le k<n/2\), \(h\ge0\), and \(h\le\log_2 g_*\), since \((1+i)^{-h}x\in I\) has positive integral grade \(g_*/2^h\). The valuation of \(I\) itself at \(\pi\) is zero. On \(S_{k,h}=\pi^{k+hn/2}I\), put
\[
 c_{k,h}=(1+i)^{-h-1}\prod_{\{j:\ {\rm bit}_j(n/2-k)=1\}}(1-\zeta_{2n}^{2^j}).
\]
Each numerator factor generates the dyadic ideal of valuation \(2^j\). The denominator has valuation \((h+1)n/2\). Thus \(c_{k,h}S_{k,h}=I\), and its house is at most \(n\,2^{-h/2}\). A word of \(S_{k,h}\) has exactly the named valuation if and only if \(q_0(c_{k,h}x)\) is odd. Indeed the parity map of the coefficient metric on \(I_2=R_2\) is coefficient sum modulo two, with kernel \(\pi R_2\).

Use the positive integral invariant metric
\[
             Q_{k,h}(x)=A q_0(x)+q_0(c_{k,h}x),\qquad A=2n^3.
\]
For positive odd \(e<A\), its shell at \(Ag_*+e\) consists precisely of the words with the two grades \(g_*,e\) in that order. A larger first grade already costs too much, and at any smaller first grade the second is at most \(n^2g_*<A\). Consequently the XOR of the scalar orbit bits at these explicit **odd** grades over all \(k,h,e\) equals **one**. This partitions actual words of a single prescribed shell into full rotation orbits. At \(n\ge16\) one may also restrict the XOR to \(k+hn/2\ge n/4-1\) by the preceding result. There are polynomially many counting targets on lattices of the original unary ring rank. The sublattices and metrics can be written using the original Gram and the scalar mark in polynomial bit time. Each positive target is within a factor \((g_*+1)/\mu(I)\) of its own minimum, since \(Q_{k,h}\ge A q_0\) on a sublattice of \(I\). The aggregate gives no individual vector or positive index.

## Physical counts and the information in even grades

For a physical check, the exact split-neighbor dynamic program on the degree-32 canonical ideal above \(p=193\) with root \(94\) gave \(73{,}152\), \(2{,}422{,}429{,}632\) and \(1{,}060{,}794{,}207{,}488\) words at grades four, eight and twelve. Division by \(64\) gives parities \(1,1,0\). The same source has zero orbit parity at **every odd grade**. At degree 64, the neighbors \((257,9)\) and \((641,243)\) give \(12{,}360{,}119{,}168\) and \(10{,}794{,}104{,}704\) words at eight. At degree 128, \((257,3)\) gives \(23{,}977{,}952{,}192{,}719{,}641{,}251{,}584\) at sixteen. Each last count has odd quotient by its rotation order. [Exact integer program](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-theta/solver.py)

Two canonical examples distinguish even-grade information from the actual minimum. In degree 64, the split neighbors \((1153,1096)\) and \((10369,4379)\) have positive-grade counts through four of \((0,0,128,8960)\) and \((0,0,0,768)\). Their minima are three and four. The even bits through \(64/12\) are the identical bits at two and four, both zero. In (2) the only even positive exponents \(j\le64/12\) are two and four, whose coefficients are determined by these two measurements. The two inputs thus have identical even-grade orbit parity at **every** numerical height. These counts were checked with the same exact split-neighbor program. Orthogonal field extension to degree \(64e\), for dyadic \(e\), preserves both minima and the entire normalized series modulo two: if \(\Theta=1+128Z_0\), each term of order \(j\ge2\) in \(((1+128Z_0)^e-1)/(128e)\) vanishes modulo two by \(v_2\binom ej\ge v_2(e)-v_2(j)\).

Equation (1) gives the parity on the whole shell. To locate a word using successive coordinate restrictions, one still needs parity on the restricted pieces. Those restrictions need not preserve unimodularity or the scalar action. Likewise the odd-grade tagged decision reduction evaluates a different lattice and cannot substitute this class-independent even bit for its input-dependent queries. [Tagged parity and recovery of an individual word](SEARCH_FROM_ONE_BIT_OF_ODD_ORBIT_COUNTS.md)
