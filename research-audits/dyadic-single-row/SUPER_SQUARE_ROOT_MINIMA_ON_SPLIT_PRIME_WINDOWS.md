# A minimum above the square-root scale from two split-prime windows

Alexander Kolpakov

For some absolute \(\delta>0,C\), at every sufficiently large dyadic degree \(n\) one can construct an integral unimodular cyclotomic ideal lattice with normalized squared minimum \(\Theta(n^{1/2+\delta})\), compute its complete shortest shell, and transport it to an arbitrary supplied marked basis of the same instance. Construction and recovery are deterministic and take \(n^C\operatorname{poly}(\beta_{\rm in})\) bit operations for written bit length \(\beta_{\rm in}\). The ordinary ideal class has trivial Galois stabilizer.

The construction uses the reciprocal lower-prime pair and consecutive checks of the earlier Vandermonde theorem. The extra estimate counts how often a small real lower-field symbol can appear in a fractional competitor. It bounds the number of preimages of a polynomial obtained by inverse Fourier transformation at the poles. A split prime in a specified interval tunes the lower ideal to the resulting scale. [Vandermonde switch shells](../../VANDERMONDE_SWITCH_SHELLS.md) · [Denominator energy gap](../../SHARP_DENOMINATOR_ENERGY_GAP.md) · [Prime twists and hidden marked readout](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md)

## A check on a specified prime

Fix a dyadic \(m\ge4\) dividing \(n\), set \(e=n/m\), \(R_j=\mathbf Z[\zeta_{2j}]\), \(K_j=\mathbf Q(\zeta_{2j})\). Write \(\zeta=\zeta_{2n}\), \(\eta=\zeta^e\), and \(q_j(x)=\operatorname{Tr}_{K_j/\mathbf Q}(x\bar x)/j\) for squared coefficient grade. For \(p\equiv1\bmod 2n\) prime pick a primitive \(2n\)-th root \(\omega\) modulo \(p\), with \(\beta=\omega^e,\ \theta=\omega^{2m}\). Define
\[
 D=(p,\eta-\beta)(p,\eta-\beta^{-1})\subset R_m,\qquad
 u=p^{4/m},\qquad E=\min_{0\ne z\in D}q_m(z).
\]

These factors are distinct and \(ND=p^2\). The field norm and AM–GM give the lower bound in
\[
                               u\le E\le 4m u.                       \tag{1}
\]
For the upper bound, two coefficient vectors with entries between zero and \(\lceil p^{2/m}\rceil\) coincide modulo \(D\). Their nonzero difference costs at most \(m\lceil p^{2/m}\rceil^2\). Similarly every nonzero element of \(D^{-1}\) has squared norm at least \(1/u\).

Above \(\beta\) take the sites \(\omega\theta^l\) for \(1\le l\le E+1\), and above \(\beta^{-1}\) take \(\omega^{-1}\theta^l\) for \(1\le l\le E\). Let \(S\) be the product of the corresponding prime ideals of \(R_n\), and \(I=S/\bar S\). Require \(2(E+1)<e\). Then the positive sites and their reciprocals are disjoint, \(I\bar I=R_n\), and \(D R_n\subseteq I\subseteq D^{-1}R_n\). In the canonical coefficient metric \(I\) is integral unimodular and has squared determinant scale one.

Put \(d=m/2\). The sufficient condition for the complete shortest shell is
\[
 2\big(2m(E+1)+1\big)\left(1+4\sqrt{2Eu/e}\right)^d<e .              \tag{2}
\]
These comparisons are exact in fixed algebraic degree for fixed \(m\).

Write \(x=\sum_{j=0}^{e-1}\zeta^j x_j\) with \(x_j\in D^{-1}\). The block grades sum. If \(x\in I\) is nonintegral with \(q_n(x)\le E\), then \(y=px\) is integral and nonzero modulo \(pR_n\). Its only possible nonzero evaluations modulo \(p\) are at the negative sites in \(\bar S\). Write \(y_j=p x_j\). For \(r_+=\omega,\ r_-=\omega^{-1}\), evaluation gives
\[
 y(r_\pm\theta^i)=\sum_{j=0}^{e-1}r_\pm^j y_j(\beta^{\pm1})\theta^{ij}.
\]
Invert this transform. With \(T_j=\omega^j\), the sum of the two lower evaluations has the form
\[
 \begin{split}
 \big(p(x_j+\bar x_j)\big)(\beta)&=y_j(\beta)+y_j(\beta^{-1})=F(T_j),\\
 F(T)&=\sum_{l=1}^{E}c_l T^{2ml-1}
                   +\sum_{l=1}^{E+1}c'_l T^{2ml+1}.                  \tag{3}
 \end{split}
\]
The coefficients are \(e^{-1}y(\omega\theta^{-l})\) and \(e^{-1}y(\omega^{-1}\theta^{-l})\) respectively. Reciprocation takes a positive site to index \(-l\) in the opposite fiber. The factor \(r_\pm^{-j}\) in Fourier inversion supplies the offsets \(-1,+1\). Some coefficient is nonzero because evaluations outside the poles vanish. The exponent sets are disjoint modulo \(2m\), and all exponents are positive. Thus \(F\) is nonconstant, and each scalar value occurs at at most \(2m(E+1)+1\) of the distinct \(T_j\).

At least \(e/2\) blocks satisfy \(q_m(x_j)\le 2E/e\). For each, \(w_j=x_j+\bar x_j\) belongs to \(D^{-1}\cap K_m^+\), with \(q_m(w_j)\le8E/e\) since conjugation is an isometry. This lattice has real dimension \(d\) and minimum squared separation at least \(1/u\). Disjoint balls of half that separation show that at most \((1+4\sqrt{2Eu/e})^d\) possible \(w_j\) lie in the indicated ball. Each yields one scalar \((pw_j)(\beta)\), also when that scalar is zero. Equation (3) bounds the number of covered positions by the product of this count and \(2m(E+1)+1\), contradicting (2). Hence every \(x\in I\) through grade \(E\) is integral.

Such a word has at most \(E\) nonzero integral blocks. In each positive fiber the \(E\) consecutive zeros of \(x(r_\pm\theta^l)\) force \(x_j(\beta^{\pm1})=0\) for every \(j\), by the invertible Vandermonde matrix on the occupied \(\theta^j\). Thus \(x_j\in D\). The converse inclusion \(D R_n\subseteq I\) yields
\[
         \mu(I)=E,\qquad
         \operatorname{Min}(I)=\{\zeta^j z:0\le j<e,\ z\in\operatorname{Min}(D)\}.    \tag{4}
\]

## Choosing the prime at fixed lower degree

There is an effective absolute \(C_0\) such that for every sufficiently large dyadic \(n\) and \(X\ge(2n)^{C_0}\), the interval \([X,2X]\) contains a prime \(1\bmod 2n\). Apply the effective Chebotarev theorem to \(\mathbf Q(\zeta_{2n})/\mathbf Q\) and the identity class, using the entire abelian Galois group as the subgroup in Theorem 1.4. Its fixed field is \(\mathbf Q\) and the maximum character conductor is \(2n\). The primitive real characters have conductor dividing 8. Their finitely many \(L\)-functions are nonvanishing at one, so none has a real zero in the shrinking exceptional interval at large \(n\). For \(x\ge(2n)^{C_0}\) the theorem gives the cumulative split-prime count \(\operatorname{Li}(x)/n\) with relative error \(O(\exp(-c\log x/\log(2n))+\exp(-c\sqrt{\log x}))\). Choose \(C_0\) so this error is below \(1/10\). Subtract the counts at \(X\) and \(2X\). [Thorner–Zaman, Theorem 1.4 and (1-11)](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)

Choose a fixed dyadic \(m>8(C_0+1)\) and put
\[
       a=\frac{d+2}{2(d+1)}=\frac12+\frac1{m+2},\qquad
       c_m=\frac1{1024m^2},\qquad X=(c_m e^a)^{m/4}.
\]
Then \(\log X/\log(2n)\to ma/4>C_0\). Scan the indicated progression between \(X\) and \(2X\), testing primality and finding a primitive root of order \(2n\) by exhaustive field scan. Everything costs \(n^{O_m(1)}\), and the rational exponents in the two endpoints permit integer-power comparisons. The resulting \(u\) satisfies \(c_m e^a\le u\le2c_m e^a\). In particular \(E=o(e)\).

Here are explicit checks on (2). Since \(E\ge1\), \(2m(E+1)+1\le5mE\le20m^2u\). By (1),
\[
 4\sqrt{2Eu/e}\le B_m u/\sqrt e,\qquad B_m=8\sqrt{2m}\le16m .
\]
For large \(e\), \(u/\sqrt e\to\infty\). The left side of (2) is at most
\[
 40m^2 (2B_m)^d\,u^{d+1}e^{-d/2}
 \ \le\ 80m^2 c_m(64m c_m)^d e\ < e ,
\]
where \(a(d+1)-d/2=1\). Thus (1) and (4) give normalized minimum \(\Theta_m(n^{1/2+1/(m+2)})\).

## Ordinary class and acquisition from the input

The selected positive support has odd cardinality \(2E+1\). The Galois group acts freely on the split primes and every nonidentity element has even order. Thus no such element preserves the positive support. If \([I]\) were fixed by \(\sigma\ne1\), the nontrivial ideal \(I/\sigma I\) would be principal and unitary, and would have denominator norm at most \(p^{\,2(2E+1)}\). Every totally positive real unit of this dyadic cyclotomic field is a square, so a generator can be rescaled by a real unit to give \(b\bar b=1\). Then \(q_n(b)=1\) and its denominator is nontrivial, but \(2(2E+1)\log_2 p=o(n)\), contradicting the sharp denominator bound \(\log_2 N\operatorname{den}(b)\ge n/4\). This proves the trivial ordinary stabilizer, including against extension up to principal scaling from any proper subfield. [Unit-signature proof](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md#ordinary-ideal-class-and-its-full-stabilizer) · [Sharp denominator bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

In the coefficient chart compute \(D,E\) and all shortest vectors of \(D\) by ordinary fixed-dimensional SVP and CVP. For example one closest representative per class modulo \(3D\) recovers all vectors through \(E\) by strict separation. Equation (4) returns all original words. For a hidden marked input extract its fractional ideal chart \(J\) and positive weight \(\alpha\) by the cyclic mark basis and rational trace pairing. Enumerate the split \(p\) in the specified interval and all order-\(2n\) roots \(\omega\), reconstructing each model \(I\) and checking the displayed guards. Decide and compute \((v)=J/I,\ v\bar v=1/\alpha\) after checking the corresponding ideal norm equality. A hit maps every word in (4) into the physical input and verifies the entire isometry. If a positive rational overall squared scale \(\lambda\) is allowed, recover it as the positive rational \(n\)-th root of the Gram determinant and use \(\lambda/\alpha\) as target. The number of trials, bit sizes of the prime products, and ideal and metric operations are polynomial in \(n,\beta_{\rm in}\) for this one fixed \(m\). On an arbitrary input a failed search reports no occurrence in this bank. [Lenstra–Silverberg, deterministic prescribed generation](https://arxiv.org/pdf/1706.07373#page=2)

## An exponential family with a common shortest shell

Keep both core windows. In the positive \(\beta\) fiber take the optional indices \(E+2,\ldots,E+1+2\lfloor E/2\rfloor\). Partition them into consecutive pairs and independently insert both sites of a pair or neither. An accepted pole now has \(l\le 2E+1\) in (3). The exponent signs and distinction modulo \(2m\) are unchanged, and the new degree bound \(2m(2E+1)+1\) is at most twice the bound in (2). The displayed constant \(80m^2c_m(64mc_m)^d\) is less than \(1/2\), so the same calibration still excludes all nonintegral words through \(E\). For sufficiently large \(n\) the longer windows remain disjoint from all their reciprocals. Every mask contains the original positive checks and retains \(D R_n\), proving exactly (4).

This gives \(2^{\lfloor E/2\rfloor}\) pairwise distinct ordinary ideal classes. A quotient for two different masks is a nontrivial unitary fractional ideal whose denominator norm has logarithm \(O(E\log p)=o(n)\). If it were principal, unit normalization and the denominator bound at grade one would give a contradiction, exactly as above. Each single mask still has an odd number of positive sites and trivial class stabilizer.

Given the coefficients, or a specified mask and an equivalent marked input, construction, validation and complete physical readout remain deterministic polynomial time. For a hidden unreported mask the earlier reference-ideal lemma prices the full search. Let \(I_0\) be the core ideal, let \(T_{\rm all}\) be the product of all optional positive sites, and put \(F=I_0T_{\rm all}\). For any chosen optional product \(T\) the actual ideal is \(I_T=I_0T/\bar T\), and \(F/I_T=(T_{\rm all}/T)\bar T\) is an integral ideal of norm \(p^{2\lfloor E/2\rfloor}\). Its norm to the power \(2/n\) tends to one. For any fixed \(1<c_*<2\) the reference lemma therefore supplies a list containing a true chart in bounded-error quantum \(2^{O(\log^2 n)}\operatorname{poly}(\beta_{\rm in})\) time at large \(n\). In each returned chart compute and verify all local orders, the allowed paired choices and literal ideal equality, then apply (4). Failed prime and root trials are charged using the lemma's norm guard. This use of optional switches and a single reference for a hidden pool follows the earlier switch-shell construction. [Optional switch families](../../VANDERMONDE_SWITCH_SHELLS.md#hidden-shortest-vector-search-at-polynomially-growing-normalized-minimum) · [One reference ideal recovers a hidden chart](../../HIDDEN_SIGNED_IDEAL_SVP.md#one-reference-ideal-recovers-a-hidden-chart)
