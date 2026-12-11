# Nonzero folded offsets at a strict affine pole

Alexander Kolpakov

There are nonprincipal split primes in every sufficiently large dyadic degree for which a deterministic algorithm computes both original squared minima and their ties in \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) time. The fixed affine pole strictly beats the homogeneous minimum. Both minima divided by \(p^{2/n}\) grow as \(\Theta(\log n)\), and the prime can exceed any prescribed binary cutoff. A short homogeneous anchor determines the direction of a folded equation. Every affine minimum needs a nonzero change to its baseline offset. The algorithm obtains progressions of possible changes from the given prime. This combines the small-cofactor prime, the deepest dyadic shell, and the lifted folded-window search. [Small split ideal with growing minimum](STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md#unlisted-nonprincipal-examples-with-growing-normalized-score) · [Deepest-shell construction](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#constructing-strict-inputs-and-measuring-their-minima) · [Folded windows with unknown digits](CLASSICAL_FOLDED_WINDOW_SEARCH_AT_COMPILER_PRECISION.md#allowing-a-progression-of-unknown-offsets)

## A strict pole with a growing minimum

Let \(R=\mathbb Z[\zeta]\), with \(\zeta\) of order \(2n\), let \(\pi=1-\zeta\), and use squared coefficient length \(q_0\). Choose a split prime \(p_0=\exp(\Theta(\log^2 n))\) avoiding the norm divisors of all nonzero integral words through \(c\log n\), and any prime \(A\mid p_0\) in \(R\). The cited deterministic quasipolynomial construction gives a nonprincipal \(A\) with \(u=\mu(A)=\Theta(\log n)\). For the first \(s\) with \(\binom ns>p_0\), two size-\(s\) subsets collide modulo \(A\), giving \(u\le2s=O(\log n)\). During generation, enumerating signed sums through \(2s\) gives the whole first shell. Take \(j\) deepest such that \(\pi^j A\) contains a first word \(w\). Then \(0\le j<n\) since \(\pi^n A=2A\) as ideals, and nonzero words of \(\pi^{j+1}A\) have integral grade at least \(u+1\).

Narrow-sample \(P=(p,\zeta-a)=(f)\pi^{j+1}A\), \(p>p_0\). The fractional multiplier has

\[
Y^2=|Nf|^{2/n}=\left(\frac p{2^{j+1}p_0}\right)^{2/n},
\qquad (1-\varepsilon)Y^2\le|\rho f|^2\le(1+\varepsilon)Y^2
\]

at every embedding. The ordinary ideal class of \(P\) equals that of \(A\), as the two remaining factors are principal. Take \(\varepsilon\le\min(2^{-n-8},1/[16(u+1)])\) and \(\sqrt n/(2Y)\le1/(16\sqrt{u+1})\). Increase the lower prime cutoff to meet the determinant tests below. These additional logarithmic thresholds are polynomial in \(n\). Prime generation uses zero-error expected polynomial time in the written parameters after constructing \(A,j\). The solver receives just \(n,p,a\). [Narrow prime sampler](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

Pole words are exactly integral \(z=\pi^{-1}+fy\) with \(y\in\pi^jA\), since their condition is \(\pi z-1\in P\). The nonzero class of \(fw\in\pi^{-1}P/P\) maps to the nonzero class in \(\pi^{-1}R/R\), both groups having order two. Hence \(z_*=\pi^{-1}+fw\) is integral. Using \(\|\pi^{-1}\|=\sqrt n/2\) gives

\[
 q_0(z_*)/Y^2\le\big(\sqrt{(1+\varepsilon)u}+\sqrt n/(2Y)\big)^2
 <(1-\varepsilon)(u+1)\le\mu(P)/Y^2 .
\]

The homogeneous witness \(\pi fw\) costs at most \(4(1+\varepsilon)Y^2u\). Every pole word has length at least \(Y\sqrt{(1-\varepsilon)u}-\sqrt n/2\), since \(y=0\) would give a nonintegral word. These inequalities and \(1\le p^{2/n}/Y^2\le4p_0^{2/n}\) give the two normalized minima.

## Recovering a fractional chart and an anchor

Fix \(M_*=\exp(C\log^2 n)\) large enough for the construction. Try each degree-one split prime \(A\) above \(p_0\le M_*\), \(p_0\ne p\), and \(0\le j<n\). Set \(U=P/(\pi^{j+1}A)\), \(D=(NU)^{2/n}\). In \(U\bar U\) apply LLL and nearest plane to \(D'\cdot1\), where \(D'\) is rational and \(|D'-D|<2^{-n-6}D\). Every nonzero element has length at least \(D\) by ideal norm and AM–GM. On the true chart \(D=Y^2\) and Parseval gives \(\|f\bar f-D\|\le\varepsilon D\), within the guaranteed radius \(2^{-(n+1)/2}\lambda_1(U\bar U)\) even after rounding \(D\). Require that the result \(h=\bar h\) be totally positive with \((h)=U\bar U\). Use deterministic prescribed generation and check \((f)=U,\ f\bar f=h\). The fractional ideal clears by \(2p_0\) since \(2p_0R\subset\pi^{j+1}A\); use \((2p_0)^2h\) in the integral call. Any two solutions differ by a signed root. [Fractional Babai and prescribed generation](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#recovering-and-checking-the-scalar-from-the-prime) · [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

Take the least dyadic \(d\ge4\log(p_0)/\log n\), computable by integer powers. Skip \(d<4\) or \(d\nmid n\). On the family \(d=\Theta(\log n)\) and \(n^{1/4}<p_0^{2/d}\le n^{1/2}\). The standard field \(F=\mathbb Q(\zeta^{n/d})\) contains \(E=\operatorname{Fix}(\sigma)=\mathbb Q(\sqrt{-2})\) for \(\sigma(\zeta)=\zeta^3\). The contracted ideal \(A\cap F\) has index \(p_0\) in the lower integer ring. Its power coordinates retain their lengths in \(K\). Norm and Hermite bounds give

\[
 p_0^{2/d}\le\mu(A\cap F)\le d\,p_0^{2/d}.
\]

Compute a shortest \(v\) there by ordinary rank-\(d\) SVP. The anchor \(g=2fv\) belongs to \(P\). On the family its length is \(o(\sqrt n\,p^{1/n})\), so it fits the native Hermite cap although it can be longer than the winning words. Choose a site \(P'\notin\{P,\sigma P\}\) above \(p\) and form

\[
 \ell(x)=(\sigma g)(P')\,x(P')-g(P')\,(\sigma x)(P').
\]

Require a nonzero row, trying at most \(n\) sites obtained from \(a\). On the family request \(p>(d\,p_0^{2/d})^{n/2}\), so \(p\nmid Nv\), and \(f\) has just its native zero above \(p\). For \(f\zeta^i\), evaluate the numerator \(2p_0 f\zeta^i\) and divide its residue by \(2p_0\). For \(\pi^{-1}\) use \(2\pi^{-1}=\sum_{i<n}\zeta^i\). All denominators used at the reading sites are invertible.

## Menus and certification

Compute \(s\) from the trial bound \(p_0\), skipping if it does not exist. Put \(b=q_0(f)/2\), \(B=32bs\), \(K_0=49s\). Require \(b\le\rho h\le4b\) at every embedding and \(bs\ge n/4\). Every pole word through \(B\) has integral \(y=(z-\pi^{-1})/f\) of length

\[
 \|y\|\le(\sqrt B+\sqrt n/2)/\sqrt b\le(\sqrt{32}+1)\sqrt s .
\]

For homogeneous words take \(y=z/f\in\pi^{j+1}A\) and omit \(\sqrt n/2\). Thus all these \(y\) have at most \(K_0\) occupied coefficients, each of absolute value at most \(\lfloor\sqrt{K_0}\rfloor\). For each support of size at most \(\min(K_0,n)\) offer the progression

\[
 \ell(z)=\ell(c)+\sum_{i\in S}\ell(f\zeta^i)t_i,\qquad
 |t_i|\le\lfloor\sqrt{K_0}\rfloor,\qquad c=\pi^{-1}\ \text{or}\ 0 .
\]

Use the lifted-digit folded-window algorithm at \(H=\lceil\sqrt B\rceil\) and the native RHS \((1-a)^{-1}\) or zero. Require its height inequalities (3), tested at the largest support size, and skip a failed chart. On the family the first inequality needs only \(\log p=O(n\log n)\). In the second, \(H^{2n}\le (C'\sqrt n)^{2n}p^2\) against \(p^3\); the remaining log loss is \(O(n^2\log n+n\log n\log\log n)\). A sufficiently tall polynomial-bit prime passes. The same tests and time limits apply on all false charts. Check every returned point for integrality, the native equation, exclusion of zero where required, and \(q_0(z)\le B\). The projected affine lattice can contain additional genuine words with other offsets.

Require a nonzero homogeneous result through \(B\) to accept the chart. The least homogeneous grade is then \(\mu(P)\). The least affine result gives the affine minimum, or an empty affine result certifies that it exceeds \(B\). Every physical word through \(B\) supplies its own digits to one of the searched supports. The true chart accepts because \(\pi fw\) costs at most \(16bu\le B\). To obtain all tied minima in a projected slice, take a closest representative in every class modulo three times its direction lattice and retain the minimizing grades. Distinct tied closest words in one class would give a strictly cheaper integral interior third. For punctured homogeneous search the zero residue contains no shortest nonzero word. Deduplicate the resulting physical words. If no chart passes, report no certificate.

On the family every winning affine numerator \(y\) is outside \(F\), since \(K_0<\mu(A\cap F)\) for sufficiently large \(n\). In particular \(z-\pi^{-1}\notin Eg\). Even the modular baseline fails on every winner. If \(\ell(z)=\ell(\pi^{-1})\), the folded determinant on \(g\) and \(2(z-\pi^{-1})\) vanishes at \(P'\). The second vector is \((2/\pi)(\pi z-1)\in P\), and the anchor is also in \(P\), and their lengths are at most \(8\sqrt n\,p^{1/n}\) on the family. Request unary test (1) of the folded-window theorem at this larger cap. Its two native prime divisors and the extra site force the determinant to vanish in \(K\), so the ratio belongs to \(E\), contradicting \(y\notin F\). This proves that a nonzero change of offset is required at the original nonzero target.

Scanning primes and residues through \(M_*\) costs \(M_*^{O(1)}\operatorname{poly}(\beta)\), including rejected trials. All lower dimensions tested are \(O_C(\log n)\). There are \(n^{O_C(\log n)}\) supports and each lifted solve has ordinary rank \(O_C(\log n)\). Normal forms, rational target approximations and ideal data have polynomial bit length, including failed prescribed-generation trials. Directly enumerating integral \(y\) through \(K_0\) and checking \(c+fy\) gives another solver at the same asymptotic price. The folded search demonstrates acquisition beyond the calibration line. General coverage by such menus remains open.
