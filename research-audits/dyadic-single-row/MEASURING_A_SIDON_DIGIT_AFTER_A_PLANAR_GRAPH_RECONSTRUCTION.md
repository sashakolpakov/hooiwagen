# A planar congruence and a binary distance certificate for shortest graph words

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\ge8\), and let \(q_0\) be the sum of squared power coefficients. Give the graph \(\Gamma_k=\{(x,y)\in R^2:y=Hx\bmod kR\}\) the sum of the two coefficient norms. The positive dyadic integer \(k\) is binary written. We give a deterministic test on the written unit \(H\bmod k\) that returns the exact first shell when it passes. There are examples with normalized squared minimum of order \(n^{1/4}\) and at least \(2^n\) different residues in each separate projection ball at that grade. The test also works when every digit above the tested binary digit is chosen adversarially.

The signed-support argument and the explicit cyclic Sidon set below previously protected a discriminant graph. The new step reads a coarser planar congruence from the inverse multiplier and proves when the remaining congruence fixes the whole physical first shell. Related searches use an identity prefix or round one projection after listing the other. [Earlier sparse unit construction](../../RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md#a-sparse-unit) · [Identity prefix and remaining congruence](IDENTITY_PREFIX_AND_REMAINING_CONGRUENCE.md) · [Affine Gram rounding across a seam](GRAM_GRADIENT_DECODING_ACROSS_AN_ARBITRARY_SEAM.md)

## Acquiring the planar coordinates

Compute \(H^{-1}\bmod kR\) by integer normal forms, rejecting nonunits for this test. Scan \(M=S^2\mid k\) with \(S\ge128\) dyadic, and put \(\ell=k/M\). Use only \(\ell\ge2\). For the trial require the constant coefficient of \(H^{-1}\bmod M\) to equal \(a=S+1\). Center the remaining coefficients in \([-M/2,M/2)\), obtaining \(g\in R\) of zero constant coefficient. The written modulus gives the exact residual
\[
             H^{-1}=a+g+M\Delta\pmod{kR},\qquad \Delta\in R/\ell R.
\]
Require \(\|g(J)\|_{\rm op}\le2\) in the coefficient norm, for instance by exact positive semidefiniteness of \(4I-g(J)^t g(J)\). For the graph modulo \(M\), use \(u=x-gy\) and write
\[
   \binom{u}{y}=P\binom{l}{m},\qquad
   P=\begin{pmatrix}S+1&-1\\1&S-1\end{pmatrix}.
\]
The columns satisfy \(u=ay\bmod M\) and \(\det P=M\), so this is a bijective integral parametrization packet by packet. In these coordinates \(u-ay=-M m\). The original graph therefore imposes exactly \(m+\Delta y=0\bmod\ell R\).

Write \(A=\left(\begin{smallmatrix}1&g\\0&1\end{smallmatrix}\right)\). The physical map from \((l,m)\) is \(AP\). Both \(A\) and \(A^{-1}\) have operator norm at most three, and \(\|P-SI\|_{\rm op}=2\). In particular every word has physical squared energy at least \((S-2)^2(q_0(l)+q_0(m))/9\). To obtain the complete coarser first shell, right multiply \(AP\) by the integral automorphism \(A^{-1}\) of \(R^2\). This basis is \(SI+F\) with
\[
 F=A(P-SI)A^{-1}
   =\begin{pmatrix}1+g&-(1+g)^2\\1&-(1+g)\end{pmatrix},
 \qquad \|F\|_{\rm op}\le18.
\]
Since \(2(S-18)^2>(S+18)^2\), the shortest words of \(\Gamma_M\) are exactly the cheapest signed coefficient columns of \(SI+F\). Let \(E\) be their common squared cost, obtained by an exact comparison on at most \(4n\) columns. This calculation accounts for terms coupling different coefficient positions through \(g\).

## Reading one bit and excluding all other firsts

Let \(W\subset\mathbb Z/n\) be the support of \(\Delta\bmod 2\), of size \(w\). Check that every nonzero ordered difference of elements of \(W\) occurs at most once. In the binary cyclic ring every nonzero \(b\) then satisfies
\[
                    \operatorname{wt}(b)+\operatorname{wt}(\Delta b)\ge w+1.
\]
In fact for \(h=\operatorname{wt}(b)\le w\), the \(h\) supports of the summands have \(hw\) positions with multiplicity, and each pair overlaps at most once. Binary cancellation loses at most twice the number of pairwise coincidences, so the sum of the two weights is at least \(h(w+2-h)\ge w+1\). For \(h>w\) the input already suffices. This test uses only the displayed digit; any other certified distance bound for this binary graph can replace \(w+1\).

For a word outside \(\ell\Gamma_M\), divide \((l,m)\) by the largest common rational power of two \(2^v\) in its coefficients. Then \(2^v<\ell\). Divide the full residual congruence by \(2^v\) and use its first bit. For the reductions \(l',m'\) one has \(y'=l'+m'\), \(m'=\Delta y'\), and \(y'\ne0\) since \((l',m')\ne(0,0)\). Hence
\[
 w+1\le \operatorname{wt}(y')+\operatorname{wt}(m')
       \le 2(\operatorname{wt}(l')+\operatorname{wt}(m'))
       \le 2(q_0(l)+q_0(m)).
\]
Every word in \(\ell\Gamma_M\) belongs to the original graph. Therefore the strict, measurable inequality
\[
                   \ell^2 E< (S-2)^2(w+1)/18                                     \tag{1}
\]
certifies that *all* original first words are \(\ell\) times the computed coarser first words. The proof also identifies the whole ball below the right side by testing only scaled coarser words. Computing the inverse, trying the \(O(\log k)\) coarse moduli, checking all differences, and finding the coarser firsts take classical polynomial time in the original written size. A failed trial is inconclusive. No primal or dual first vector, shape mask, affine branch or promise on the high digits is needed by a successful trial.

## Growing normalized minimum and the separate projections

Choose an odd prime \(p\in[\sqrt n/8,\sqrt n/4]\) for sufficiently large \(n\), and put \(s_i=2p i+(i^2\bmod p)\) for \(0\le i<p\). These sites are below \(n/2\). Equality of two ordinary differences first forces equality of \(i-j\), since the remainder has absolute value below \(p\). Modulo \(p\), equality of the nonzero differences then gives equality of \(i+j\), fixing the two endpoints. The signed differences lie strictly between \(-n/2\) and \(n/2\), so the same property holds cyclically. Trial division can find \(p\) at polynomial cost. Set \(w=p\), use exactly these bits in \(\Delta\), and allow any higher \(\ell\)-digits. Take \(\ell\) to be the greatest dyadic integer at most \(\sqrt w/16\), \(S\) any dyadic integer at least \(\max(128,2\sqrt n)\), and \(g=X+X^2\). The inverse multiplier \(a+g+M\Delta\) is a unit because it evaluates to one at \(X=1\) modulo two. Its inverse supplies the written \(H\).

The two respective column grades of \(SI+F\) are \((S+1)^2+3\) and \((S-1)^2+21\). Here \(q_0((1+X+X^2)^2)=19\) with no wrap. The second column is uniquely cheapest up to signed rotations. It gives exactly one coarser root orbit with representative \((-(1+X+X^2)^2,S-1-X-X^2)\). In particular \(E<2S^2\), and \((S-2)^2\ge S^2/2\); the choice of \(\ell\) proves (1). The ordinary index of \(\Gamma_k\) in the coefficient cube is \(k^n\), so its squared determinant scale in rank \(2n\) is \(k\). Its normalized minimum is \(\ell E/S^2=\Theta(n^{1/4})\). There are exactly \(2n\) original first words.

The projection to each arm is all of \(R\) and the pure lattice there is \(kR\). Each of the \(2^n\) distinct sign vectors has grade \(n\le\ell^2E\), and they remain distinct modulo \(k\). Thus each arm taken separately has at least that many affordable projected states. Every state extends to an unrestricted graph word; affordability of both arms in a matched word is an additional condition. Only \(2n\) states per arm occur on actual first words in this example. Even the projection ball at the winning first-arm contribution \(19\ell^2\) contains \(2^t\binom nt\) distinct residues at \(t=\lfloor19\ell^2\rfloor\), which is superquasipolynomial. The deterministic certificate avoids listing those marginal alternatives.

For an integer check take \(n=2^{26},p=1031,S=2^{14}\). Enumerating the ordered differences of the 1,031 sites modulo \(n\) gives 1,061,930 distinct nonzero values, exactly \(1031\cdot1030\). Here \(\ell=2\), \(E=268402710\), and (1) reduces to \(19324995120<276957761568\) after multiplication by 18. The resulting first grade is \(1073610840\); the first arm contributes 76. These checks use the Sidon set and the symbolic column formulas, without expanding a degree-\(2^{26}\) Gram or enumerating its first ball.

## Recovering the graph chart on this family

For a hidden marked presentation use the known integral extension search on \(C=L+kL^\#\). In the native chart its index in the coefficient cube equals \(|R/(k,1+H\bar H)|\). Here \(H^{-1}\equiv1+X+X^2\bmod2\). Multiplying by its reciprocal shows the valuation of \(1+H\bar H\) equals that of \(1+(1+X+X^2)(1+X^{-1}+X^{-2})=X^{-2}(X+1)^4\bmod2\). It is precisely four at \(1-X\) for \(n>4\); hence \([R^2:C]=16\) and the discriminant of \(C\) is \(256\). The native Gram has integral content one, so the earlier content test also removes an unknown common rational scale. Its determinant then gives \(k\). [Discriminant, normalization and stable-overlattice search](RANDOM_BALANCED_DYADIC_GRAPHS_WITH_A_PURE_FIRST_SHELL.md#finding-the-axes-from-the-original-marked-gram)

Enumerate the stable unimodular overlattices in \(C^\#/C\) and use the published integral closed-unit-ball algorithm in each one. Verify the cube by requiring an ordinary integral orthonormal basis made of two full root orbits under the given mark. Try the two orbit orders and relative rotations and signs, using all root pairs if desired. In each chart recover the congruence from a lift of the first coordinate generator and verify equality of its full graph to \(L\) by HNF. Apply the measured tests above. A passing chart certifies the complete physical first shell, even if an alternative chart fails. The true cube occurs among the candidates; the norm-one decoding step gives the existing bounded-error quantum strict quasipolynomial acquisition with fixed original-height exponent, including inconclusive attempts. After the chart is known the solver is deterministic and classical. The written hypothesis that at least one chart passes remains necessary for coverage claimed here.
