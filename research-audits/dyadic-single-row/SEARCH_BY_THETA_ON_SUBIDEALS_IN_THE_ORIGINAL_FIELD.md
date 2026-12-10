# Recovering a shortest word by theta queries on subideals in the original field

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge2\), \(R=O_K\), and \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/n\). Let \(I\) be a fractional ideal with a positive integral Gram for \(q(x)=\operatorname{av}(\alpha x\bar x)\), where \(\alpha\in K^+\) is totally positive. Write \(B\) for a known integer upper bound on the squared minimum \(\mu\), with **\(B=n\) on every integral unimodular unary input**. This includes an arbitrarily presented canonical unitary ideal \(I\bar I=R,\ \alpha=1\).

One original shortest vector can be recovered from unshifted scalar theta values on **integral subideals of \(I\)**. Every query uses the original field, mark and weight \(\alpha\), at the single temperature \(i(n+1)/n\). More precisely its lattice is \(kDI\), where \(k\) is a common positive integer and \(D\subseteq R\) an integral ideal. The number of scalar evaluations, their requested fractional precision and every queried minimum are bounded by polynomials in \(n,B\). The remaining work is polynomial in \(n,B\) and the original written bit length, with verified quantum integer factorization. With a factorization of the selected cofactor ideal, the rest of the reduction is classical deterministic.

The support-function ascent and the subsequent greedy prime restrictions follow the bounded-minimum and original-field decision reductions. The added point is the realization of every support-function value on a principal subideal \((M-a)I\). This permits the full search, including allocation, using only subideals with the **unchanged** metric. Such subideals can have nontrivial determinant. An evaluator limited to canonical unitary classes does not automatically answer these calls. [Bounded support-function ascent](../../BOUNDED_MINIMUM_FREE_EVEN_DECISION.md) · [Original-field allocation](../../INVARIANT_SEARCH_TO_VALUE.md#recovery-in-the-original-field) · [Fixed-temperature decisions by scaling](SEARCH_FROM_SCALED_CONGRUENCE_THETA_VALUES.md)

## Measuring a support function with a square

For \(x\in I\), put \(h(x)=\alpha x\bar x\). Its \(j\)-th power-basis coefficient is \(\operatorname{av}(\zeta^{-j}h(x))\), the original integral Gram pairing of \(x\) and \(\zeta^j x\). Thus \(h(x)\in R^+\), and each coefficient has magnitude at most \(q(x)\) by Cauchy–Schwarz. More generally \(H=\alpha I\bar I\subseteq R\) by the same pairing with two different words and their rotations. In the unimodular model \(H=R\), since the coefficient trace pairing makes \(R\) selfdual and the dual of \(I\) in this metric is \(\alpha^{-1}\bar I^{-1}\). Given only an ordinary marked basis, recover \(I,\alpha\) by using the orbit of a nonzero vector as a rational field chart and solving the trace pairing. All these bases have polynomial written bit length. [Marked field coordinates](../../INVARIANT_SEARCH_TO_VALUE.md)

Set \(r=n/2-1\). A first profile is uniquely determined by \(h_0=\mu\) and \(v=(h_1,\ldots,h_r)\in[-\mu,\mu]^r\cap\mathbb Z^r\). Realness gives \(h_{n-j}=-h_j\) and \(h_{n/2}=0\). For an integer weight vector \(w\in[-\mu,\mu]^r\), define

\[
 a_w=\sum_{j=1}^r w_j(\zeta^j+\zeta^{-j}),\qquad
 A=2rB,\qquad M=8(B+1)(A+1)^2,\qquad b_w=M-a_w .
\]

Every embedding of \(a_w\) has magnitude at most \(A\), and \(\operatorname{av}(a_w h(x))=2w\cdot v\) on the first shell. All first words in \(b_wI\) are \(b_w x\) for an original first word \(x\), because

\[
       (M-A)^2(\mu+1)>(M+A)^2\mu.
\]

Among the original firsts the exact objective is \(M^2\mu-4M w\cdot v+q(a_w x)\). Its last term belongs to \([0,A^2B]\subset[0,M/8)\). Consequently each winner maximizes \(w\cdot v\), and a single value \(E_w=\mu(b_wI)\) determines the support function

\[
       S(w)=\max_{x:\,q(x)=\mu} w\cdot v(x)
          =\operatorname{round}\big((M^2\mu-E_w)/(4M)\big).
\]

Start at \(w=0\) and consider neighbors \(w\pm e_j\) in the box. Move whenever the integer \(2S(w)-\|w\|^2\) strictly increases. For any active maximizer \(v\), if \(v_j\ne w_j\), the neighbor in the direction of \(v_j\) improves the potential by at least \(2|v_j-w_j|-1\). The potential starts at zero and is bounded by \(r\mu^2\) because \(2w\cdot v-\|w\|^2\le\|v\|^2\). Thus at most \(rB^2\) moves and \(1+2r(rB^2+1)\) support evaluations suffice. At termination **every active profile equals \(w\)**. We now know the entire \(h\), the scalar \(b=b_w\), and its attained grade \(E_b\). The case \(r=0\) uses the empty box and \(h=\mu\).

## Converting the profile to an original word

Form the integral ideal \(C=(h)H^{-1}\). For every \(x\) on the selected profile the integral cofactor \(F_x=(x)I^{-1}\) satisfies \(F_x\bar F_x=C\). Factor \(C\) and verify the product. Begin with \(J=R\), and for each prime \(\mathfrak p\mid C\) try \(J\mathfrak p\), up to \(v_{\mathfrak p}(C)\) factors at that site. Accept exactly when \(bJ\mathfrak p I\) contains a nonzero word through the unchanged grade \(E_b\). A test therefore asks for a source triple \((D,I,\alpha)\) with \(D=(b)J\mathfrak p\) and its original norm. Every successful test retains an actual \(bI\)-winner of profile \(h\).

At the end let \(x\in JI\) be any survivor after dividing by \(b\). For each \(\mathfrak p\), either the known upper bound for \(v_{\mathfrak p}(F_x)\) was reached or a further factor already failed on a superset of the terminal survivors. Thus \(F_x=J\), even when different orientations were viable before the cuts. Use deterministic prescribed generation on \(JI\) with absolute square \(h/\alpha\). The resulting \(x'\) generates \(JI\), lies in \(I\), and has verified grade \(\mu\) in the original Gram. The division by \(\alpha\) matters after a weighted chart change. One representative suffices for this search result. [Prescribed generator and prime-by-prime proof](../../INVARIANT_SEARCH_TO_VALUE.md#recovery-in-the-original-field)

## Uniform numerical and bit bounds

Let \(g=(NH)^{1/n}\ge1\), the squared determinant root of \(I\). Indeed the ordinary covolume is \(NI\,(N\alpha)^{1/2}\) in the coefficient normalization. Positivity and AM–GM give \(NC\le(\mu/g)^n\), so at most \(n\log_2(2B)\) prime restrictions are tried. Every tested \(J'\), including a failed extension, divides \(C\). Its induced squared determinant root is \(g(NJ')^{2/n}\le\mu^2/g\). Minkowski's cube bound and the house estimate for \(b\) give

\[
      \mu(bJ'I)\le (M+A)^2 n B^2 .
\]

Thus even a negative instance has a polynomially bounded actual minimum before the common scaling. Ideal factorization uses verified quantum factoring of the rational norm and polynomial-time finite-field factorization (expected time is sufficient) at odd primes, plus the unique known prime at two. All ideal norms, numerators, denominators, HNF bases and original Gram restrictions have bit lengths polynomial in the written input, \(n\), and \(\log(2B)\).

For explicit oracle parameters set \(U=n(M+A)^2B^2\), \(c=n\lceil\log_2(4U+12)\rceil+6\), \(k=\lceil\sqrt c\rceil\), and \(P=8Uk^2+10\). This choice uses the initial bound \(B\) throughout. On any queried \(T\subseteq I\), with \(u=\exp(-\pi(1+1/n)k^2)\), the contribution strictly above \(j\), divided by \(u^j\), is less than \(1/16\) for every \(1\le j\le U\). The packing proof in the fixed-temperature reduction applies with \(1+2\sqrt{j+t}\le(2U+5)2^t\). Each scalar value to absolute error \(2^{-P}\) therefore determines the minimum by comparison of \(\Theta_{kT}-1\) with \(u^j/2\), using ordinary polynomial-bit comparisons. This covers \(T=I\) for initial \(\mu\), all \(b_w I\), and all allocation tests. Even after scaling, the actual minimum is at most \(k^2U\). The number of evaluations is at most \(3+2r(rB^2+1)+n\log_2(2B)\). In particular arbitrarily large coordinate denominators in a unimodular chart do not change any numerical oracle budget.

## An exact small check

Take \(n=8\), \(\alpha=1\), \(I=(17,\zeta-3)\). Exhausting the ternary coefficient arrays through grade three gives two groups of sixteen firsts. Their \((h_0,h_1,h_2,h_3)\) are \((3,1,0,1)\) and \((3,-1,1,-1)\). At \(B=3\) the construction uses \(M=11552\). For \(w=(1,0,1)\), direct negacyclic multiplication gives the two scaled grades \(400253708\) and \(400438544\), respectively. Rounding the smaller gives \(S(w)=2\) and the first profile. Representatives \(1-\zeta^4-\zeta^5\) and \(1-\zeta-\zeta^6\) each have absolute norm 17. This example checks the normalization factor four on a nonunimodular source with competing profiles.
