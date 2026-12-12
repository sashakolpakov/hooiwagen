# A Gram quadratic with a local shortest-word ratio and no global root

Let \(K=\mathbb Q(\zeta_{2n})\) for dyadic \(n\ge8\), \(R=O_K\), \(F=K^+\), \(\pi=1-\zeta_{2n}\) and \(\gamma(\zeta)=\zeta^5\). A unary marked input in a written field chart consists of a fractional ideal \(I\) and a totally positive weight \(\alpha\in F\), with squared norm \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n\). Suppose \(I_{(\pi)}=R_{(\pi)}\), which is directly testable. Use \(1\) as the local basis in this fixed ambient chart. The following trial obtains its coefficients solely from the original Gram:
\[
                       P_\alpha(T)=T^2-\alpha/(\gamma\alpha).
\]
The constant is a dyadic unit because \(\gamma\) fixes the unique place above two. On the family below, this polynomial has no root in \(K\) and at least \(2^n\) roots at the full local precision. Two lower-precision residues suffice to recover an original optimizer. The family includes sources of normalized minimum \(n^{1-o(1)}\). The covered word is the unrotated representative in the construction. An independent original-metric test then certifies its complete orbit.

## The two trials

Take \(M_0\) to be a power of two greater than \(2n\), let \(M=M_0^2\), and write \(J=v_\pi(M_0)=n\log_2 M_0\). Given \(I,\alpha\), compute the constant of \(P_\alpha\) modulo \(M\) by local ideal arithmetic. Find the length-\(J\) prefixes of its roots modulo \(\pi^{2J}\). The ramified digit algorithm constructs at most two candidate prefixes without listing full roots. Here is the argument for this quadratic. At a current \(j\)-digit prefix \(a\), divide \(P_\alpha(a+\pi^j T)\) by its coefficient content at \(\pi\), and reduce modulo \(\pi\). For \(j<J\) the content valuation is at most \(2j<2J\) by monicity. Continue on each root digit in \(\mathbb F_2\), charged to its multiplicity in the normalized reduction. At a digit of multiplicity \(m\), the Taylor coefficient of degree \(m\) is a unit before substituting \(\pi T\), and every coefficient of degree \(>m\) after that substitution has valuation \(>m\). Thus the next normalized reduction has degree at most \(m\). This bounds the total number of candidates per depth by two and retains every true prefix. All calculations have polynomial bit cost in \(n,\log M\) and the source bits. [General polynomial and coupled relations](DYADIC_POLYNOMIAL_RELATIONS_FOR_ORIGINAL_SHORTEST_WORDS.md)

For each returned scalar \(s\bmod M_0\), run the original-metric dyadic decoder on \(\gamma z=sz\bmod M_0\) in \(I\). Concretely, in the marked pair \(I\oplus\gamma I\) of respective weights \(\alpha,\gamma\alpha\), the congruence \(y=sx\bmod M_0\) defines a rank-two lattice of squared determinant scale \(M_0g\), where \(g=\operatorname{GM}(\alpha)(NI)^{2/n}\). Its canonical prefix through \(2ng\) is proper. A hit puts a pair \((z,\gamma z)\) of grade \(2\mu\le2ng\) in it. Intersect the resulting \(K\)-line with the semilinear graph to obtain a line over \(\operatorname{Fix}\gamma=\mathbb Q(i)\), and minimize in the original metric there. An empty prefix or graph intersection is discarded. Each trial has the fixed-rank expected quantum quasipolynomial cost of the canonical filtration, including incorrect trials. Alternatively choose \(M_0>2^{(n+1)/2}n\) and use the classical polynomial-bit LLL implementation per scalar. This increases \(\log M\) to \(O(n)\) when taking the least qualifying dyadic power. A single captured first word suffices for optimization. [Direct dyadic decoder](ONE_DYADIC_ADDRESS_IN_THE_ORIGINAL_MARKED_LATTICE.md)

## Generating the source and preserving its actual minimum

Choose a public reference weight \(\alpha_*\in F\) for which the exact first shell of \(R\) consists of all \(2n\) signed powers of \(\zeta\). The ordinary cube works in every degree. For a growing sequence the certified Fourier multiplier construction on cubes gives such weights, with polynomial written height and normalized minimum \(n^{1-o(1)}\). Its pure packets retain the full lower root shell and the mixed packets have strictly larger grade. The reference is used in construction and in the optional certificate below. Forming the trial \(P_\alpha\) uses neither it nor a generator of \(I\). [Fourier amplification](FOURIER_AMPLIFICATION.md)

Let \(\mu_*=q_{\alpha_*}(1)\). Clear the rational entries of its coefficient Gram by an integer \(L\ge1\), so every other nonzero grade is at least \(\mu_*+1/L\). Set \(\eta=1/[8(L\mu_*+1)]\). Choose a completely split rational prime \(p_0\) and one place \(P_0\) above it. The least-prime bound in the progression \(1\bmod 2n\), with trial division and a scan for a root of exact order \(2n\), supplies the entire auxiliary data in polynomial time in \(n\). [Explicit split-prime search](UNITARY_PRIME_TWISTS_OF_ORTHOGONAL_PACKETS.md)

Make a totally positive real weight \(\alpha_0\) close to \(\alpha_*\) with \(\alpha_0\equiv1\pmod{M}\) and \(\alpha_0\equiv1\) at every \(p_0\)-place. Write \(d=n/2\) and use the integral basis \(1,s_j=\zeta^j+\zeta^{-j}\) for \(1\le j<d\) of \(O_F\); it follows by pairing coefficients in \(R\) under conjugation. Coefficientwise rounding in this basis has error of house at most \(d\). For a sufficiently large positive odd \(D\) coprime to \(p_0\), use
\[
     \alpha_0=1+\frac{Mp_0}{D}\,
                 \operatorname{round}_{O_F}\!\left(\frac{D(\alpha_*-1)}{Mp_0}\right).
\]
If \(a_*>0\) is a certified lower bound on all embeddings of \(\alpha_*\), taking \(D>4dMp_0/(\eta a_*)\) bounds the relative error by \(\eta/4\). A lower bound with polynomial bit length follows by clearing the denominator of \(\alpha_*\) and bounding the other conjugates in its nonzero integral norm. Integers of the form \(1+2p_0 k\) supply all sufficiently large sizes for this choice.

Keep a separate perturbation \(t=1+(Mp_0/D')s_1\), with \(D'\) again positive odd and coprime to \(p_0\). Choose \(D'>8Mp_0/\eta\), so \(|\sigma t-1|<\eta/4\). Here \(t\) is not \(\gamma\)-fixed. Require \(\gamma(\alpha_0t)\ne\alpha_0t\) as well. At most one candidate \(D'\) can fail: the fixed subfield of \(\gamma\) in \(F\) is \(\mathbb Q\), and two distinct failures would imply that both \(\alpha_0\) and \(\alpha_0s_1\) are rational. In particular
\[
               1-\eta\ <\ \sigma(\alpha_0t/\alpha_*)\ <\ 1+\eta
                        \quad\text{for every real embedding }\sigma .
\]

Choose any \(b\in1+4O_F\bmod M\). By ordinary CRT compute an integral \(w\) congruent to \(b\) modulo \(M\), to \(p_0\) modulo \(P_0^2\), and to \(1\) modulo \(P'^2\) at every other place \(P'\mid p_0\). Since the prime splits completely, coefficient representatives modulo \(Mp_0^2 R\) suffice. In particular \(v_{P_0}(w)=1\), \(w\) is a unit at all its other \(p_0\)-places and at \(\pi\), and its written bit size is polynomial. Give the solver only the original chart
\[
                             I=wR,\qquad \alpha=\frac{\alpha_0t}{w\bar w}.
\]
For any power \(\epsilon\) of \(\zeta\), the word \(\epsilon w\) costs at most \((1+\eta)\mu_*\), and all these costs are equal. For every nonzero \(z\in R\) outside the root orbit, \(wz\) costs at least \((1-\eta)(\mu_*+1/L)>(1+\eta)\mu_*\). These comparisons prove the exact first shell before any decoding. The normalized minimum changes from its reference value by a factor between \((1-\eta)/(1+\eta)\) and its reciprocal. All source and generation operations have bit lengths polynomial in \(n,\log M\) and the reference bits.

## Why the Gram relation hits

In the ambient dyadic unit chart, \(w\equiv b\equiv\bar w\bmod M\), and \(\alpha_0t\equiv1\bmod M\). For \(v=\gamma w/w\) it follows that
\[
        v\equiv\bar v\bmod M,\qquad
        v^2\equiv v\bar v
            =\frac{\gamma(w\bar w)}{w\bar w}
            \equiv\frac{\alpha}{\gamma\alpha}\pmod M .
\]
At the odd place \(P_0\), the valuations of \(\alpha_0t\) and all its conjugates are zero. The ideals \(P_0,\bar P_0,\gamma^{-1}P_0,\bar\gamma^{-1}P_0\) are distinct since \(n\ge8\) and the prime is completely split. Therefore \(v_{P_0}(\alpha/(\gamma\alpha))=-1\). The exact quadratic has no root in \(K\). Moreover \(\alpha/(\gamma\alpha)\) differs in \(K\) even from \(\gamma(w\bar w)/(w\bar w)\), by the nontrivial factor \(\alpha_0t/\gamma(\alpha_0t)\). The congruence alone captures \(w\).

Every full root \(u\bmod M\) yields at least \(2^n\) different roots \(u+(M/2)e\), indexed by \(e\bmod 2R\), since \(4\mid M\). At the shorter precision the two actual residues \(v,-v\bmod M_0\) are distinct and the digit tree has room for no others. The marked or classical decoder thus returns a first word. Other rotations need not satisfy the displayed quadratic. To certify all ties, for a returned \(x\) check \(I=xR\) by integer normal form and the embedding inequalities \(1-\eta<\sigma(\alpha x\bar x/\alpha_*)<1+\eta\) exactly. The same strict grade gap then proves that precisely the \(2n\) rotations of \(x\) attain the source minimum. Every generated input passes. The two trials on a general input give genuine competitors, with optimality conditional on a hit or a successful independent certificate.

The Gram carries information beyond a shared local ideal \(I_{(\pi)}=R_{(\pi)}\). To quantify this, vary \(b\) through \(1+4O_F\). At each level \(2\le j<\log_2 M_0\), multiplying \(b\) by \(1+2^j z\) leaves earlier bits fixed and changes the next bit of \(\gamma b/b\) by \((\gamma-1)z\bmod 2\). The inclusion \(O_F/2O_F\to R/2R\) is injective by saturation. In the integral real basis above the constant is fixed and contributes no rank. Modulo two the remaining \(d-1\) pair coordinates are permuted under multiplication of indices by five, up to sign. Their \(\log_2 n-1\) orbits are indexed by the two-adic order of \(j\), because \(5,-1\) generate the units of every dyadic modulus. The rank on this part is \(n/2-\log_2 n\). Successive layers therefore give at least \((M_0/4)^{n/2-\log_2 n}\) distinct unrotated directions. The complete first-shell direction sets are translates by the same group of at most \(2n\) values \(\gamma\epsilon/\epsilon\), and such translates are equal or disjoint. For \(M_0>2n\), a ratio bank independent of the varying source chart and Gram would need \(n^{\Omega(n)}\) entries to hit every member. A single source-dependent quadratic supplies the two required trials. The construction uses a known reference shell; stronger global generator tests can also apply on particular instances. Universal coverage for arbitrary marked inputs remains open.

For a small exact example take \(n=8\), \(M_0=32\), \(M=1024\), \(p_0=17\), \(P_0=(17,\zeta-3)\), \(\alpha_0=\alpha_*=1\), \(D'=17\cdot2^{18}+1\) and \(b=1+4(\zeta+\zeta^{-1})\). Take \(w=9217+1028\zeta-4\zeta^7=b+1024(9+\zeta)\). Its only vanishing site above \(17\) is \(3\); the lift of that root modulo \(289\) is \(224\), where \(w(224)=68\bmod289\). The proof uses precisely these valuations. The CRT residues \(p_0\) and \(1\) above \(p_0\) can each be multiplied by a local unit. Exact negacyclic multiplication gives coefficient vectors
\[
 \alpha/(\gamma\alpha)\bmod1024=(129,760,96,504,0,520,928,264),
 \qquad \gamma w/w\bmod32=(1,28,0,28,0,4,0,4).
\]
The minimum is \(q_t(1)=1\), with sixteen ties. For \(\epsilon=\zeta^j\), the ratio changes by \(\zeta^{4j}\), so the two prefixes cover exactly the eight even \(j\) and the source gap certifies all sixteen. This verifies the odd valuation, the finite relation and its tie scope on the same original chart.
