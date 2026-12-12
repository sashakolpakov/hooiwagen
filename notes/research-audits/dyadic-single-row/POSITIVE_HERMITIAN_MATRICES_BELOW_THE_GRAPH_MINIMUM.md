# Positive Hermitian matrices below the first native graph word

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), where \(n\ge2\) is dyadic, \(K=\mathbb Q\otimes R\), \(\bar X=X^{-1}\), and \(Q=2^t\). The native graph \(L_H=\{(x,y)\in R^2:y=Hx\bmod QR\}\) has squared coefficient energy \(q(x,y)\) and first nonzero grade \(\mu\). Write \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/n\). Every word \(w\) gives a Hermitian matrix \(ww^*\) of mean trace \(q(w)\). Its entries obey
\[
 M=\begin{pmatrix}T&\bar W\\ W&G\end{pmatrix},\qquad
 W-HT\in QR,\qquad G-H\bar W-\bar H W+H\bar H T\in Q^2R. \tag{1}
\]
These integral conditions use both powers of the modulus and are independent of the lift of \(H\). They can acquire a minimum-bearing line when the trace belongs to a prescribed small space. Here the trace may range over the entire real field. [Hermitian acquisition on a scalar trace](RECONSTRUCTING_A_COMPLEMENTARY_LINE_FROM_HERMITIAN_MATRICES.md) · [Acquisition on a prescribed trace space](BLIND_COMPLEMENTARY_LINE_RECONSTRUCTION.md#acquiring-the-profile-within-a-small-linear-space)

**Gap.** There are graphs with \(H\equiv1+2X\bmod4R\) on which (1) has a totally positive-definite matrix of mean trace \(36Q\), with the following lower bounds on \(\mu\).

- For \(n=Q^5\), one can attain \(\mu>Q^2/16\). The period axis gives \(\mu\le Q^2\).
- For \(Q=4n\), one can attain \(\mu>n\sqrt Q/1024\) for every dyadic \(n\ge2^{20}\). The usual smaller public ceiling here is \(2nQ\), compared with \(Q^2\) in the first family. The second bound gives a ratio to \(36Q\) exceeding \(\sqrt n/73728\).

The matrices have an explicit nonconstant trace profile. At sufficiently large parameters their trace lies below the energy of every nonzero graph word and hence below the trace of every nonempty sum of nonzero physical outer products.

## A norm constraint on the slope

For \(Q\ge8\), fix \(s\equiv1\bmod4\) with \(s^2\equiv-7\bmod Q\). Start with \(s=1\bmod8\) as a square-root trial, and at precision \(2^j\), \(j\ge3\), use \(s\) or \(s+2^{j-1}\) to correct the next square bit. Put \(b=1+2X\), and sample \(u\) uniformly in \(1+4R\bmod QR\), all of whose elements are units. Set
\[
 H=s b\,u/\bar u\bmod QR,\qquad
 \rho=7b\bar b=35+14(X+X^{-1}).
\]
Then \(H\bar H=-\rho\bmod QR\) and \(H\equiv1+2X\bmod4R\). Every embedding of \(\rho\) is positive, and \(\operatorname{av}(\rho)=35\). Thus \(M=Q\operatorname{diag}(1,\rho)\) has mean trace \(36Q\) and determinant \(Q^2\rho\). Its second expression in (1) is \(Q(\rho+H\bar H)\). Sampling the slope and verifying the matrix take polynomial bit time.

For a cap \(B<Q^2\), a nonzero graph word through \(B\) has \(x\notin QR\). Indeed \(x\in QR\) would give \(y\in QR\), so one nonzero coefficient would already cost at least \(Q^2\). Write \(Q/q\) for the greatest power of two dividing every coefficient of \(x\). It also divides \(y\). The divided pair \(x',y'\) satisfies
\[
  y'=Hx'\bmod qR,\qquad q(x',y')\le B'=Bq^2/Q^2 .
\]
Both divided tracks have nonzero binary residue since \(H\equiv1\bmod 2R\). In particular \(B'\ge2\).

There are two useful bounds on the chance that a fixed divided pair satisfies the congruence. In \(A=R/2R=\mathbb F_2[\pi]/(\pi^n)\), \(\pi=1+X\), let \(n-d\) be the valuation of the binary residue of \(x'\). Its annihilator is \((\pi^d)\). The \(d\)-dimensional span of its shifts has a basis of \(d\) of those shifts. Their combined support contains the support of every shift and therefore all \(n\) sites. Reduction modulo two changes the negacyclic seam to a cyclic seam, so \(d\,\mathrm{wt}(x'\bmod2)\ge n\).

For \(q\ge8\), condition on \(u\bmod(q/2)R\). Its lifts modulo \(qR\) are \(u_0(1+(q/2)a)\) for uniform \(a\in A\). Their top corrections to \(H\) are \((q/2)H_0(a-\bar a)\), and \(H_0\bmod2\) is a unit. In \(A\), \(\bar\pi=\pi/(1+\pi)\). For odd \(1\le j\le d-2\), the first nonzero term of \(\pi^j-\bar\pi^j\) is \(\pi^{j+1}\). The distinct leading powers are independent after passage to \(A/(\pi^d)\), which acts faithfully on \(x'\bmod2\). Consequently
\[
 \Pr[y'=Hx'\bmod qR]\le 2^{-\lfloor(d-1)/2\rfloor}\le 2^{1-d/2}. \tag{2}
\]

The same congruence determines \(H\bmod(q/2)R\) uniquely if it is feasible. Indeed \(v_{1-X}(x')<n\) whereas \(v_{1-X}(2)=n\), so two compatible slopes differ by a multiple of \(q/2\). On the whole of \(A\) the map \(a\mapsto a-\bar a\) has rank \(n/2-1\), since the exponents \(0,n/2\) are fixed and each other inverse pair contributes one independent sum. Conditional on each previously sampled lift of \(u\), a prescribed next digit of \(H\) therefore has probability at most \(2^{-(n/2-1)}\). The success event through a previous digit is measurable at that precision. Multiplying from modulus \(4\) up through \(q/2\) gives
\[
 \Pr[y'=Hx'\bmod qR]\le (8/q)^{\,n/2-1}\qquad(q\ge8). \tag{3}
\]

For \(n=Q^5\), take \(B=Q^2/16\). The cases \(q=2,4\) violate \(B'\ge2\). At the remaining \(q\), \(d\ge16n/q^2\). The integral ball in \(2n\) coordinates has at most \((4n+1)^{\lfloor q^2/16\rfloor}\) candidates by writing each as a sum of signed axes and zeros. By (2), the probability of any word through \(B\) is at most
\[
 (\log_2 Q)(4n+1)^{Q^2/16}\,2^{1-8n/Q^2}.
\]
For \(Q\ge8\), \(\log_2(4Q^5+1)\le 3+5\log_2 Q\le4Q\). The displayed bound is below one and decays as \(2^{-\Omega(Q^3)}\).

For \(Q=4n\), take \(c=1/1024\) and \(B=cn\sqrt Q\). Now \(B'\ge2\) implies \(q\ge128n^{1/4}\ge4096\). For a fixed \(q\), put \(v=\sqrt{\pi_{\rm circ} c}\,q/Q^{3/4}\), where \(\pi_{\rm circ}\) is the circle constant. The number of integer pairs through \(B'\) is at most \(e^n(1+v)^{2n}\). This follows by majorizing the ball indicator by the Gaussian of exponent \(n/B'\), and bounding the one-dimensional Gaussian sum by \(1+\sqrt{\pi_{\rm circ} B'/n}\).

If \(v\le1\), multiplying this count by (3) gives at most \((q/8)(4e\sqrt{8/q})^n\le(Q/8)2^{-n}\). If \(v\ge1\), use \(1+v\le2v\) to get at most
\[
 (q/8)\bigl(4\pi_{\rm circ}e\sqrt8\,c\bigr)^n(q/Q)^{3n/2}
 \le(Q/8)2^{-n}.
\]
Summing over the dyadic precisions gives failure probability at most \((Q\log_2 Q/8)2^{-n}\). This proves the two existence claims. The second estimate establishes the displayed \(n\sqrt Q\) lower bound in the regime of a public \(2nQ\) cap.

## Reading out a supplied full-rank matrix

Given \(H,Q\) and a particular integral, totally positive-definite \(M\) satisfying (1), one can decide exactly whether \(M=ww^*+zz^*\) for two graph words and recover the least possible summand energy over all such decompositions. Write
\[
 B_H=\begin{pmatrix}1&0\\H&Q\end{pmatrix},\qquad
 C=B_H^{-1}M(B_H^{-1})^*,\qquad \delta=\det C .
\]
Equation (1) gives \(C\in\operatorname{Herm}_2(R)\). Write \(N\delta=|N_{K/\mathbb Q}(\delta)|\), the full degree-\(n\) norm. The zero-error expected quantum time is
\[
                 (N\delta)^{O(1)}\,2^{O(\log^2(2n))}\operatorname{poly}(\beta),
\]
where \(\beta\) includes the written matrix. All enumeration outside the marked filtration is deterministic. This prices a named matrix at arbitrary coefficient height, with a separate numerical cost for its determinant.

A decomposition is equivalent to \(C=UU^*\) for \(U\in R^{2\times2}\). Equip \(P=R^2\) with the physical form \(\operatorname{av}(x^*Cx)\). Under the ordinary coefficient pairing \(R\) is self-dual, so \(P^\#=C^{-1}R^2\), and \([P^\#:P]=N\delta\). The map \(U^*\) is an \(R\)-linear isometry of \(P\) into the standard \(R^2\). The pullback of that cube is thus an intermediate \(R\)-module \(P'\) of index \([P':P]=m=\sqrt{N\delta}\). Here \(\delta\) is totally positive in \(K^+\), so \(m=N_{K^+/\mathbb Q}(\delta)\).

Compute the finite module \(P^\#/P\) by integer normal forms and enumerate all ordered pairs of its residue classes. Take the \(R\)-span of each pair by adjoining its \(X\)-rotations, lift to a module \(P'\), and retain index \(m\) with integral physical Gram. This takes at most \((N\delta)^2\) pairs. At each prime of \(R\), the preimage of a submodule of \(P^\#/P\) is a rank-two lattice over a discrete valuation ring. Its image is generated by at most two elements. Combining the two local generators across the finite support by CRT gives two generators globally. This proves coverage without factoring \(N\delta\) in the enumeration. All HNF and Smith bases have polynomial bit length in the input and \(\log(N\delta)\).

Each retained \(P'\) is integral of ordinary determinant one. An integral positive Gram on every ordinary sublattice gives determinant at least one, so \(P'\) has least root covolume one. Find all the attaining \(K\)-subspaces by marked equal-slope enumeration. If \(P'\) is a marked cube its two coordinate field lines occur on this list. For each pair of returned lines, test orthogonality and that their saturated sections sum to \(P'\). On each line express the section as a fractional \(R\)-ideal \(J\) with form \(\operatorname{av}(\alpha z\bar z)\). Test \(J\bar J=\alpha^{-1}R\) and apply the deterministic prescribed-generator algorithm to find \(zR=J,\ z\bar z=\alpha^{-1}\), after clearing denominators. The two verified generators provide an isometry from the standard cube onto \(P'\). Conversely these checks certify the isometry whenever they return one. [All equal-slope marked subspaces](ALL_EQUAL_SLOPE_SUBSPACES.md) · [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

Restrict the inverse isometry to \(P\) to obtain \(U^*\), and return the columns of \(B_HU\) after checking their graph congruences and outer-product sum. Every two isometries for the same \(P'\) differ by a marked automorphism of the standard cube. Such an automorphism sends a pair of orthogonal \(R\)-basis vectors of grade one to signed monomials on distinct tracks, permuting tracks and multiplying by roots of unity. These operations preserve the unordered summand energies, so one chart per accepted \(P'\) suffices for the displayed optimization. If no chart passes, the named matrix has no two-word decomposition. Finding a matrix carrying a global shortest word, with determinant norm small enough for the desired runtime, remains an acquisition problem.

## Cyclic discriminant modules

If the four entries of \(C\) generate \(R\), local Smith form gives
\(D=P^\#/P\simeq R/(\delta)\). Finite local cyclic generators patch by CRT. For \(e_{\mathfrak p}=v_{\mathfrak p}(\delta)\), a local submodule of \(D_{\mathfrak p}\) is uniquely determined by its length \(l_{\mathfrak p}\) between \(0\) and \(e_{\mathfrak p}\). The nondegenerate discriminant pairing induced by the physical Gram pairs the \(\mathfrak p\)-component perfectly with the \(\bar{\mathfrak p}\)-component. This follows from adjointness of multiplication by \(a\) and \(\bar a\) and the coprimality of the other components. Orthogonal complement thus replaces \(l_{\mathfrak p}\) by \(e_{\mathfrak p}-l_{\bar{\mathfrak p}}\). A self-dual overlattice has \(l_{\mathfrak p}=e_{\mathfrak p}/2\) at each self-conjugate prime, requiring even \(e_{\mathfrak p}\). Each pair \(\mathfrak p\ne\bar{\mathfrak p}\) allows \(e_{\mathfrak p}+1\) choices.

For each such choice form \(P'=P+\mathfrak a P^\#\) by HNF, with \(\mathfrak a=\prod_{\mathfrak p}\mathfrak p^{e_{\mathfrak p}-l_{\mathfrak p}}\), then run the cube test above. The number of tests is at most \(\prod_{\{\mathfrak p,\bar{\mathfrak p}\},\,\mathfrak p\ne\bar{\mathfrak p}}(e_{\mathfrak p}+1)\). To acquire the primes, factor the integer \(N\delta\), verify the prime factors and their product, factor \(X^n+1\) at the odd divisors, and take ideal valuations by HNF. Finite-field factors can likewise be checked for irreducibility and product. This preprocessing takes zero-error expected quantum polynomial bit time. With purely dyadic determinant ideal the unique prime is \((1-X)\), and a single candidate suffices at every even valuation without factoring. [Shor, integer factorization](https://arxiv.org/abs/quant-ph/9508027)

The explicit matrix above has \(\delta=\rho\), and its sheared entries include \(Q\) and \(-H\), which generate \(R\) since \(H\) is a dyadic unit. For \(n\ge8\) there are at most four primes over \(7\), since \(\operatorname{ord}_{2n}(7)=n/4\) by \(v_2(7^{2^j}-1)=j+3\) for \(j\ge1\). The other primes come from \(b=1+2X\) and \(\bar b\). Every prime divisor of \(N(b)=2^n+1\) is \(1\bmod 2n\), because \(2\) has order \(2n\) there. Hence the sum of prime-ideal valuations in \((b\bar b)\) is at most \(2\log(2^n+1)/\log(2n+1)\). The same matrix that gives the relaxation gap therefore admits an exact two-word decomposition decision in \(2^{O(n/\log n)}\,2^{O(\log^2 n)}\operatorname{poly}(\beta)\) time on every sampled slope. For the samples on which \(36Q<\mu\), the answer is negative.
