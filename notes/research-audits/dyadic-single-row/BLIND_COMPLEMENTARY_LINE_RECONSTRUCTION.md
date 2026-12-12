# Recovering a complementary minimum from the dyadic graph alone

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge2\) dyadic, with fraction field \(K\), \(\bar X=X^{-1}\), \(i=X^{n/2}\) and \(\pi=1-X\). Input consists of \(Q=2^k\ge2\) and \(H\in R/QR\). The graph is \(L=\{(x,y)\in R^2:y=Hx\bmod QR\}\), and the energy is the sum of squared integer coefficients. A complementary word has \(x\bar x+y\bar y=C\in\mathbb Z_{>0}\). Its energy equals \(C\).

There is a **deterministic polynomial bit-time** algorithm returning a certified shortest nonzero graph word whenever \(L\) contains a complementary word with
\[
           2C^2<Q,\qquad (x,y)=\pi^sR\quad\text{for some }s\ge0 .
\]
The word, \(s\), \(C\) and its field line are all unknown. With a supplied candidate \(C\), the size condition can instead be \(2^{v_2(C)+1} C<Q\). A polynomial list of candidate energies is also allowed. On other inputs the algorithm either certifies a global shortest word or declines. Earlier work uses a quantum filtration to recover primitive complementary words up to \(C\le Q\); the deterministic method here reconstructs two coefficient correlations directly at the stated precisions. [Earlier complementary-pair solver and dense examples](COMPLEMENTARY_PAIRS_AND_GRAPH_FIBERS.md) · [Rational-line reconstruction for general keys](../../DYADIC_GRAPH_RATIONAL_LINE.md)

## Reconstructing the field line in classical polynomial time

Write \(A=1+H\bar H\) modulo \(Q\). For the hidden word, put \(T=x\bar x,\ U=y\bar x\). As \(C<Q\), \(x\ne0\): a word with \(x=0\) has energy at least \(Q^2\). The two exact congruences are
\[
               AT=C\bmod QR,\qquad U=HT\bmod QR .
\]
Each coefficient of \(T\) has absolute value at most \(q_0(x)\le C\), and each coefficient of \(U\) has absolute value at most \(\sqrt{q_0(x)q_0(y)}\le C/2\), by the signed shift and Cauchy–Schwarz.

For \(0\le j<k\), solve the additive congruence \(A u=2^j\bmod QR\) by HNF and skip inconsistent values. For the correct \(j=v_2(C)\), a solution exists because \(C_{\rm odd}=C/2^j\) is invertible modulo \(Q\): the residue of \(T/C_{\rm odd}\) is one solution. For **every** solution at that \(j\), multiplying the two equations for \(A\) gives
\[
     T=C_{\rm odd}u\bmod (Q/2^j)R,\qquad
     U=C_{\rm odd}Hu\bmod (Q/2^j)R .
\]
In particular this step permits zero divisors and multiple HNF lifts.

Let \(N=\lfloor\sqrt{(Q-1)/2}\rfloor\) and \(D_j=\lfloor N/2^j\rfloor\). With \(D_j\ge1\), perform ordinary rational reconstruction on every coefficient of \(u,Hu\bmod Q/2^j\), using absolute numerator bound \(N\) and positive denominator bound \(D_j\). Reduced denominators must be odd. There is at most one rational per residue since \(2ND_j<Q/2^j\); the extended Euclidean algorithm finds it or certifies failure. For example, apply continued fractions to the centered residue divided by the modulus: the modular relation gives an approximation of error strictly below \(1/(2q^2)\) for a candidate denominator \(q\), so the reduced approximant is a convergent; check all candidates directly. At the correct \(j\), \(C\le N\), and the recovered arrays are exactly \(T/C_{\rm odd}\) and \(U/C_{\rm odd}\). Form \(v=(U/C_{\rm odd})/(T/C_{\rm odd})\) in \(K\), declining a zero denominator. This gives the true field slope \(y/x\). If \(C\) was named, take its \(j\) and center \(C_{\rm odd}u,C_{\rm odd}Hu\) modulo \(Q/2^j>2C\) directly. All unsuccessful candidates proceed only to the independent checks below.

## Solving and certifying the recovered line

Compute the fractional-field slope's integral direction
\[
       I=\{z\in R: vz\in R,\ (v-H)z\in QR\}
\]
by integer normal forms. Put \(\alpha=1+v\bar v\). The true line norm on \(I\) is \(\operatorname{Tr}_{K/\mathbb Q}(\alpha z\bar z)/n\). On the correct line one has \(xR\subseteq I\subseteq x(x,y)^{-1}\). The upper inclusion follows from \(z/x\) multiplying both \(x\) and \(y\) to integral elements. Since \((x,y)=\pi^s R\), there is an integer \(0\le l\le s\) with \(I=x\pi^{-l}R\). No such structure is assumed when the candidate is tested.

For each \(0\le e<n\) put \(J=I\pi^{-e}\). Test whether \(N(\alpha)N(J)^2\) is the \(n\)-th power of a positive rational \(h\), using absolute ideal norms. Test \(J\bar J=(h/\alpha)R\). If these hold, decide and construct \(j_0\) with \(J=j_0R\) and \(j_0\bar j_0=h/\alpha\) by the deterministic prescribed-generator algorithm. To use the integral-ideal algorithm, clear a common positive integer denominator in \(J\) and multiply the prescribed value by the square of that denominator. Check the ideal and positivity premises on every call and verify the two generator equalities on its output. Since \(I=x\pi^{-l}R\) on the good line, writing \(-l=e+an\) gives \(J=x\,2^aR\), and the generator \(x\,2^a\) has the required form because \(\alpha x\bar x=C\). Thus one chart succeeds. [Lenstra and Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3#S1.Thm3)

On any successful chart, the metric on \(I=j_0\pi^eR\) is exactly \(h q_0\) on \(\pi^eR\). Its shortest word is attained at \(z=j_0(1-i)^{\lceil2e/n\rceil}\). Return \(w_0=(z,vz)\) only after checking its physical membership, its nonzeroness, and its scalar complementary energy \(m=h2^{\lceil2e/n\rceil}<Q\). On the good branch \(m\le C<Q\). For any graph word \(w'=(x',y')\) of energy at most \(m\), its determinant \(z y'-vz x'\) lies in \(QR\). Embedding-wise Cauchy–Schwarz and complementarity give squared coefficient norm of that determinant at most \(m q(w')\le m^2<Q^2\). Hence the determinant vanishes and \(w'\) is on the optimized line. This proves global minimality on every accepted branch. Search takes polynomially many normal form, rational reconstruction, ideal arithmetic and prescribed-generator calls, all at polynomial bit length. [Ramified first minimum](../lee-local-density/DIVISIBLE_PURE_GRADES_AND_PLANT_RECOVERY.md)

The line reconstruction itself uses no common-ideal hypothesis. On the correct trial the recovered field line contains every global minimum by the determinant bound applied to the original complementary word of energy \(C<Q\). The dyadic common-ideal hypothesis gives the running time for optimizing this line. It holds for any complementary pair of power-of-two energy since its common ideal contains \(C\).

For an exact check of the modular step, take two recursions starting at \(a=b=1\). At the dyadic lengths \(\ell\) from one through \(n/2\), the first replaces \((a,b)\) by \((a+X^\ell b,a-X^\ell b)\). The second uses \((3a+4X^{2\ell-1}b,3b-4X^{-(2\ell-1)}a)\). For \(n=4,8,16\), form \(H=b/a\bmod Q\), with \(Q\) the first dyadic integer above \(2C^2\). Exact arithmetic recovered both normalized correlations and the field slope on all six instances. The second recursion tested odd denominators \(625,15625,390625\). A separate full-ball enumeration at degrees four and eight found squared minima \(4,8\) for the binary pairs and \(1250,31250\) for the second recursion. Every word through the planted energy lay on the recovered line. These checks use the exact coefficient-ball enumerator. The prescribed-generator step uses the theorem cited above. [Enumeration routine](../../../code/research-audits/dyadic-single-row/check_native_graph_polynomial_avoidance.py)

## A prescribed nonconstant autocorrelation profile

Let \(\rho=\bar\rho\in R\) be totally positive and primitive as a vector of integer coefficients. It specifies a ray of profiles. Put \(a=\operatorname{Tr}(\rho)/n\), the positive integer constant coefficient, and \(t=\lceil v_\pi(\rho)/n\rceil\in\{0,1\}\). Suppose a graph word has
\[
          x\bar x+y\bar y=s\rho,\qquad C=sa,\qquad
          2^{1+t}C^2<aQ .
\]
Here \(s\) is a positive integer because \(\rho\) is primitive. The field line can be recovered with the same polynomial number of rational-reconstruction trials, without knowing \(C\) or \(s\). This recovers a line from the graph. A related algorithm searches a given unary source on a prescribed profile ray. [Unary profile-ray descent](GLOBAL_PROFILE_RAY_SEARCH.md)

Indeed, in the trial \(j=v_2(s)\), solve \(Au=2^j\rho\bmod QR\). A solution exists because \(T/s_{\rm odd}\) is one, where \(s_{\rm odd}=s/2^j\). Equating \((Au)T\) with \((AT)u\) gives \(2^j\rho(T-s_{\rm odd}u)\in QR\). Since \(v_\pi(2)=n\) and \(v_\pi(\rho)<n\), both correlations \(T,U\) are congruent to \(s_{\rm odd}u,s_{\rm odd}Hu\) modulo \(q_j=Q/2^{j+t}\). Skip trials with \(j+t\ge k\). Set
\[
       N=\left\lfloor \sqrt{(aQ-1)/2^{1+t}}\right\rfloor,\qquad
       D_j=\left\lfloor N/(a2^j)\right\rfloor.
\]
Then \(2ND_j<q_j\). The true \(C\le N\) and \(s_{\rm odd}\le D_j\), giving the claimed recovery. On a promise sufficient for reconstruction, \(a\le C\) implies \(C<Q\).

For a global shortest word, again assume no odd prime ideal divides both tracks. Use the same ideal \(I\) and the prescribed-generator checks with \(\alpha/\rho\) in place of \(\alpha\). The successful true chart now gives a metric \(h\operatorname{Tr}(\rho u\bar u)/n\) on \(u\in\pi^e R\). Put \(D_\rho=\lceil a/\min_\sigma \sigma(\rho)\rceil\). Integer binary search with rational semidefiniteness tests computes this quantity from \(\rho\). The test at an integer \(b>0\) uses the coefficient Gram of \(b\rho-a\). Its eigenvalues are the embedded values. Coefficient heights and the nonzero integral norm of \(\rho\) give a polynomial bit bound for the search endpoints. The word \((1-i)^{\lceil2e/n\rceil}\) has constant squared length at all embeddings, at most four. It supplies an incumbent of energy at most \(4ha\). Every improving \(u\) thus has \(q_0(u)\le4D_\rho\). Enumerate these vectors by sums of at most \(4D_\rho\) signed unit vectors, testing dyadic ideal membership and the exact original energy. This costs \(n^{O(D_\rho)}\operatorname{poly}(\beta)\), and \(D_\rho=O(\log n)\) gives the target quasipolynomial time. A family of supplied profiles costs the sum of its individual bounds.

For any two field-independent graph words \(w,w'\), the nonzero determinant belongs to \(QR\). Its absolute field norm and the embedding-wise determinant bound give
\[
   Q^2\le |N_{K/\mathbb Q}\det(w,w')|^{2/n}
       \le \left(\prod_\sigma \|\sigma w\|^2\right)^{1/n}
           \left(\prod_\sigma \|\sigma w'\|^2\right)^{1/n}
       \le q(w)q(w').
\]
Thus a verified line minimum of energy \(m<Q\) is globally shortest, even if its own profile differs from the supplied ray. On the promised input at least one chart has \(m\le C<Q\).

The modular reconstruction was also checked for \(n=8,16\) on the two starting pairs \((1,b)\), with \(b=1+X\) or \(b=1+X+X^2\), after applying the third-shift transformation \((1,b)\mapsto(3+4X^3b,3b-4X^{-3})\). The two profiles have respectively \((C,a,t,Q)=(75,3,0,4096)\) and \((100,4,1,16384)\). Both correlations and the actual slope were recovered in all four cases.

## Acquiring the profile within a small linear space

A supplied rational linear space \(V\subset K^+\) can replace the supplied ray. Let \(d=\dim_{\mathbb Q}V\), fix a rational \(0<\delta<1\), and put \(E=2^{\min(k,\lceil v_\pi(1+H\bar H)/n\rceil)}\), \(q=Q/E>1\), using \(E=Q\) for zero residue. Suppose some graph word with dyadic common ideal has profile \(S_*=x\bar x+y\bar y\in V\), root mean square over the embeddings at most \(q^{1-\delta}\), and \(\operatorname{av}(S_*)/\min_\sigma\sigma(S_*)\le K_0\), where \(\operatorname{av}=\operatorname{Tr}/n\). For \(d,K_0=O(\log n)\) a deterministic algorithm returns a certified global shortest word in \(2^{O_\delta(\log^2 n)}\operatorname{poly}(\beta)\) time. Its inputs are \(V,K_0,H,Q\). It acquires a qualifying ray in the search.

Use the lattice of integral Hermitian matrices
\[
 M=\begin{pmatrix}T&\bar W\\ W&S-T\end{pmatrix},\quad S\in V,\qquad
 W-HT\in QR,\quad S-T-H\bar W-\bar H W+H\bar H T\in Q^2R.
\]
Use every matrix entry in the coefficient Frobenius norm. For the outer product of a graph word it equals the root mean square of its profile. Subtracting \(H\) times the first row from the second and applying the adjoint operation on the right proves \(\det M\in Q^2R\). Every coefficient of the determinant has absolute value at most half the squared Frobenius norm by convolution and Cauchy–Schwarz. For two matrices the corresponding bound on the polarized determinant is the product of the Frobenius norms. Thus through radius \(q^{1-\delta}<Q\) all nonzero matrices have determinant zero and pairwise polarized determinant zero. At a complex embedding each such rank-one Hermitian matrix is a signed outer product. Vanishing of the mixed determinant forces their images to coincide. Under the promise this recovers the field line of the qualifying word, of slope \(W/T\) with \(T\ne0\). [Hermitian reconstruction with scalar trace](RECONSTRUCTING_A_COMPLEMENTARY_LINE_FROM_HERMITIAN_MATRICES.md)

On the zero-trace sublattice the congruences imply \((1+H\bar H)T\equiv0\bmod Q\), so \(q\) divides every entry. The image modulo \(q\) of the full matrix lattice therefore factors through its lattice of attainable traces, of rank at most \(d\). Every coefficient-prefix lattice inherits at most \(d\) generators modulo \(q\). For \(h>d\) independent prefix vectors through the radius, a nonzero minor gives \(q^{h-d}\le(q^{1-\delta})^h\), so \(h\le d/\delta\). Acquire the linear span of affordable points one coordinate at a time. Compute each original projected lattice by HNF, intersect it with the preceding span times one free coordinate, and search for additional independent witnesses in the ball. To leave a rational subspace, try both signs of its integral defining equations. Each search has ordinary dimension at most \(1+\lfloor d/\delta\rfloor\), including unsuccessful searches. At the final prefix obtain a nonzero matrix or certify emptiness. The cost is \((2+d/\delta)^{O(1+d/\delta)}\operatorname{poly}(\beta)\). For fixed rational \(\delta\), use exact squared cap \(\lfloor q^{2(1-\delta)}\rfloor\). [Acquisition from attained prefix lattices](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md)

On that line compute \(I,\alpha\) as above, \(P=\alpha I\bar I\), and \(g=(NP)^{1/n}\). On the good branch \(I=x\pi^{-l}R\), so \(P=S_*(\pi\bar\pi)^{-l}R\) and \(g=\operatorname{GM}(S_*)2^{-2l/n}\), using the geometric mean over embeddings. Only in the proof put \(u=\lfloor l/n\rfloor\). The first coordinate \(x/2^u\) belongs to \(I\), so its profile \(S'=S_*/4^u\) belongs to \(P\cap V\) and \(\operatorname{av}(S')/g\le4K_0\). Choose a rational \(g\le g_0\le2g\) by integer root comparison. List the totally positive values in \(P\cap V\) through mean \(4K_0g_0\). This costs \(2^{O(d^2)}(1+\sqrt n K_0)^{O(d)}\operatorname{poly}(\beta)\) and includes values without integral word representatives. [Listing positive values on the saturated line](AFFINE_HERMITIAN_PROFILE_SEARCH.md#listing-physical-values)

Filter listed values by the mean-to-minimum ratio \(K_0\). For each survivor \(S'\) try the prescribed-generator charts with \(\alpha/S'\). A chart for the actual \(S'\) succeeds since \(I=(x/2^u)\pi^{-(l-nu)}R\). Each successful chart prices the entire line in the original metric for \(n^{O(K_0)}\operatorname{poly}(\beta)\) work. Under the promise the line minimum has energy \(m\le\operatorname{av}(S_*)<Q\). A verified \(m<Q\) certifies global optimality on every accepted branch.
