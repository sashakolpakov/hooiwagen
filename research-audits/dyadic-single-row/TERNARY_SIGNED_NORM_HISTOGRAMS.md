# Exact ternary histograms of joint signed and norm measurements

Alexander Kolpakov

For a unary marked input in dyadic degree \(n\ge4\), the complete **local** joint histogram of \(t\) signed linear measurements and \(s\) linear measurements of the normalized Hermitian norm is computable in \(3^{s+t}\operatorname{poly}(n,\text{input bits},s+t)\) bit operations. One may instead prescribe the whole nonzero ternary norm and compute all \(3^t\) signed bins at the same per-bin polynomial cost. Both statements concern the unit residues, a sector containing every physical shortest word. Degree two is an ordinary fixed-dimensional computation and has a different ternary splitting type.

## Local coordinates from the written lattice

Write \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(m=n/2\), \(q=3^m\), and \(R=O_K\). Obtain a unary chart \(I,\alpha\) with squared norm \(Q(x)=\operatorname{av}_F(\alpha x\bar x)\): the orbit of any nonzero written vector is a rational basis, and its pairings with that vector give the relative metric coefficients. The order of \(3\bmod 2n\) is \(m\), and \(-1\notin\langle3\rangle\) already modulo eight. Hence \(O_F/3=\mathbb F_q\), \(R/3R=\mathbb F_q\times\mathbb F_q\), and identifying the second residue field by conjugation makes conjugation exchange the entries. These fields and projections follow from ordinary polynomial arithmetic in fixed characteristic.

Choose \(u\in I\) generating \(I\otimes\mathbb Z_3\) over \(R\otimes\mathbb Z_3\). Concretely, project the input basis of \(I/3I\) onto each of the two field components, choose a nonzero vector in each, and combine their preimages by the two CRT idempotents. Multiplication by \(u\) now identifies \(R/3R\) with \(I/3I\), including for fractional and nonprincipal \(I\). Write the residue of \(x/u\) as \((a,b)\); its normalized Hermitian norm is \(H=ab\). For a named physical profile \(h\), take \(H=h/(\alpha u\bar u)\bmod3\) after checking local integrality. This division takes place in the local field even when the separate quantities have nonzero ternary valuations.

Both components are nonzero for every shortest \(x\). Indeed \(1+\sqrt{-2}\) and \(1-\sqrt{-2}\) generate the two primes over three (their norms are \(3^m\)). Vanishing in the corresponding component would permit division by this generator inside \(I\), reducing \(Q\) by three. The unit sector used in the histogram is therefore exactly \(a,b\in\mathbb F_q^\times\). [Signed dual readings from the marked Gram](COMPLEMENTARY_SIGNED_READINGS.md)

Every integral linear reading on \(I\), including a dual pairing, reduces to \(\operatorname{Tr}(A_i a+B_i b)\), where \(\operatorname{Tr}\) is the finite-field trace to \(\mathbb F_3\). The coefficients are obtained by finite linear algebra using its nondegenerate trace pairing. Norm measurements are \(\operatorname{Tr}(C_j ab)\). For a rational Gram, clear its denominator by a common positive integer \(D\). The element \(D\alpha u\bar u\) is integral: its power-basis coefficients are the integral pairings of \(u\) with its rotations in the scaled metric. Consequently the physical measurement \(D Q(x)\bmod3\) uses \(C_j=(D\alpha u\bar u)/m\bmod3\); zero is allowed. A supplied or trial integral grade yields that one ternary value. Further linear functionals on \(H\) are specified by their public \(C_j\).

## Without a supplied profile

Put \(\omega=e^{2\pi i/3}\), \(\psi(v)=\omega^{\operatorname{Tr}(v)}\), and \(S(U)=q-1\) if \(U=0\), \(S(U)=-1\) otherwise. For every Fourier character of the \(s+t\) bins form the corresponding linear combinations \(A,B,C\) of the input coefficients. Its unnormalized Fourier coefficient on unit residues is
\[
 \sum_{a,b\ne0}\psi(Aa+Bb+Cab)
 =\begin{cases}
 S(A)S(B),& C=0,\\
 q\psi(-AB/C)-q\,{\bf1}_{A=0}-q\,{\bf1}_{B=0}+1,& C\ne0 .
 \end{cases}
\]
For \(C\ne0\), summing over all \(b\) forces \(a=-B/C\); inclusion and exclusion remove the two coordinate axes. In particular \(A=B=0,C\ne0\) gives \(1-q\), while exactly one zero coefficient gives 1. No finite-field norm residue is enumerated.

Remove ternary linear dependencies among the triples. For resulting rank \(r\), fast ternary Fourier inversion over the exact Eisenstein integers gives every bin count using \(O(r3^r)\) arithmetic operations plus field arithmetic, with polynomial bit heights. Restore dependent coordinates by their known linear relations. Each bin in the independent coordinates has
\[
 \left|\#\mathrm{bin}-(q-1)^2/3^r\right|
       \le (1-3^{-r})(q+1).
\]
This follows from the explicit coefficients, including the case \(C=0\). Thus whenever \((q-1)^2>(3^r-1)(q+1)\), every compatible proposed tuple occurs locally.

## With the full nonzero norm residue

Fix \(H\in\mathbb F_q^\times\) and substitute \(b=H/a\). For a signed Fourier character with coefficients \(A,B\) the sum is \(q-1\) if both vanish, and \(-1\) if exactly one vanishes. When \(AB\ne0\), the change of variable \(v=Aa\) gives
\[
 K_q(ABH)=\sum_{v\ne0}\psi(v+ABH/v).
\]
For \(c\ne0\) in characteristic three, \(K_q(c)=\#E_c(\mathbb F_q)-q-1\) for the elliptic curve \(E_c:y^2+cy+xy=x^3\). Thus Schoof's algorithm evaluates each character in time polynomial in \(\log q\). Fourier inversion again gives the exact histogram. [Moisio, Lemma 8.1](https://arxiv.org/pdf/0706.2112#page=19) · [Schoof's point-counting algorithm](https://doi.org/10.1090/S0025-5718-1985-0777280-6)

The Hasse bound gives \(|K_q(c)|\le2\sqrt q\). With \(r\) independent pairs \((A_i,B_i)\), every bin therefore satisfies
\[
 \left|\#\mathrm{bin}-(q-1)/3^r\right|
          \le (1-3^{-r})\,2\sqrt q .
\]
In particular \(q-1>2(3^r-1)\sqrt q\) guarantees that **every** signed tuple occurs for **every** nonzero \(H\). One or two ternary energy readings and polylogarithmically many signed readings can be processed without writing down all \(3^m-1\) possible \(H\)'s. If \(r=o(m)\), the occupied-bin test on signed residues alone excludes none of them. A physical word's exact integer readings obey additional Archimedean bounds and its complete signed vector determines it; those conditions require an integral lift. The local counts above do not count shortest words or give the cost of finding such a lift.

### Prescribed integer readings at every ternary precision

The nonemptiness extends through **all** powers of three for rows independent modulo three. The completed split chart is \(O\times O\), where \(O\) is the unramified degree-\(m\) extension of \(\mathbb Z_3\). Trace duality identifies integral linear readings with coefficient pairs in \(O\), and \(\operatorname{Tr}_{O/\mathbb Z_3}(Cab)\) lifts each linear norm reading. With prescribed unit \(H\in O\), parametrize by \((a,H/a)\). Modulo three, the derivative of a row combination in direction \(v\) is \(\operatorname{Tr}((A-BH/a^2)v)\). Jacobian rank is deficient only if some nonzero combination gives \(Aa^2=BH\). At most \(2(3^r-1)\) values of \(a\) in the entire domain can do this, since \((A,B)\ne(0,0)\). If \(3^r\le\sqrt q/4\), the fiber bound leaves \(\Omega(q/3^r)\) regular points in every bin. Without a supplied profile the two derivative coefficients are \(A+Cb,B+Ca\). There is at most one critical pair per nonzero triple, and none at \(C=0\). For \(3^r\le q/4\) each bin contains \(\Omega(q^2/3^r)\) regular points.

Hence every simultaneous \(\mathbb Z_3\) target for such independent rows has a local lift, including the residues of named exact integers. Uniform sampling in the finite-field domain finds a matching regular point in \(O(3^r)\) expected trials. At each subsequent digit the surjective Jacobian solves one linear system over \(\mathbb F_3\) for the correction. This constructs a witness through any prescribed \(e\) digits in expected \(3^r\operatorname{poly}(n,e,\text{input bits})\) time. Compatible lifts converge to an exact local solution. Exact integral row dependencies must also hold for the requested targets. Dependencies arising only modulo three can encode extra constraints in later digits, so the one-digit rank alone does not justify discarding these rows at higher precision. The output is local and gives no physical energy bound for a global representative.

At finite precision one can resolve **all** dependent rows within this price. In a \(\mathbb Z_3\)-basis write their trace coefficients as a matrix \(T\) on pairs, or on triples without a fixed norm. Compute \(U T V=\operatorname{diag}(3^{d_i},0)\) over \(\mathbb Z/3^e\) with invertible \(U,V\), keeping only the \(r_e\) rows with \(d_i<e\). A target \(v\) must have \((Uv)_i\) divisible by \(3^{d_i}\) on these rows and zero on the other rows. When these tests pass, divide and arbitrarily extend each quotient from \(e-d_i\) digits to \(e\) digits. The first \(r_e\) rows of \(V^{-1}\) are still trace-coefficient pairs or triples and are independent modulo three. Apply the regular-point sampler and the digit lifts to these rows. This proves the Smith tests sufficient, with the bounds above using \(r_e\), and expected cost \(3^{r_e}\operatorname{poly}(n,e,\text{input bits})\). The calculation uses the supplied precision, including the \(e\) digits of \(H\) for a fixed-profile test.

Choosing the higher-digit corrections uniformly gives a concrete test of shortest-word coverage. At any regular base point with fixed \(H\), each of the \(e-1\) digits has \(3^{m-r_e}\) distinct allowable corrections, all giving different resulting word residues. Without \(H\) the dimension is \(n-r_e\). The number of shortest words of any rank-\(n\) Euclidean lattice is less than \(3^n\), by packing radius-\(\lambda_1/2\) balls around them and zero. Thus even if the prescribed readings and \(H\) come from a true minimum, the probability the sampled residue class contains any shortest word is at most \(3^{n-(e-1)(m-r_e)}\) for fixed \(H\), or \(3^{n-(e-1)(n-r_e)}\) without \(H\). In the respective rank ranges the first bound is exponentially small already at \(e=6\), and the second at \(e=4\). This applies even with exact integral completion of the chosen class. A higher-digit rule biased by additional information from the full Gram need not be uniform and has a different coverage question.
