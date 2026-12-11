# Direct searches on the original scores of a factorial reading

Use the attained additive chart \(X=a+ib+W\) of the [factorial value-ideal construction](FACTORIAL_VALUE_IDEALS_FROM_FEW_ORIGINAL_SCORES_ON_EVERY_MARKED_INPUT.md). The packing field \(K=\mathbb Q(\xi)\) has dyadic degree \(m\), \(E=\mathbb Q(i)\), and the remaining integer scores \(u\) are on disjoint power axes in \(W\) with common scale \(H>0\). In the squared coefficient norm \(q_0\), one has \(q_0(W)=H^2\|u\|_2^2\) and \(q_0(X)=a^2+b^2+q_0(W)\). At a fixed score pair let

\[
 P(W)=D![s^D]e^{Ws}(1+s)^a(1+is)^b,\qquad
 g=\gcd(D!,H^D),\qquad Y=P(W)/g .
\]

The integer scores through a feasible incumbent are bounded by a known \(Q=n^{O_r(1)}\). All the searches below preserve the inverse chart and compare the original Gram on the candidate words.

## From a polynomial value to a ball on the original scores

For any monic complex polynomial \(P\) of degree \(D\), let \(c\) be the mean of its roots and let \(\rho=\max_j|r_j-c|\). Then at every complex \(z\),

\[
                  |z-c|^2\le |P(z)|^{2/D}+\rho^2 .
\]

Inside the disk this is immediate. Outside, put \(t=\rho/|z-c|<1\), and \(u_j=\Re((r_j-c)/(z-c))\), so \(|u_j|\le t\) and \(\sum_j u_j=0\). The inequality \(|1-(r_j-c)/(z-c)|\ge1-u_j\) and the linear chord below the concave function \(\log(1-u)\) on \([-t,t]\) give
\(\frac1D\sum_j\log(1-u_j)\ge\frac12\log(1-t^2)\). This proves the bound after exponentiation. The case \(\rho=0\) holds with equality.

For the stated factorial polynomial \(c=-a-ib\), from its coefficient of \(W^{D-1}\). Conjugating the Gaussian coefficients preserves \(\rho\). Apply the inequality at all complex embeddings and use concavity of the \(1/D\)-th power. Whenever \(q_0(Y)\le T\), this gives the score-specific bound

\[
               H^2\|u\|_2^2\le g^{2/D}T^{1/D}+\rho^2-a^2-b^2 .
\]

In particular a negative right side excludes this score pair from the normalized value ball. For \(D=2\) the exact value is \(P(W)=(W+a+ib)^2-(a-b)\), so \(\rho^2=|a-b|\). No root isolation is needed at this degree.

There is an explicit bound at every degree. Put \(A=a+ib\), \(M=|a|+|b|\) and \(P_j(Z)=j![s^j]e^{(Z-A)s}(1+s)^a(1+is)^b\). Logarithmic differentiation gives

\[
  P_{j+1}(Z)=ZP_j(Z)+\sum_{k=1}^j(-1)^k (j)_k(a+i^{k+1}b)P_{j-k}(Z),
\]

where \((j)_k=j!/(j-k)!\). In \(\mathbb C[Z]/P_D\), use the basis \(P_j/L^j\) for \(0\le j<D\) and \(L=D+\sqrt{DM}\) when \(M>0\). Multiplication by \(Z\) has each column sum of absolute values bounded by \(L+M\sum_{k\ge1}(D/L)^k=D+2\sqrt{DM}\). At the last column \(P_D=0\). The eigenvalues are the roots of \(P_D\), giving \(\rho\le D+2\sqrt{DM}\) for the original polynomial in \(W\). At \(M=0\) all roots are zero.

From \(|X_v|\le \rho+|P(W)_v|^{1/D}\) and the triangle inequality for the embedding norm, put \(z=\sqrt{q_0(X)}\) and obtain \(z\le D+2\sqrt{DM}+g^{1/D}T^{1/(2D)}\). The inequality \(M\le\sqrt2\,z\) and Young's inequality now give

\[
   \|u\|_2\le (2+4\sqrt2)\,D/H+
                   2(g^{1/D}/H)\,T^{1/(2D)} .
\]

Since \(g\le H^D\), if \(T=O(\log(2n))\) and \(D/H=O(\sqrt{\log(2n)})\), every word in that value ball already has an integer residual of squared norm \(O(\log(2n))\). Enumerate the residuals directly as sums of at most their squared norm in signed coordinate vectors, and try the polynomially many score pairs. This uses \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) time including preprocessing at its stated cost. It searches a superset, so it returns an original shortest word if the value ball contained any first. This implication uses the disjoint score axes and the coefficient metric on the normalized output.

There is an elementary Gram-only sufficient test for an original residual search on any fixed score pair, independently of the polynomial. In actual score coordinates write the Gram in blocks \(A_0,B,C\), with \(C\) acting on \(u\) and upper-right block \(B\). Put \(l=(a,b)^\mathsf{T}\), \(u_*=-C^{-1}B^\mathsf{T}l\), and \(q_* = l^\mathsf{T}(A_0-BC^{-1}B^\mathsf{T})l\). Omit a fiber if \(q_*>U\). Choose any rational \(\lambda>0\) with \(C\succeq\lambda I\), tested by rational linear algebra, and round \(u_*\) to an integer center \(z_l\). Every word in this fiber of original energy at most \(U\) has \(\|u-z_l\|\le \sqrt{(U-q_*)/\lambda}+\|u_*-z_l\|\), by completing squares. If the squared bound is \(O(\log(2n))\) on every surviving fiber, direct search covers the entire original incumbent ball. All centers are computed before a shortest word is known.

## A small subfield in place of a bound on the value

Fix any intermediate field \(E\subseteq F\subseteq K\) in the cyclic extension \(K/E\). Let \(d_0\) be the smaller of \([K:F]\) and \(2^{\lfloor\log_2 D\rfloor}\), and let \(F'\) be the unique intermediate field of degree \(d_0\) over \(F\). If \(Y\in F\), then \(P(W)-gY=0\) has coefficients in \(F\), and \([F(W):F]\le D\). This degree is a power of two. The subfields of \(K/F\) form a chain, hence \(W\in F'\) and \(X\in F'\). This conclusion is simultaneous over all score pairs, independent of the height of \(Y\).

Compute the original lattice cut out by \(X\in F'\) by rational linear equations on the scores and an integer kernel. The field is available as the fixed space of a power of \(\xi\mapsto\xi^5\). The ordinary rank \(s\) of this lattice is measured exactly and is at most \([F':\mathbb Q]\), by injectivity. If \(s>0\), solve ordinary SVP on this one lattice in the original Gram. This returns an original minimum whenever any first had value in \(F\), at cost \(2^{O(s)}\operatorname{poly}(m,\beta,\log(2+H))\) after the chart has been acquired. In particular a Gaussian value, including zero, gives a candidate section of rank at most \(2D\) regardless of its numerical size. Some inputs have no first in the resulting section. [Micciancio and Voulgaris, exact shortest vectors in single-exponential time](https://cseweb.ucsd.edu/~daniele/LatticeLinks/Voronoi.html)
