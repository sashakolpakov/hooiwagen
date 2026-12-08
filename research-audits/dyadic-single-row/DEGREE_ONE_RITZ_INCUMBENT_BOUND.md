# An incumbent barrier for degree-one Ritz expectations

Alexander Kolpakov

This limits the degree-one expectation in the [polynomial Ritz search](PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md) in every written basis, including an ordinarily LLL-reduced basis. It does **not** lower-bound the word returned by deterministic extraction: that word can beat its starting expectation. No experiments are used.

## The expectation exceeds the cheapest column

Let \(G\) be real symmetric positive definite of ordinary dimension \(D\ge6\), and put \(B=\min_iG_{ii}\). Let \(X\) be uniform on the integer cube \([-R,R]^D\), with integral \(R\ge1\). Set
\[
s=\mathbb EX_i^2=R(R+1)/3,\quad t=\mathbb EX_i^4,\quad
\kappa=t/s-3s=-(6s+1)/5.
\]
Every nonzero real linear amplitude \(p(X)=c^tX\) satisfies
\[
\frac{\mathbb E[(X^tGX)p(X)^2]}{\mathbb E[p(X)^2]}
\ge\frac{\operatorname{tr}G}{6}+\frac56\lambda_{\min}(G)>B. \tag{1}
\]
Normalize \(\|c\|_2=1\). Independence and the even marginal law express the quotient as \(\operatorname{tr}(GT_c)\), where
\[
T_c=sI+2scc^t+\kappa\operatorname{diag}(c_i^2).
\]
The identity
\[
z^t[I+cc^t-2\operatorname{diag}(c_i^2)]z
=\sum_{i<j}(c_i z_j+c_j z_i)^2
\]
gives \(2\operatorname{diag}(c_i^2)\preceq I+cc^t\). Since \(\kappa<0\) and \(s\ge2/3\),
\[
T_c\succeq\frac{4s-1}{10}I+\frac{14s-1}{10}cc^t
\succeq\frac16I+\frac56cc^t. \tag{2}
\]
Trace against \(G\). This proves the first inequality in (1); strictness follows from \(\operatorname{tr}G\ge DB\) and \(\lambda_{\min}(G)>0\), including at \(D=6\).

For \(A=\mathbb E[XX^t]\) and \(C=\mathbb E[(X^tGX)XX^t]\), therefore,
\[
C-BA\succ0. \tag{3}
\]
The same holds at every threshold \(U\le B\), in every basis. Ordinary Gram-LLL preprocessing cannot change this conclusion.

## Anisotropic centered boxes

Let \(X\) instead be uniform on \(\prod_i[-R_i,R_i]\), every \(R_i\ge1\) integral. Put \(s_i=R_i(R_i+1)/3\), \(S=\operatorname{diag}(s_i)\). For \(p(X)=\sum_i a_iX_i\), normalize \(c_i=a_i\sqrt{s_i}/\sqrt{\sum_j a_j^2s_j}\). The weighted second-moment matrix is
\[
\frac{\mathbb E[XX^tp(X)^2]}{\mathbb E[p(X)^2]}
=S^{1/2}\left[I+2cc^t-
\operatorname{diag}\left(\left(\frac65+\frac1{5s_i}\right)c_i^2\right)
\right]S^{1/2}.
\]
Each diagonal coefficient is at most \(3/2\). The same sum-of-squares identity bounds this matrix below by
\[
\frac14S+\frac54S^{1/2}cc^tS^{1/2}.
\]
Since \(S\succeq(2/3)I\), tracing against \(G\) again gives (1) and (3). Thus changing positive side lengths does not repair the mean test. Zero-width sides instead restrict to a coordinate subspace and can omit every shortest word.

## Strict-gain thresholds

For integral \(G\), let \(\varepsilon>0\) and \(K=\lfloor(1-\varepsilon)B\rfloor\). Then \(K+1\le B\), so \(C-(K+1)A\) has neither a negative direction nor a kernel vector. A negative direction would allow strict signed-moment extraction of an integral word of energy at most \(K\); this particular gain test can never succeed in dimension at least six.

This does not rule out an improved word from extraction at the larger Ritz threshold, nor settle the [priced rebasing procedure](PRICED_RITZ_REBASING.md).

## An exact-minimum certificate and its ceiling

A separate, classical sufficient condition is
\[
S_0=2G-\operatorname{diag}(G_{ii})\succeq0. \tag{4}
\]
If it holds, the squared integer minimum is \(\mu=B\). A cheapest signed coordinate vector attains \(B\), and every signed coordinate vector costs at least \(B\). Every non-axis integer vector has \(\|x\|_2^2\ge2\), and
\[
q(x)\ge\tfrac12\sum_iG_{ii}x_i^2\ge B.
\]
This is a positive-semidefinite near-orthogonality certificate, not a new general shortest-vector algorithm.

The whole first shell is also priced. Besides the cheapest signed coordinate vectors, only signed two-coordinate vectors can attain \(B\). Both occupied diagonal entries must equal \(B\), and the vector must lie in \(\ker S_0\). Coefficient energy at least three costs more than \(B\). Exact rational symmetric elimination and testing \(O(D^2)\) candidates therefore give the complete shell in polynomial input-bit time.

With squared determinant scale \(g=(\det G)^{1/D}\), condition (4) implies
\[
\det G\ge2^{-D}\prod_iG_{ii}\ge(B/2)^D,\qquad \mu/g\le2. \tag{5}
\]
Unimodular rebasing preserves \(\mu/g\). A lattice with \(\mu/g>2\) admits no basis satisfying (4). Passing the test certifies a minimum; failure of this test, the mean-based gain test, or a proposed basis pivot certifies no such conclusion.
