# Exact SVP reduces to the standard coefficient norm

There is a deterministic polynomial-time, single-instance reduction from an
arbitrary integral invariant metric to the standard coefficient norm on an
integral submodule of the same \(R\)-rank. It preserves exact shortest-vector
answers by the integer energy gap. The resulting submodule can be proper
and nonfree. A classical search algorithm on that submodule has a total
bound in terms of its active cosets. [Coefficient-tree search](COEFFICIENT_TREE.md)

Let \(n\ge2\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\),
\(R=\mathbb Z[\zeta_{2n}]\), and \(D=rn\). The input is
\[
 G\in\operatorname{Sym}_D(\mathbb Z)_{>0},\qquad
 J\in\operatorname{Mat}_D(\mathbb Z),\qquad
 J^n=-I,\qquad J^T GJ=G.
 \tag{1}
\]
Write \(S\) for the block diagonal standard negacyclic action on the
coefficient coordinates of \(K^r\). Input length includes the full matrices.
All polynomial bounds below are in that bit length at fixed \(r\).
Degree \(n=1\) follows from the same rational LDL construction without a
nontrivial embedding transform, and is also fixed-dimensional at fixed \(r\).

## 1. Identify the field action exactly

Choose \(v_1,\ldots,v_r\in\mathbb Z^D\) greedily from the input basis,
each outside the rational span of the preceding root orbits. Irreducibility
of \(X^n+1\) makes
\[
 V=[v_1,Jv_1,\ldots,J^{n-1}v_1,\ldots,
            v_r,Jv_r,\ldots,J^{n-1}v_r]
\]
an invertible integer matrix. It satisfies
\[
 JV=VS,\qquad \Lambda=V^{-1}\mathbb Z^D\subset K^r.
 \tag{2}
\]
Thus \(\Lambda\) is the original projective module in a coefficient chart;
no \(R\)-basis of the original module is assumed. Matrix powers, rational
rank tests, and inversion have polynomial bit cost.

The coefficient metric \(H_0=V^TGV\) is symmetric positive definite and
commutes with \(S\). It therefore represents a positive Hermitian matrix
\(H\in\operatorname{Mat}_r(K)\), with
\[
 q(z)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(x^*Hx),
 \qquad x=V^{-1}z.
 \tag{3}
\]
Here the standard coefficient squared norm is
\(n^{-1}\operatorname{Tr}(x^*x)\). Transpose of a multiplication block
corresponds to field conjugation. Positivity of \(H_0\) says that every
complex embedding of \(H\) is positive definite.

## 2. A rational field-linear approximate square-root factor

The construction needs a factor with Gram matrix close to \(H\), rather
than a polynomial approximation to the matrix square root. Exact Hermitian
elimination gives
\[
 H=T^*\operatorname{diag}(d_1,\ldots,d_r)T,
 \qquad d_j\in K^+\text{ totally positive}.
 \tag{4}
\]
Every pivot is nonzero at every embedding. Exact field arithmetic in
\(\mathbb Q[X]/(X^n+1)\) gives (4) with polynomially many bits at fixed
\(r\).

For any rational \(0<\varepsilon<1\), construct \(a_j\in K^+\) with
rational power-basis coefficients such that, at every embedding \(\rho\),
\[
 (1-\varepsilon)\rho(d_j)
 \le \rho(a_j)^2\le
 (1+\varepsilon)\rho(d_j).
 \tag{5}
\]
This requires polynomial precision, even when the numerical condition
number is large. Explicitly, clear denominators so
\(d_j=\beta_j/Q_j\), where \(Q_j\ge1\) is an integer and
\(\beta_j\in R\) is totally positive. Put
\[
 M_j=\max\{1,\textstyle\sum_k|\operatorname{coeff}_k\beta_j|\},
 \qquad \lambda_j=(Q_jM_j^{n-1})^{-1}.
\]
Every conjugate of \(\beta_j\) is at most \(M_j\), whereas its norm is a
positive integer. Consequently
\[
 \rho(d_j)\ge\lambda_j>0.
 \tag{6}
\]
The logarithm of \(1/\lambda_j\) is polynomial in the input length.

Set
\[
 \eta_j=\frac{\varepsilon}{16}\min\{1,\lambda_j\}.
\]
Compute the conjugate-symmetric tuple \(\sqrt{\rho(d_j)}\) to absolute
accuracy \(\eta_j/4\). Compute its inverse cyclotomic Fourier transform
to error \(\eta_j/(8n)\) in each coefficient, round the real coefficients
within the same error, and average with field conjugation. The inequality
\(\left|\rho(\sum_k c_k\zeta^k)\right|\le\sum_k|c_k|\) then bounds every
embedding error by \(\eta_j/2\), in particular by \(\eta_j\).
Since \(\min\{1,\lambda_j\}\le\sqrt{\rho(d_j)}\), the relative
square error is at most
\(\varepsilon/8+\varepsilon^2/256<\varepsilon\), proving (5).
Certified evaluation of roots of unity and scalar square-root bisection
uses a number of bits polynomial in
\[
 n,\quad \log Q_j,\quad \log M_j,\quad\log(1/\varepsilon).
\]
These scalar routines can use rational intervals, sine/cosine series on
bounded angles, and binary bisection; their iteration and precision bounds
are polynomial in those bit parameters. No algebraic square root is
adjoined to \(K\).

Set
\[
 A=\operatorname{diag}(a_1,\ldots,a_r)T.
\]
This matrix is invertible and exactly \(K\)-linear. Congruencing (5) by
\(T\), and then taking normalized traces, gives for every coefficient
vector \(x\)
\[
 (1-\varepsilon)x^TH_0x
 \le\|A_{\rm coef}x\|_2^2
 \le(1+\varepsilon)x^TH_0x.
 \tag{7}
\]
The rational matrix \(A_{\rm coef}\) commutes exactly with \(S\).
The two rational matrix inequalities in (7) can also be checked directly
by exact positive-definiteness tests; the construction has strict slack.

## 3. Clear denominators and preserve the integer energy gap

Let
\[
 U=\min_iG_{ii},\qquad \varepsilon=(4U+4)^{-1}.
\]
This accuracy parameter adds \(O(\log(U+1))\) bits to the preceding
precision bound. Choose a positive integer
\(d\) clearing all denominators of \(A_{\rm coef}V^{-1}\), and output the
integer basis matrix
\[
 B'=dA_{\rm coef}V^{-1},\qquad
 L'=B'\mathbb Z^D\subseteq\mathbb Z^D=R^r.
 \tag{8}
\]
The basis matrix and \(d\) have polynomial bit length. Covariance is exact:
\[
 B'J=SB'.
 \tag{9}
\]
Thus \(L'\) is an integral \(R\)-submodule of the standard coefficient
space, of the original ring rank \(r\). Equation (8) is an \(R\)-module
isomorphism onto its image, so it also handles nonfree input modules.

Let \(\mu=\min_{z\ne0}z^TGz\). It is an integer and \(\mu\le U\).
For an original minimum \(z\), (7) gives
\(\|B'z\|^2\le d^2(1+\varepsilon)\mu\). For any original nonminimum
\(w\), integrality gives
\[
 \|B'w\|^2\ge d^2(1-\varepsilon)(\mu+1)
             >d^2(1+\varepsilon)\mu,
 \tag{10}
\]
because \(\varepsilon(2\mu+1)<1\). Therefore **every shortest nonzero
vector of \(L'\) decodes to an exact shortest vector of the original
input**. Original minima need not remain tied with one another.

For a returned image vector \(y\in L'\), compute
\(z=(B')^{-1}y\in\mathbb Z^D\) and return its original coordinates.
The inverse, membership check, and witness verification are exact rational
arithmetic. A shortest image vector has energy at most
\(d^2(1+\varepsilon)U\), so its coordinates and the decoded witness have
polynomial bit length as well.

The Lean theorem `approximate_minimizer_lifts` also allows a factor
\(1+\varepsilon\) in the perturbed **squared energy**. It checks the
integer-gap argument for a zero-preserving bijection and a known upper
bound. Equations (2)–(9) supply that bijection and its energy inequalities
by the mathematical construction above. Run
`python3 lean/check.py IntegralEnergyGap.lean` to check the lifting theorem.
[Lean proof](../formalization/IntegralEnergyGap.lean)

The construction makes one standard-coefficient SVP instance and makes no
SVP call itself. It preserves the exact optimizer through (10), while
the image lattice retains all its congruence and ideal-class constraints.
It does not identify \(L'\) with the whole ambient \(R^r\) or bound the
numerical shortest length polynomially. The subsequent coefficient
search must still respect this explicitly supplied submodule.
