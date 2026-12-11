# Polynomial value ideals on an ordinary affine source and exact scalar ball readout

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\) dyadic, \(R=\mathbb Z[\zeta_{2n}]\). Give an affine source \(a+A\subset K\) by a point and an ordinary integral basis of its additive difference lattice. The rank of \(A\) may be any integer from zero to \(n\). Give a bank \(F\in K[X]^r\) of numerical degree at most \(h\) by its coefficients. In deterministic time polynomial in \(n,h,r\) and the written bits one can acquire the exact joint module
\[
             V=\sum_{x\in A}R\big(F(a+x)-F(a)\big)\subset K^r.
\]
Every subsequent scalar row \(\lambda\in K^{1\times r}\) has exact difference ideal \(J_\lambda=\lambda V\), by ordinary module arithmetic. The algorithm works even when multiplying a source word by \(\zeta_{2n}\) takes it outside the source. The rank of the joint value module can exceed one.

Bhargava's ordering argument and earlier project work give the arithmetic precedents. For a marked module the prior algorithm uses local coordinates over a DVR and a Newton simplex. The ordinary additive source here has a different sequence of residue indices, including at primes with large residue field. The proof below constructs its physical interpolation nodes in the single field variable. Its cost has no binomial coefficient in the ordinary rank of \(A\). [Joint polynomial value modules on marked sources](../global-unconditional-audit-2026-12-06/Q_ORDERING_JOINT_E_VALUE_MODULES.md) · [Bhargava, P-orderings](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/)

## A factorial bound independent of the original height

Return zero when \(A=0\), \(h=0\) or the whole bank is constant. Otherwise write
\[
 f(X)=F(a+X)-F(a)=\sum_{j=1}^h r_jX^j,\quad J=RA,\quad C=\sum_{j=1}^h J^jr_j.
\]
Then \(h!C\subseteq V\subseteq C\). For the lower inclusion let \(t_1,\ldots,t_s\) be the given basis of \(A\). For every \(i\), the integer Newton expansion of the vector polynomial in \(T\) is
\[
 f(t_iT)=\sum_{k=0}^h \Delta^k(f(t_i\,\cdot))(0)\binom{T}{k}.
\]
Each difference belongs to \(V\), since it is an integral combination of the evaluations at \(0,t_i,\ldots,kt_i\). The polynomial \(h!\binom{T}{k}\) has integral coefficients for every \(k\le h\). Coefficient extraction therefore gives \(h!t_i^jr_j\in V\) for every \(i,j\). At every prime \(\mathfrak p\) some \(t_i\) attains \(v_{\mathfrak p}(J)\), so it generates \(J_{\mathfrak p}\) locally. Localize the inclusions just proved and sum over \(j\). Equality of modules can be tested at all primes, giving the asserted global sandwich also when the bank is linearly dependent. The upper inclusion follows by evaluation. In particular \(V_{\mathfrak p}=C_{\mathfrak p}\) away from rational primes \(p\le h\).

## Actual interpolation nodes at the small rational primes

For each rational prime \(p\le h\) and **every** \(\mathfrak p\mid p\), take a basis element \(t\) attaining \(v_{\mathfrak p}(J)\). Set
\[
 A_e=\{x\in A:v_{\mathfrak p}(x/t)\ge e\},\qquad d_e=[A:A_e].
\]
Thus \(A_0=A\), \(d_0=1\), and \(d_e\mid d_{e+1}\). Intersect \(A\) with \(J\mathfrak p^e\) by integer normal forms to get \(A_e\). This works at the other primes since \(A\subset J\). Stop at an \(E\) with \(d_E>h\). If \(b\) is the ramification index above \(p\), one may take \(E=b\lceil\log_p(h+1)\rceil\): the multiples of \(t\) already give \(p^{\lceil\log_p(h+1)\rceil}\) distinct cosets at that depth.

For \(0\le i\le h\) take mixed-radix digits of \(i\) in the bases \(d_{e+1}/d_e\), for \(0\le e<E\). In each quotient \(A_e/A_{e+1}\) assign its digit zero the zero representative, and assign distinct coset representatives to all used digits. Form \(z_i\in A\) by adding its representatives. Ordinary Smith coordinates allow direct integer indexing of any required coset in a finite quotient. Only the first \(h+1\) possible digits per level can be requested, even if the group order is huge. Congruence of \(z_i,z_j\) modulo \(A_e\) is equivalent to \(i\equiv j\bmod d_e\), by their first differing digit. More generally an arbitrary \(x\in A\) matches one of the \(d_e\) digit prefixes. This counting statement can use an abstract completion of the unused digit choices in each quotient.

Among \(z_0,\ldots,z_{j-1}\), every \(x\in A\) therefore has at least \(\lfloor j/d_e\rfloor\) matches mod \(A_e\). Equality holds at \(x=z_j\) for each \(e\), and \(z_j\) has zero matches at all depths \(e\ge E\). Summing the counts gives
\[
 v_{\mathfrak p}\left(\prod_{i<j}(x-z_i)\right)
 \ \ge\ jv_{\mathfrak p}(t)+\sum_{e\ge1}\lfloor j/d_e\rfloor
 \ =\ v_{\mathfrak p}\left(\prod_{i<j}(z_j-z_i)\right).
\]
This includes the case that the left side is infinite. For each \(j\le h\), divide its numerator polynomial by the displayed product evaluated at \(z_j\). The resulting Newton polynomial has values in \(R_{\mathfrak p}\) on \(A\), vanishes at earlier nodes and takes value one at its own node. These polynomials, one per degree through \(h\), form a basis of \(K[X]_{\le h}\). Their unitriangular evaluation matrix proves that all Newton coefficient vectors of \(f\) are \(R_{\mathfrak p}\)-linear combinations of \(f(z_0),\ldots,f(z_h)\), and therefore that these actual values generate \(V_{\mathfrak p}\). This reasoning only interpolates evaluations on the specified \(A\).

Globally sum \(h!C\) and the \(R\)-spans of all evaluated rows from all small-prime grids. The result is contained in \(V\) by construction and equals it at every localization by the preceding two arguments. It is computed by a single ordinary normal-form sum, including marked rotations of each generating row. At most \(nh\) prime ideals are needed. Factoring the defining polynomial at these numerical small odd primes is polynomial in \(n,h\), and the unique dyadic prime and its ramification index are explicit. Ideal arithmetic, HNF, Smith coordinates and local valuations take polynomial bit cost on these inputs. For example the intersection chain has index at most \((N\mathfrak p)^E\) inside \(A\), by mapping \(A\) into \(J/J\mathfrak p^E\); \(E\le n\lceil\log_2(h+1)\rceil\). This controls the intermediate basis and representative heights, even when the source is given in an unreduced basis. Products, translations and the \(h+1\) polynomial evaluations per prime have polynomial written height, including the original source denominators. No large input-dependent integer is factored.

## A union of direct scalar decoders

Fix a finite paid list of scalar rows \(\lambda_i\) for which \(P_i(X)=\lambda_iF(X)\) is nonconstant. For \(A\ne0\) each \(J_i=J_{\lambda_i}\) is nonzero since a nonconstant univariate polynomial cannot be constant on the infinite set \(a+A\). Put \(q_d(y)=\operatorname{Tr}(d y\bar y)/n\) and \(g_d(J)=(NJ)^{2/n}\operatorname{GM}(d)\). Give centers \(c_i\in K\), totally positive \(d_i\in K^+\), and nonnegative real weights \(w_i\) with positive sum. A sufficient coverage certificate for a protected set of original words is
\[
  \sum_i w_i q_{d_i}(P_i(x)-c_i)\ \le\ \sum_i 2w_i g_{d_i}(J_i)
                   \qquad\text{on every protected }x.
\]
Every such \(x\) satisfies one of the closed scalar bounds with positive weight. Run the arbitrary-center \(2g\) ideal decoder for each positive-weight row on \(J_i\) at center \(c_i-P_i(a)\), add \(P_i(a)\) to each reported ideal element, and call the result \(z\). Factor the nonzero polynomial \(P_i(X)-z\) over \(K\) and test every \(K\)-root in the original affine lattice, physical cap and further original conditions. Deduplicating produces the full eligible set under full coverage, and retains every protected original minimizer under minimum coverage. The original objective is compared on actual recovered words. This argument uses finite fibers of nonconstant univariate polynomials. A row depending on several independent field words needs its own fiber solver. [Unary arbitrary-center decoder](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md) · [Joint mean cap for the tag \((1,x)\)](EXACT_UNARY_BALLS_FROM_JOINT_MEAN_METRICS_ON_AFFINE_CAPS.md) · [A. K. Lenstra, factorization over number fields](https://ir.cwi.nl/pub/2541/2541D.pdf)

With \(s\) written rows, bounded-error quantum work is \(2^{O(\log^2(2n))}\operatorname{poly}(s,r,h,n,\beta)\) plus the costs of forming the certificate and evaluating original tests. Amplify the scalar calls over all rows. No canonical flag in native rank \(r\) and no Cartesian product of scalar lists is required. Weights need only certify the bound. For a rational check one can use rational lower thresholds for the \(2g_i\) verified by field norms, and certify the resulting weighted energy bound by a supplied joint positive form or an exact identity. Constructing a favorable menu and establishing its coverage remain source-dependent. [Earlier disjunction by weighted multiplier readings](COFACTOR_RELATIONS_AND_WEIGHTED_INTEGRAL_READINGS_ON_A_DYADIC_GRAPH_LINE.md)

For a small strict example let \(n>2\), \(A=R\), \(a=0\), \(P_1(X)=X,\ P_2(X)=(X-1)(X-2)\). Both centers are zero; use unit metric and equal weights. The difference ideals are \(R\) and \((1-\zeta_{2n})\), respectively. Indeed \(P_2(x)-2=x(x-3)\) is zero in the dyadic residue field, its value at \(1\) is \(-2\), and its value at \(\zeta_{2n}\) has dyadic valuation exactly one. Thus the two closed squared-radius limits are \(2\) and \(2\cdot2^{2/n}\). The entire clipped source given by \(q_0(P_1(x))+q_0(P_2(x))\le4\) is covered. Its point \(x=0\) fails the second scalar test, and its point \(x=2\) fails the first. This separates the two-row coverage certificate from requiring either of these particular rows to cover the entire same cap.

## Selecting the scalar rows from a joint mean metric

Suppose the input gives a positive definite Hermitian field matrix and a common bound on the original tag. Completing the square on the constant coordinate gives \(q_B(F(x)-c)\le H\), where \(B>0\), \(c\in K^r\), \(H\in\mathbb Q\), and \(q_B(v)=\operatorname{av}_\sigma v_\sigma^*B_\sigma v_\sigma\). Compress to the actual difference space \(S=KV\) first. If \(L\) is a basis matrix of this space, write \(F(x)=F(a)+L\psi(x)\). This is a polynomial identity since \(a+A\) is infinite. Compute the minimum-distance projection of \(c-F(a)\) onto \(S\) in the metric \(B\) by solving the field normal equations with \(L^*BL\). Subtract the mean squared perpendicular offset from \(H\). We now use \(B,c,H\) for the resulting direction metric, center and bound, \(V\) for the actual difference module in these coordinates, and \(s=\dim_K S\). A negative bound excludes protection, a zero bound fixes the tag, and a constant tag requires a separate original fiber solver. Assume \(s,H>0\).

In the chosen coordinates exact Hermitian elimination gives \(B=T^*\operatorname{diag}(d_1,\ldots,d_s)T\), with \(T\) invertible over \(K\) and each \(d_i\in K^+\) totally positive. Indeed the pivots are ratios of consecutive principal minors, positive at every embedding. For \(t_i\) the rows of \(T\), set \(J_i=t_iV,\ g_i=g_{d_i}(J_i)\). All \(J_i\) are nonzero and \(t_i\psi(X)\) is nonconstant since the centered curve spans \(S\). The mean bound gives
\[
                 \sum_{i=1}^s q_{d_i}\big(t_i\psi(x)-t_i c\big)\le H .
\]
Hence the \(s\) computed rows cover every protected point whenever \(H\le2\sum_i g_i\). Use the disjunctive decoder above on those rows. Its classical preparation and number-field root work are polynomial in all written dimensions, numerical degree and original bits. Field elimination admits determinant/minor height bounds polynomial in the field degree, matrix size and input bit length; all ideal operations use ordinary normal forms. The quantum calls have native rank one for every \(s\). This supplies the menu from the given joint metric and affine source even when \(s\) or the polynomial degree grows.

The coverage implication holds at its closed endpoint. Running the menu always returns original candidates, and needs no sum-of-radicals comparison when coverage is already promised. Two inexpensive numerical certificates are also available. For any rational \(0<\eta<1/2\), \(g_i^n=(NJ_i)^2N_{K/\mathbb Q}(d_i)\) is positive rational; use rational bisection and exact power comparisons to obtain \(g_i\ge l_i\ge(1-\eta)g_i\). The work and precision are polynomial in the written data and \(\log(1/\eta)\), since the logarithm of the larger of this rational and its reciprocal is polynomially bounded. Then \(H\le2\sum_i l_i\) certifies coverage, in particular whenever \(H\le2(1-\eta)\sum_i g_i\).

For an exact closed sufficient test, compute the ordinary index \(D=[\bigoplus_i J_i:TV]\) by Smith form. With the induced metric \(g_B(V)=\operatorname{covol}_{B}(V)^{2/(ns)}\) one has
\[
        g_B(V)^s = D^{2/n}\prod_i g_i .
\]
Indeed \(TV\) is isometric to the original \(V\), is a sublattice of the orthogonal sum of its coordinate images, and has covolume \(D\) times the product of their covolumes. Consequently
\[
 H\le 2s\left(\prod_i g_i\right)^{1/s}
       =2s\,g_B(V)D^{-2/(ns)}
\]
implies coverage; raising to the \(ns\)-th power gives a rational comparison of polynomial bit length. This explicitly prices the index from using the actual coordinate ideals. All trials at any fixed finite family of coordinate choices may likewise be charged. No bound on that index is assumed.

For an equal-scale calibration of arbitrary numerical degree \(s\), take \(A=\mathbb Z\subset K,\ a=0,\ \psi_i(X)=\binom Xi,\ 1\le i\le s\). Evaluation at the integers \(1,\ldots,s\) is unitriangular, and all integer evaluations are integral, so \(V=R^s\). For \(B=I\) the computed rows have \(g_i=1,\ D=1\) and the bound is \(H\le2s\) for every rational center. This example illustrates the change of radius available from scalar root readout on a curve; its original one-dimensional source also permits elementary search. In the same ordinary source the single falling-factorial tag \(h!\binom Xh\) has \(C=R\) and \(V=h!R\), so the earlier arithmetic sandwich is sharp uniformly in \(h\).
