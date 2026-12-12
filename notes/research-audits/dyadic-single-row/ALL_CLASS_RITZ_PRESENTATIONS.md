# An adverse presentation of every marked input for binary Ritz extraction

Alexander Kolpakov

Let \(G,J\) be any integral positive definite marked cyclotomic input of ordinary dimension \(D\ge2\). Given a nonnegative binary integer cap \(T\), a deterministic polynomial-bit algorithm constructs a basis of the **same marked lattice** with three properties.

* The [degree-one binary variational search](../../../code/research-audits/dyadic-single-row/polynomial_ritz_word.py), with its cheapest written column as incumbent, returns energy greater than \(T\). This holds in every coordinate order, after gcd normalization, for every rational amplitude admitted at the least integer threshold.
* Every nonzero word through \(T\) uses all written coordinates. Even exact search in every proper written coordinate subspace misses the cap.
* Every nonzero integral ring multiple of the gcd-normalized extracted word or an individual written column has energy greater than \(T\).

One may take \(T=F B\) for any original incumbent \(B\) and positive factor \(F\) in binary. The statement covers nonprincipal and high-normalized-minimum inputs directly, since basis changes preserve the lattice, metric, mark up to conjugacy, and class. It concerns the specified written-basis algorithm. Adaptive subsequent rebasing, jointly optimizing several outputs, saturation to the full intersection with a field line, and higher-degree extraction remain available. An independently supplied incumbent already below the requested cap survives by design.

## Preparing the basis

In a current presentation write \(P_b=(b,Jb,\ldots,J^{n-1}b)\), so \(P_b z\) gives scalar multiplication of the word by \(z\) in the power basis. Bound the extreme singular values of \(G^{1/2}P_b\) by an upper bound \(S_b\) and, for \(b\ne0\), a positive lower bound \(s_b\). Irreducibility makes \(P_b\) injective on scalars. Traces of \(P_b^tGP_b\) and its inverse give bounds rounded outwards to powers of two, with polynomial bit length.

First hide the cap from every coordinate hyperplane as in the [fixed-prefix construction](../cm-packet-audit/FIXED_PREFIX_SUPPLIER_LIMIT.md). The following choice also controls the generated orbit lattices of the columns. Let \(K=\lfloor\sqrt{T\max_i(G^{-1})_{ii}}\rfloor,\ m=2K+2,\ t=(1,m,\ldots,m^{D-1})^t\). On every nonzero cap word \(x\), \(t^tx\ne0\) by successive reduction modulo \(m\). Put \(v=(-\sum_{j=2}^D t_j,1,\ldots,1)^t\), so \(t^tv=0\). The basis change \(U=I+bvt^t\) has determinant one and inverse \(I-bvt^t\). Choose a positive integer
\[
 b>\max(K,(\sqrt T+\max_i S_{e_i})/s_v).
\]
Every coordinate of \(U^{-1}x\) is nonzero. For the new column \(e_i+b t_i v\), every nonzero multiplied length exceeds \(\sqrt T\) by the reverse triangle inequality and \(\|z\|_2\ge1\) for a nonzero integral scalar. Write \(G_0,J_0\) for the resulting presentation.

Compute an integer \(H\) at least as large as \(2,D,T,\|G_0\|,\|G_0^{-1}\|,\max_i S_{e_i}\), and \(1/s_{e_1}\), using \(G_0,J_0\) for the fresh orbit bounds. Set \(a=2^{64}H^{10}\) and use
\[
 P=\operatorname{diag}\left(\begin{pmatrix}a&2a+1\\1&2\end{pmatrix},I_{D-2}\right),
 \qquad G'=P^tG_0P,\quad J'=P^{-1}J_0P .
\]
Every prehidden coordinate of a nonzero cap word is nonzero, with magnitude at most \(H\). Its new first two coordinates are \(-2z_1+(2a+1)z_2,\ z_1-az_2\), so both remain nonzero; all others are unchanged. The transformations and their inverses have polynomial bit size.

## Stability of the extraction

Set \(v_*=(1,2,0,\ldots)^t,\ g=(G_0)_{11}\ge1,\ M=G'/(a^2g)\). Write \(P=a e_1v_*^t+E\), with \(\|E\|<3\). Then \(\|M-v_*v_*^t\|\le40H/a\). The signed box radius satisfies \(R\ge a/\sqrt H\) by the first row \((-2,2a+1,0,\ldots)\) of \(P^{-1}\) and the integral nonzero incumbent.

Put \(s=R(R+1)/3\). After removal of the common trace shift and division by \(sga^2\), the linear pencil is \(K_a=2M-(6+1/s)\operatorname{diag}(M)/5\). Its limit \(K_*\) has first block \(\left(\begin{smallmatrix}4/5&4\\4&16/5\end{smallmatrix}\right)\) and is zero elsewhere. Its simple least eigenvalue is below \(-2\), with eigengap above two. A least direction is \((1,-d_0,0,\ldots)\) for \(d_0=(\sqrt{109}-3)/10\). We have \(\delta=\|K_a-K_*\|\le160H/a+2/s\). A unit threshold witness exceeds the least Rayleigh quotient of \(K_a\) by at most \(1/(sga^2)\). The gap and the variational inequality put it within Euclidean distance \(2\sqrt{\delta+1/(sga^2)}\) of one of the two signed unit limit eigenvectors.

Use \(X_i=x_i/R\). Multiply the threshold witness by \(\sqrt{1+d_0^2}\) and choose its sign. On the entire cube its amplitude differs from \(X_1-d_0X_2\) by at most \(4\sqrt{D(\delta+1/(sga^2))}\). The normalized energy differs from \((X_1+2X_2)^2\) by at most \(40DH/a\). The normalized integer threshold \(U'/(ga^2 R^2)\) differs from \(\Lambda=(29/5-4d_0)/3\) by at most
\[
 \frac{s}{R^2}(40DH/a+\delta)+3/R+1/(ga^2R^2).
\]
Here \(s/R^2=(1+1/R)/3\). With the stated \(a,H\) each error is below \(10^{-5}\). The normalized signed loss therefore differs pointwise by less than \(10^{-3}\) from
\[
 [(X_1+2X_2)^2-\Lambda](X_1-d_0X_2)^2 .
\]
This comparison holds uniformly after fixing arbitrary values of every nuisance coordinate. The [four-branch interval table](UNARY_RITZ_EXTRACTION.md#the-implemented-binary-splitting-rule) separates each tested conditional loss mean from zero by more than \(1/25-40\cdot10^{-5}\). Through five binary splits, normalized discrete endpoints differ from their dyadic real endpoints by at most \(5/R\) by the integer midpoint rule. Coupling a uniform interval grid to its uniform interval costs at most a further \(2/R\) in coordinate distance. An individual first pin can similarly be clamped to the limiting interval. Both partial derivatives of the limiting quartic have magnitude below 64, giving an additional error below \(1024/R\). Thus the strict signs persist, with nuisance coordinates processed anywhere in the order. Both first-half choices are covered for either active axis. The implemented preference for the eligible lower half gives \(|x_1+2x_2|>R/8\).

## Physical cost

Put \(u=x_1+2x_2\), and denote the prehidden basis columns by \(c_j\). The raw output is
\[
 (a u+x_2)c_1+u c_2+\sum_{j>2}x_jc_j .
\]
Write \(g_x\) for its ordinary coordinate gcd in the written basis, so \(1\le g_x\le R\). Since \(|u|\le3R\) and \(|x_j|\le R\), the triangle inequality shows that after gcd division and multiplication by any nonzero integral ring scalar \(z\) its length is at least
\[
\frac{R}{g_x}[(a/8-1)s_{c_1}-(D+1)\max_j S_{c_j}]\|z\|_2>\sqrt T .
\]
The coefficient in brackets is positive by the choice of \(H,a\). For either of the new first two columns the corresponding lower bound is \(a s_{c_1}-2\max_j S_{c_j}>\sqrt T\). The other columns retain the first-stage guarantee. This proves the assertion about the incumbent and each generated orbit lattice without solving an additional shortest-vector instance.

## Exact four-dimensional check

For \(G=3I-J-J^t\) with the degree-four negacyclic shift \(J\), direct enumeration gives minimum \(3\) and exactly \(48\) nonzero vectors of energy at most \(8\). After the change of basis, all \(48\) have four nonzero written coordinates. The degree-one program used a 413-bit box radius, made 1,656 binary splits and retained a word of energy 346,898,691. Mapping this word back and evaluating it with the original Gram matrix gives that same energy. The replay verifies the determinant of the change of basis and the isometry equation for the transported mark. [Basis construction and replay](../../../code/research-audits/dyadic-single-row/ritz_adverse_basis.py)
