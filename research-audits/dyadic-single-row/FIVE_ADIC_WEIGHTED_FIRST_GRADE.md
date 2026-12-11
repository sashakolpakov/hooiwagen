# A weighted first-grade evaluator on the two five-primary arms

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\) for dyadic \(n\ge2\), with ordinary squared coefficient norm \(q_0\). Write \(q(x,y)=q_0(x)+q_0(y)\). In the reference graph \(L_0=\{(x,y)\in R^2:y=x\bmod QR\}\), \(Q\ge2\) dyadic, impose one primitive linear equation on \((x,y)\) at each of \((2+i)^j,(2-i)^k\), where \(i=\zeta^{n/2}\). Denote the resulting lattice by \(C\), its nonzero squared minimum by \(\mu\), and the physical integer coordinates of \(w=(x,y)\) by \(w_1,\ldots,w_{2n}\). The stated bit costs use the written binary moduli and normals. These inputs include the two-track [fixed-five transport](FIXED_FIVE_UNITARY_TRANSPORT.md).

For integral units \(U_i\) in a finite unramified extension of \(\mathbb Q_2\), consider
\[
 \Phi_C(U)=\sum_{0\ne w\in C}2^{q(w)}\prod_{i=1}^{2n}U_i^{[w_i]_3},
 \qquad [a]_3\in\{0,1,2\}.
\]
This converges coefficientwise and has total tag degree at most \(4n\). The ambient index of \(C\) has prime factors only two and five, so \(C\cap3R^2=3C\). In particular the distinct shortest words have distinct tags. Consequently \(v_2(\Phi_C)=\mu\) with probability at least \(3/4\) for independent uniform nonzero residues in a field with at least \(16n\) nonzero elements, by polynomial identity testing on the first coefficient. The valuation is always at least \(\mu\). The [characteristic-two CRT readout](CHARACTERISTIC_TWO_CRT_READOUT_AUDIT.md) proves the sharper open injectivity radius \(q<3\mu\) and treats physical pins. Here we compute the unpinned weighted value to **relative** precision, then give a limit on one proposed way of obtaining its valuation.

## Gaussian-fiber evaluation

Let \(p_+=2+i,p_-=2-i\), let \(j_+=j,j_-=k\), and write the normals as \((a_\pm,b_\pm)\). Define
\[
 t_\pm=\min(j_\pm,v_{p_\pm}(a_\pm+b_\pm)),\quad
 h=\prod p_\pm^{t_\pm},\quad D=\prod p_\pm^{j_\pm-t_\pm}.
\]
The [two-prime fiber calculation](FIVE_ADIC_ONE_DIGIT_MINIMA.md) gives all feasible differences as \(y-x=Qhz\), \(z\in R\). For fixed \(z\) the first arm ranges over a single CRT coset \(x_0+DR\). Indeed at one prime the congruence is \((a+b)x\equiv-Qb h z\pmod{p^{j_p}}\). Whenever \(t>0\), primitivity makes \(b\) a unit. Once solvable it fixes \(x\bmod p^{j_p-t}\). Thus the affine fiber and its representative cost polynomially many bit operations. Its grade is
\[
 \frac{Q^2|h|^2}{2}q_0(z)+2q_0(x+Qhz/2).
\]
In the Gaussian basis \(1,\zeta,\ldots,\zeta^{n/2-1}\), the second term separates into ordinary Gaussian squares. Rounding in each real coordinate gives the minimum \(\nu_z\) for \(z\ne0\). At \(z=0\) the least **nonzero** grade is \(B_0=2|D|^2\).

For any integer \(W\ge0\), the following algorithm returns \(\mu\) and \(2^{-\mu}\Phi_C(U)\bmod 2^{W+1}\). Supply the units modulo \(2^{W+1}\); the operation does not write \(\mu\) leading zero bits.

1. Find \(\mu\) by doubling the cap from one, enumerating \(q_0(z)\le\lfloor2B/(Q^2|h|^2)\rfloor\) and testing the fiber minima, including \(B_0\). Minimize at the first successful cap. This cap is below \(2\mu\). One may also stop at the known incumbent \(B_0\). For an integer squared radius \(K\), a vector in the coefficient ball has integer one-norm at most \(K\). Canonical ordered signed-unit representations enumerate all such vectors in \((2n+1)^{O(1+K)}\) time, including rejected nodes and without duplicate leaves.
2. Enumerate \(z\ne0\) through \(Q^2|h|^2q_0(z)/2\le\mu+W\). Discard fibers with \(\nu_z>\mu+W\). At each Gaussian site sum the four-coordinate tag monomials for the local choices of \((x_i,y_i)\), grouped by **excess** above the rounded local minimum. These excess grades are nonnegative integers: they are differences of the integral local grade \(|x_i|^2+|y_i|^2\). If a correction from a nearest Gaussian integer has real displacement \(c\in\mathbb Z\) along one axis, its excess is at least \(2|D|^2(c^2-|c|)\). Inspecting both axes through \(|c|\le1+\sqrt{W/(2|D|^2)}\) includes every local correction of excess at most \(W\), including every tie. Multiply the local excess polynomials, truncating above \(W-(\nu_z-\mu)\). Evaluate at two modulo \(2^{W+1}\), shift by \(2^{\nu_z-\mu}\), and sum. Each tag uses the real and imaginary coefficients of both arms at that one site.
3. In the diagonal fiber write \(x=y=Dv\). Its grade is \(B_0q_0(v)\). Skip it if \(B_0>\mu+W\). Otherwise sum local tag polynomials with grade variable counting \(q_0(v)\) through \(\lfloor(\mu+W)/B_0\rfloor\le1+\lfloor W/B_0\rfloor\). Omit degree zero after multiplying. A coefficient of degree \(l\ge1\) is shifted by \(2^{B_0 l-\mu}\). This treats every nonzero diagonal word and omits the zero word exactly once.

The cost, including the minimum search, rejected fibers, and the truncated products, is
\[
 (2n+1)^{O(1+\lfloor2(\mu+W)/(Q^2|h|^2)\rfloor)}
 \operatorname{poly}(\text{input bits},W+1,f),
\]
where \(f\) is the residue-field degree. An unramified basis modulo \(2^{W+1}\) uses \(O(f(W+1))\) bits per scalar. For the tag probability above one may take \(f=O(\log n)\); construction from a degree-\(f\) irreducible binary polynomial costs polynomial time in \(n\) even by enumeration. The cost is quasipolynomial at polynomial relative precision when the displayed integer radius is \(O(\log n)\). No uniform bound on that radius is assumed.

## A fixed-filter lower bound for the unpinned valuation

The following family is an actual special-unitary transport and has an elementary shortest word. Its role is to test the cost of replacing the return constraint by a short signed linear combination of low-dimensional readings **before** evaluating the independent tags.

Put
\[
 A_0=\begin{pmatrix}-3&4\\-4&-3\end{pmatrix},\qquad
 e=\min\{l\ge1:5^{4l}>n\},\qquad d=5^e,
 \qquad V=A_0^e/d .
\]
Choose the least dyadic \(Q>2d^2\). Thus \(\sqrt n<d^2\le25\sqrt n\). The matrix \(V\) is special unitary, with \(V\equiv I\bmod4\) at two. Define \(N=L_0\cap A_0^e R^2\). The inverse image of \(L_0\) under \(A_0^e\) inside \(R^2\) is a systematic dyadic graph: the last entry of \((-1,1)A_0^e\) is odd. Multiplication by \(A_0^e=dV\) maps it onto \(N\) and scales squared grades by \(d^2\).

The integral Smith factors of \(A_0^e\) are \(1,d^2\). Indeed its determinant is \(d^2\) and \(A_0^e\equiv(-6)^{e-1}A_0\bmod5\) by Cayley–Hamilton, so some entry is a unit modulo five. Its image is therefore one primitive congruence modulo \(d^2\), or one at each of \((2+i)^{2e},(2-i)^{2e}\). Modulo five the image has slope three, since the first column has slope \(4/3\bmod5\). The image of \((1,1)\) in its cyclic integer cokernel generates modulo five, hence generates modulo \(d^2\). Coordinatewise this gives \((x,x)\in N\) exactly when \(x\in d^2R\). The two coprime ambient indices give
\[
 E=L_0/N\simeq (\mathbb Z/d^2)^n,\qquad \mu(N)=2d^4>2n .
\]
For the minimum, the diagonal attains \(2d^4\) and any off-diagonal word costs at least \(Q^2/2>2d^4\).

Let \(F:E\to\mathcal O\), where \(\mathcal O\) is the ring of integers in a finite unramified extension of \(\mathbb Q_2\), with \(F(0)\) a unit. Suppose \(F\) is a sum of \(T\) terms, each an arbitrary function of at most \(k\) homomorphisms from \(E\) into cyclic groups. The coefficients and functions may be chosen after the entire lattice input. They are fixed across words, grades, and draws of the tags. Let \(\Phi_F\) sum over all nonzero words of \(L_0\) with the same nome and tags as above, multiplying each term by \(F(w\bmod N)\). Then
\[
 T(d^2)^k<2^n\quad\Longrightarrow\quad
 \Pr_U\big[v_2(\Phi_F(U))<\mu(N)\big]\ge3/4 .
\]

To see this, let \(s_u\in E\) be the syndrome of \((u,u)\) for \(u\in\{0,1\}^n\). The matrix \([F(s_u-s_v)]_{u,v}\) has rank at most \(T(d^2)^k\): each term has at most \((d^2)^k\) different rows, since each cyclic image has order at most \(d^2\). One may take the rank over the fraction field even if individual terms have nonintegral coefficients. If all off-diagonal entries reduced to zero, the determinant would be a unit, contradicting this bound. Thus some difference \(w=(u-v,u-v)\ne0\) has a unit value of \(F\). Its grade is at most \(2n\), and its coordinates all belong to \(\{-1,0,1\}\). It is the unique least-grade integer vector with its mod-three coordinate monomial. The coefficient of that monomial in \(\Phi_F\), viewed as a tag polynomial before evaluation, has valuation exactly \(q(w)\): every other contribution to it is divisible by \(2^{q(w)+1}\).

Let \(b\) be the minimum valuation of the coefficients of this tag polynomial. Then \(b\le2n<\mu(N)\), and \(2^{-b}\Phi_F\) reduces to a nonzero polynomial of degree at most \(4n\). Independent nonzero residues from a set of size at least \(16n\) give the claimed probability by Schwartz–Zippel. In contrast, the genuine zero-syndrome series always has valuation at least \(\mu(N)\). This proof addresses mixed-characteristic carries after substitution at two and uses a single unpinned scalar output.

In particular an explicit sum of Frobenius orbits of additive characters is subject to the bound: the characters in one such orbit are powers of one character and the orbit sum factors through its cyclic image. For \(k=O(\log n)\) the required number of terms is \(\exp(\Omega(n))\). The statement concerns integral fixed filters of the specified form. It leaves open nonlinear contraction, tag-dependent selection and direct first-minimum algorithms. In fact the elementary diagonal test above solves the exhibited family.
