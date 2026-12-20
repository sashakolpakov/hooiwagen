# Two-stage approximation of the canonical polygon

Alexander Kolpakov — Advent 2026

**WORKING MANUSCRIPT CHAPTER — 10 December 2026.** This chapter constructs the algorithm `Approx` from the preceding rank-one, square-root and improvement constructions. The combinatorial shape estimates are developed separately in the companion on primary Section 16. Here they are applied to actual computed forms, with the order of every operation specified. The result is initially relative to a correct rank-two oracle. The final section explains why the field-tower construction supplies that oracle without calling `Find` or assuming the current-field approximation theorem.

All statements about completed outputs hold for arbitrary oracle answers that pass the exact acceptance tests. Almost-sure termination and conditional expected costs require the stated Gaussian sampling and correct rank-two contracts. No success probability for sampling a shortest vector is used.

## 1. Source, degree and the theorem to be proved

Let \(E=E_{N}\) be the maximal real subfield of the \(4N\)-th cyclotomic field, with \(N\) dyadic, and \(O\) its ring of integers. The input is a written \(O\)-lattice \(U\) of native rank \(\delta \ge 2\), with a positive symmetric metric \(h\) defined over \(E\), and a rational \(0<\eta \le 1\). Let \(\beta\) be their total binary length. Nonfree modules and arbitrary rational metric heights are allowed. The underlying ordinary metric is \(\operatorname{tr} h\), where \(\operatorname{tr}=\operatorname{Tr}_{E/\mathbb Q}/N\).

The normalized Arakelov degree is denoted \(\deg\). In particular, for \(U=\bigoplus_i a_i e_i\),

\[
\exp(-2N\deg U)=\operatorname{Norm}\bigl(\prod_i a_i\bigr)^2 \operatorname{Norm}\bigl(\det(h(e_i,e_j))\bigr).
\tag{1}
\]

The right side is a positive rational number computed exactly. Write \(\mu_{\mathrm{av}}(U)=\deg U/\delta\). This is a slope, not the shortest squared length. The canonical polygon \(p_{U}\) is the least concave majorant of the largest degree attained by a saturated submodule of each rank. Its slopes are \(\mu_{1}(U)\ge \dots \ge \mu_{\delta}(U)\). For a chain \(W\) of canonical terms containing \(0,U\), let \(p_{W}\) interpolate its rank-degree points. Then \(p_{W}\le p_{U}\) and \(p_{W}(\delta)=\deg U\).

Put \(t_{g}=g(\delta -g)\), \(\tau =\lfloor \delta^{2}/4\rfloor\), and \(\delta_{0}=\lfloor \delta /2\rfloor\). A shape \(\nu =\sum_{g} a_{g} \omega_{g}\) has \(a_{g}\) columns of height \(g\), total number of columns \(\nu_{1}=\sum_{g} a_{g}\), and

\[
\begin{aligned}
p(\nu)&=\sum_{g} a_{g} p(g),\qquad f(\nu)=\sum_{g} a_{g} t_{g},\\
\nu^{\circ}&=\nu -a_{\delta} \omega_{\delta}.
\end{aligned}
\tag{2}
\]

The actual flag lattice \(L_{\nu}(U)\) and its natural tensor metric \(T_{\nu}\) are the integral compact constructions of the earlier flag-lattice and Pieri chapters. They are not replaced by the full tensor ambient lattice or by its rational span.

The sampling oracle is the preceding Gaussian-rounding interface: on each valid written dual-lattice Gaussian instance, conditionally on the entire history, its law is within the requested total variation error \(\epsilon\in\{1/4,1/8\}\) of that Gaussian. Its response has at most \(B^{c_{s}}\) bits for an instance of \(B\) bits. This finite response-length contract is used in the height proof; an ideal Gaussian has unbounded support.

A correct rank-two oracle takes \(O^{2}\) with \(g_{r,t}=r(z_{1}-tz_{2})^{2}+z_{2}^{2}/r\), where \(r\) is dyadic and \(t \in E\), and \(\kappa \ge 0\) specified by a dyadic \(\exp (2\kappa)\). It returns either an \(O\)-valued symmetric form \(h_{2}\) with \((1/3)g_{r,t}\le h_{2}\le a_{0} \exp (2\kappa)g_{r,t}\), or a saturated line \(\ell\) with \(\deg_{g_{r,t}} \ell >\kappa\). Here \(a_{0}\) is a fixed dyadic upper approximation to \(C_{a} \Theta_{0}(N)^{4}\). Its answer may depend on every preceding history. The integrality, definiteness, bounds, inclusion and strict degree tests are exact. No shortest-vector answer is required of this oracle.

**Theorem 1 (oracle-parameterized approximation).** With a correct rank-two oracle over \(O\), the algorithm below terminates almost surely for a Gaussian sampling oracle. It returns a chain \(W\) of canonical terms, a positive integer \(m\), integral positive forms \(\phi_{g}\) on \(L_{m\omega_g}(U)\), \(0<g<\delta\), and an integral positive form \(F\) on \(U\) with a positive rational \(a\). They satisfy

\[
\begin{aligned}
\delta^{2}&\le m\le C \delta^{2} \log (2\delta N/\eta)/\eta,\\
\phi_{g}&\le \exp (2m(p_{W}(g)+3\eta /16)) T_{m \omega_{g}},\\
p_{W}&\le p_{U}\le p_{W}+3\eta /16,
\end{aligned}
\tag{3}
\]

\[
\begin{aligned}
(3/10)a h&\le \delta F\le a h,\\
\log a&\le 2p_{W}(1)+1+4\log \Theta_{0}(N)+C_{c} \delta^{2},\\
p_{W}(1)&\le \mu_{1}(U),\qquad \Theta_{0}(N)=17N \sqrt{\log (2N^{2})}.
\end{aligned}
\tag{4}
\]

The chain contains every canonical term whose adjacent slope gap is greater than \(3\eta /8\). For the numerical \(D\) chosen below, put

\[
X=N(2D+1)^{\delta^{2}} \beta.
\tag{5}
\]

Outside rank-two oracle calls, all computed objects have \(X^{C}\) bits, and the conditional expected number of classical steps and sampling-oracle calls is at most \(X^{C}\). The sampling instances have ordinary rank at most

\[
N(2D+1)^{\delta (\delta -1)/2}
\tag{6}
\]

and \(X^{C}\) bits. Each rank-two query has \(O(N(N+c_{Q}))\) bits, independently of \(\beta\). Constants have one absolute exponent on \(\beta\); \(C\) may depend on the fixed sampler output exponent. The expected costs of an actual rank-two implementation and of an actual sampler are charged by substitution, not hidden in (5).

## 2. Majorized forms and their exact operations

At each real place \(v\), the norming set \(P_{v}\) of \(L_{\nu}\) consists of its complex unit flag vectors. It is compact, spans the complexified representation, and is a unitary-group orbit. A majorized form is a triple \((\phi,G,s)\), with \(\phi\) an \(O\)-valued symmetric form positive at every place, \(G\) a positive \(E\)-valued metric, \(s>0\) rational, and

\[
\operatorname{Tr}(G_{v}^{-1}\phi_{v})\le 1,\qquad \sup_{p \in P_{v}} G_{v}(p,\bar p)\le s.
\tag{7}
\]

The trace in (7) is the ordinary matrix trace at that place. It is not the normalized field trace. Positivity gives \(\phi_{v}\le G_{v}\). Averaging \(p\otimes\bar p\) over the unitary orbit gives \(T_{v}^{-1}/R\), \(R=\operatorname{rk} L_{\nu}\); hence

\[
G_{v}\le s R T_{v}.
\tag{8}
\]

The compact norming set is used in the proof of a bound, not enumerated as part of an algorithm.

There are five operations used below.

**Weak duality.** If \(W\) is a saturated rank-\(g\) submodule of \(U\), the actual saturated line \((\bigwedge^g W)^{\otimes m}\in L_{m\omega_g}\) has degree \(m \deg W\) and is spanned by a real flag vector at every place. Restrict \(\phi \le G\) to this line. In a pseudo-basis \(a e\), the coefficient ideal \(a^{2} \phi (e,e)\) is a nonzero integral ideal. Its norm is at least one. Multiplying \(\phi_{v}(e,e)\le s T_{v}(e,e)\) over the embeddings and using the degree formula yields

\[
2m \deg W\le \log s.
\tag{9}
\]

This argument applies to every saturated \(W\) and does not require knowing one of maximal degree.

**Products.** If two majorized forms are given on \(L_{\nu}\) and \(L_{\nu'}\), restrict \(\phi\otimes\phi'\) and \(G\otimes G'\) to the actual saturated \(L_{\nu +\nu '}\). Integral values are preserved. In a \(G\otimes G'\)-orthonormal basis, the trace on the subspace is a partial sum of nonnegative diagonal terms, so it is at most

\[
\operatorname{Tr}(G^{-1}\phi) \operatorname{Tr}(G'^{-1}\phi ')\le 1.
\]

A unit flag tensor in the subspace is a product of the corresponding unit flag tensors. Its new majorant is at most \(ss'\). Thus logarithmic bounds add exactly. This operation does not presume that an orthogonal projection is integral.

**Determinant lines.** For each \(k\ge 1\) the proved unary powering and rounded-square-root construction gives a majorized form on \((\bigwedge^\delta U)^{\otimes k}\) with logarithmic bound

\[
2k \deg U+c_{\phi},\qquad c_{\phi}=2\log \Theta_{0}(N)+12.
\tag{10}
\]

The numerical powering exponents in that construction are at most \(N\). Its simultaneous height proof, and its conditional expected at most \(2\log_{2} N\) sampling calls, were established in the rank-one bootstrap chapter.

**General square roots.** For a shape \(\nu\) with \(l\ge 1\) columns, acquire all component labels of the tensor-square filtration. Their shapes \(\lambda\) satisfy \(\lambda \le 2\nu\) in dominance order and have at most \(2l\) columns, including multiplicities. From a majorized form on each \(L_{\lambda}\) of bound at most \(\exp (\Omega)\), the proved filtered rounding construction returns \((F,sT_{\nu},s)\) with

\[
\begin{aligned}
(3/10)sT_{\nu}&\le R F\le sT_{\nu},\\
\log s&\le \Omega /2+\theta_{0}+z(l),\\
\theta_{0}&=\log \Theta_{0}(N),\qquad z(l)=C_{z} \delta^{2} \log (1+l).
\end{aligned}
\tag{11}
\]

The earlier chapter proves the stronger constant \(3/5\) for its direct implementation; (11) is the weaker common interface. The algorithm uses each actual component majorant, not a requested solution of a norm inequality. Only its analysis takes the maximum \(\Omega\). Its exact integral comparison maps, acceptance tests and simultaneous filtered-rounding height bound have already been constructed.

**Rectangular improvement.** Let \(m=2j\ge 4\), \(0<g<\delta\), \(\Sigma=L_{m\omega_g}\), and let \(\alpha\) range over nonempty partitions with at most \(\min (g,\delta -g)\) parts, \(\alpha_{1}\le m\), and even \(|\alpha |\). This is \(P_{j}\). If \(a=\alpha_{1}\) and \(c_{1},\dots,c_{a}\) are its column lengths, put

\[
\begin{aligned}
\lambda^{-}&=\sum_{i} \omega_{g-c_{i}},\qquad \lambda^{+}=\sum_{i} \omega_{g+c_{i}},\\
\nu (\alpha)&=2(m-a)\omega_{g}+\lambda^{-}+\lambda^{+}.
\end{aligned}
\tag{12}
\]

Here \(\omega_{0}=0\). The acquired positive weights \(w_{\alpha}\) are those of the quantitative tensor construction. Explicitly, with \(t=t_{g}\), \(e=|\alpha |\), \(b_{e}=\binom{t+e}{t}\), choose the prescribed dyadic upper approximation

\[
\begin{aligned}
\epsilon_{\alpha} &\mathrel{\text{approximately}} 2^{t} b_{e}^{2} \min (1,(\delta_{0} e/m)^{e/2});\\
w_{\alpha}&=\epsilon_{\alpha}\qquad \text{ if } e<4t+8,\\
w_{\alpha}&=(3j)^{t} \epsilon_{\alpha}\qquad \text{ otherwise }.
\end{aligned}
\tag{13}
\]

Every approximation in this chapter lies between its displayed target and four times that target, by the fixed dyadic convention. These are computable weights with numerical \(m\) charged; they are not arbitrary unspecified constants. Given a majorized form on \(\Sigma\), component forms of bounds \(\exp (\Omega_{\alpha})\), and a written positive power of two \(B_{\mathrm{sum}}\) satisfying

\[
\sum_{\alpha} w_{\alpha} \exp (\Omega_{\alpha}/2)\le B_{\mathrm{sum}},
\tag{14}
\]

the proved improvement iteration returns either a height-reset majorized form of bound at most \(\exp (c_{Q})B_{\mathrm{sum}}\) or a saturated rank-\(g\) \(W\) with \(2m \deg W\ge \log B_{\mathrm{sum}}\). Its expected trial bound, exact oracle tests and all-height proof were established in the improvement chapter. In particular it uses at most

\[
2+\max (0,\Omega_{\mathrm{in}}-\log B_{\mathrm{sum}})
\tag{15}
\]

improvement steps, and at most \(16\operatorname{rk}\Sigma\) trials per step in conditional expectation. It does not call an approximation or filtration algorithm on \(U\). The only non-sampling oracle used by this operation is the explicit rank-two oracle.

## 3. A reset that prevents height accumulation

We record the reset because a separate polynomial height bound for each iteration would be insufficient. Suppose \((\Sigma,T)\) has \(\beta_{\Sigma}\) bits and \((\phi,G,s)\) is majorized on an irreducible unitary norming orbit. Let \(s'\ge 4s\) be a power of two. There is a polynomial-time construction of \((\phi,G',s')\) whose entire encoding has

\[
(\beta_{\Sigma}+|\log s|+|\log s'|)^{C} \text{ bits }.
\tag{16}
\]

The bound does not depend on the old denominator of \(G\).

Indeed, set \(G_1=G+sT\). By (8), \(sT\le G_{1}\le s(R+1)T\) and its norming bound is at most \(2s\). In the fixed field-coordinate basis, compute a dyadic \(\tau_{0}>0\) that bounds every local least eigenvalue of \(T\) below. Such a bound has polynomial binary length: the ordinary rational trace Gram has a determinant/trace eigenvalue bound, and the fixed cyclotomic basis converts it to a local bound. Choose a dyadic \(\epsilon\) with

\[
s \tau_{0}/8 < RN \epsilon \le s \tau_{0}/4.
\]

Round the field coordinates of \(G_{1}\) to nearest multiples of \(\epsilon\), symmetrically, obtaining \(G_{2}\). The cyclotomic coordinate bound makes every local entry error at most \(N \epsilon\). Therefore

\[
-(s/4)T\le G_{2}-G_{1}\le (s/4)T.
\]

With \(G'=(4/3)G_{2}\) one has \(G\le G_{1}\le G'\le (5/3)G_{1}\). Thus the relative trace only decreases and the new norming bound is at most \((10/3)s\le s'\). The coefficients of \(G'\) lie on the explicitly chosen rational grid. Their magnitude and denominator satisfy (16).

The same bound holds for \(\phi\): it is \(O\)-valued on the fixed actual module and \(\phi \le G'\le (5/3)s(R+1)T\). The group of integral symmetric forms is a written rational lattice, obtained from the coefficient ideals of \(\Sigma\). A bound at all embeddings in that fixed lattice bounds both numerator and denominator. Archimedean size alone would not bound denominators of an arbitrary rational matrix.

When no \(s'\) is specified, choose the least power of two at least \(4s\). Then \(s'<8s\) and the logarithmic loss is less than \(\log 8<3\). This loss is charged explicitly in the second-stage shape estimate.

## 4. Finite parameters and the shape estimates used by the algorithm

The [shape-error companion](SHAPE_ERROR_POTENTIALS_AND_TWO_STAGE_CONTRACTION.md), published at SHA-256 6cd9b2f69433f4504a03da6ca3482d0d568a5e7a363e7349d32d10f11591e891, proves the estimates in this section, with a finite choice of absolute constants. We state the complete interface so that the computation below has no unknown numerical thresholds.

Set

\[
\begin{aligned}
c(l)&=4\theta_{0}+C_{c} \delta^{2}(1+\log l),\qquad l\ge 1,\\
A_{*}&=\eta /(4\tau),\\
m_{c} &\mathrel{\text{approximately}} C_{m} \delta^{2} \log (2\delta N/\eta)/\eta,\\
L&=\log (2N)+\delta^{2}+\log (1/\eta),\\
M &\mathrel{\text{approximately}} \exp (C_{M} L),\qquad D=16\tau M.
\end{aligned}
\tag{17}
\]

The \(m_{c}\) and \(M\) are powers of two. For the fixed improvement constant choose

\[
\begin{aligned}
\Delta &=2^{\delta^{2}} N \lceil \log_{2} D\rceil,\\
\Theta &\mathrel{\text{approximately}} \Delta^{C},\qquad c_{Q}=22\log \Theta.
\end{aligned}
\tag{18}
\]

The exponent \(C\) in (18) is fixed by the prior completion, tail and rank-two-oracle guards; it is chosen before \(C_{M}\). In particular \(c_{Q}=O(\log (2N)+\delta^{2}+\log\log D)\). The oracle normalization \(a_{0}\) is bounded by a fixed multiple of \(\Theta_{0}(N)^{4}\) and is included in these fixed guards. The constant order is \(C_{z},C_{c}\) first, then \(C_{a}\ge \max (6,2\exp (1+16C_{c}))\) for the field-tower oracle, then the improvement constants and the exponent defining \(\Theta\), then \(C_{m},C_{M}\). In particular \(c(l)\) and the final form bound below do not depend on \(c_{Q}\). This is the noncircular constant order needed by the rank-four application.

Choose \(C_{c},C_{m},C_{M}\) in the order established in the shape companion so that

\[
\begin{aligned}
c(2l)/2+c_{\phi}/2+\theta_{0}+z(l)&\le c(l),\\
\log 4+(\delta^{2}/2)\log (1+l)&\le c(l),\\
c(m_{c})&\le \eta m_{c}/8,\qquad m_{c}\ge \delta^{2},\\
M&\ge \max (m_{c},N,2^{\delta^{2}}),\qquad \log D\le 2\log M,\\
c(D)+c_{\phi}+c_{Q}&\le (\log M)^{2},\\
\eta M^{1/4}&\ge \delta^{3}(\log M)^{4}.
\end{aligned}
\tag{19}
\]

The required larger constant in \(\log M\ge C'(L+c_{Q})\) is also imposed. The apparent \(\log\log D\) in \(c_Q\) is harmless: with \(\log M=C_{M} L+O(1)\), it is at most \(O(L+\log C_M)\), while the left side grows linearly in \(C_{M} L\). The companion gives the finite constant-selection argument for all these inequalities. Consequently

\[
\log D=O(\log (2N)+\delta^{2}+\log (1/\eta)).
\tag{20}
\]

All parameters are obtained from logarithm approximations of fixed absolute accuracy followed by dyadic rounding. The algorithm never loops up to \(\exp (A)\) or up to an input denominator. The numerical \(D\), shape counts and all representation dimensions are charged below.

For a function \(H\) on shapes, \(H(0)=0\), the shape bound for \(A\) and a concave \(p\) with \(p(0)=0,p(\delta)=\deg U\) is

\[
\begin{aligned}
H(\nu)&\le 2p(\nu)+A f(\nu)+c(\nu_{1})\\
\text{ if } \nu \ne 0, a_{\delta}&=0, \nu_{1}\le D.
\end{aligned}
\tag{21}
\]

For full columns use an actual determinant-line form (10): if \(\lambda =\lambda^{\circ}+k \omega_{\delta}\), \(k\ge 1\), define its form by product, so

\[
H(\lambda)\le H(\lambda^{\circ})+2k p(\delta)+c_{\phi}.
\tag{22}
\]

This extension is essential in both stages. It is not an assumption that full determinant columns vanish.

For \(A\ge A_{*}\) put

\[
\begin{aligned}
A'&=(1-1/(2\tau))A,\\
B_{g}(i)&=2i p(g)+A't_{g} i+(A/2)M+c(M).
\end{aligned}
\tag{23}
\]

The rectangular estimates from the companion are as follows. If \(H\) satisfies (21), and \(\gamma_{g}(0)=0\) with

\[
\begin{aligned}
\gamma_{g}(i)&\le B_{g}(i)\qquad \text{ for } i\le M \text{ or } i \text{ even },\\
\gamma_{g}(i)&\le B_{g}(i)+A/2+c(1)\qquad \text{for every } i,
\end{aligned}
\tag{24}
\]

then, when computing the next even \(m>M\) from earlier indices, the weaker second inequality for \(i<m\) already implies

\[
\begin{aligned}
&\sum_{\alpha} w_{\alpha} \exp (\gamma_{g}(m-\alpha_{1})\\
&+H(\lambda^{-})/2+H(\lambda^{+})/2)\\
&\le \exp (B_{g}(m)-c_{Q}-2),
\end{aligned}
\tag{25}
\]

\[
B_{g}(m)-c_{Q}-2>2mp(g)+A(t_{g}-1)m+c(m).
\tag{26}
\]

The weight estimates use \(m\ge 2^{\delta^{2}}\), not merely \(m\ge 2\delta^{2}\). Finally, if \(H'\) is constructed by products of the \(\gamma_{g}\) above \(D/2\) columns with logarithmic reset loss at most 3, and by (11) downwards for \(l\le D/2\), using \(H'\) on components with more than \(l\) non-full columns and \(H\) on the remaining components, then

\[
H'(\nu)\le 2p(\nu)+(1-1/(4\tau))A f(\nu)+c(\nu_{1}).
\tag{27}
\]

The dominance argument behind this last assertion distinguishes \(\lambda^{\circ}\), not just \(\lambda\): if \(\lambda \le 2\nu\) has at most \(l\) non-full columns, its \(f\)-value is at most \(2(1-1/(2\tau))f(\nu)\). Otherwise the already improved value at the larger non-full column count is available. The inequalities (19) absorb the square-root and determinant-line losses. This is why the downward schedule is necessary.

## 5. First stage: rectangular improvement or an actual canonical term

A family \(C\) stores a majorized form for each nonzero \(\nu\) with \(a_{\delta}=0\) and at most \(D\) columns. Its extensions to full columns are the products (22), using the precomputed determinant-line forms. Let \(H\) be the logarithm of these actual stored bounds. The input of this stage is a chain \(W\) of canonical terms, the known polygon \(p=p_{W}\), a rational \(A\ge A_{*}\), and a family satisfying (21).

For each \(g=1,\dots,\delta -1\), initialize \(G_g(i)=C(i\omega_g)\), \(1\le i\le M\). Then for even \(m=M+2,M+4,\dots,D\) perform the following operations in that order.

1. Define \(G_{g}(m-1)\) as the product of \(G_{g}(m-2)\) and \(C(\omega_{g})\).
2. On \(L_{m\omega_g}\), form the product \(G_{g}(m-2) \otimes C(2\omega_{g})\). This is the input form to rectangular improvement.
3. For every \(\alpha \in P_{m/2}\), \(a=\alpha_{1}\), form on the actual \(L_{\nu}(\alpha)\) the product

\[
G_{g}(m-a) \otimes G_{g}(m-a) \otimes C(\lambda^{-}) \otimes C(\lambda^{+}).
\tag{28}
\]

   Factors of shape zero are omitted. All \(m-a\) are smaller than \(m\), including \(m-a=0\), so the required rectangular forms have already been computed.
4. Set \(y=B_{g}(m)-c_{Q}-2\) and choose the prescribed dyadic \(B_{\mathrm{sum}}\) between \(\exp (y)\) and \(4\exp (y)\). Run the proved improvement procedure with (28), the input in step 2, and \(B_{\mathrm{sum}}\). If it returns \(W_{\mathrm{new}}\), stop the stage with that submodule. Otherwise store its output as \(G_{g}(m)\).

The total shape \(\nu (\alpha)\) can have \(2m\) columns. The construction does not request \(C(\nu (\alpha))\) from a family stored only through \(D\). It builds (28) from the available smaller pieces and uses the compact lattice and maps through \(2D\). Both the extra dimensions and their numerical degree are paid.

**Lemma 2 (first-stage output).** Every completed first stage returns either a nonzero proper canonical term \(W_{\mathrm{new}}\) with \(\deg W_{\mathrm{new}}>p(\operatorname{rk} W_{\mathrm{new}})\), or rectangular forms whose actual logarithmic bounds satisfy (24). Every improvement call in the stage has

\[
\Omega_{\mathrm{in}}-\log B_{\mathrm{sum}}\le A+c(2)+c_{Q}+2.
\tag{29}
\]

**Proof.** The initial bounds follow from (21) and the first rectangular inequality in the shape companion. The odd index \(m-1\) is a product with \(C(\omega_{g})\); it therefore has the permitted \(A/2+c(1)\) slack. Inductively the half logarithmic bound of (28) is precisely the exponent inside (25). Thus the written \(B_{\mathrm{sum}}\) satisfies (14). An improved form has logarithmic bound at most

\[
\log B_{\mathrm{sum}}+c_{Q}\le y+\log 4+c_{Q}\le B_{g}(m),
\]

proving (24) at the even index. No equality involving a transcendental logarithm is used as a test; the factor-four dyadic upper approximation suffices.

Suppose instead that the procedure returns a rank-\(g\) saturated \(W_{\mathrm{new}}\). Define \(u(0)=0\), \(u(\delta)=p(\delta)\), and for \(0<g'<\delta\) set

\[
u(g')=p(g')+(A/2)t_{g'}+c(m)/(2m).
\tag{30}
\]

It is concave. By (21) for the existing \(C(m\omega_{g'})\) and weak duality (9), it majorizes the degree of every saturated submodule. The returned degree and (26) give

\[
\begin{aligned}
2m \deg W_{\mathrm{new}}&\ge \log B_{\mathrm{sum}}\ge y\\
&>m(u(g-1)+u(g+1)).
\end{aligned}
\tag{31}
\]

At an endpoint the right side only decreases; in the interior use \(t_{g-1}+t_{g+1}=2t_{g}-2\) and concavity of \(p\).

For clarity, the canonical-term criterion used here is elementary. If a concave \(u\) majorizes all submodule degrees and \(2\deg W>u(g-1)+u(g+1)\), then \(g\) is a strict vertex of \(p_{U}\). Let \(Y\) be its canonical term. If \(W\) differs from \(Y\), their intersection has rank \(g-c\) and their sum has rank \(g+c\) for some \(c\ge 1\). The degree inequality for intersection and sum, followed by concavity, yields

\[
\begin{aligned}
2\deg W&\le \deg W+\deg Y\le p_{U}(g-c)+p_{U}(g+c)\\
&\le p_{U}(g-1)+p_{U}(g+1),
\end{aligned}
\]

contradicting the strict inequality. Thus \(W=Y\). Applying this to (31) proves the first alternative. Equation (26) also implies \(\deg W_{\mathrm{new}}>p(g)\), since \(t_{g}\ge 1\) and \(c(m)\ge 0\).

Finally step 2 has bound

\[
\begin{aligned}
\Omega_{\mathrm{in}}&\le B_{g}(m-2)+4p(g)+2At_{g}+c(2)\\
&=B_{g}(m)+2t_{g}(A-A')+c(2).
\end{aligned}
\]

Since \(2t_{g}(A-A')\le A\) and \(\log B_{\mathrm{sum}}\ge B_{g}(m)-c_{Q}-2\), (29) follows. This bounds the number of improvement steps on every attempted rectangular position, including positions at which a section is returned. \(\square\)

## 6. Second stage: all shapes, in a well-founded order

Assume the first stage returned the rectangular forms rather than a section. Keep the old family \(C\) and form a new family \(C'\).

For each \(\nu =\sum_{g<\delta} a_{g} \omega_{g}\) with \(D/2<\nu_{1}\le D\), take the product of \(G_{g}(a_{g})\) for \(a_{g}>0\), then apply the reset of Section 3 with the least dyadic \(s'\ge 4s\). This is \(C'(\nu)\). Its logarithmic bound is at most \(3+\sum_{g} \gamma_{g}(a_{g})\).

Next descend through \(l=D/2,D/2-1,\dots,1\). For every \(\nu\) with no full columns and exactly \(l\) columns, acquire its tensor-square component labels. For a component \(\lambda\), use \(C'(\lambda)\) if \(\lambda^{\circ}\) has more than \(l\) columns, and \(C(\lambda)\) otherwise. Extend either family by its precomputed determinant-line form when \(\lambda\) has full columns. Apply the actual square-root algorithm (11) to these component forms; its output is \(C'(\nu)\).

This is a finite dependency order. Every component has at most \(2l\le D\) columns. Its new part has more than \(l\) columns and was computed earlier, or its old part was present before the stage. No fixed point or simultaneous nonlinear solve is required. The second-stage estimate (27) applies to these actual forms, including the product reset loss and full-column extensions. Therefore \(C'\) satisfies (21) for

\[
\bar A=(1-1/(4\tau))A.
\tag{32}
\]

The operations at \(l\le D/2\) return scalar majorants \(sT_{\nu}\), with the two-sided inequality (11). This fact is retained for the final output, rather than discarded after obtaining only an upper norm bound.

## 7. Initialization and the outer iteration

Start with \(W=\{0,U\}\), so \(p_{W}(g)=g \mu_{\mathrm{av}}(U)\). Compute the least positive integer \(b\) such that \(\phi_{0}=b h\) is \(O\)-valued on \(U\). To do so evaluate \(h\) on all pairs of an ordinary \(\mathbb Z\)-basis of \(U\) and take the least common multiple of the denominators of their coordinates in a fixed integral basis of \(O\). This computes \(b\) with polynomial binary length; it does not enumerate \(b\) integers.

Choose a power of two \(A_{0}\) between \(B\) and \(4B\), where

\[
B=\max (1,\log b-2\mu_{\mathrm{av}}(U)).
\tag{33}
\]

Compute the determinant-line forms (10) for \(1\le k\le D\). For every nonzero shape \(\nu\) with no full columns and at most \(D\) columns, of column lengths \(c_{i}\), form the restriction to the actual \(L_{\nu}\) of

\[
\phi_{\nu}=\bigotimes_i\bigwedge^{c_{i}}(b h).
\tag{34}
\]

It is integral and positive. For \(0<g<\delta\), \(g\le t_{g}\) and \(\log b\le 2\mu_{\mathrm{av}}(U)+A_{0}\). Consequently

\[
\phi_{\nu}\le \exp (2p_{W}(\nu)+A_{0} f(\nu))T_{\nu}.
\]

Choose a dyadic \(s\) between \(R\) times the right scalar and four times it, \(R=\operatorname{rk} L_{\nu}\), and set \(C(\nu)=(\phi_{\nu},sT_{\nu},s)\). Its relative trace is at most one. The dimension formula and (19) give \(\log (4R)\le c(\nu_{1})\), so this initial family satisfies (21).

Now set \(A=A_{0}\). While \(A>A_{*}\), run the following outer iteration.

* Run the first stage with the current \(W,A,C\). Whenever it returns \(W_{\mathrm{new}}\), adjoin that term to \(W\) and rerun the first stage, still with the old \(C\) and the same \(A\).
* When the first stage returns all rectangular forms, execute the second stage, replace \(C\) by \(C'\), and replace \(A\) by \(\max (A_{*},(1-1/(4\tau))A)\).

If a new term is adjoined, it is a canonical term and has degree strictly above the old polygon at its rank. Thus no term of that rank was already in \(W\). Canonical terms form a chain, so adjoining it preserves the invariant. The new polygon is pointwise at least the old one. Hence the old family still satisfies (21), without recomputation, for the enlarged chain. There are at most \(\delta-1\) such restarts in the entire execution, not \(\delta-1\) per outer iteration.

After a successful second stage, (32) proves the shape invariant for the new \(A\). If \(A\) is clamped upward to \(A_{*}\), the same bound still holds because \(f(\nu)\ge 0\). Since \(A_{0}\ge 1>A_{*}\), there is at least one outer iteration. The number is at most

\[
1+4\tau \log (A_{0}/A_{*})=O(\delta^{2} \log (2\beta /\eta)).
\tag{35}
\]

The last estimate uses the original bit bound \(|\deg U|\le \beta^{C}\) and \(\log b\le \beta^{C}\). Every intermediate A is \(A_{*}\) or \(A_{0}\) times a bounded power of the rational number \(1-1/(4\tau)\), so its written height is polynomial in the original parameters. The algorithm counts iterations of this rational contraction; it does not scan the real value of the degree.

## 8. Certificate and form at termination

At termination \(C\) satisfies (21) for \(A_{*}=\eta /(4\tau)\). Set \(m=m_{c}\) and take

\[
\begin{aligned}
(\phi_{g},s_{g} T,s_{g})&=C(m_{c} \omega_{g}),\\
(F,a h,a)&=C(\omega_{1}).
\end{aligned}
\tag{36}
\]

These forms were produced in the square-root part of the last second stage, since \(m_{c}\le M\le D/2\). Their scalar majorants and two-sided inequalities are therefore known. With \(t_{g}\le \tau\) and (19),

\[
\begin{aligned}
\log s_{g}&\le 2m p_{W}(g)+A_{*}\tau m+c(m)\\
&\le 2m p_{W}(g)+(\eta /4)m+(\eta /8)m\\
&=2m(p_{W}(g)+3\eta /16).
\end{aligned}
\tag{37}
\]

For every saturated rank-\(g\) submodule, (9) and (37) give \(\deg W\le p_{W}(g)+3\eta /16\). Taking the least concave majorant proves (3). This is a certificate on actual lattices consisting of explicit integral matrices, not just an assertion that the polygon is close.

To obtain the slope-gap conclusion, let a canonical term have rank \(g\) and gap greater than \(3\eta /8\). Then \(p_{U}(g)-(3\eta /16)\) lies strictly above the midpoint of \(p_{U}(g-1),p_{U}(g+1)\). Since \(p_{W}\ge p_{U}-3\eta /16\) and \(p_{W}\le p_{U}\), the polygon \(p_{W}\) has a strict vertex at \(g\). Such a vertex is one of the given chain points. The uniqueness of a canonical term of that rank identifies it with the desired term.

For \(\nu =\omega_{1}\), (11) gives the two-sided form bound in (4). The shape bound gives

\[
\begin{aligned}
\log a&\le 2p_{W}(1)+A_{*}(\delta -1)+c(1)\\
&\le 2p_{W}(1)+1+4\theta_{0}+C_{c} \delta^{2}.
\end{aligned}
\tag{38}
\]

Here \(p_{W}(1)\le p_{U}(1)=\mu_{1}(U)\). The bound in (38) does not depend on \(c_{Q}\) or on the constant \(a_{0}\) of the rank-two oracle. Those constants affect the auxiliary degree \(D\) and the computation, not the final approximation factor in (38).

Every accepted primitive operation has integral, positive output with the asserted invariant. Thus (3)–(4) and (35) hold in every terminating execution, even if an arbitrary sampling oracle obstructs termination. The expected termination claim is proved separately below.

## 9. Actual finite-dimensional arithmetic and exact acceptance

The representation dimensions are bounded by the Weyl formula

\[
\begin{aligned}
\operatorname{rk} L_{\nu}&=\prod_{a<b} (1+(\nu_{a}-\nu_{b})/(b-a))\\
&\le (1+l)^{\delta (\delta -1)/2}
\end{aligned}
\tag{39}
\]

for at most \(l\) columns. There are at most \((1+D)^{\delta}\) stored shapes, and at most \((1+m)^{\delta_0}\) rectangular labels. The compact constructions require at most \((1+2D)^{O(\delta^{2})}\) arithmetic operations on polynomial-height data. They enumerate semistandard tableaux or the specified compact flag-vector grids, not all coordinates of a \(\delta^{|\nu |}\) tensor space.

For completeness, the map acquisition is concrete. A lower unitriangular matrix \(\gamma\) with entries in \(\{0,\dots,l\}\) gives a flag vector \(\gamma p_{\nu}\). Its coordinates are products of minors. These vectors span because a polynomial of individual degree at most \(l\) vanishing on this grid vanishes identically; irreducibility then forces the functional to be zero. Linear algebra selects a basis and computes its Gram matrix. Ideal factors \(a^{\sigma}\) are acquired by exact products and HNF. Products of forms and tensor restrictions are recovered from their values on this basis.

Equivariant maps are obtained from the linear equations \(A\gamma=\gamma A\) for the elementary unipotents, with the already proved normalization and orthogonality conditions. Weight-preserving integral projections in the filtered form construction use HNF adapted to the saturated intersections of the actual weight lattices. Thus integral comparison maps are computed separately from rational orthogonal projections. All component labels, matrices, multiplicities and weights are part of this bounded computation. The exact coordinate reader for a recognized flag line recovers exterior-coordinate ratios and then intersects its annihilator with \(U\) by HNF.

Field comparisons and oracle acceptance are also explicit. An \(E\)-valued symmetric form is positive or semidefinite at every place exactly when its ordinary rational normalized-trace form has the corresponding property; rational matrix decomposition decides this. \(O\)-valuedness is checked in the actual inverse coefficient ideals. Saturation and inclusion are HNF computations. Degree comparisons against a rational exponential reduce via (1) to rational products of ideal norms and field norms. The rank-two queries use dyadic exponentials; their strict line-degree inequalities are therefore exact rational comparisons after raising to a known integer power. No numerical test of an unknown Gaussian probability is required.

Bounds involving logs or exponentials, such as \(y\) and (33), are used only to choose fixed-factor dyadic upper approximations. Certified logarithm approximations at fixed absolute accuracy, and rational upper approximations to their exponentials, suffice. Their cost is polynomial in the bit lengths and in the absolute logarithmic magnitude, which is bounded in Section 10. The finite norming sets used in Gaussian tail arguments are never searched.

## 10. Simultaneous original-height bounds

This section proves the \(X^{C}\) bound, rather than iterating a statement that one polynomial-time call produces polynomially many bits. Such iteration could otherwise raise the exponent once per shape or once per improvement.

First, all fixed lattices and component maps through \(2D\) have \(X^{C}\)-bit encodings by Section 9. The determinant-line initialization also uses powers through \(DN\): its unary bootstrap raises \((\bigwedge^\delta U)^{\otimes k}\) to exponents at most \(N\). Since \(N\le M\le D\), these descriptions remain bounded by a fixed power of \((2D+1)^{\delta^{2}} \beta\). In particular their numerical degrees, ideal products and metric powers are charged.

All logarithmic scales are uniformly bounded. For any majorized form on a rank-\(R\) \(\Sigma\), (8) and integrality imply

\[
\log s\ge 2\deg(\Sigma)/R-\log R.
\tag{40}
\]

Indeed \(\phi \le sRT\) and the determinant inequality for an integral form gives \(2\deg(\Sigma)/R\le \log(sR)\). The degrees of every fixed \(\Sigma\) have polynomial magnitude in its encoding. Upper bounds follow from the initial family, (24), (27), the determinant-line bound and the fact that improvement decreases its current bound. The polygon \(p_{W}\) has original polynomial magnitude: its terms have degree at most \(\beta^{C}\), while a canonical term has degree at least \(\min (0,\deg U)\ge -\beta^{C}\) by concavity. Thus every \(\log s\), \(\log B_{\mathrm{sum}}\), \(A\), \(c_{Q}\), \(\log \Theta\) and scalar logarithm occurring in the constructions has magnitude \(X^{C}\). Dyadic numbers with these logarithms have \(X^{C}\) bits even when their numerical values are exponentially large.

Next consider data passed between iterations.

* The outputs of rectangular improvement and the large-column product step are reset by Section 3. Their heights depend on their fixed lattice and current bounded logarithmic scale, not on old denominators. Outputs of square-root steps have scalar majorants \(sT\) and integral forms bounded by \(sT\), so the same integral-coordinate bound applies directly. Rectangular odd steps and improvement inputs are products of at most four already controlled forms. There is no uncontrolled chain of products passed around an iteration.
* In a determinant-line bootstrap each accepted integral form is bounded relative to its originally computed powered metric. Its height is bounded directly from that metric and the logarithmic recurrence, independently of earlier output denominators.
* In a filtered rounding, the accepted functionals are controlled simultaneously. If \(\chi_{\alpha}\) are the successively accepted values, their correction map is block triangular with injective diagonal \(2\iota_{\alpha}\). The image of the whole vector \((\chi_{\alpha})\) consists of fixed target components plus errors bounded by the exact acceptance tests. A rational left inverse bounds all coordinates simultaneously. Since the \(\chi_{\alpha}\) lie in the fixed direct sum of actual integral dual lattices, clearing its one written denominator gives a polynomial height bound. Centers and partial sums follow from this bound. Applying a fresh polynomial estimate to each previous center is unnecessary.
* In a low-rank completion round, the accepted random-sign functionals have a height bound independent of the form being approximated. Every residual is the original \(K_{1}\) minus the sum of the already bounded correction forms. This gives one bound for all residuals.
* During one improvement step the sampling instance and its preparation forms are fixed. The sampler output-length contract bounds every response. The rank-two query is first sheared and dyadically rounded to its prescribed bounded chart. Correct form answers are integral and have bounded local norm; correct line answers have bounded-below degree and are given in canonical HNF. Both therefore have controlled height. The only state passed between trials is an attained intersection \(\Sigma\) intersect \(J\). It is represented by at most \(\operatorname{rk} \Sigma\) independent, already bounded equations in the original fixed basis, so HNF minor bounds control it directly.

Finally, the terms inserted into \(W\) have original polynomial height. Their degrees have the lower bound just given. The underlying ordinary lattice of a saturated native rank-\(g\) submodule has rank \(gN\). In the fixed original \(\mathbb Z\)-basis, the metric's polynomial-bit eigenvalue floor and the degree bound control its ordinary covolume. The standard determinant bound on a canonical HNF basis then gives \(\beta^{C}\) bits. This is a property of canonical terms and does not use an algorithm that has already found the full filtration.

The nesting depth of the fixed collection of primitive algorithms is absolute. An induction from its innermost loops, using the direct bounds above at each loop boundary, gives \(X^{C}\) bits for every object outside rank-two oracle calls. Rejected samples obey the same output-length contract. Incorrect or arbitrarily long rank-two responses are not covered by the resource theorem; output soundness still uses the exact tests before acceptance. Under the stipulated correct, canonically encoded oracle, all answers obey the bounds used here.

## 11. Conditional running time and all failed trials

There are at most (35) outer iterations and \(\delta-1\) total section restarts. In a completed first stage there are fewer than \(\delta D\) improvement positions; an interrupted stage has fewer. At each position, (29) and (15) bound the number of improvement steps by \(O(1+A+c(2)+c_{Q})\), uniformly by \(X^{C}\). Product and second-stage square-root operations are indexed by at most \((1+D)^{\delta}\) shapes. The \(D\) determinant-line initializations have their stated numerical powering and rounding costs.

Inside these finite loops, a filtered rounding needs at most two sample proposals in conditional expectation. A random-sign completion round needs at most two sign proposals in conditional expectation. An improvement step needs at most \(16\operatorname{rk}\Sigma\) trials in conditional expectation. These statements hold after every complete history, including all preceding rank-two answers. They are the proved acceptance probabilities of the preceding construction chapters; no independence between a tail test and a line event is substituted for their joint bound.

Apply conditional expectation from the innermost loops outwards. If the conditional expected cost of a reached iteration is at most \(C_{0}\) and its conditional expected number of repetitions is at most \(C_{1}\), the expected sum is at most \(C_{0} C_{1}\): sum over the events that the \(i\)-th iteration is reached and condition on its history. All deterministic loop counts, local dimensions, bit costs and these conditional expectation factors are bounded by \(X^{C}\). The number of nesting levels is absolute, so this proves the outside-oracle expected bound in Theorem 1 with one exponent. It also proves almost-sure termination: every reached retry loop terminates almost surely and only finitely many outer positions can be reached.

All sampling calls are in unary rounding, component rounding or rectangular trials. Their ordinary rank is \(N\) times the native rank of a line, an \(L_{m\omega_g}\) with \(m\le D\), or a component with at most \(2D\) columns. Equation (39) proves (6). The simultaneous height bounds prove the \(X^{C}\)-bit claim for every such instance.

In rectangular trials the prescribed rank-two metric is

\[
\begin{aligned}
g_{r,t}&=r(z_{1}-t z_{2})^{2}+z_{2}^{2}/r,\\
r&=\Theta^{11},\qquad \exp (2\kappa)=\Theta^{4}.
\end{aligned}
\]

The preceding improvement chapter proves, by integral shearing and dyadic metric rounding, that every oracle query has \(O(N(N+c_{Q}))\) bits. This includes the actual \(O\)-module and the exponent parameter, and is independent of the source height \(\beta\). The queries occur at most \(X^{C}\) times in conditional expectation. If \(T_{2}(N,c_{Q})\) is a uniform conditional expected cost for the correct oracle on these inputs, and \(T_{\mathrm{samp}}(R,B)\) a bound for the sampling implementation, a valid end-to-end bound is

\[
\begin{aligned}
&X^{C} [1+T_{2}(N,c_{Q})\\
&+T_{\mathrm{samp}}(N(2D+1)^{\delta (\delta -1)/2},X^{C})].
\end{aligned}
\tag{41}
\]

Every false trial and rejected sample is included. A recognized-failure clock may be imposed only after these component costs have been supplied. Markov's inequality then bounds timeout probability; a timeout is not an accepted certificate. The structural invariant and exact acceptance tests remain valid under any such cutoff.

## 12. The rank-four interface and the field-tower closure

Theorem 1 was proved for an abstract correct rank-two oracle. Its proof never used `Find`, exact canonical filtration of \(U\), or `Approx` itself. This separation is what makes the tower induction legitimate.

At native rank \(\delta =4\) and \(\eta =1\), (20) gives \(D=(2N)^{O(1)}\), \(c_{Q}=O(\log (2N))\), \(X=(2N)^{O(1)} \beta\). Therefore Theorem 1 supplies an actual rank-four approximation algorithm with polynomial outside-oracle cost in \(N,\beta\) and rank-two queries of \((2N)^{O(1)}\) bits independent of \(\beta\). It supplies in particular its correctly identified canonical terms, certificate, and the two-sided integral form (4). If \(Y\) is the first nonzero returned term, linear interpolation gives \(p_{W}(1)=\deg Y/\operatorname{rk} Y\). Thus the bound in (4) is tied to this actual returned \(Y\), not merely to the potentially larger unknown \(\mu_{1}(U)\). These are exactly the objects used in the lower-field restriction step of the separate Section 23 construction. They are not an additional oracle in this chapter.

The dependency order is the following. The rank-two oracle for \(E_1=\mathbb Q\) is the classical Gauss-reduction construction. Assuming the oracle for \(E_{N/2}\), execute the present explicit rank-four algorithm over \(E_{N/2}\) on the restriction of a rank-two \(E_{N}\)-lattice. The proved rank-two tower chapter then constructs the correct oracle for \(E_{N}\) by its trace/intersection and degree tests. Only after this lower-field step is complete is the present algorithm instantiated over \(E_{N}\) at arbitrary rank. Thus every recursive edge strictly decreases the field degree. The construction is not `Approx_N` calling `RankTwo_N` calling `Approx_N`.

For the cost, write \(t_{N}(b)\) for the conditional expected cost of that rank-two algorithm on \(b\) bits, with ordinary sampling calls counted as one. The rank-four conclusion above and the bounded-query proof give an absolute \(c\) with

\[
\begin{aligned}
t_{1}(b)&\le b^{c},\\
t_{N}(b)&\le (2Nb)^{c} [1+t_{N/2}((2N)^{c})].
\end{aligned}
\tag{42}
\]

The source \(b\) occurs only in the leading polynomial. Descending the dyadic tower, the product of the fixed polynomial factors has logarithm \(O\bigl(\sum_{j\le\log_2 N}\log(2N/2^j)\bigr)=O(\log^2(2N))\). Consequently

\[
t_{N}(b)\le 2^{O(\log^{2}(2N))} b^{C}.
\tag{43}
\]

This does not raise the exponent of \(b\) once per field level. The reset of oracle-query height to a bound independent of \(b\) is essential.

Choose

\[
m_{*}=\lceil (2N/\eta)^{C \delta^{2}} 2^{C \delta^{4}}\rceil
\]

large enough to dominate \(N(2D+1)^{\delta^{2}}\) and the query-height polynomial. From (20), this is possible with one absolute \(C\). Substituting (43) in the already proved assembly yields the primary bound

\[
2^{O(\log^{2}(2N))}(m_{*} \beta)^{C}
\tag{44}
\]

with a Gaussian sampling oracle counted as one step per call; every sampling instance has rank at most \(m_{*}\) and \((m_*\beta)^C\) bits. Substituting the independently constructed Gaussian sampler gives its charged quantum implementation. For fixed native rank and inverse \(\eta\) of polynomial numerical size, these are strict quasipolynomial dimension bounds with fixed polynomial dependence on the original height.

The separate Section 23 proof remains the cited proof of the rank-two restriction/intersection algorithm; this chapter discharges its formerly isolated rank-four approximation premise by the explicit two-stage construction above. The conversion from approximate polygons to the full canonical filtration, with certificates checked by `Find/Verify`, requires the separate elementary-modification argument of Section 24. It is not inferred solely from (3), since arbitrarily small slope gaps may remain.

## Sources and review scope

The primary source is *Quasi-polynomial quantum algorithms for lattices*, pinned at commit 487d55985d80f85f6b749248c513ec43eae38336:

https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf

The operative development is primary Sections 17.1–17.16, with the shape estimates in Section 16. The exact arithmetic and simultaneous bit proof use Appendix C.5–C.8 and Appendix D.1–D.4. The canonical-term criterion and the gap conclusion are Lemmas 10.11 and 10.13; certificate soundness is Definition 15.13 and Corollary 15.14. The term-height argument is the proof of Proposition 24.1(b), independently of `Find`.

The construction uses the reviewed manuscript chapters on actual flag lattices, integral Pieri maps, quantitative tensor norms, Gaussian rounding, rank-one bootstrap and shape square roots, flag-vanishing completion, rank-two pullbacks, and the improvement iteration. The new shape companion proves the numerical estimates (19), (25)–(27). The tower manuscript is [RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md](RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md); its rank-four assembly premise is supplied by this chapter, with the well-founded order stated in Section 12.
