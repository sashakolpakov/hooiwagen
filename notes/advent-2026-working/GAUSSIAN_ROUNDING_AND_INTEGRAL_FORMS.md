# Gaussian rounding and the construction of integral forms

**Alexander Kolpakov — Advent 2026**

**WORKING CHAPTER 23 — 10 December \(2026.*^{*}\) This chapter proves an algorithm that turns majorized forms on the components of a tensor filtration into a positive integral form on the original module. The quantum operation is the previously constructed ordinary dual-Gaussian sampler. Every accepted output is checked by exact arithmetic. The chapter proves both the expected number of sampling calls and a simultaneous bit bound for the entire adaptive rounding history. [Chapter 24](RANK_ONE_BOOTSTRAP_AND_SHAPE_SQUARE_ROOTS.md) constructs the rank-one initial forms and proves the shape square-root step.

The preceding algebraic unit constructs the integral comparison maps and the actual lattices on which we round. The quantitative tensor unit supplies their norm estimates. Here those maps and bounds are written inputs. This separation will let us identify exactly where the later construction uses quantum computation.

## 1. Conventions and the available sampling algorithm

Let \(E\) be the totally real dyadic cyclotomic field of degree \(N\), let \(O\) be its ring of integers, and put \(\operatorname{tr}=\operatorname{Tr}_{E/Q}/N\). We use the integral basis \(\theta _{0}=1, \theta _{j}=z^{j}+z^{-j}, 1\le j<N\), from Chapter 20. It is orthogonal for \(\operatorname{tr}(ab)\), with squared lengths \(d_{0}=1\) and \(d_{j}=2\) for \(j>0\). Its normalized-trace dual satisfies

\begin{align*}
 & O^{\#} = Z \theta _{0} + \sum _{j>0} Z(\theta _{j}/2), \\
 & O \subset  O^{\#} \subset  (1/2)O,   4(O^{\#})^{2} \subset  O. \tag{1}
\end{align*}

A lattice \(\Sigma\) over \(O\) is an actual projective \(O\)-module of finite rank, written by a pseudo-basis and fractional coefficient ideals. \(\Sigma ^{\vee}=\operatorname{Hom}_{O}(\Sigma ,O)\). All metrics in this chapter are positive at every real embedding. For a metric \(S=(S_{v})\), its ordinary real form is \(\operatorname{mean}_{v} S_{v}\). If \(S\) is defined over \(E\), this is \(\operatorname{tr}\) composed with \(S\). The same convention applies to linear functionals \(c\).

For a free abelian lattice \(L\), a positive form \(S\) on \(L_{R}\), and a real functional \(c\), define the dual Gaussian by

\begin{align*}
 & \Pr [y] = \exp (-\pi  S^{-1}(y-c,y-c)) / \rho _{S^{-1}}(L^{\vee}-c), \\
 & y \in  L^{\vee}=\operatorname{Hom}(L,Z). \tag{2}
\end{align*}

Here \(\rho _{Q}(A)=\sum _{a \in  A} \exp (-\pi  Q(a,a))\); the subscript is a form, not a width. The inverse form in (2) is on the dual vector space.

The preceding quantum chapters prove the following interface. Given an ordinary integral positive Gram \(b\), a rational positive form \(S\), a rational functional \(c\) and \(\epsilon\) in \(\{1/4,1/8\}\), the condition

\begin{align*}
 & \operatorname{Tr}(S^{-1}b) \le  1/(4 \ln (2/\epsilon )) \tag{3}
\end{align*}

permits sampling (2) to statistical distance at most \(\epsilon\). Its expected preprocessing and each subsequent sample cost \(2^{O(\log ^{2}(2D))} \operatorname{poly}(\beta )\), where \(D=\operatorname{rank}_{Z} L\) and \(\beta\) includes the written rational input. Every advice string used by the circuit is verified. The accuracy holds conditionally on every preceding history and every valid advice string, not merely for the marginal distribution of an isolated call. Advice may be cached for a repeated \(b\). This is the actual circuit and advice-acquisition theorem of the earlier chapters, rather than a new sampling assumption.

We first prove the probability estimates that make this sampler useful for rounding.

## 2. Gaussian estimates with their normalizers

**Lemma \(1.*^{*}\) Suppose \(b\) is positive on \(L_{R}\) and \(b(w,w)\ge 1\) for every nonzero \(w\) in \(L\).

\((a)\) If \(\operatorname{Tr}(S^{-1}b)\le 1/8\), then \(\rho _{S}(L \setminus  \{0\})\le 1/100\).

\((b)\) If \(\rho _{S}(L \setminus  \{0\})\le 1/100\), a sample \(y\) from (2) satisfies, for \(z \in  L_{R}\) and \(x\ge 1\),

\begin{align*}
 & \Pr [ |(y-c)(z)|^{2} > x S(z,z) ] \le  1.03 \exp (-x). \tag{4}
\end{align*}

\((c)\) If \(\operatorname{Tr}(S^{-1}b)\le 1/16\) and \(c=0\), then for every nonzero \(e \in  L_{R}\),

\begin{align*}
 & \Pr [y(e)=0] \le  3/4. \tag{5}
\end{align*}

**Proof.** We recall the quadratic Gaussian-tail inequality proved in the Gaussian class-state chapter. In a Euclidean space, for a lattice Gaussian of width one and center \(c\), a positive semidefinite operator A has upper-tail threshold

\begin{align*}
 & (\sqrt{\operatorname{Tr} A}+\sqrt{2x \Vert A\Vert })^{2}/(2\pi ),
\end{align*}

with probability at most \(\exp (-x)\) times the ratio of the centered Gaussian normalizer to the normalizer at \(c\). That proof is by a Gaussian moment bound, Poisson summation and Markov's inequality, and applies to every positive rational metric.

For \((a)\), use the space \((L_{R},S)\), the centered Gaussian on \(L\), and the operator \(A=S^{-1}b\). Since \(\Vert A\Vert \le \operatorname{Tr} A\le 1/8\), at \(x=6\) the threshold is at most

\begin{align*}
 & (\sqrt{1/8}+\sqrt{12/8})^{2}/(2\pi ) < 1.
\end{align*}

All nonzero lattice vectors have \(b\)-value at least one. Thus, writing \(R=\rho _{S}(L \setminus  \{0\})\), we obtain \(R/(1+R)\le \exp (-6)\), whence \(R\le \exp (-6)/(1-\exp (-6))\le 2\exp (-6)<1/100\).

For \((b)\), the assertion is immediate if \(z=0\). Otherwise apply the same tail inequality on \((L_{R}^{*},S^{-1})\) to the orthogonal projection onto \(S(z, .)\). Its trace and norm are both one, and its quadratic value on \(w\) is \(w(z)^{2}/S(z,z)\). For \(x\ge 1\),

\begin{align*}
 & (1+\sqrt{2x})^{2}/(2\pi ) \le  x.
\end{align*}

Poisson summation gives

\begin{align*}
 & \rho _{S^{-1}}(L^{\vee}-c) \\
 & = (\det _{L} S)^{1/2} \sum _{a \in  L} \exp (-\pi  S(a,a)) \exp (2\pi  i c(a)). \tag{6}
\end{align*}

The centered numerator is at most \(1.01(\det _{L} S)^{1/2}\), while the denominator is at least .\(99(\det _{L} S)^{1/2}\). Their ratio is at most \(101/99<1.03\), proving (4).

For \((c)\), rescale \(e\) so that \(S(e,e)=1\), which does not change the event. The indicator of \(y(e)=0\) is at most \(\exp (-\pi  y(e)^{2})\). Its expectation is the quotient of centered Gaussian masses for the dual forms

\begin{align*}
 & A=S^{-1}+ e e^{t},    S'=A^{-1}=S-(1/2)S(e, .)^{2}.
\end{align*}

The rank-one inverse identity shows \(S'\ge S/2\) and \(\det _{L} S'=(\det _{L} S)/2\). Consequently \(\operatorname{Tr}(S'^{-1}b)\le 1/8\). Part \((a)\), followed by (6), bounds the numerator by \(1.01(\det _{L} S)^{1/2}/\sqrt{2}\); the denominator is at least \((\det _{L} S)^{1/2}\). Their ratio is less than \(3/4\). No assumption that \(e\) is an integral vector was used. □

The argument for \((a)\) is independent of dimension once the trace is small. In particular it does not replace the lattice minimum by a determinant estimate.

## 3. From an ordinary dual sample to an O-valued functional

An integral form \(\phi\) on \(\Sigma\) means a symmetric \(O\)-valued bilinear form that is positive at all real embeddings. Let \(S\) and \(c\) be defined over \(E\) and suppose

\begin{align*}
 & \sum _{v} \operatorname{Tr}(S_{v}^{-1} \phi _{v}) \le  1/64. \tag{7}
\end{align*}

**Lemma \(2.*^{*}\) The map \(\chi  \to  \operatorname{tr}\) composed with \(\chi\) identifies \(\Sigma ^{\vee}\) with \(\operatorname{Hom}(O^{\#} \Sigma ,Z)\). On a written \(Z\)-basis of \(L=O^{\#} \Sigma\),

\begin{align*}
 & b=4 \operatorname{tr} \text{ composed } \text{ with } \phi ,  S_{\operatorname{ord}}=\operatorname{tr} \text{ composed } \text{ with } S, \\
 & c_{\operatorname{ord}}=\operatorname{tr} \text{ composed } \text{ with } c \tag{8}
\end{align*}

is a valid sampling instance for either error \(\epsilon =1/4\) or \(\epsilon =1/8\). For the ideal Gaussian law on \(\Sigma ^{\vee}\), every \(v, z \in  \Sigma _{v} \otimes  C\) and \(x\ge 1\) satisfies

\begin{align*}
 & \Pr [ |(\chi _{v}-c_{v})(z)|^{2} > x N S_{v}(z,\overline{z}) ] \le  5 \exp (-x). \tag{9}
\end{align*}

**Proof.** Every homomorphism \(L\to Z\) extends uniquely to a rational functional on \(\Sigma _{Q}\). Nondegeneracy of the trace pairing expresses it uniquely as \(\operatorname{tr}\) composed with an \(E\)-linear \(\chi\). For \(y\) in \(\Sigma\), integrality on \(O^{\#} y\) says \(\operatorname{tr}(O^{\#} \chi (y)) \subset Z\). The trace dual of \(O^{\#}\) is \(O\), so \(\chi (y)\) belongs to \(O\). This proves both directions of the identification.

It is also explicit. Extend a given integer functional \(y\) on \(L\) rationally. Then

\begin{align*}
 & \chi (x)=\sum _{j=0}^{N-1} y(\theta _{j} x) \theta _{j}/d_{j}. \tag{10}
\end{align*}

Orthogonality of the \(\theta _{j}\) verifies the formula by pairing with each \(\theta _{j}\). Hence no generator or ideal factorization is required to read the \(O\)-valued sample.

Equation (1) implies that \(b\) in (8) takes integer values on \(L\). Indeed products of two factors from \(O^{\#}\) become integral after multiplication by four, and \(\operatorname{tr}(O) \subset Z\). Its positive values on nonzero lattice vectors are therefore at least one. In a basis adapted to the \(N\) real summands,

\begin{align*}
 & \operatorname{Tr}(S_{\operatorname{ord}}^{-1}b)=4 \sum _{v} \operatorname{Tr}(S_{v}^{-1}\phi _{v})\le 1/16.
\end{align*}

This is less than \(1/(4 \ln  16)\), and so implies (3) for both allowed \(\epsilon\).

For real \(z\) in the \(v\)-th summand, the ordinary functional value is \((\chi _{v}-c_{v})(z)/N\) and the ordinary \(S\)-value is \(S_{v}(z,z)/N\). Substituting these into (4) gives (9) with 1.03 instead of 5. For complex \(z\), apply that assertion to its real and imaginary parts with the same \(x\) and add the squared inequalities. The failure probability is at most \(2.06 \exp (-x)\), which is smaller than the stated bound. □

The factors \(N\) and four are necessary: one comes from normalized trace, and the other from the actual trace-dual module. Dropping either would change the sampling contract.

## 4. One rounding with an exact acceptance test

A norming set \(P_{v}\) below is a specified collection of complex vectors, such as the unit flag tensors. We do not assume that its members are enumerable. A **majorized form** on \((\Sigma ,T,P)\) is a triple \((\phi ,G,s)\), where \(\phi\) is integral positive, \(G\) is a metric over \(E, s>0\), and at every place

\begin{align*}
 & \operatorname{Tr}(G_{v}^{-1} \phi _{v})\le 1, \\
 & G_{v}(z,\overline{z})\le s \text{ for } z \in  P_{v}. \tag{11}
\end{align*}

Let \(\iota\) be a written injective \(E\)-linear map from \(\Sigma _{E}^{*}\) to symmetric forms on a finite-dimensional \(E\)-space \(X\). Let A be a written form on \(X\) positive at every place, and let \(m_{Z}\ge 1\). Suppose that, for each \(v\), a finite set \(Z_{v} \subset  P_{v}\) of cardinality at most \(m_{Z}\) exists and satisfies

\begin{align*}
 & \pm  \iota _{v}(u) \le  \epsilon _{\iota} \max _{z \in  Z_{v}}|u(z)| A_{v} \\
 & \text{ for } \text{ every } \text{ real } \text{ functional } u. \tag{12}
\end{align*}

The inequalities are inequalities of quadratic forms. The sets \(Z_{v}\) need not be computed: the algorithm tests the resulting form inequality directly.

Put

\begin{align*}
 & \Theta _{0}(N,m_{Z})=17 N \sqrt{\ln (2\operatorname{Nm}_{Z})}. \tag{13}
\end{align*}

Its square is at least \(64 N^{2} \ln (20\operatorname{Nm}_{Z})\). To check this, at \(\operatorname{Nm}_{Z}=1\) the comparison follows from \(289 \ln  2>200\) and \(64 \ln  20<192\); increasing \(\ln (\operatorname{Nm}_{Z})\) increases the difference with positive coefficient 225. Rational upper bounds for (13) to a fixed factor are computed using ordinary interval approximations for logarithms and square roots.

**Theorem 3 (rounding one functional).** Given the data above, a center \(c \in  \Sigma _{E}^{*}\), and rational \(\rho \ge \Theta _{0}(N,m_{Z}) \epsilon _{\iota} \sqrt{s}\), one computes \(\chi  \in  \Sigma ^{\vee}\) such that

\begin{align*}
 & \pm  \iota (\chi -c) \le  \rho  A \tag{14}
\end{align*}

at every place. The expected number of calls to the previously constructed Gaussian sampler is at most two. Every returned \(\chi\) satisfies (14), even on an atypical sampling history.

**Algorithm and proof.** Use Lemma 2 with \(S=64 N G\) and error \(\epsilon =1/4\). Equation (11) implies (7). Draw a sample, convert it by (10), and accept it precisely when (14) holds.

For the ideal law, take \(x=\ln (20\operatorname{Nm}_{Z})\). There are at most \(\operatorname{Nm}_{Z}\) test vectors in all the sets \(Z_{v}\). By (9), with probability at least \(3/4\) they all satisfy

\begin{align*}
 & |(\chi _{v}-c_{v})(z)|^{2} \le  x N (64 N G_{v}(z,\overline{z})) \\
 & \le \Theta _{0}(N,m_{Z})^{2} s.
\end{align*}

Equation (12) then implies (14). Conditional statistical error at most \(1/4\) lowers the actual success probability to at least \(1/2\) on every attempt, with the entire preceding history fixed. The geometric tail bounds the expected number of attempts by two.

The test itself is exact. Positive semidefiniteness of a symmetric matrix over \(E\) at all real embeddings can be decided by rational symmetric elimination with exact signs of real algebraic numbers. A negative diagonal pivot rejects; a zero diagonal with a nonzero entry in its row rejects; a positive pivot reduces to its Schur complement. Algebraic sign isolation and these operations have polynomial bit complexity in the written matrices and field degree. Thus acceptance uses no finite sampling of the sphere and no undecided numerical sign. □

The accepted output need not have a Gaussian distribution. Only the sampler's proposal distribution was Gaussian. Exact acceptance, rather than its output law, is the invariant used in subsequent steps.

## 5. Rounding successively along an actual filtration

Fix a lattice \((\Sigma ,T)\) with \(T\) defined over \(E\). Let \(S\) be either all \(E\)-bilinear forms on \(\Sigma _{E}\) or all symmetric ones. A **filtered space of forms** consists of a finite totally ordered set \(\mathcal A\) and, for each \(\alpha\) in \(\mathcal A\):

* a nonzero actual \(O\)-lattice \(\Sigma _{\alpha}\) with metric and norming sets \((T_{\alpha},P_{\alpha})\);
* injective \(E\)-linear maps \(\iota _{\alpha}\) and \(\vartheta _{\alpha}\) from \(\Sigma _{\alpha},E^{*}\) into \(S\);
* a positive constant \(\epsilon _{\alpha}\).

The required properties are

\begin{align*}
 & S = \bigoplus _{\alpha} \iota _{\alpha}(\Sigma _{\alpha},E^{*}); \\
 & \vartheta _{\alpha}(\Sigma _{\alpha}^{\vee}) \text{ consists } \text{ of } O-\text{ valued } \text{ forms }; \\
 & \vartheta _{\alpha}(u)-2 \iota _{\alpha}(u) \in S_{>\alpha}; \tag{15}
\end{align*}

where \([F]_{\alpha}\) denotes the component in this direct sum, and \(S_{>\alpha}\) means vanishing components at all indices \(\le \alpha\). Finally there are sets \(Z_{\alpha ,v} \subset  P_{\alpha ,v}\), each of at most \(m_{Z}\) vectors, such that

\begin{align*}
 & \Vert \iota _{\alpha},v(u)\Vert _{T_{v}} \\
 & \le \epsilon _{\alpha} \max _{z \in  Z_{\alpha ,v}}|u(z)|. \tag{16}
\end{align*}

For a bilinear form the norm is \(\sup  |F(x,y)|\) over two \(T\)-unit vectors. The coefficient two in (15) is retained, including when it originates in symmetrization. In the tensor application the \(\iota\) maps describe orthogonal representation components; generic data satisfying (15) need not be orthogonal. Their values need not be integral. The \(\vartheta\) maps describe integral comparison maps; they need not be orthogonal. The construction must keep both.

Let \(\mathcal B=\{\alpha :\alpha _{-}\le \alpha \le \alpha _{+}\}\) be an interval. Assume a majorized form with bound \(s_{\alpha}\) and a rational

\begin{align*}
 & \rho _{\alpha}\ge \Theta _{0}(N,m_{Z}) \epsilon _{\alpha} \sqrt{s_{\alpha}} \tag{17}
\end{align*}

are supplied for every \(\alpha\) in \(\mathcal B\).

**Theorem 4 (filtered rounding).** For any written \(F_{*}\) in \(S_{\ge \alpha _{-}}\), one computes an \(O\)-valued \(F\) in that same space and an error \(F_{e}\) such that

\begin{align*}
 & F-F_{*}-F_{e} \text{ belongs } \text{ to } S_{>\alpha _{+}}, \\
 & \Vert F_{e}\Vert _{v}\le 2 \sum _{\alpha  \in  \mathcal B} \rho _{\alpha}. \tag{18}
\end{align*}

It uses \(|\mathcal B|\) accepted roundings and at most \(2|\mathcal B|\) Gaussian calls in expectation.

**Proof.** For a possibly nonsymmetric \(F\) define a symmetric form on \(\Sigma _{E} \bigoplus  \Sigma _{E}\) by

\begin{align*}
 & \widehat F((x,y),(x',y'))=F(x,y')+F(x',y).
\end{align*}

Its matrix has off-diagonal blocks \(F\) and \(F^{t}\). Consequently \(\Vert F\Vert _{T}\le r\) is equivalent to \(\pm \widehat F\le r(T \bigoplus  T)\). This reduces (16) to the symmetric setting of Theorem 3.

Process \(\alpha\) in increasing order. After the earlier \(\chi _{\beta}\) have been accepted, compute

\begin{align*}
 & c_{\alpha}=[F_{*}-\sum _{\beta <\alpha , \beta  \in  \mathcal B} \vartheta _{\beta}(\chi _{\beta})]_{\alpha}.
\end{align*}

Apply Theorem 3 at center \(c_{\alpha}/2\) to obtain

\begin{align*}
 & \Vert \iota _{\alpha}(\chi _{\alpha}-c_{\alpha}/2)\Vert _{v}\le \rho _{\alpha}.
\end{align*}

At the end set

\begin{align*}
 & F=\sum _{\alpha} \vartheta _{\alpha}(\chi _{\alpha}), \\
 & F_{e}=\sum _{\alpha} \iota _{\alpha}(2\chi _{\alpha}-c_{\alpha}). \tag{19}
\end{align*}

The first is integral by (15), and the norm bound follows by the triangle inequality. By triangularity, its \(\alpha\) component is

\begin{align*}
 & 2\chi _{\alpha} + [\sum _{\beta <\alpha} \vartheta _{\beta}(\chi _{\beta})]_{\alpha} \\
 & =2\chi _{\alpha}-c_{\alpha}+[F_{*}]_{\alpha}.
\end{align*}

This is the component of \(F_{*}+F_{e}\). All components before \(\alpha \_\)- vanish. Thus (18) follows. Conditional success at each call was proved for every center, so adaptivity changes neither correctness nor the expectation. □

The construction does not round each coefficient independently. The later centers compensate for the higher components of earlier integral maps. That compensation is why the actual filtration, rather than a rational direct-sum replacement of its lattice, is needed.

## 6. The integral square-root step

**Theorem \(5.*^{*}\) Suppose the hypotheses of Theorem 4 hold for every component of \(S\). Let \(X>0\) be rational and satisfy \(X\ge 16 \sum _{\alpha} \rho _{\alpha}\). Then an algorithm constructs an integral positive form \(F\) on \(\Sigma\) with

\begin{align*}
 & (3/4)XT \le  F \le  (5/4)XT. \tag{20}
\end{align*}

**Proof.** Set \(F_{*}=(X/2)T\) and round over the whole index set. There are no components after its last element, so Theorem 4 gives an \(O\)-valued bilinear form

\begin{align*}
 & B_{0}=(X/2)T+F_{e},    \Vert F_{e}\Vert _{v}\le X/8.
\end{align*}

Put \(F(x,y)=B_{0}(x,y)+B_{0}(y,x)\). It is symmetric and \(O\)-valued. Its value at \(x\) is \(XT(x,x)+2F_{e}(x,x)\), which proves (20), including positive definiteness. □

This is a construction of an integral form from supplied component majorants. Let \(r=\operatorname{rank}_{O} \Sigma\) and assume \(P\) consists of \(T\)-unit vectors. Taking \(s=(5/4)Xr\) makes \((F,sT,s)\) a new majorized form: \(\operatorname{Tr}((sT)^{-1}F)\le r(5X/4)/s=1\), and \((sT)(z,\overline{z})=s\) on \(P\). Moreover that trace is at least \(3/5\). If the input bounds have the form \(s_{\alpha}=\exp (\Omega _{\alpha})\), choosing the \(\rho _{\alpha}\) and \(X\) within fixed factors of their lower bounds gives

\begin{align*}
 & \ln  s \le  (1/2)\max _{\alpha} \Omega _{\alpha} \\
 & +\ln  \Theta _{0}(N,m_{Z}) \\
 & +\ln (r |\mathcal A| \max _{\alpha} \epsilon _{\alpha})+O(1). \tag{21}
\end{align*}

The square root in (17) is the source of the name and of the halving of the logarithmic error in (21). This theorem alone does not control the component constants or supply initial majorants. Those are the tasks of the tensor estimates and the subsequent improvement algorithm.

## 7. Why adaptive rounding has a fixed bit exponent

A separate height argument is essential. Merely bounding each new center polynomially in all previous centers could multiply the polynomial exponent once per component. We instead bound all accepted outputs simultaneously.

First recall an elementary fact. If a written \(E\)-linear map \(L:E^{r}\to E^{s}\) is injective and \(\Lambda\) is a written finitely generated additive subgroup of \(E^{r}\), then vectors \(u \in  \Lambda\) with \(|L(u)|\le Y\) have polynomially bounded bit length in the data and \(\log (2+Y)\). Here |.| is the maximum absolute coordinate at every embedding. Indeed compute a rational left inverse of \(L\); its coefficients have polynomial bit length by minors or exact elimination. Thus \(|u|\le 2^{\operatorname{poly}(\beta )}Y\). A common denominator of the generators of \(\Lambda\) has at most \(\beta\) bits. After clearing it, every \(\theta\)-coordinate of \(u\) is an integer bounded by twice its archimedean bound, by orthogonality of the \(\theta\) basis. This gives the asserted bit bound. The statement works for nonfree coefficient ideals because it is about their actual additive generators.

Let \(x\) be the total written size of \(F_{*}, T\), all component maps, all \(\Sigma _{\alpha}\) and all \(\rho _{\alpha}\) in one call to Theorem 4. Fix any initial segment \(\mathcal C\) of accepted components. On families \((u_{\alpha})_{\alpha  \in  \mathcal C}\), define

\begin{align*}
 & L_{C}((u_{\alpha})) = \\
 & ( \widehat\iota _{\gamma}( [\sum _{\alpha  \in  \mathcal C} \vartheta _{\alpha}(u_{\alpha})]_{\gamma} ) \\
 & )_{\gamma  \in  \mathcal C}. \tag{22}
\end{align*}

The \(\operatorname{hat}\) is the symmetric doubling used above. By (15), this map is block triangular with injective diagonal maps \(2 \widehat\iota _{\gamma}\). It is therefore injective. Its matrices and the additive group \(\bigoplus _{\alpha  \in  \mathcal C} \Sigma _{\alpha}^{\vee}\) are computed from the original data with polynomial bit length in \(x\).

For the actual accepted family, the component formula in the proof of Theorem 4 gives

\begin{align*}
 & L_{C}((\chi _{\alpha}))_{\gamma} \\
 & = \widehat\iota _{\gamma}([F_{*}]_{\gamma}) \\
 & +\widehat\iota _{\gamma}(2\chi _{\gamma}-c_{\gamma}). \tag{23}
\end{align*}

The last term is bounded between \(\pm 2\rho _{\gamma}(T \bigoplus  T)\). Its matrix entries at each embedding are bounded by \(2\rho _{\gamma}\) times the geometric means of the corresponding diagonal entries of \(T \bigoplus  T\). Hence every entry on the right of (23) is at most \(2^{\operatorname{poly}(x)}\). Applying the preceding injective-map bound to the whole family proves that all accepted \(\chi _{\alpha}\) in this initial segment have total bit length \(x^{C}\) for an absolute \(C\). The bound is uniform over the initial segment and over the sampling history.

All centers \(c_{\alpha}\), partial sums \(F\) and \(F_{e}\) are then obtained by polynomially many additions and applications of the originally written linear maps; they too have total bit length \(x^{C}\) after enlarging the same absolute exponent. This proof never iterates a polynomial height bound along the component chain.

For actual sampling costs, include in the input length also the component majorants \(\phi _{\alpha},G_{\alpha},s_{\alpha}\) and their rational upper bounds. Equations \((8), S=64NG_{\alpha}\), and the uniformly bounded centers show that every sampling instance has polynomial height in this total input. Rejected samples have the output-size bound of the earlier finite sampler at that instance. Exact acceptance, component extraction and arithmetic between attempts all have polynomial bit cost. If \(D_{\mathrm{max}}=\max _{\alpha} N \operatorname{rank}_{O} \Sigma _{\alpha}\), the expected cost of this single filtered rounding is therefore

\begin{align*}
 & |\mathcal B| 2^{O(\log ^{2}(2D_{\mathrm{max}}))} \operatorname{poly}(\text{ total } \mathrm{written} \text{ input }). \tag{24}
\end{align*}

The exponent on the original input height is fixed. Caching can only reduce repeated advice acquisition; alternatively pay for fresh valid advice on each attempt. For a bounded-error rather than expected-time statement, interrupt after twice a proved expectation bound and report failure on timeout. Every completed answer still passes all exact tests. A later proof of the full algorithm must additionally bound how many filtered roundings it invokes and the data supplied to them; (24) does not assert those global bounds.

## 8. What has now been acquired

Given the written component majorants and the actual integral comparison maps, the positive form (20) is now produced by an algorithm with a proved success and height budget. The norming points are used only to prove the acceptance probability; no enumeration of a sphere, flags, or tensor coordinates is hidden in the algorithm. No postselection with an unknown normalizer is used. The sampler handles the normalized law in (2) at the admitted width, and acceptance has probability at least one half.

[Chapter 22](QUANTITATIVE_FLAG_TENSOR_NORMS.md) supplies the tensor norm bounds for (17). Chapters 24–29 construct the majorants and iterate their improvement. [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) recovers the exact canonical polygon and its sections. Repeated ordinary Gaussian sampling is the quantum step in the rounding algorithm proved here.

## Sources and exact scope

This chapter develops Sections 19.1–19.3 and Appendix \(D\), Lemma \(D.3\) on rounding heights of the [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pinned at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The source's constants \(2^{6}\) and \(2^{-6}\) are written here as 64 and \(1/64\) to avoid ambiguous extracted superscripts. Lemma 1 is proved from the Gaussian tail and Poisson identities already developed in this manuscript; Lemma 2 uses the explicit trace-dual arithmetic of Chapter 20. Exact normal forms, real-algebraic sign determination and rational linear algebra are the standard arithmetic foundations stated there. The ordinary quantum sampling circuit is developed in the earlier decoder chapters and connected to (3) in [Chapter 19](https://github.com/sashakolpakov/hooiwagen/blob/05ec3a79475ecc9af5f45c294a538b2261968019/manuscript/advent-2026-working/CANONICAL_FILTRATION_FOUNDATIONS_AND_SAMPLING.md).
