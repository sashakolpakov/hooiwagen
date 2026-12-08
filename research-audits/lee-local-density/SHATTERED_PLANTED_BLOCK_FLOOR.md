# An advised scalar-graph reduction up to the golden-ratio prime exponent

Alexander Kolpakov

Put \(\varphi=(1+\sqrt5)/2\). A syndrome sampled from a signed floor favors large fibers. Its law can be far from uniform. Bounding only its probability of an unwanted short tag permits the exponent \(\varphi\) with polynomial classical advice. The advice selects two physical sites in each payload block after the syndrome is chosen. An earlier planted-density result gave shattered coordinates in affine ideal cosets. The uniform scalar-graph reduction achieves exponent \(\sqrt2\) with two sites fixed in advance. [Earlier planted cosets](../../DENSE_ODD_SYNDROME_COSETS.md) · [Uniform reduction](TWO_SIDED_BLOCK_FLOOR.md)

**Theorem.** Fix \(0<\epsilon<1/10\). There are constants \(C_\epsilon,K_\epsilon\) with the following property. For a graph size \(s\), take the least dyadic \(d\ge C_\epsilon s\). Suppose every sufficiently large \(s\) has a dyadic \(n\) and prime \(p\) satisfying
\[
 d^{K_\epsilon}\le n\le s^{O_\epsilon(1)},\qquad
 p\equiv\pm1\pmod{2n},\qquad p\le n^{\varphi-\epsilon}.                \tag{1}
\]
Then Independent Set has a deterministic polynomial-time many-one reduction **with polynomial classical advice** to exact squared-minimum decision on
\[
 \{(x,y)\in R_N^2:y=H_{\rm graph}x\bmod NR_N\},\quad
 R_N=\mathbb Z[X]/(X^N+1),\quad H_{\rm graph}\equiv1\bmod 2R_N,
\]
with the ordinary coefficient norm. One advice string serves all graphs and thresholds on \(s\) vertices. A bounded-error quantum quasipolynomial solver on all these graphs would therefore give \(\mathrm{NP}\subseteq\mathrm{BQQuasiP}/\mathrm{poly}\) under (1). The prime supply is an external hypothesis. Sampling a planted syndrome is efficient, while the simultaneous site choices are obtained by counting and supplied as advice.

## A large fiber with no competing tag

Write \(q_0\) for squared coefficient norm on \(R=R_n\). Use the existing \(d\) Sidon classes \(c_i\bmod Q\), with dyadic \(Q=O(d^2)\) dividing \(n\), \(c_i=i\bmod d\), and all nonzero ordered differences \(c_i-c_j,\ i\ne j\), distinct. Let \(V=\sum_i X^{c_i}\) and let \(D_Q\) read the coefficient-sum parity in each class. Put \(A=\log_n p,\ a=\lceil cd\rceil,\ h=d+a\), with \(1/6<c<7/10\) chosen below. Let \(e=1\) for the split progression and \(e=2\) for the reciprocal progression. Take \(l=ek\) the least multiple of \(e\) at least \(h/2\). In \(\mathbb F_{p^e}\) take a primitive \(2n\)-th root \(\omega\), and \(S(x)_j=x(\omega^{2j+1})\) for \(0\le j<k\). The syndrome group has size \(p^l\). Impose
\[
 D_Q(x)=V D_Q(y),\qquad S(x)=bS(y),\qquad Q_0=q_0(x)+a q_0(y).       \tag{2}
\]
Syndrome multiplication is coordinatewise. If \(y=0\), the Lee bound excludes nonzero words through \(h\). If \(y\) has odd coefficient sum, reducing the parity equation modulo \(X^d-1\) forces all \(d\) parities of \(x\) odd. Then \(Q_0\le h\) forces a signed monomial \(y\) and \(q_0(x)=d\). Divide by \(y\) to obtain a normalized word with tag one and a signed monomial in each of the \(d\) designated blocks. [Sidon construction, Lee bounds and normalized floor](BLOCK_FLOOR_FIRST_MINIMUM.md)

Let \(\mathcal B\) contain all syndromes admitting a nonzero even-parity tag at cap \(h\). Such a tag has even squared grade \(2\le j\le6\). A grade-two tag is nonzero at every selected primitive root and, together with a fixed residual \(x\), specifies at most one syndrome. At grades four and six, the sparse-tag lemma bounds the fraction of zero evaluations by \(1/100\) for all sufficiently large parameters. Thus fixed \(x,y\) specify at most \(p^{l/100}\) syndromes. There are at most \((2n+1)^6\) tags and at most \((2n+1)^{d-(j-1)a}\) residuals for each, or none if the exponent is negative. The higher grades save at least \(2a\) in the latter exponent and \(Al/100<a\). Consequently
\[
                         |\mathcal B|\le n^{d-a+o(d)}.                 \tag{3}
\]
[Proof of the sparse-tag lemma](TWO_SIDED_BLOCK_FLOOR.md#sparse-tags-vanish-at-few-of-the-chosen-checks)

Plant a floor word by choosing each signed site independently and uniformly among its \(H_0=2n/Q\) options. Write \(P\) for the law of its syndrome, \(U\) for the uniform law, and \(u=U(\mathcal B)\). The signed choices on any \(l\) blocks inject under \(S\) by the Lee bound and their fixed total parity. Orthogonality gives \((p/H_0)^l\) for the sum over characters of the squared products of these \(l\) block Fourier coefficients. Each remaining block has nontrivial character bias at most \(Ck\sqrt p/H_0\) in either progression. Parseval and Cauchy–Schwarz on \(\mathcal B\) give
\[
 V_2=\chi^2(P\Vert U)\le(p/H_0)^l(Ck\sqrt p/H_0)^{2(d-l)},\qquad
 P(\mathcal B)\le u+\sqrt{u V_2}.                                    \tag{4}
\]
All \(d\) blocks are available before payloads are selected. If \(\mathcal F_b\) is the signed floor fiber, \(P(b)=|\mathcal F_b|/H_0^d\). Hence the probability that it has size below \(H_0^d/(2p^l)\) is at most \(1/2\). [Split and reciprocal character bounds](BLOCK_FLOOR_FIRST_MINIMUM.md#mixing-with-complete-multiplicative-cosets)

## The exponent and the site pairs

Take \(K_\epsilon\) large enough that \(\log_n Q,\log_n(Ck)\le\theta_\epsilon\) for a chosen small constant. By (3)–(4) and \(l=(1+c)d/2+O(1)\),
\[
\begin{aligned}
 d^{-1}\log_n u &\le 1-c-A(1+c)/2+o(1),\\
 d^{-1}\log_n(uV_2)&\le [A-1-(A+1)c]/2+O(\theta_\epsilon)+o(1),\\
 d^{-1}\log_n(H_0^d/p^l)&\ge 1-A(1+c)/2-O(\theta_\epsilon)-o(1).
\end{aligned}
\]
The middle line adds the first bound to \((A-1)l/d+(A-2)(1-l/d)+O(\theta_\epsilon)\). The required signs follow when
\[
 \max\left\{\frac{2-A}{2+A},\frac{A-1}{A+1}\right\}<c<\frac2A-1.     \tag{5}
\]
The upper endpoint exceeds the first lower bound for \(1\le A<2\) and the second for \(A^2-A-1<0\). On \([1,\varphi-\epsilon]\) they have uniform positive separation. The maximum of the two lower bounds lies between \(3-2\sqrt2>1/6\) and \(1/3\). Capping the upper endpoint at \(7/10\) still leaves a fixed margin. Choose \(c\) on a sufficiently fine fixed rational grid, then \(\theta_\epsilon\) sufficiently small. The constants depend only on \(\epsilon\). It follows that \(P(\mathcal B)=o(1)\) and \(H_0^d/(2p^l)\ge n^{\alpha_\epsilon d}\) for some \(\alpha_\epsilon>0\). Thus there is a single \(b\notin\mathcal B\) with a fiber of at least that size.

Keep a common sign pattern in \(\mathcal F_b\), losing a factor of at most \(2^d\). Letters now record physical positions. A set of \(v\) blocks is shattered when there are two specified distinct letters at each and every one of the \(2^v\) products occurs. If the largest such set has size \(v\), the subfamily has at most
\(\sum_{j=0}^v\binom dj\binom{H_0}{2}^j\le2^dH_0^{2v}\) members. Indeed, drop a last block, keep one representative per prefix, and bound the remaining members by the sum over letter pairs of the number of prefixes extending by both. Each double-extension family has dimension at most \(v-1\) since the last block can be adjoined. This gives the binomial recursion, with at most one word at dimension zero. Hence \(v=\Omega_\epsilon(d)\). Choose \(C_\epsilon\) large enough to keep \(s\) shattered blocks and their ordered signed monomial pairs \(v_i^0,v_i^1\), \(1\le i\le s\). The signs in each pair agree, the positions differ, and every assignment has a completion in the same protected fiber. [Natarajan’s shattering bound](https://doi.org/10.1023/A:1022605311895)

## Scoring arbitrary advised pairs

The four position differences from two advised pairs can collide. Their mixed difference still reads the product of two bits. Write \(\langle\cdot,\cdot\rangle\) for coefficient dot product, \(\delta_i=v_i^1-v_i^0\), and \(w_{ij}=\delta_i\bar\delta_j\) for an edge \(i<j\). Here conjugation sends \(X\) to \(X^{-1}\). Since \(R_n\) is a domain, \(w_{ij}\ne0\). Its support belongs to the nonzero residue \(c_i-c_j\bmod Q\), with the chosen block labels relabeled. All \(d\) block classes, including the fillers, have distinct directed differences. Thus on any normalized floor only \(x_i\bar x_j\) from \(x\bar x\) contributes to
\[
 L_{ij}(z)=\langle z,w_{ij}\rangle/q_0(w_{ij}).
\]
For permitted choices write \(x_i=v_i^0+z_i\delta_i\), \(z_i\in\{0,1\}\). Put \(c_{ij}=L_{ij}(v_i^0\bar v_j^0)\), \(u_{ij}=L_{ij}(\delta_i\bar v_j^0)\), and \(v_{ij}=L_{ij}(v_i^0\bar\delta_j)\). Then
\(L_{ij}(x\bar x)=c_{ij}+u_{ij}z_i+v_{ij}z_j+z_i z_j\).

Let \(Z_i=\langle x,v_i^1y\rangle\) and \(A_0=\sum_i(v_i^0+v_i^1)\). At a permitted floor \(Z_i=z_i\). On every normalized floor, \(\langle x,A_0\rangle\le s\), with equality precisely when every payload block uses a permitted site with the correct sign. All additional sites and wrong signs in those blocks lose at least one in this single linear score. Other blocks have no restrictions. Use
\[
 \mathcal D=-W\langle x,A_0y\rangle-\sum_i Z_i+
  2\sum_{ij\in\mathcal E}\big(L_{ij}(x\bar x)-u_{ij}Z_i-v_{ij}Z_j\big).
\]
Every term is invariant under simultaneous signed rotation. At any root floor the part outside the \(W\) term has absolute value at most \(C=s+2|\mathcal E|(4d+16)\), since \(\|w_{ij}\|_1\le4\), \(q_0(w_{ij})\ge1\), \(\|x\bar x\|_\infty\le d\), \(|Z_i|\le1\), and \(|u_{ij}|,|v_{ij}|\le8\). Set \(W=2C+2\). Every unpermitted floor is then more expensive than every permitted one. On a permitted floor the score is
\[
             -Ws+C_{\mathcal E}-|U'|+2|E(U')|,\qquad
             C_{\mathcal E}=2\sum_{ij\in\mathcal E}c_{ij},
\]
where \(U'\) is the set of true vertices. Deleting an endpoint of any occupied edge strictly improves the score. All \(2^s\) assignments occur, so the minimum is exactly \(-Ws+C_{\mathcal E}-\alpha(G)\).

## Canonical scalar graph and advice size

On the whole real space \(\mathcal D=2\langle x,E x-Fy/2\rangle\), where \(E=\sum_{ij\in\mathcal E}w_{ij}/q_0(w_{ij})\) has zero constant coefficient and \(F\) collects the displayed unary terms. Indeed \(\langle x\bar x,w\rangle=\langle x,w x\rangle\). Both coefficient one-norms and \(|C_{\mathcal E}|\) are polynomial in \(n\). Each \(q_0(w_{ij})\le16\), so one fixed integer clears all new denominators. The known constant \(C_{\mathcal E}\) is absorbed into the threshold.

These are exactly the score requirements of the determinant-one scalar-graph compiler. In particular \(\langle y,Ey\rangle=0\) for every root tag. Take \(I=\ker D_Q\cap\ker S\) and use the two-column free realization with enlarged tag lane \(I^{-1}\). After increasing \(K_\epsilon\), the bound \(n>32(Q+l\lceil\log_2p\rceil)\) holds. Every nonintegral tag has squared norm greater than eight by the denominator-energy bound, hence \(a q_0(y)>h+1\) for large \(d\). Integral tags retain exactly (2). In the scalar compiler use \(1+\|E\|_1+\|F\|_1\) as its bound \(L\). At integer threshold \(b_*\in[1,s]\) for Independent Set the pre-scaling decision cutoff is
\[
                   h+\theta(-Ws+C_{\mathcal E}-b_*)+\theta/2 .
\]
The compiler takes \(\theta^{-1}\) polynomial in \(h,a,L\), with absolute error below \(\theta/16\) on each root floor and a lower bound \(h+3/4\) for every word of base grade at least \(h+1\), including fractional tags. These estimates preserve the one-unit score gap. The determinant-one rounding on two tracks preserves the decision with polynomial numerical size, and dyadic degree padding to the resulting modulus preserves the physical minimum. Trivial thresholds and finitely many small inputs can be decided directly. [Free module and denominator bound](FREE_CANONICAL_BLOCK_FLOOR.md) · [Determinant-one compiler and padding](../dyadic-single-row/SCALAR_GRAPH_HARDNESS.md)

Advice can contain \(n,p\), a field representation and primitive root, \(b\), the price-grid index, and the \(s\) pairs and their block indices. This costs \(O_\epsilon(d\log p+s\log n)\) bits per vertex count. For an arbitrary NP language, polynomial reduction to Independent Set and a table for all relevant vertex counts at each binary input length still require polynomial advice. No completions are needed as advice. The large protected syndrome exists with positive probability under the planted law. The selection of the common site pairs is existential. Neither a uniform algorithm selecting those pairs nor the supply of primes in (1) follows from the proof.
