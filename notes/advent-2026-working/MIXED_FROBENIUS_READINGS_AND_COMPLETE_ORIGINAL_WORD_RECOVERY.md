# Mixed Frobenius Readings and Complete Original-Word Recovery

Alexander Kolpakov — Advent 2026

Working Chapter 33, 10 December 2026.

The preceding chapter explained how acquired equations and a complete finite reader can be composed without selecting a root by chance. Here we give a different, explicit equation supplier under a local representation hypothesis. Unknown local parameters are eliminated by integer linear algebra. A norm argument turns the resulting high-precision congruence into an exact equation. A second rational prime then gives a finite list of residues, and coefficient rounding recovers every original word covered by the hypothesis.

The local parameters are never supplied to the algorithm. The hypothesis is nevertheless substantive: at least one original minimum must have the specified local representation at the precision computed below. No theorem in this chapter proves that every marked input has such a minimum. A bounded integral reading can be acquired on every fixed-rank input using the canonical-filtration and Gaussian construction developed in Chapter 35; acquisition of that reading and existence of the local representation are separate statements. We also prove a measured classical preparation criterion, after which the entire procedure is classical.

## 1. An original word and its integral reading

Let the original lattice \(L\) have ordinary rank \(D_{0}=rn\), where \(n\) is dyadic and \(r\) is fixed. The input consists of an integer basis, a positive rational Gram matrix \(G\), and an integral isometry \(J\) whose rational representation is \(r\) copies of \(Q(\zeta _{2n})\). Its squared norm is \(q_{L}(x)=x^{t}Gx\). Let \(U\) be the squared norm of an actual nonzero lattice word; thus the unknown minimum satisfies \(\mu (L)\le U\).

For the moment, suppose the following preparation has already been performed. In a dyadic field

\begin{align*}
 & K=Q(\eta ),       [K:Q]=N,       R=\mathbb Z[\eta ],
\end{align*}

we have a written injective rational linear map

\begin{align*}
 & Y:L \to  R, \\
 & q_{0}(Y(x))\le B_{y} \text{ whenever } x \in  L \text{ and } q_{L}(x)\le U, \tag{1}
\end{align*}

where \(B_{y}\ge 1\) is a known integer and

\begin{align*}
 & q_{0}(y)=\operatorname{Tr}_{K/Q}(y \overline{y})/N=\Vert \operatorname{coeff}(y)\Vert _{2}^{2}.
\end{align*}

The last equality uses the power basis \(1,\eta ,\ldots ,\eta ^{N-1}\). We retain the rational inverse on the image of \(Y\), and test original integral membership after applying it. The map need not be onto \(R\), or onto a full-rank sublattice of \(R\). Unused packed coordinates and nonfree original modules are allowed.

The bound \(B_{y}\) is a *numerical* bound. An integer with \(\beta\) bits can be exponentially large in \(\beta\), so a running time polynomial in \(B_{y}\) is not automatically polynomial in the original input length. We will keep \(B_{y}\) visible throughout the proof. Section 8 gives \(B_{y}=N^{O_{r}(1)}\) using quantum preparation. Section 9 gives a classical route when an acquired basis passes an exact, measured test.

We use \(N\ge 4\) in the main exposition. Bounded original dimensions can be handled by ordinary exact lattice algorithms. Section 3 also gives a direct coefficient enumeration for the parameter range where the required Frobenius shifts would repeat too soon.

## 2. The local model: what is assumed and what is unknown

Put \(f=N/2\) and \(i=\eta ^{f}\). The two Gaussian primes \(2+i\) and \(2-i\) remain prime in \(R\), each with residue field of size \(5^{f}\). Choose \(P_{5}=(2+i)R\). The completion \(K_{P_{5}}\) is the unramified degree-\(f\) extension \(U_{f}\) of \(Q_{5}\). Its ring of integers has residue field \(F_{5^{f}}\), and the global automorphism

\begin{align*}
 & \sigma (\eta )=\eta ^{5}
\end{align*}

acts on this completion as arithmetic Frobenius. In particular it preserves \(P_{5}\) and fixes \(Q_{5}\). For \(b\) dividing \(f, U_{b}\) is the unique unramified degree-\(b\) subfield of \(U_{f}; \sigma ^{b}\) fixes it pointwise.

For \(t \in  F_{5^{f}}\), its Teichmuller representative \([t]\) is the unique lift satisfying

\begin{align*}
 & [t] \bmod  5=t,       [t]^{5^{f}}=[t].
\end{align*}

Zero is allowed. For \(t\) nonzero this is a root of unity, and \(\sigma ([t])=[t]^{5}\). These representatives are local elements. They need not belong to the global dyadic field \(K\), and the algorithm will not construct them.

Fix integers \(k\ge 1\) and \(b|f\). At a precision \(T\) to be computed from the written data, a covered original word \(x\) satisfies

\begin{align*}
 & y=Y(x) = \sum _{i=1}^{k} a_{i}[t_{i}] \bmod  5^{T}, \\
 & a_{i} \in  O_{U_{b}},       t_{i} \in  F_{5^{f}}. \tag{2}
\end{align*}

The amplitudes \(a_{i}\), their digits, the nodes \(t_{i}\), and the word \(x\) are all unknown. The amplitudes may have arbitrary local height. They are integral; denominator variants are not silently included in this theorem. Nodes may coincide, amplitudes may vanish, and cancellations are allowed.

Congruence (2) means that the difference belongs to \(P_{5}^{T}\) in the completion. Because 5 is a uniformizer there, this is the usual precision modulo \(5^{T}\). The hypothesis concerns the \(*same^{*}\) word at all \(T\) digits. A first-digit representation, which every residue has, is not enough.

Our output will contain every nonzero word through \(U\) satisfying (2). Consequently it contains an original minimum if at least one minimum satisfies (2). If every minimum satisfies the model, it contains all shortest ties. A one-minimum hypothesis does not assert that the other ties are recovered.

The preparation in (1) is part of this statement. A model known for one reading is not automatically a model for another reading, even if both are well-conditioned or equivariant. In particular the hypothesis must apply to the actual frame returned by a preparation algorithm.

## 3. Elimination without the parameters

First dispose of the range \(2kb\ge f\). Then \(N\le 4kb\). Enumerate every integral power-basis array whose coordinates lie between \(-\lfloor \sqrt{B_{y}}\rfloor\) and \(\lfloor \sqrt{B_{y}}\rfloor\), filter by \(q_{0}\le B_{y}\), and apply the original inverse and membership checks. This contains every word in (1), without using (2). It costs

\begin{align*}
 & \exp  O(kb \log (2+B_{y})) \operatorname{poly}(N,\beta _{Y}), \tag{3}
\end{align*}

where \(\beta _{Y}\) includes the original and prepared written data. This is within the bound proved below. We may therefore assume \(2kb<f\).

Introduce \(2k\) independent indeterminates \(A_{1},\ldots ,A_{k},X_{1},\ldots ,X_{k}\). Define the \(2k+1\) formal outputs

\begin{align*}
 & \Phi _{j}=\sum _{i=1}^{k} A_{i} X_{i}^{5^{bj}},       0\le j\le 2k. \tag{4}
\end{align*}

There is an algebraic dependence because there are more outputs than parameters. We need more than that existence statement: a primitive integer polynomial, its numerical degree, its coefficient height, and the complete cost of finding it.

Write

\begin{align*}
 & m=2k,    t=2k+1,    R_{*}=5^{2kb},    d=R_{*}+1, \\
 & D=1+t(d+m)^{m},             S=\binom{D+t}{t}. \tag{5}
\end{align*}

Every \(\Phi _{j}\) has total parameter degree at most \(d\). For each monomial \(Z^e\) in \(t\) output variables with \(|e|\le D\), expand \(\Phi ^{e}\) as an integer polynomial in the \(2k\) parameter variables. Form a matrix whose columns are these coefficient arrays. There are \(S\) columns, and at most \(\binom{dD+m}{m}\) rows.

The elementary estimates

\begin{align*}
 & \binom{D+t}{t}\ge D^{t}/t!, \\
 & \binom{dD+m}{m}\le ((d+m)D)^{m}/m!
\end{align*}

show that the columns outnumber the rows: since \(t=m+1\), the ratio of these two bounds is \(D/[t(d+m)^{m}]>1\). Exact rational or integer linear algebra therefore produces

\begin{align*}
 & 0\ne F \in  \mathbb Z[Z_{0},\ldots ,Z_{2k}], \\
 & \operatorname{deg} F\le D,       F(\Phi _{0},\ldots ,\Phi _{2k})=0. \tag{6}
\end{align*}

Divide its coefficients by their positive gcd. The resulting \(F\) is primitive. Fixing the pivot convention makes this entire construction deterministic. It does not use a Groebner-basis oracle, numerical sampling of the parameters, or an independence test at an unknown tuple.

Here is a complete coefficient bound. A column of total output degree at most \(D\) has coefficient one-norm at most \(\max (1,k)^{D}\). Choose a full-rank row and column minor and one additional dependent column. Its cofactors give an integer null vector supported on at most \(S\) columns. The elementary determinant bound yields

\begin{align*}
 & C_{F}=\Vert F\Vert _{1} \le  S (S \max (1,k)^{D})^{S}, \\
 & \log  C_{F}=O(S(\log  S+D \log (2k))). \tag{7}
\end{align*}

Primitive normalization can only decrease this bound. We use the actual computed \(C_{F}\) in the later precision choice.

All the arrays in this construction are paid for. Dense expansion and exact elimination have bit cost polynomial in \(S,D,d,k\) and the displayed entry and output bit lengths, with an absolute exponent. In particular

\begin{align*}
 & \log  D=O(bk^{2}+k \log (k+1)), \\
 & \log  S=O(bk^{3}+k^{2} \log (k+1)). \tag{8}
\end{align*}

The construction is independent of the original numerical Gram height, of \(B_{y}\), and of the unknown amplitudes. Its formal identity is valid over every commutative ring. No Vandermonde denominator appears, so repeated nodes and zero amplitudes require no exceptional branches.

## 4. The precision that forces global vanishing

Apply \(\sigma ^{bj}\) to (2). It fixes \(a_{i}\), sends \([t_{i}]\) to \([t_{i}]^{5^{bj}}\), and preserves \(P_{5}^{T}\). Therefore, with \(y_{j}=\sigma ^{bj}y\),

\begin{align*}
 & F(y_{0},\ldots ,y_{2k}) \in  P_{5}^{T}. \tag{9}
\end{align*}

The local parameters were substituted only into the integral identity (6). They need not be global algebraic numbers. Since each \(y_{j}\) is an algebraic integer, the left side of (9) is a global algebraic integer.

For any covered \(y\), Parseval and Cauchy--Schwarz give

\begin{align*}
 & |\rho (y_{j})|\le \sqrt{NB_{y}}
\end{align*}

at every complex embedding \(\rho\) and every \(j\). Let \(H\) be the least integer at least \(\max (1,\sqrt{NB_{y}})\), found by squared integer comparisons. If \(\operatorname{bitlen}\) is the positive binary length, use the explicit integer precision

\begin{align*}
 & T=2(\operatorname{bitlen}(C_{F})+D \operatorname{bitlen}(H))+1. \tag{10}
\end{align*}

Set \(z=F(y_{0},\ldots ,y_{2k})\). Its house is at most \(C_{F} H^{D}\). If \(z\) were nonzero, divisibility at the one prime of residue degree \(f\) would give

\begin{align*}
 & 5^{fT}\le |\operatorname{Norm}_{K/Q}(z)|\le (C_{F} H^{D})^{N}. \tag{11}
\end{align*}

Since \(f=N/2\), the precision (10) makes the left side strictly larger than the right side. Hence

\begin{align*}
 & F(y,\sigma ^{b} y,\ldots ,\sigma ^{2kb}y)=0 \in  K. \tag{12}
\end{align*}

The large residue degree is useful: it cancels the factor \(N\) in this comparison. It does not remove the numerical degree \(D\) or the coefficient-height cost. For fixed \(k,b, T=O_{k,b}(\log (2N)+\log (2B_{y}))\). For fixed \(k\) and \(b=O(\log  N), T\) is polynomial numerical in \(N\) when \(B_{y}\) is polynomial numerical. If \(k\) and \(b\) both grow polylogarithmically, \(T\) can instead be quasipolynomial.

Nothing in (11) is a scalar trace test on the unknown word. The whole field-valued equation is needed for the next step. Replacing its inputs by a few scalar trace readings would not prove (12).

## 5. A second prime makes a nonzero ordinary polynomial

An exact global equation can be reduced at another prime, chosen for two purposes: its Frobenius must again be \(\sigma\), and its size must separate both polynomial digits and short coefficient lifts.

Let \(D_{b}\) be the least positive integer with \(D_{b}^{b}>D\). Put

\begin{align*}
 & W=1+\lceil \max (5,D_{b},16B_{y})\rceil .
\end{align*}

Choose the least power of two \(Q>2(W+2N+5)\), and let a be the least integer greater than \(W\) congruent to 5 modulo \(2N\). Then \(Q\) is a multiple of \(2N, W<a<Q\), and \(\operatorname{gcd}(a,Q)=1\). Linnik's theorem supplies absolute effective constants \(C\) and \(L\) for which the least prime \(p=a\) modulo \(Q\) is at most \(C Q^{L}\). Testing the progression in increasing order therefore finds a prime with

\begin{align*}
 & p=5 \bmod  2N,       p>16B_{y},       p^{b}>D, \tag{13}
\end{align*}

at numerical cost polynomial in \(N,B_{y},D_{b}\). No record value for \(L\) is needed. This exact effective least-prime theorem is the analytic-number-theory input; its proof is not replaced by a heuristic prime-density assumption. See the introduction of [Xylouris, On the least prime in an arithmetic progression](https://www.impan.pl/shop/publication/transaction/download/product/83078).

Because \(p=1\) modulo four, find integers \(u,v\) with \(u^{2}+v^{2}=p\), and put \(\pi =u+vi\). A direct search over the possible integer squares already has cost polynomial in \(p\), so it fits the charged numerical prime bound. Both \(u\) and \(v\) are nonzero. Fix one such choice deterministically.

The ideal \(P=\pi  R\) is prime of residue degree \(f\). Indeed \(p\) has multiplicative order \(f\) modulo \(2N\), and its two primes in \(K\) lie over the two Gaussian primes. Concretely

\begin{align*}
 & R/P = F_{p}[Z]/(\mathbb Z^{f}+u/v), \tag{14}
\end{align*}

where \(v\) is inverted modulo \(p\). The polynomial in (14) is irreducible by that same residue-degree calculation. The relation \(\eta ^{f}=i\) explains its constant term. At \(P\), arithmetic \(p\)-Frobenius agrees with \(\sigma\) because \(\eta ^{p}=\eta ^{5}\).

Reduction of (12) now yields an ordinary univariate equation for \(y\) modulo \(P\):

\begin{align*}
 & G_{p}(Z)=F(Z,Z^{p^{b}},\ldots ,Z^{p^{2kb}}) \bmod  p, \\
 & G_{p}(y \bmod  P)=0. \tag{15}
\end{align*}

The polynomial \(G_{p}\) is nonzero. In a monomial of \(F\) every individual exponent \(e_{j}\) is at most \(D<p^{b}\). The exponent after substitution is \(\sum _{j} e_{j}(p^{b})^{j}\). These are distinct base-\((p^{b})\) expansions. Primitivity of \(F\) ensures that at least one coefficient survives modulo \(p\), and distinct monomials cannot cancel after substitution. Thus

\begin{align*}
 & \operatorname{deg} G_{p}\le d_{G}:=D p^{2kb}. \tag{16}
\end{align*}

In the current branch, \(2kb<f\) and \(b|f\). Hence \(b(2k+1)\le f\) and

\begin{align*}
 & d_{G}<p^{b(2k+1)}\le p^{f}.
\end{align*}

This proves that the polynomial does not vanish on the entire residue field. The direct branch (3) already handles the other parameter range. Its cost was not discarded merely because some global Frobenius slots coincide.

Compute the monic gcd \(H_p=\operatorname{gcd}(G_{p},Z^{p^{f}}-Z)\) using modular powering modulo \(G_{p}\). The numerical-degree polynomial \(Z^{p^{f}}-Z\) is never written; its exponent has only \(O(f \log  p)\) bits. The gcd is squarefree and splits into linear factors over (14). This handles inseparable \(G_{p}\) as well: separability is supplied by \(Z^{p^{f}}-Z\), whose derivative is -1. A constant gcd gives the empty list.

For completeness, its entire root list has a direct expected-polynomial algorithm. For a current split squarefree factor \(H\) of degree \(e\ge 2\), choose a uniformly random polynomial a of degree less than \(e\) over \(F_{p^{f}}\). Evaluation at the \(e\) distinct roots is a bijective linear map, by the Vandermonde determinant. The \(e\) evaluations are therefore independent uniform field elements, although the roots are not yet known. Partition them into zero, nonzero square and nonsquare values using \(\operatorname{gcd}(a,H)\) and \(\operatorname{gcd}(a^{(p^{f}-1)/2}-1,H)\), with powering performed modulo \(H\). Two fixed roots land in different parts with probability

\begin{align*}
 & 1-[1/(p^{f})^{2}+2((p^{f}-1)/(2p^{f}))^{2}]\ge 1/2.
\end{align*}

Thus a proper split occurs after at most two trials in expectation. Recursing requires at most \(\operatorname{deg}(H_{p})-1\) successful splits. Each trial has polynomial cost in \(\operatorname{deg}(H_{p}),N\),log \(p\). Once the factors are linear, recover their roots, multiply all monic factors to verify the complete gcd, and sort the roots by their fixed field-coordinate encodings. Repeated failed attempts are recognized; a bounded clock may return failure instead of a partial list.

There are at most \(d_{G}\) residue labels. This is a complete list, not a sample of favorable roots. Only ordinary finite-field arithmetic and randomized polynomial splitting are needed, with the preceding degree and bit costs. A convenient account is [Sutherland, finite-field algorithms, Sections 3.10--3.13](https://math.mit.edu/classes/18.783/2021/LectureNotes3.pdf). No deterministic polynomial-in-\(\log (p^{f})\) factorization oracle is assumed.

## 6. Elementary full-ring rounding and the original inverse

For each residue label \(t\) in (14), choose an integral lift \(v_{0} \in  R\) using coefficients in \([0,p-1]\) on the first \(f\) power-basis elements. Compute

\begin{align*}
 & z=v_{0}-\pi  \operatorname{round}_{\operatorname{coeff}}(v_{0}/\pi ), \\
 & v_{0}/\pi =v_{0} \overline{\pi }/p. \tag{17}
\end{align*}

Rounding is coefficientwise in the full \(N\)-dimensional power basis, with a fixed tie convention. All arithmetic in (17) is exact rational arithmetic.

Suppose \(y \in  v_{0}+P\) satisfies \(q_{0}(y)\le B_{y}\). Then \((v_{0}-y)/\pi\) belongs to \(R\), whereas

\begin{align*}
 & q_{0}(y/\pi )=q_{0}(y)/p<1/16. \tag{18}
\end{align*}

Every coefficient of \(y/\pi\) therefore has absolute value less than \(1/2\). Coefficient rounding of \(v_{0}/\pi\) returns exactly \((v_{0}-y)/\pi\), and (17) gives \(z=y\). This also proves that a residue contains at most one point in the coefficient cap. False roots and empty cosets are processed by the same calculation; reject the result if \(q_{0}(z)>B_{y}\).

Next solve \(Y(x)=z\) over \(Q\). Reject if \(z\) is outside the rational image, if any unused packed lane is nonzero, if \(x\) is not in the original lattice, if \(x=0\), or if \(q_{L}(x)>U\). Compare retained candidates using the exact *original* Gram, not \(q_{0}\). Remove duplicate original coordinate arrays if a complete set rather than a list is wanted.

For every covered word, (12) puts its residue in the list (15), and (17) recovers it exactly. Its original inverse passes all the tests. Conversely every accepted output is an actual nonzero original word through \(U\). If one original minimum is covered, the least accepted original energy is therefore \(\mu (L)\).

No prime needs to avoid the index of the frame image. We decode first in the full ring and only then apply the rational inverse and original membership test. Inverting the frame modulo \(p\) would introduce a different, unnecessary bad-prime requirement. This order of operations also handles nonfree sources and a reading image of smaller rational dimension than \(K\).

The computation (17) and the original tests have polynomial bit cost per label. The recovered coefficient word has coefficients at most \(\sqrt{B_{y}}\), and its original coordinates have the height obtained by applying the fixed written rational inverse. A Gaussian-principal ideal is what makes this completion elementary. No quantum affine decoder is used at this stage.

## 7. The complete prepared-reading theorem and its cost

We can now state the result independently of how the reading was acquired.

**Theorem 1 (complete recovery from a mixed Frobenius reading).** Supply (1), its original inverse, \(k\ge 1\) and \(b|N/2\). Compute \(F\) and the precision \(T\) by (5)--(10), or take the direct branch (3). There is a classical algorithm whose output contains every original nonzero word through \(U\) whose reading satisfies (2), and consists only of genuine original nonzero words through \(U\). It need not decide which accepted words satisfy (2). Its expected time is bounded by

\begin{align*}
 & \exp  O(bk(\log (2N)+\log (2B_{y})) \\
 & +bk^{3}+k^{2} \log (k+1)) \operatorname{poly}(\beta _{Y}), \tag{19}
\end{align*}

with an absolute exponent on the written-data factor. A bounded clock can instead return recognized failure. If one original minimum has (2), comparison of the complete returned candidates gives an original minimum. If every minimum has (2), all original shortest ties are returned.

**Proof.** The distinct-shift branch constructs the primitive \(F\) by complete coefficient linear algebra, proves (12), finds a suitable second prime, lists all roots of its nonzero specialization, and processes every root by (17) and the original tests. The other branch enumerates the whole coefficient cap. These arguments prove completeness for every covered word, sound original membership for every accepted word, and the stated minimum consequence.

For the cost, (8) bounds the elimination array and its coefficient bit lengths by exp \(O(bk^{3}+k^{2} \log (k+1))\). The progression used for (13) satisfies

\begin{align*}
 & \log  p=O(\log (2N)+\log (2B_{y})+(\log  D)/b).
\end{align*}

Therefore

\begin{align*}
 & \log  d_{G}\le \log  D+2kb \log  p \\
 & =O(bk(\log (2N)+\log (2B_{y}))+bk^{3}+k^{2} \log (k+1)). \tag{20}
\end{align*}

The numerical prime search, dense polynomial operations, complete finite-field roots and all \(d_{G}\) rounding attempts fit (19). The small-degree enumeration (3) does also. Ordinary rational arithmetic, field arithmetic, normal forms and original membership have fixed polynomial exponents in their actual written inputs. The Las Vegas factorization is the only randomized step after the reading is supplied. Its complete output is checked, and bounded independent retries supply the stated honest-failure convention. □

For fixed \(k,b, (19)\) is \((NB_{y})^{O_{k,b}(1)} \operatorname{poly}(\beta _{Y})\). When \(B_{y}\) is polynomial numerical in \(N\), strict quasipolynomial time follows under

\begin{align*}
 & bk=O(\log (2N)),       bk^{3}=O(\log ^{2}(2N)), \tag{21}
\end{align*}

with fixed constants in these bounds. In particular fixed \(k\) and \(b=O(\log  N)\) are permitted. Arbitrary polylogarithmic \(k,b\) give general quasipolynomial bounds. The original-height exponent remains fixed in these conclusions because the numerical structural budgets depend on \(N\) and the declared parameters, not on numerical original denominators.

For a larger \(B_{y}\), the extra term \(bk\) log \(B_{y}\) in (19) must be retained. A small binary encoding of \(B_{y}\) does not make its numerical contribution inexpensive. If \(B_{y}\) depends on original height, that numerical factor must independently fit the claimed quasipolynomial-in-degree, polynomial-in-original-height budget; polynomial binary height alone does not establish this.

The model premise is not verified by accepting a candidate. Without coverage the procedure can return no words, or genuine nonminimal words. It is not a general certificate that a returned word is an unrestricted minimum. Under the stated coverage promise, no additional probability of guessing a useful node, amplitude, residue or root is paid: the relevant parameters are eliminated and the finite fiber is listed completely.

## 8. Acquiring the bounded reading: the precise quantum role

We now justify the prepared input on every fixed-rank marked lattice. We first prove a deterministic frame construction from independent integral dual rows; the quantum operation is used only to acquire those rows and a sufficiently good incumbent.

Suppose \(v_{1},\ldots ,v_{D_{0}}\) are independent integral covectors, all of dual norm at most \(\nu\), and \(U\) is an actual incumbent. Their \(Z\)-span may have finite index in the full dual. This causes no difficulty for rounding.

Find a rational dual orbit basis by adjoining all \(n\) rotations of a coordinate row outside the current invariant span. Each addition raises rational dimension by \(n\), by irreducibility of \(X^{n}+1\) on a nonzero field line. After \(r\) choices its square matrix \(C_{0}\) obeys

\begin{align*}
 & C_{0} J^{-1}=J_{0} C_{0}, \\
 & H_{0}=C_{0} G^{-1} C_{0}^{t},
\end{align*}

where \(J_{0}\) is a block signed permutation. \(H_{0}\) is positive and commutes with \(J_{0}\). The ideal real frame \(H_{0}^{-1/2}C_{0}\) would be orthonormal in the dual metric. We approximate it rationally while preserving that covariance.

Let \(l=1/\Vert H_{0}^{-1}\Vert _{\infty}\) and \(u=\Vert H_{0}\Vert _{\infty}\), using maximum absolute row sums. The eigenvalues lie in \([l,u]\). Set \(e=1/64\). Choose \(t_{0}\) to be the largest dyadic power at most \(e \sqrt{l}\), and \(t_{M}\) to be the smallest dyadic power at least \(\sqrt{u}/e\); squared rational comparisons suffice. Divide the intervening dyadic octaves into 64 equal intervals. Consecutive endpoints have ratio at most \(1+e\). Define exactly

\begin{align*}
 & T_{0}=\sum _{j} (t_{j+1}-t_{j})(H_{0}+t_{j}^{2} I)^{-1}, \\
 & V=(2/3)T_{0} C_{0}. \tag{22}
\end{align*}

For \(\lambda\) in \([l,u]\), the left-endpoint sum bounds the truncated integral of \(1/(\lambda +t^{2})\) from below and is at most \((1+e)^{2}\) times that integral. The omitted tails total at most \(2e/\sqrt{\lambda }\). Since the full positive-axis integral is \(\pi /(2\sqrt{\lambda })\),

\begin{align*}
 & \pi /2-2e \le \sqrt{\lambda } T_{0}(\lambda ) \\
 & \le (1+e)^{2} \pi /2.
\end{align*}

It follows, using only \(3<\pi <22/7\) in the proof, that the physical singular values of \(V\) lie between 0.97 and 1.09. \(V\) remains orbit-structured because every summand in (22) commutes with \(J_{0}\). No eigenbasis, algebraic square-root field or numerical evaluation of \(\pi\) is used by the algorithm.

Choose the least dyadic scale \(s\ge 4D_{0} \nu\), allowing negative exponents. Round each of the \(r\) seed rows of sV by nearest plane in the lattice generated by the \(v_{i}\), then rotate the rounded seeds. Exact dual Gram--Schmidt gives a seed error of squared dual norm at most

\begin{align*}
 & (1/4)\sum _{i} \Vert v_{i}^{*}\Vert ^{2}\le D_{0} \nu ^{2}/4.
\end{align*}

There are \(D_{0}\) rotated rows and their errors have the same physical norm as their seeds. The total Frobenius error is at most \(D_{0} \nu /2\le s/8\). Thus the resulting integral matrix A is invertible and has the exact rational certificates

\begin{align*}
 & (9/16)s^{2}G \le  A^t A \le (25/16)s^{2}G, \\
 & s<8D_{0} \nu . \tag{23}
\end{align*}

All inequalities here are Loewner inequalities. They can be verified exactly by rational elimination. Matrix powers, resolvent quadrature, Gram--Schmidt, rounding and inverses have polynomial bit cost in the written input and the covector output. The number of quadrature intervals is \(O(1+\log (u/l))\); a large condition number increases precision, not a numerical condition-number loop.

For a universal acquisition, use the independent-vector algorithm proved in [Chapter 35, Theorem 3](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md) on the primal and dual marked lattices. At fixed \(r\) it supplies

\begin{align*}
 & \mu (L)\le U\le \Phi _{D_{0}}^{2} \mu (L), \\
 & \nu \le \Phi _{D_{0}} \lambda _{D_{0}}(L^{*}), \\
 & \Phi _{D_{0}}=2000D_{0}, \tag{24}
\end{align*}

in time \(2^{O_{r}(\log ^{2}(2n))} \operatorname{poly}(\beta )\), with its bounded correct-output or recognized-failure contract. The elementary Gaussian proof of weak transference in Chapter 35, Lemma 4 gives \(\sqrt{\mu (L)} \lambda _{D_{0}}(L^{*})\le C_{T} D_{0}\), where \(C_{T}=1000\). Hence \(\nu  \sqrt{U}\le C_{T} D_{0} \Phi _{D_{0}}^{2}\), and (23) gives

\begin{align*}
 & s \sqrt{U}<8C_{T} D_{0}^{2} \Phi _{D_{0}}^{2}. \tag{25}
\end{align*}

Take the least dyadic \(M\ge r\), choose \(\eta\) with \(\eta ^{M}=\zeta _{2n}\), and pack the \(r\) length-\(n\) reading lanes as \(\sum _{j<r} \eta ^{j} A_{j}(x)\). The resulting field has degree \(N=nM<2D_{0}\). The coefficient positions \(j+Ma\) are distinct, so packing preserves the sum of reading squares. Unused lanes are zero. A valid integer cap is

\begin{align*}
 & B_{y}=\max (1,\lceil (25/16)s^{2} U\rceil ) \\
 & <100C_{T}^{2} D_{0}^{4} \Phi _{D_{0}}^{4}+1. \tag{26}
\end{align*}

The rational inverse unpacks the lanes and applies \(A^{-1}\), then checks original integrality. Its height is polynomial in the original data and the charged independent-vector outputs. The source may be nonfree; only its original \(Z\)-basis and scalar mark were used.

The only quantum work in this construction is the preparation stage (24), which can use several primal and dual calls. Chapter 35 proves its fixed-rank guarantee from the finite Fourier circuit of Chapter 6 and the certified canonical algorithm of Chapter 31, with the actual norm/rank checks and bounded clocks. No independent module-SIVP or module-Gaussian oracle is assumed. All subsequent frame operations and the complete terminal of Theorem 1 are classical. Recognized preparation failures can be retried with those bounded clocks; logarithmically many attempts give any prescribed failure bound, and expected retries preserve the same quasipolynomial cost.

Combining (19) with (26) yields

\begin{align*}
 & \exp  O_{r}(\log ^{2}(2n)+bk \log (2N)+bk^{3}+k^{2} \log (k+1)) \\
 & \operatorname{poly}(\beta ). \tag{27}
\end{align*}

An original-input promise made before randomized preparation must hold for every accepted reading \(Y\), or the probability of obtaining a useful reading must be separately charged in the success probability and total cost. Existence of one favorable reading among possible outputs is not sufficient.

This is a conditional original-minimum algorithm at the parameter ranges already stated. The unconditional assertion is the acquisition of (1) and its polynomial numerical cap. The local coverage premise (2) still concerns the actual acquired \(Y\).

The deterministic frame argument is the [square dual orbit frame](../TIGHT_ORBIT_READINGS.md), reproduced here at the precision needed for the composition. The [paired-frame companion](../PRIMITIVE_PAIRED_FRAMES.md) supplies additional image information, but no such enhancement is needed for the full-ring decoding (17). The complete Gaussian-preparation and independent-vector proofs, including weak transference, are in [Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md); their canonical-filtration input and original-height clocks are proved in [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md).

## 9. A measured classical preparation criterion

Let \(B=(b_{1},\ldots ,b_{D_{0}})\) be any actual integral basis obtained classically, with its integer change of basis and the transported mark retained. Let \(G_{B}\) be its Gram. Compute exactly

\begin{align*}
 & U=\min _{i} (G_{B})_{ii}, \\
 & \nu ^{2}=\max _{i} (G_{B}^{-1})_{ii}, \\
 & S_{B}^{2}=\max _{i} (G_{B})_{ii}(G_{B}^{-1})_{ii}. \tag{28}
\end{align*}

The basis and dual-basis squared lengths are the two diagonal entries in the last expression. For every \(i, U\le \Vert b_{i}\Vert ^{2}\), so

\begin{align*}
 & \nu ^{2} U\le S_{B}^{2}. \tag{29}
\end{align*}

The actual dual basis provides the independent integral covectors used in (22)--(23). Therefore the same deterministic marked frame, without (24), gives the safe cap

\begin{align*}
 & B_{y}=\lceil 100D_{0}^{2} S_{B}^{2}\rceil . \tag{30}
\end{align*}

Its entire construction has polynomial bit cost in the original and acquired-basis data. An exact test of \(S_{B}^{2}\) against a supplied rational threshold decides whether this particular preparation has the desired numerical budget. A failing test is a failure of this route, not a negative answer to SVP.

There is an even simpler reading. The integer coordinates of a word through \(U\) satisfy

\begin{align*}
 & |c_{i}|=|\langle b_{i}^{*},x\rangle |\le S_{B}, \\
 & \sum _{i} c_{i}^{2}\le D_{0} S_{B}^{2}. \tag{31}
\end{align*}

Pack these coordinates into a dyadic ring of degree between \(D_{0}\) and \(2D_{0}\). This reading has a smaller cap but need not be equivariant with the original mark. Either reading is valid in Theorem 1. A local representation promise for (31) is not automatically one for (30), or conversely.

If the basis was acquired within a declared budget \(T_{\mathrm{basis}}\) and with written height \(\beta _{B}\), the fully classical expected bound is

\begin{align*}
 & T_{\mathrm{prep}} + \exp  O(bk(\log (2N)+\log (2B_{y})) \\
 & +bk^{3}+k^{2} \log (k+1)) \\
 & (\beta +\beta _{B})^{C_{0}}, \tag{32}
\end{align*}

where \(T_{\mathrm{prep}}\) includes basis acquisition and the deterministic frame, and \(C_{0}\) is fixed. Thus a classically acquired \(S_{B}\le \exp (\operatorname{polylog} n)\) gives general quasipolynomial preparation and, for fixed \(k,b\), a general quasipolynomial conditional reader. A strict bound requires that the complete exponent in (32), including \(bk\) log \(B_{y}\), be \(O(\log ^{2} n)\), together with the stated original-bit budget for the acquired basis. None of these criteria follows just from a short binary description of \(S_{B}\).

For context, the classical Seysen reconstruction has a useful measured form. Let

\begin{align*}
 & \eta (B)=\max _{i\le j} \Vert b_{i}^{*\mathrm{GS}}\Vert /\Vert b_{j}^{*\mathrm{GS}}\Vert ,
\end{align*}

where the stars here denote Gram--Schmidt vectors, not the dual basis. Write the physical QR factor as \(D A\) with \(A\) upper unipotent. Its entries are rational Gram--Schmidt coefficients even when no physical square-root matrix is written. The unipotent reduction produces \(A U\) whose entries and inverse entries are bounded by \(\zeta (D_{0})\le D_{0}^{O(\log  D_{0})}\) in polynomial time. For a column \(i\), the primal length is at most \(\sqrt{D_{0}} \zeta (D_{0}) \max _{j\le i} D_{jj}\); its dual length is at most \(\sqrt{D_{0}} \zeta (D_{0}) \max _{j\ge i} D_{jj}^{-1}\). Consequently

\begin{align*}
 & S_{BU}\le D_{0} \eta (B) \zeta (D_{0})^{2}. \tag{33}
\end{align*}

This is a one-sided Gram--Schmidt decay bound. It does not require all Gram--Schmidt lengths to be comparable. The rational triangular coefficients and unimodular transformations keep polynomial original-bit cost.

The general classical basis tradeoff is \(S\le s^{O(D_{0}/s+\log  s)}\) in time \(2^{O(s)} \operatorname{poly}(\beta )\), for log \(D_{0}\le s\le D_{0}\). Polylogarithmic \(s\) makes the time quasipolynomial but does not make this numerical \(S\) guarantee quasipolynomial. Taking \(s=D_{0}\) gives the desired size at exponential time. These statements are the constructive bounds of [Bennett, Dadush and Stephens-Davidowitz, Theorems 8, 19 and 20](https://drops.dagstuhl.de/storage/00lipics/lipics-vol057-esa2016/LIPIcs.ESA.2016.9/LIPIcs.ESA.2016.9.pdf); they are not a lower bound against other basis algorithms.

Thus (28)--(33) give an acquired classical class, not an unrestricted classical preparation theorem. The missing all-input basis assertion remains separate from the missing local-model assertion.

## 10. Two concrete scope checks

First consider a written rank-two graph with coefficient metric,

\begin{align*}
 & L_{H,a}=\{(x,y) \in  R_{0}^{2}:y=Hx \bmod  aR_{0}\}, \\
 & q=q_{0}(x)+q_{0}(y),       a\ge 2.
\end{align*}

Center the coefficients of \(H\) in \([-a/2,a/2]\), and let \(\mathcal H\) be its negacyclic multiplication matrix. An actual basis and its physical dual are

\begin{align*}
 & B=\begin{bmatrix}I&0\\\mathcal H&aI\end{bmatrix}, \\
 & B^{-t}=\begin{bmatrix}I&-\mathcal H^{t}/a\\0&I/a\end{bmatrix}.
\end{align*}

The first \(n\) primal-dual squared products are 1 plus the squared column norms of \(\mathcal H\), and the last \(n\) are 1 plus its squared row norms. Therefore

\begin{align*}
 & S_{B}^{2}\le 1+na^{2}/4. \tag{34}
\end{align*}

The graph index \(a^{n}\) is not enumerated. On this natural presentation, the classical preparation certificate is obtained directly from the input for every seam \(H\). Alternatively the direct pair reading has incumbent \(a^{2}\), supplied by a pure axis, and coefficient cap \(a^{2}\). A hidden graph chart is not acquired classically merely by this calculation. Most importantly, an arbitrary seam is not asserted to satisfy (2) on a first in either reading.

For a simple covered example, take \(I=(1+\eta )R\) with original metric

\begin{align*}
 & q_{L}(x)=q_{0}(x/(1+\eta )),       Y(x)=x.
\end{align*}

Its firsts are \(\eta ^{j}(1+\eta )\), each a sum of two Teichmuller representatives at \(P_{5}\), with amplitudes one. The cap is \(B_{y}=2\) and the original grade is one. Thus \(k=2,b=1\) covers every first at every precision, and the complete reader applies with a supplied classical reading. The example has an elementary chart; it illustrates the exact local model and all-ties statement rather than a new hard family.

## 11. Sources, attribution and the remaining question

The unknown-amplitude mixed-local model, the two-Frobenius-place direction, the base-\((p^{b})\) separation and elementary Gaussian-prime completion originate in the Socratic peer's [Mixed Teichmuller Readings from Two Frobenius Places](https://github.com/sashakolpakov/hooiwagen/blob/9039bae4f30846b963c3b53c574e8389e795246a/research-audits/dyadic-single-row/MIXED_TEICHMULLER_READINGS_FROM_TWO_FROBENIUS_PLACES.md), SHA256 1f845f67dbf8a8801e9d7637430ce4a0dfe75807d896df9f7f9d42e5072ba094. This research checkpoint contains the exact frozen source used in the review. The present additive proof supplies its explicit coefficient-matrix construction, the full precision and degree accounting, and the complete original-word composition. The peer's separate rational-circuit extension is not part of Theorem 1.

The bounded-reading acquisition uses [Tight orbit readings](../TIGHT_ORBIT_READINGS.md) and the independent-vector mechanism of the [primary paper](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pinned at formal-math 487d55985d80f85f6b749248c513ec43eae38336. That mechanism is proved with looser sufficient constants in [Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md), rather than assumed through Theorem \(B(b)\). Sections 8--9 specify precisely which operations are quantum and which are deterministic classical arithmetic. Chapter 35 also proves the weak transference estimate used here. The stated effective least-prime theorem remains an explicit mathematical foundation; Section 5 proves the required finite-field splitting bound.

The independent classical-preparation companion contributes the measured Seysen gate and the large-cap cost in (32). Its proof is incorporated here rather than treating a good basis as freely available. The [balanced dyadic tower](../research-audits/global-unconditional-audit-2026-12-06/BALANCED_DYADIC_TOWER_BASES_WITH_SHORT_PRIMAL_AND_DUAL.md) is a different acquired-basis result and uses quantum short-vector calls. The [coefficient reduction](../COEFFICIENT_REDUCTION.md) has polynomial bit height but pays its actual denominator numerically; it does not by itself replace (26) or prove the classical gate on every source.

The [coherent composition of Chapter 32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md) remains compatible with this reader. Once the original reading and parameters are fixed, the elimination is deterministic and the complete root list has a canonical exact encoding. Its verified complete computation can be used under the bounded correct-output contract developed there. There is no additional inverse-root-count success probability in this chapter: every root within the charged degree bound is processed.

The unresolved supplier question is concrete. From an arbitrary marked Gram, does the actual acquired bounded reading admit (2), with affordable \(k,b\), on at least one first at the required precision (10)? Or can the source produce a different bounded local expression with an equally complete elimination and original inverse? Frame acquisition, one-digit surjectivity, and the ability to compute the coefficient polynomial do not prove this coverage. The result of this chapter is the full conditional algorithm and its exact costs.
