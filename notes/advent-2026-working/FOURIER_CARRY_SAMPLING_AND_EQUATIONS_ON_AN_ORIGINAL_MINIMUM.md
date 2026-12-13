# Fourier carry sampling and equations on an original minimum

Alexander Kolpakov — Advent 2026

Working Chapter 36, 11 December 2026.

A cyclic presentation makes the value of an individual lattice word easy to compute, but leaves a potentially enormous set of residue labels to search. This chapter constructs a different operation. A Fourier circuit samples several correlated modular readings. With constant probability, those readings give a nonzero, short tag of any fixed unknown shortest word. An exact canonical-filtration call then puts that tag in a proper subspace of a constant-rank target lattice. A stronger, separately checked scale permits classical LLL to replace this call.

The resulting equation is genuine as a linear equation on the tag coordinates. It need not be a useful equation on the original lattice. Centering a modular reading is nonlinear, and a proper target subspace can pull back to the whole source. We prove this distinction precisely: under a separate, stronger height condition, all the readings become linear on a protected original cap, and in unary rank successful capture then gives the entire source as the inverse image. The forward construction and this linearization result have different hypotheses.

The quantum operations used here are explicit finite circuits and the certified canonical algorithm of [Chapter 31](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md). We use the finite-precision and recognized-failure conventions developed in [Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md). No cold Gaussian preparation or exact shortest-vector oracle is assumed.

The subsequent [Chapter 37](CLASSICAL_SIMULATION_OF_FOURIER_CARRY_SAMPLING.md) shows that the measured Fourier law itself admits a classical simulation under a certified dual-separation bound. In unary rank the existing paired scale below already suffices. That result preserves the proofs in this chapter and provides an additional classical implementation; it does not simulate an arbitrary coherent continuation or supply useful original-word progress.

## 1. The cyclic input and the forward theorem

Let \(n\ge2\) be a power of two, put \(K=\mathbb Q(\zeta)\), where \(\zeta\) has order \(2n\), and set \(R=\mathbb Z[\zeta]\). Its normalized trace norm is
\[
 q_0(z)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(z\bar z).
\]
The power basis is orthonormal. We identify \(R^r\) with the coefficient cube \(\mathbb Z^N\), where \(N=rn\), and use its Euclidean norm throughout the forward construction. The native rank \(r\) is fixed.

The written data are an odd integer \(q>1\), a residue \(t\in(\mathbb Z/q)^\times\) with \(t^n=-1\), and residues \(c_1,\ldots,c_r\) which jointly generate \(\mathbb Z/q\): on integer lifts, \(\gcd(q,c_1,\ldots,c_r)=1\). Individual amplitudes need not be units. Choose an integral vector \(u\in\mathbb Z^N\) satisfying
\[
 u_{\nu,j}\equiv c_\nu t^j\pmod q,
 \qquad 1\le\nu\le r,\quad 0\le j<n,
 \qquad \gcd(q,u_1,\ldots,u_N)=1.
 \tag{36.1}
\]
The last condition is equivalent to \(u\bmod q\) having additive order \(q\).

Consider the full lattice
\[
 V=\mathbb Z^N+\mathbb Z\frac uq.
 \tag{36.2}
\]
An original-word inverse may be supplied with this presentation. The all-input compiler that provides it is discussed in Section 8.

For an integer \(z\), let \([z]_q\) be its representative in

\[
 \left[-\frac{q-1}{2},\frac{q-1}{2}\right].
\]
The unique least-length representative of the label \(k\in\mathbb Z/q\) modulo the coefficient cube is
\[
 x(k)=\frac{[ku]_q}{q}.
 \tag{36.3}
\]
Centering is coordinatewise. Multiplication by \(\zeta\), denoted by \(J\), is the signed cyclic shift on each track. It preserves \(V\), and acts on its labels by \(k\mapsto t^{-1}k\).

We require a certified bound
\[
 \lambda_1(V^*)>2\sqrt N,
 \tag{36.4}
\]
where \(V^*\) is the Euclidean dual and \(\lambda_1\) denotes length. This is not an invocation of a shortest-vector oracle: Section 8 gives a direct matrix certificate for compiler outputs. For a supplied cyclic lattice, the certificate is part of the input hypotheses.

Put \(m=r+1\). Compute a dyadic rational \(\eta\) such that
\[
 q^{-1/N}\le\eta<2q^{-1/N},
 \qquad
 \tau=64(m+1)nN\eta,
 \qquad
 B=4mnq^2\tau^2.
 \tag{36.5}
\]
For example, if \(a=\lfloor\log_2q\rfloor\), take \(\eta=2^{-\lfloor a/N\rfloor}\). No transcendental comparison is required. The remaining gates are
\[
 \tau<\frac14,
 \qquad
 B^{nm}<q^{2nm-2}.
 \tag{36.6}
\]
They are exact comparisons between written rational numbers.

**Theorem 1 (a proper target section containing a nonzero first tag).** On a cyclic input satisfying (36.1)--(36.6), a bounded quantum algorithm constructs residues \(A_1,\ldots,A_m\), a full \(R\)-lattice \(\mathcal M\subset R^m\), and a certified saturated canonical term \(\mathcal S\subset\mathcal M\) of native rank at most \(r\). For each \(w\in V\), with label \(l(w)\), define
\[
 Y_s(w)=\sum_{j=0}^{n-1}[A_st^{-j}l(w)]_q\zeta^{-j},
 \qquad
 Y(w)=(Y_1(w),\ldots,Y_m(w)).
 \tag{36.7}
\]
For any fixed unknown shortest nonzero word \(w\in V\), the ideal sampling model has probability at least \(103/400\) that
\[
 0\ne Y(w)\in\mathcal S,
 \qquad
 \sum_{s=1}^m q_0(Y_s(w))\le B.
 \tag{36.8}
\]
With finite circuits and the bounded canonical clock, the probability is greater than \(1/5\). Every returned filtration is correct for its actual sampled lattice; a failed filtration attempt is recognized. At fixed \(r\), the cost is
\[
 2^{O_r(\log^2(2n))}\operatorname{poly}(\beta),
 \tag{36.9}
\]
where \(\beta\) is the original written size of the cyclic data and certificates. The exponent on \(\beta\) is fixed.

A nonzero row over \(K\) annihilating \(K\mathcal S\) is computed by field linear algebra. Thus the output gives an explicit field equation in the centered readings (36.7). The row is nonzero as a functional on \(K^m\); the theorem does not say that its composition with the original tag map is nonzero as a function on the source. Nor does the algorithm recognize whether a sampled branch captured a first.

We prove the theorem in Sections 2--7.

## 2. Discriminant coordinates and carries

At every prime \(p\mid q\), the residue \(t\) has order exactly \(2n\). Its order divides \(2n\), which is a power of two, but cannot divide \(n\), since \(t^n=-1\ne1\) in odd characteristic. Consequently \(p\equiv1\pmod{2n}\), and \(t^2-1\) is a unit modulo \(q\).

Summing the geometric progression in each track gives
\[
 \|u\|^2\equiv
 \sum_{\nu=1}^r c_\nu^2\sum_{j=0}^{n-1}t^{2j}
 =0\pmod q.
\]
Hence
\[
 s_0=\frac{\|u\|^2}{q}\in\mathbb Z.
 \tag{36.10}
\]
Changing the integral lift of \(u\) changes \(s_0\), but not the validity of any construction below; one lift is fixed throughout.

The Euclidean dual has the simple description
\[
 V^*=\{z\in\mathbb Z^N:u\cdot z=0\pmod q\}.
 \tag{36.11}
\]
Indeed, pairing integrally with \(\mathbb Z^N\) first forces \(z\) to be integral, and pairing with \(u/q\) gives the one displayed congruence. In particular \(V^*\subset\mathbb Z^N\subset V\).

For \(w\in V\), let \(l=l(w)\in\mathbb Z/q\) be its label and set
\[
 d(w)=\frac{s_0l}{2}-u\cdot w\pmod q,
 \qquad
 \Phi(w)=(l(w),d(w)).
 \tag{36.12}
\]
Division by two means multiplication by its inverse modulo the odd integer \(q\). The dot product is integral: if \(w=lu/q+z\), then \(u\cdot w=s_0l+u\cdot z\). Formula (36.12) is independent of the chosen integer representative of \(l\), and is additive.

Its kernel is \(V^*\). It is also onto \((\mathbb Z/q)^2\). The first coordinate is onto by (36.2); on the integral cube the second coordinate is \(-u\cdot z\), which is onto by the joint gcd condition in (36.1), or explicitly by one integer Bezout row. No individual coordinate is required to be a unit modulo \(q\). Thus
\[
 V/V^*\simeq(\mathbb Z/q)^2.
 \tag{36.13}
\]
The quadratic form on this quotient is hyperbolic:
\[
 \|w\|^2\equiv-\frac{2l(w)d(w)}q\pmod{\mathbb Z}.
 \tag{36.14}
\]
To check the sign, use \(w=lu/q+z\), so that \(d(w)\equiv-s_0l/2-u\cdot z\pmod q\). Substitution in the right side of (36.14) gives \(s_0l^2/q+2l(u\cdot z)/q\), which differs from \(\|w\|^2\) by the integer \(\|z\|^2\). Each coordinate axis of (36.13) is isotropic; the form pairs the two axes.

The mark acts by
\[
 \Phi(Jw)=(t^{-1}l(w),t d(w)).
 \tag{36.15}
\]
Here is a proof that also covers nonunit labels. The second coordinate of the induced additive map has the form \(\alpha l+\beta d\). Preservation of (36.14), first at \((l,d)=(1,0)\), gives \(\alpha=0\pmod q\), because \(2t^{-1}\) is a unit. Preservation at \((1,1)\) then gives \(\beta=t\pmod q\). No cancellation of an unknown label is used.

Define \(D(k)=d(x(k))\). If \(r_i(k)\) is the integer removed when centering \(ku_i/q\), then
\[
 D(k)=\sum_i u_i r_i(k)-\frac{s_0k}{2}\pmod q.
 \tag{36.16}
\]
The label \(k\mapsto(k,D(k))\) is a graph in the discriminant group, with one point above each first coordinate. Equation (36.16) shows why this graph is a carry graph: the deviation from a linear expression is the weighted sum of the ordinary centering carries. It is computable with \(O(N)\) exact arithmetic operations on polynomial-bit integers.

## 3. The phase state is prepared directly

Choose \(b\in\mathbb Z/q\) uniformly. For this known classical value, prepare
\[
 |f_b\rangle=\frac1{\sqrt q}\sum_{k\in\mathbb Z/q}
       e^{2\pi i bD(k)/q}|k\rangle.
 \tag{36.17}
\]
Uniform range preparation uses the known number \(q\). One may prepare it by the usual binary-prefix probabilities, whose counts are computed by integer arithmetic, and approximate the resulting rotations to a prescribed accuracy. Reversible evaluation of (36.16), a phase rotation, and uncomputation implement the displayed phases. Neither operation needs a table of \(q\) entries.

Use the plus-sign Fourier convention
\[
 F_q|k\rangle=\frac1{\sqrt q}\sum_a e^{2\pi i ak/q}|a\rangle.
\]
Measurement after applying \(F_q\) has probability
\[
 p_b(a)=\frac1{q^2}
       \left|\sum_k e^{2\pi i(ak+bD(k))/q}\right|^2.
 \tag{36.18}
\]
Approximation of \(F_q\) for arbitrary \(q\) costs polynomially in \(\log q\) and the requested accuracy bits; this is the finite-circuit theorem of Cleve and Watrous cited in Section 12.

Preparing the two-register graph state and Fourier-transforming both registers would give amplitude
\[
 q^{-3/2}\sum_k e^{2\pi i(ak+bD(k))/q}.
\]
The marginal law of \(b\) is uniform, by Parseval in the \(a\)-coordinate. This identity explains the conditional distribution (36.18), but it is not how we obtain a chosen \(b\): the direct circuit (36.17) avoids conditioning on an event of probability \(1/q\).

For the one chosen \(b\), take \(m+1\) conditionally independent samples
\[
 a_0,a_1,\ldots,a_m\sim p_b,
 \qquad A_s=a_s-a_0\pmod q\quad(1\le s\le m).
 \tag{36.19}
\]
All outcomes are retained. Sharing \(b\), rather than resampling it independently in each draw, will cancel its contribution to a short word's discriminant coordinate.

## 4. Wrap probabilities give a linear tail bound

Fix a centered word \(w=x(l)\), and write \(\epsilon=\|w\|_1\). The \(i\)-th coordinate can have a smaller denominator than \(q\). Put
\[
 q_i=\frac q{\gcd(u_i,q)}.
\]
For uniform \(k\), the coordinate \(x_i(k)\) is uniform on the centered grid of order \(q_i\). To see this, divide \(u_i\) and \(q\) by their gcd; multiplication by the resulting numerator permutes the residues modulo \(q_i\), and each residue occurs equally often as \(k\) ranges modulo \(q\). The increment \(w_i=x_i(l)\) lies on this same grid. Adding it crosses the centering boundary at exactly \(q_i|w_i|\) of its grid points. Thus the wrap probability is exactly \(|w_i|\), including the case \(q_i=1\), when both quantities are zero. A union bound gives probability at most \(\epsilon\) that some coordinate wraps.

This elementary grid observation is why individual unit taps are unnecessary. The weaker joint-generation condition is enough for the entire forward theorem.

When no coordinate wraps, \(x(k+l)=x(k)+w\). Additivity of \(d\) then gives
\[
 D(k+l)-D(k)=d(w).
 \tag{36.20}
\]
Expanding the square in (36.18) and summing over \(a\) proves the characteristic-function identity
\[
 \mathbb E_{a\sim p_b}e^{2\pi i al/q}
 =\frac1q\sum_k e^{2\pi i b(D(k)-D(k+l))/q}.
 \tag{36.21}
\]
The sign comes from the plus-sign Fourier transform: the sum over \(a\) forces the second label in the squared modulus to be \(k+l\).

For an integer \(j\ge1\), telescope through \(j\) successive additions of \(w\). Each intermediate starting label is uniform, so a union bound gives exceptional probability at most \(j\epsilon\). Outside that exception, \(D(k+jl)-D(k)=j d(w)\). Put
\[
 Z=\frac{al+b d(w)}q\pmod{\mathbb Z}.
\]
Equation (36.21), applied at \(jl\), therefore yields, for every fixed \(b\),
\[
 1-\operatorname{Re}\mathbb E e^{2\pi i jZ}
 \le2j\epsilon.
 \tag{36.22}
\]
This estimate is valid even when \(j\epsilon>1\), where it is simply a weaker bound.

We need a tail linear in \(\epsilon\), rather than a bound from just the first cosine moment. Let \(0<\delta\le1/2\), and put \(H=\lceil1/\delta\rceil\). For a point \(z\in\mathbb R/\mathbb Z\) at distance at least \(\delta\) from the integers, the geometric-series identity gives
\[
 \left|\frac1H\sum_{j=1}^H e^{2\pi i jz}\right|
 \le\frac1{H|\sin(\pi z)|}\le\frac12.
\]
The last inequality uses \(|\sin(\pi z)|\ge2\operatorname{dist}(z,\mathbb Z)\). Consequently the average of \(1-\cos(2\pi jz)\) is at least \(1/2\) on that tail. Averaging (36.22) and applying this pointwise bound gives
\[
 \Pr[\operatorname{dist}(Z,\mathbb Z)\ge\delta]
 \le2\epsilon(H+1)\le\frac{4\epsilon}{\delta}.
 \tag{36.23}
\]
The final inequality follows from \(H+1\le1/\delta+2\le2/\delta\). This finite trigonometric averaging argument is the tail estimate used below. It concerns the actual law (36.18), without assuming an interpretation as a mixture of short dual lifts.

The lattice \(V\) has covolume \(1/q\), since \(V/\mathbb Z^N\) has order \(q\). Minkowski's cube bound and Cauchy--Schwarz imply, for every first \(w\),
\[
 \|w\|^2\le Nq^{-2/N},
 \qquad \|w\|_1\le Nq^{-1/N}\le N\eta.
 \tag{36.24}
\]
The gate \(\tau<1/4\) makes this squared minimum less than one. Thus a first is the centered representative of a nonzero label.

Apply (36.23), with \(\delta=\tau\), to all \(J^jw\), \(0\le j<n\), and all \(m+1\) samples in (36.19). Their \(\ell^1\)-norms agree, and (36.15) gives their discriminant coordinates. The union bound, conditional on any \(b\), is at most
\[
 n(m+1)\frac{4N\eta}{\tau}=\frac1{16}.
\]
Hence, with probability at least \(15/16\),
\[
 \big|[a_st^{-j}l+b t^j d(w)]_q\big|<q\tau
 \quad(0\le s\le m,\ 0\le j<n).
 \tag{36.25}
\]
Subtract the reading with \(s=0\). Because \(2\tau<1/2\), the difference remains in the centered interval and is exactly \([A_st^{-j}l]_q\). The common term involving \(b\) has cancelled. The powers \(\zeta^{-j}\), \(0\le j<n\), are an orthonormal signed permutation of the usual power basis, so the tags (36.7) satisfy
\[
 \sum_s q_0(Y_s(w))<4mnq^2\tau^2=B.
 \tag{36.26}
\]
Reindexing (36.7), using both \(t^n=-1\) and \(\zeta^n=-1\), also gives the exact covariance \(Y(Jw)=\zeta Y(w)\).

## 5. The short tag is nonzero with constant probability

The preceding argument alone would allow every sampled difference to vanish on \(l\). We now bound that event, using the dual certificate (36.4).

Let \(d>1\) be the additive order of \(l\ne0\) in \(\mathbb Z/q\). For fixed \(b\), the probability that two independent samples have \((a_1-a_0)l=0\) is the collision probability of the pushforward of \(p_b\) under \(a\mapsto al\). Parseval on that cyclic image of order \(d\) gives
\[
 \Pr_b[(a_1-a_0)l=0]
 =\frac1d\sum_{j=0}^{d-1}|\rho_b(jl)|^2,
 \quad
 \rho_b(h)=\frac1q\sum_k e^{2\pi i b(D(k)-D(k+h))/q}.
 \tag{36.27}
\]
The subscript on the probability here indicates that \(b\) is held fixed.

Averaging over uniform \(b\in\mathbb Z/q\) turns \(|\rho_b(h)|^2\) into the probability, for independent uniform \(k,k'\), that
\[
 D(k+h)-D(k)=D(k'+h)-D(k')\pmod q.
 \tag{36.28}
\]
This is exact character orthogonality, with no approximation or numerical sum required by the algorithm.

Define the integral wrap vector
\[
 e(k,h)=x(k)+x(h)-x(k+h).
\]
Its \(i\)-th coordinate is either zero or the sign of \(x_i(h)\). By additivity of (36.12),
\[
 D(k+h)-D(k)=D(h)+u\cdot e(k,h)\pmod q.
\]
Thus (36.28) means that the integral vector \(e(k,h)-e(k',h)\) lies in \(V^*\). Its coordinates lie in \(\{0,1,-1\}\), so its norm is at most \(\sqrt N\). Condition (36.4) forces this vector to be zero. Equality of the two modular differences therefore implies equality of the complete wrap patterns.

Choose one coordinate \(i\) for which \(lu_i\ne0\pmod q\). Such a coordinate exists: otherwise the joint gcd condition would give \(l=0\), contrary to the choice of the first's nonzero label. This choice is only for the proof; the algorithm does not know the first or this coordinate. Equality of the complete wrap patterns implies equality of that coordinate's wrap indicator. The indicator is Bernoulli with parameter \(p_h=|x_i(h)|\), so its collision probability is
\[
 (1-p_h)^2+p_h^2.
\]
Let \(d_i>1\) be the additive order of \(lu_i\bmod q\). It divides \(d\). As \(j\) ranges from zero to \(d-1\), the chosen coordinate runs through its centered \(d_i\)-grid exactly \(d/d_i\) times. Uniform repetition, rather than a unit-coordinate permutation, is the needed fact. Since \(d_i\) is odd, direct summation gives
\[
 \frac1d\sum_{j<d}|x_i(jl)|=\frac{d_i^2-1}{4d_i^2},
 \qquad
 \frac1d\sum_{j<d}|x_i(jl)|^2=\frac{d_i^2-1}{12d_i^2}.
\]
These follow by summing the positive integers \(1,\ldots,(d_i-1)/2\) and their squares, with the two signs. Therefore
\[
 \frac1d\sum_{j<d}\big((1-p_{jl})^2+p_{jl}^2\big)
 =\frac23+\frac1{3d_i^2}.
 \tag{36.29}
\]
Combining (36.27)--(36.29),
\[
 \Pr_{b,a_0,a_1}[(a_1-a_0)l\ne0]
 \ge\frac{1-d_i^{-2}}3\ge\frac8{25}.
 \tag{36.30}
\]
For the last inequality, \(d_i>1\) divides \(q\), whose every prime factor is at least \(2n+1\). Thus \(d_i\ge2n+1\ge5\). The event in (36.30) already makes the \(j=0\) coefficient of \(Y_1(w)\) nonzero.

No independence is required between nonvanishing and smallness. Subtracting the failure probability in (36.25) gives
\[
 \Pr[Y(w)\ne0\text{ and }q_0(Y(w))\le B]
 \ge\frac8{25}-\frac1{16}=\frac{103}{400}.
 \tag{36.31}
\]
Here \(q_0\) on a tuple means the sum of its track norms. This is the promised probability for each fixed unknown first, obtained without discarding an unfavorable Fourier outcome.

## 6. A large-index target with a proper canonical prefix

The \(n\) elements \(t^{2j+1}\) are roots of \(X^n+1\) modulo \(q\), with pairwise differences that are units. Indeed they are distinct modulo every prime factor of \(q\), by the exact order \(2n\). Also \(n\) is a unit modulo \(q\). Consequently the element
\[
 e_-=\frac1n\sum_{j=0}^{n-1}t^{-j}\zeta^{-j}
       \quad\text{in }R/qR
 \tag{36.32}
\]
has value one at \(\zeta=t^{-1}\) and zero at the other \(n-1\) sites. This follows by the finite geometric sum; it is the idempotent for that single site.

Choose an integral lift of \(e_-\), and construct the full \(R\)-lattice
\[
 \mathcal M=qR^m+R e_-(A_1,\ldots,A_m)\subset R^m.
 \tag{36.33}
\]
Ordinary HNF on the displayed generators gives its actual basis, coefficient Gram and mark. The reduction of \(Re_-\) modulo \(q\) has exactly \(q\) elements, since it is the one-site factor isomorphic to \(\mathbb Z/q\). Multiplication by the vector \(A\) can only decrease this cardinality. Thus
\[
 [R^m:\mathcal M]\ge q^{nm-1}.
 \tag{36.34}
\]
No enumeration of these residue classes is performed.

For an ordinary lattice \(L\) of rank \(d\), write \(\operatorname{nd}(L)=\operatorname{covol}(L)^{1/d}\), a length scale, and \(g(L)=\operatorname{nd}(L)^2\). The coefficient cube \(R^m\) has covolume one. Equation (36.34) therefore gives
\[
 g(\mathcal M)\ge q^{2-2/(nm)}>B,
 \tag{36.35}
\]
where the strict inequality is precisely the second gate in (36.6). A nonprimitive sampled vector \(A\) only increases this determinant lower bound.

On the other hand, reduction of the actual tags modulo \(q\) gives
\[
 Y(w)\equiv n l(w)e_-(A_1,\ldots,A_m)\pmod{qR^m}.
\]
Thus \(Y(w)\in\mathcal M\) exactly. We use a containing lattice for all tags; we do not need to identify their full value module.

Apply Chapter 31 to \(\mathcal M\) in its coefficient metric, and let \(\mathcal S\) be the canonical prefix through length cutoff \(\sqrt B\). We recall why this retains every vector of squared length at most \(B\). The scalar orbit of a nonzero \(y\) spans a \(K\)-line. Its \(n\) ordinary vectors \(y,\zeta y,\ldots,\zeta^{n-1}y\) all have norm \(\|y\|\). Hadamard bounds the normalized determinant of their lattice by \(\|y\|\), and saturation only decreases its covolume. Orthogonal projection to a later canonical quotient also cannot increase this bound. A nonzero projected line of this size would contradict semistability of a quotient whose first canonical scale exceeds \(\sqrt B\). Hence \(y\in\mathcal S\).

The prefix is proper. If all canonical scales of \(\mathcal M\) were at most \(\sqrt B\), multiplication of their quotient covolumes would give \(g(\mathcal M)\le B\), contradicting (36.35). The chain is invariant under the mark, so its terms are \(R\)-modules. Its proper term \(\mathcal S\) has native rank at most \(m-1=r\).

Combining this retention with (36.31) proves the ideal-model assertion of Theorem 1. Exact field elimination produces an annihilating row whenever the certified prefix has been returned, including branches whose prefix is zero. A row from a missed capture is not represented as an equation on an actual first.

## 7. Finite precision, bounded clocks and repetitions

The arithmetic defining \(D(k)\), the residues, the idempotent, and HNF is exact. Only state preparation and Fourier gates are approximated. Choose their accuracies so that the joint law of \(b,a_0,\ldots,a_m\) is within total variation \(1/100\) of the ideal law. Uniform per-call bounds, conditional on the chosen \(b\), give this joint estimate by the usual telescoping or coupling argument. Phase approximation and scratch-register uncomputation follow Chapter 35's finite-circuit convention; inverses are inverses of the actual compiled gates.

There are \(m+1\) Fourier samples, each with \(O(\log q)\) output bits. Arbitrary-modulus QFT and the phase arithmetic have cost polynomial in \(N,\log q\), the written lift of \(u\), and the accuracy bits. No sum over \(q\) labels is evaluated classically. Equations such as (36.27) are used to prove the distribution bound, not as instructions to form a numerical table.

For each sampled \(\mathcal M\), repeat the bounded, certified canonical procedure enough times that recognized failure is at most \(1/100\). All its inputs have ordinary dimension \(nm\), native rank \(m\), and polynomial original-bit height. Its successful chains are exact. Rational determinant-power comparisons extract the cutoff prefix even at an arbitrarily small slope gap. Uniformly over the sampled residues, the cost is (36.9).

Allowing the two error budgets gives capture probability at least
\[
 \frac{103}{400}-\frac1{100}-\frac1{100}
 =\frac{95}{400}>\frac15.
 \tag{36.36}
\]
The output may instead be recognized failure. It never includes an incorrect certified filtration. A correct filtration may of course miss the unknown first tag; capture itself is not verified by the algorithm.

Repeating independent trials gives a finite bank containing a capturing branch with high probability for a fixed first. \(O(\log(1/\delta))\) trials suffice for bank-failure probability \(\delta\). The same target word is used in this probability statement, but no output label identifies its branch. In particular equations from different branches must not be conjoined: each can capture a different event, and the individual probability bounds supply no common-capture certificate.

## 8. The all-input compiler corollary and its height

The main theorem is stated for a written cyclic lattice with checkable gates. We now explain the existing compiler that supplies such an input from an arbitrary fixed-rank marked Gram. This is an imported exact reduction with its original-word inverse, rather than an assumed short-coordinate presentation.

The coefficient-metric reduction first gives an integral coefficient lattice \(L\subset\mathbb Z^N\), after clearing a rational denominator. It retains an exact original-word map and uses a sufficiently accurate metric comparison to preserve the first grade. Write \(d_L=[\mathbb Z^N:L]\). A written nonzero word gives an incumbent, and the integral grade gap fixes the necessary relative accuracy with polynomially many bits.

Use the deterministic repository theorem [A same-rank reduction to one cyclic quotient of the coefficient cube](../research-audits/dyadic-single-row/SAME_RANK_CYCLIC_CUBE.md). In notation separating its scalar pencil parameter from the final residue root, it constructs
\[
 F=sI+W,\qquad s=d_LT,\qquad V=F^{-1}L,
 \tag{36.37}
\]
where \(W\) is a known integral \(R\)-linear map with image in \(L\), and \(T\) is an adjustable integer in a computed arithmetic progression. Its quotient \(L/FR^r\) is additively cyclic. Its order is the residue modulus \(q\), and a specified quotient generator gives \(u\bmod q\) of order exactly \(q\). Thus \(\gcd(q,u_1,\ldots,u_N)=1\), which is precisely the condition needed here. The mark supplies the geometric strings (36.1).

The compiler constructs its good progression by polynomially many gcd, modular-powering, ideal-normal-form and CRT operations, not by factoring its defining integers. It accepts any supplied binary lower bound on \(T\): the least member of the progression above that bound is computed by one division. Enlarging \(T\) retains the cyclic-generator certificate and improves the near-scalar metric accuracy. No rough-modulus sampling and no individual unit-tap guarantee are needed.

The dual certificate is also deterministic. Since \(L^*\subset d_L^{-1}\mathbb Z^N\) and \(V^*=F^{\mathsf T}L^*\),
\[
 \lambda_1(V^*)\ge
 \frac{s-\|W\|_{\mathrm{op}}}{d_L}
 =\frac{d_LT-\|W\|_{\mathrm{op}}}{d_L}.
 \tag{36.38}
\]
An integer upper bound on the operator norm, for example \(N\max_{ij}|W_{ij}|\) in ordinary coordinates, makes (36.4) a direct rational certificate. The pencil parameter \(T\) is distinct from the final residue modulus \(q\) and residue root \(t\).

The determinant gate also requires only a binary lower bound. From (36.5) and \(N=rn, m=r+1\),
\[
 \frac{B}{q^{2-2/(nm)}}
 <65536m(m+1)^2n^3N^2\,q^{-2/(Nm)}.
 \tag{36.39}
\]
Thus a sufficiently large polynomial lower bound on \(q^{1/(Nm)}\) implies the strict determinant gate, and a polynomial lower bound on \(q^{1/N}\) also gives \(\tau<1/4\). These are sufficient lower bounds only. They do not assert that the final numerical modulus is small, and no loop enumerates its labels.

The determinant of \(F\) grows as \(T^N\) once the fixed matrix \(W\) is dominated. In particular, \(q=|\det_{\mathbb Q}F|/d_L\ge(s-\|W\|_{\rm op})^N/d_L\). Explicit singular-value bounds therefore give a binary lower bound on \(T\) enforcing all the gates; the actual output is checked. The deterministic compiler charges the length of this bound and of the computed arithmetic progression. Every final number has polynomial length in the original input, for fixed \(r\). All subsequent Fourier, HNF and canonical calls therefore have a fixed polynomial exponent on the original height, as required in (36.9).

**Corollary 2 (all-input source-derived tag sections).** From any written fixed-rank marked lattice of dyadic degree \(n\ge2\), the deterministic cyclic compiler followed by Theorem 1 produces, within a bounded \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta_{\rm original})\) clock, a certified proper target section with the stated fixed-first capture probability, or recognized canonical failure. The fixed word in this assertion is a first of the compiled lattice; its inverse is an original first. We do not assert that compilation keeps every original tie shortest. The original-word inverse is retained.

The preprocessing is deterministic classical polynomial bit time. The quantum operations in this implementation are the conditional Fourier samples and the bounded canonical procedure. There is no factoring or rejection-sampling stage and no additional expected-time preprocessing clock. Independent repetition gives the bank described in Section 7. This remains a tag-section construction, not an exact-SVP algorithm.

### 8.1. A classical section reader at a stronger determinant scale

The canonical algorithm is useful at the weaker gate (36.6). At a larger, still polynomial-bit height, ordinary LLL suffices to obtain a proper target section. This is a separate implementation of the same sampled-tag event.

Let \(M\) be an actual marked lattice of native rank \(m\) and ordinary dimension \(D=nm\), with an invariant positive rational metric. Suppose a rational squared cap \(B\) satisfies
\[
                 g(M)>2^{D+1}B.
 \tag{36.39a}
\]
Compute a size-reduced \(3/4\)-LLL basis \(b_1,\ldots,b_D\), using exact rational Gram arithmetic or a common denominator clearing. Write \(h_i=\|b_i^*\|^2\) for its Gram--Schmidt squares. Let \(k\) be the largest index with \(h_k\le B\), or zero if no such index exists.

Every vector of squared norm at most \(B\) lies in the rational span of \(b_1,\ldots,b_k\). Indeed, its last nonzero integer basis coefficient, at an index \(j\), gives an orthogonal component of squared norm at least \(h_j\). Such an index must be at most \(k\). This argument uses the last qualifying Gram--Schmidt index; it does not presume that the qualifying indices form an initial interval.

The LLL recurrence and size reduction give
\[
 h_i\le2h_{i+1},\qquad
 \|b_j\|^2\le h_j+\frac14\sum_{i<j}h_i
 \le 2^{k-j}B+\frac14\sum_{i<j}2^{k-i}B
 \le2^{D+1}B\quad(j\le k).
 \tag{36.39b}
\]
The last constant is deliberately loose. Close the rational prefix under the mark, take its \(K\)-span, and intersect that space with the actual \(M\) by HNF. The result is a saturated marked section containing every vector through \(B\).

This section is proper. Otherwise one could choose \(m\) \(K\)-independent vectors from the prefix basis. Their \(D\) marked rotations form an ordinary independent set in \(M\); all have squared norm at most \(2^{D+1}B\). Their lattice is a full sublattice of \(M\). Hadamard and the sublattice index would therefore give
\[
 \operatorname{covol}(M)\le(2^{D+1}B)^{D/2},
 \qquad g(M)\le2^{D+1}B,
\]
contrary to (36.39a). This proof uses the actual ambient lattice and works equally for nonfree \(R\)-modules. It does not identify the resulting section with a canonical term.

For the target \(\mathcal M\) of Section 6, it suffices to check
\[
                 2^{nm+1}B<q^{2-2/(nm)}.
 \tag{36.39c}
\]
Raising both sides to the integer power \(nm\) makes this an exact rational comparison. Under (36.39c), replace the canonical-prefix call by the LLL section just proved. Its native rank is at most \(r\), and it retains the same nonzero sampled tag. The canonical failure budget is no longer needed: the paid probability is at least \(103/400-1/100>1/5\).

Equation (36.39) shows that a sufficient extra lower bound on \(\log q\) is \(O_r(n^2)\), beyond the other written lower bounds. The deterministic compiler accepts the corresponding polynomial-bit lower bound on its progression parameter. Classical LLL, field closure, saturation and all false trials have polynomial bit cost. Consequently this stronger-scale **forward tag-section construction has a bounded polynomial quantum running time**, for fixed native rank. Its only quantum operation is conditional Fourier sampling; the coefficient reduction, cyclic compilation and proper-section extraction are classical. The cost is polynomial in the original input length, with a fixed exponent. Neither a proper inverse-image section nor a shortest-word optimizer follows from this improvement.


The same LLL implementation also gives coherent candidate preparation in the sense of [Chapter 32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md). Prepare \(b\) in uniform superposition, retain it, and apply the controlled phase-state and Fourier circuits to the \(m+1\) sample registers without measuring them. Reversibly compute \(A\), the actual target lattice, and the LLL/HNF section, using fixed deterministic output conventions; in unary rank, under the paired gate below, the same construction computes the candidate \(C\) or its failure flag. Copy this output into a fresh register and reverse the classical workspace computation, retaining all sampling registers. Uniform polynomial time and bit bounds across every outcome give one bounded circuit. The sampling registers are orthogonal labels, so the output has the same Born capture probability as the measured procedure; choose uniform operator-norm errors for the controlled phase and Fourier gates, and state-vector errors for the \(b\)-independent range preparations, with total at most \(1/200\). The resulting coherent-state bound preserves the same \(1/100\) Born-probability budget at polynomial accuracy cost. No readout branch is postselected. This prepares coherent candidate sections or ideals, not a shortest-word state, and supplies no probability of a proper first-retaining cut. Discarding the sampling registers need not leave a pure candidate state.

## 9. A separate stronger-height linearization theorem

We now impose a different height requirement. It controls the complete original lattice basis, rather than just an unknown first. It is not inferred from the forward gate (36.6), its LLL strengthening (36.39c), or the paired gates (36.51)--(36.52).

Let \(v_1,\ldots,v_N\) be the complete ordinary basis of \(V\) obtained by transporting the original basis into the compiled coordinates. Let \(J_{ji}\) be the integral matrix of the mark in this basis, and put
\[
 H_J=\max_i\sum_j|J_{ji}|.
\]
Choose known integers \(X_i\ge1\), and protect the box
\[
 \mathcal P=\left\{\sum_i z_iv_i:z_i\in\mathbb Z, |z_i|\le X_i\right\},
 \qquad Z_0=\sum_iX_i.
 \tag{36.40}
\]
For an original Gram \(G_{\rm src}\) and source cap \(U\), the inequality \(|z_i|^2\le U(G_{\rm src}^{-1})_{ii}\) supplies such a box. Use the cap guaranteed by the preceding grade-gap reduction, so every relevant compiled first is protected. The box has polynomial binary description; its points are not enumerated.

Set
\[
 \gamma=\frac1{16(1+Z_0+H_J)},\qquad
 \tau_0=\frac\gamma2,\qquad
 K_0=(m+1)nN.
\]
The new, separately checked condition is
\[
 E_0:=\max_i\|v_i\|_1\le\frac{\tau_0}{64K_0}.
 \tag{36.41}
\]
In the all-input construction, the original coordinate box and the mark matrix stay fixed as the \(R\)-linear pencil parameter grows. The inverse of the near-scalar \(F\) shrinks every basis vector. Consequently (36.41) can be imposed with polynomial additional binary height, even if the original basis or coordinate box has very large numerical entries. This may demand substantially more height than the forward theorem's sufficient determinant cutoff. The actual rational basis is tested.

For one sampled trial, define exact \(\mathbb Q\)-linear maps \(T_s:KV\to K\) by their values on the complete basis:
\[
 T_s(v_i)=\frac{Y_s(v_i)}q,
 \qquad T=(T_1,\ldots,T_m).
 \tag{36.42}
\]
Residue additivity immediately gives
\[
 T_s(w)\equiv\frac{Y_s(w)}q\pmod R
 \quad\text{for every }w\in V.
 \tag{36.43}
\]
This is initially a congruence, not an equality or an assertion of \(K\)-linearity.

Condition (36.41) makes each basis vector centered. Apply the tail argument of Section 4 to these \(N\) words, their \(n\) rotations, and the \(m+1\) samples, using \(\tau_0\). The total exceptional probability is at most
\[
 \frac{4K_0E_0}{\tau_0}\le\frac1{16}.
\]
Outside that event, every power coefficient of every \(T_s(v_i)\) has absolute value at most \(2\tau_0=\gamma\). This is an exact, input-computable matrix test. A trial failing it can be rejected at bounded cost; its rejection does not consult an unknown first.

**Theorem 3 (whole-cap linearization under the stronger gate).** On every trial passing this matrix test, \(T\) is exactly \(K\)-linear, \(qT(V)\subset\mathcal M\), and
\[
 Y(w)=qT(w)\qquad\text{for every }w\in\mathcal P.
 \tag{36.44}
\]

**Proof.** By (36.43) and exact root covariance, \(T_s(Jv_i)-\zeta T_s(v_i)\in R\). Each coefficient is bounded in absolute value by \(\gamma(H_J+1)<1\), since the first term is the integral linear combination with coefficients \(J_{ji}\), and multiplication by \(\zeta\) only permutes and signs the second term's coefficients. An integral coefficient strictly between \(-1\) and \(1\) is zero. Thus \(T_sJ=\zeta T_s\) exactly. Commutation with the cyclotomic generator makes \(T_s\) a \(K\)-linear map.

For \(w\in\mathcal P\), each coefficient of \(T_s(w)\) has absolute value at most \(\gamma Z_0<1/2\). Its coefficients lie on the \(q^{-1}\mathbb Z\) grid and agree modulo integers with those of \(Y_s(w)/q\). The latter are the unique centered representatives on that grid. Hence they agree exactly, proving (36.44).

Finally (36.43), without any cap restriction, gives \(qT(w)-Y(w)\in qR^m\). Since \(Y(w)\in\mathcal M\) and \(qR^m\subset\mathcal M\), it follows that \(qT(V)\subset\mathcal M\). \(\square\)

The use of the complete ordinary basis is essential. A short orbit generating only a finite-index sublattice would not justify (36.43) on all of \(V\), the integral coefficient argument for the written mark, or the claimed whole-cap equality.

## 10. Pulling the section back, and the unary conclusion

For a trial satisfying Theorem 3, compute the actual source subspace
\[
 W_T=T^{-1}(K\mathcal S)\subset KV,
 \qquad L_T=V\cap W_T.
 \tag{36.45}
\]
Field linear algebra computes \(W_T\), and HNF computes its integral intersection. Retain the original source Gram on \(L_T\), through the supplied original-word map. This is a complete original-domain construction, with no residue-label enumeration.

If a protected first has a captured tag, it belongs to \(L_T\) by (36.44). If \(W_T\) is proper, this is a genuine original rank reduction. Properness is measured, not implied by the target rank bound. Intersecting the ideal forward event with the complete-basis test leaves probability at least
\[
 \frac{103}{400}-\frac1{16}=\frac{39}{200}
 \tag{36.46}
\]
before the separately budgeted circuit and canonical errors. No independence between the two events is used.

In unary rank there is a stronger, exact description of this inverse image.

**Proposition 4 (a unary captured linearized image is the whole source).** Suppose \(r=1\), the stronger gate and matrix test hold, and a protected first has a nonzero captured tag. Then
\[
 K\mathcal S=\operatorname{image}T,
 \qquad W_T=KV,
 \qquad qT(V)\subset\mathcal S.
 \tag{36.47}
\]

**Proof.** A nonzero \(K\)-linear map from the one-dimensional \(K\)-space \(KV\) has a line as its image. Nonzero capture makes \(T\) nonzero. The proper target prefix has native rank at most one and contains a nonzero point of that line, so its span is exactly the line. This proves the first two equalities. The prefix is saturated in \(\mathcal M\); together with \(qT(V)\subset\mathcal M\), equality of spans implies \(qT(V)\subset\mathcal S\). \(\square\)

Every row annihilating \(\mathcal S\) therefore annihilates \(T\) on the entire original unary source. On the protected cap its centered-reading equation is this identity. It cannot automatically be interpreted as the Gaussian line obtained from a nontrivial semilinear-ratio equation.

The proposition requires (36.41), not merely the forward cutter gates. It says nothing about a lower-height execution in which the centered tag map remains nonlinear on the original cap. It also does not discard the additional computable data: in the unary nonzero case the pullback metric
\[
 H_T(x,y)=\langle qT(x),qT(y)\rangle
\]
is positive, and the finite-index inclusion \(qT(V)\subset\mathcal S\) is exact. A metric or ideal-descent algorithm using these data must price their actual geometry and membership. No uniformly successful such reader is proved here.

## 11. A unary paired ideal and measurable original descent

There is another use of one sampled reading which does not require whole-cap linearization. In this section the original unary source means the supplied fractional ideal \(V\), with its actual coefficient metric \(q_0\); a prior compiler's original-word map and original Gram are also retained. Set \(r=1\), so \(N=n\) and \(m=2\). Write \(a\) for the unit amplitude of the cyclic generator, to distinguish it from the Fourier samples \(a_s\). Thus
\[
 u_j\equiv a t^j\pmod q,
 \qquad u\equiv na e_-\pmod{qR}.
\]
Use \(A=A_1\) and the first tag \(Y_1\). Its normalization is
\[
 Y_1(w)\equiv nA l(w)e_-\pmod{qR},
 \qquad c\equiv Aa^{-1}\pmod q.
 \tag{36.48}
\]
Therefore \(v=Y_1(w)/q\) belongs to \(V\) and satisfies \(v-cw\in R\). The two factors \(n\) cancel. There is no extra \(n\) in the multiplier \(c\), and \(c\) need not be a unit.

### 11.1. The pair lattice and its separate scale gate

Construct the actual native-rank-two lattice
\[
 L_c=\{(x,v)\in V^2:v-cx\in R\},
 \qquad q_{L_c}(x,v)=q_0(x)+q_0(v).
 \tag{36.49}
\]
The map \((x,v)\mapsto v-cx+R\) onto \(V/R\) is surjective, even for nonunit \(c\). Its kernel is \(L_c\). Since \(\operatorname{covol}(V)=q^{-1}\),
\[
 [V^2:L_c]=q,
 \qquad \operatorname{covol}(L_c)=q^{-1},
 \qquad g(L_c)=q^{-1/n}.
 \tag{36.50}
\]
All generators, the product Gram and the mark are acquired by normal forms in ordinary dimension \(2n\).

Let \(U=n\eta^2\) and put
\[
                E=U+B/q^2.
\]
On the nonzero small-tag event of Sections 4--5, the actual pair \((w,Y_1(w)/q)\) has squared norm at most \(E\). Impose the additional gate
\[
                      E<q^{-1/n},
                      \quad\text{equivalently }qE^n<1.
 \tag{36.51}
\]
This is another exact rational check. It is not inferred from a marginally passing forward determinant inequality. Since \(E\) is a polynomial in \(n\) times \(\eta^2\), it can be supplied by a polynomial-bit lower bound on \(q\).

The complete canonical prefix of \(L_c\) through squared cap \(E\) is proper by (36.50)--(36.51). Its native rank is at most one, and it retains the captured pair by the same orbit-Hadamard argument as in Section 6. This paired execution does not need the original tag-lattice canonical call. Allocating \(1/100\) to its own canonical failure and \(1/100\) to the Fourier law leaves nonzero-pair capture greater than \(1/5\), exactly as in (36.36).

Alternatively, the separate stronger gate
\[
                      2^{2n+1}E<q^{-1/n}
 \tag{36.52}
\]
permits the classical LLL construction of Section 8.1 on \(L_c\). Its saturated \(K\)-span is a line on the capture event. The sampling error alone then leaves probability at least \(103/400-1/100>1/5\). Gate (36.52) has a sufficient lower bound \(q^{1/n}>2^{O(n)}\operatorname{poly}(n)\), which has polynomial binary height. In unary rank the joint-generator condition forces the single amplitude to be a unit. This is stronger than what was needed for the general-rank Fourier proof, and it justifies the inverse in (36.48). On such a verified compiler output, this paired variant has polynomial classical preparation and readout, with the conditional Fourier sampling as its only quantum operation.

### 11.2. The exact candidate in the original ideal

A zero section or a line with zero first projection is a recognized unsuccessful trial. Otherwise compute its graph multiplier \(T\in K\), so its span is \(K(1,T)\). Exact saturation gives
\[
 L_c\cap K(1,T)=\{(x,Tx):x\in C\},
 \qquad
 C=\{x\in V:Tx\in V, (T-c)x\in R\}.
 \tag{36.53}
\]
Ideal intersections or rational HNF acquire this full fractional subideal, its basis, and its exact index in \(V\). Equation (36.53) uses preimages, so \(T=0\) introduces no division problem. The coarser candidate
\[
                C_0=\{x\in V:Tx\in V\}
\]
is equally explicit and contains \(C\).

Both candidates retain the original metric \(q_0\), rather than the paired graph metric \(q_0(x)+q_0(Tx)\). Through the preceding compiler, keep the original input Gram on their inverse images as well. On the capture event they contain that same original first. On a missed branch they may contain no first, even if their index is large. All membership, projection and index computations are exact and are charged for every trial.

The multiplier ring of a nonzero fractional ideal in the maximal order \(R\) is \(R\). Consequently
\[
                       C_0=V\quad\Longleftrightarrow\quad T\in R.
 \tag{36.54}
\]
Also \(C=V\) implies \(T\in R\). The converse for \(C\) requires an additional hypothesis: if the captured first has a unit label, its class generates \(V/R\). For an integral \(T\), the relation \((T-c)w\in R\) then implies \((T-c)V\subset R\), so \(C=V\). This argument works over composite or nonsquarefree \(q\); it never cancels a nonunit label. Without that hypothesis, an integral \(T\) can still give a proper congruence cut in \(C\).

For a genuine hit let \(J_C=[V:C]\). The original squared determinant scale and minimum satisfy
\[
       g(C)=g(V)J_C^{2/n}=q^{-2/n}J_C^{2/n},
       \qquad \mu(C)=\mu(V).
 \tag{36.55}
\]
For a nonzero \(x\in C\), ideal integrality gives \(|N_{K/\mathbb Q}x|\ge N(C)\), and AM--GM gives \(q_0(x)\ge N(C)^{2/n}=g(C)\). Combined with the Minkowski upper bound \(\mu(V)\le nq^{-2/n}\), this proves
\[
                         J_C\le n^{n/2}.
 \tag{36.56}
\]
An index exceeding this bound certifies a miss and can be discarded. This is a binary-size budget, not permission to enumerate the cosets. A hypothetical strict nested chain retaining one fixed first has product of indices at most \(n^{n/2}\), hence length at most \((n/2)\log_2 n\). The chain bound does not give a randomized algorithm: useful capture is not recognized, probabilities can multiply, and retaining all branches can require exponentially many paths.

### 11.3. What capture does and does not guarantee

The paired construction gives a candidate \(C\) containing a fixed unknown first with paid probability greater than \(1/5\); on the nonzero-tag event its multiplier is nonzero. It gives no lower bound on the joint event that this capture occurs and \(C\ne V\). In particular, postselecting proper candidates does not preserve the unconditioned probability bound. Repetitions create a bank containing a captured candidate, possibly the unchanged ideal. Candidates from different trials cannot be intersected without a same-first retention argument.

The complete-basis regime of Section 9 makes this limitation exact. For \(r=1\), each normalized basis tag \(T_1(v_i)=Y_1(v_i)/q\) belongs to \(V\) and satisfies \((T_1-c)v_i\in R\). If the coefficient test passes, \(T_1\) is multiplication by a field element. Integer linearity on the complete basis then gives \(T_1V\subset V\) and \((T_1-c)V\subset R\). Thus \(T_1\in R\) and both candidates computed from this multiplier equal \(V\). If a paired line captures a protected first, its multiplier is this same \(T_1\). No unit-label assumption is needed for this conclusion because the argument uses the complete basis.

The failure probability of that coefficient test can be made at most a supplied \(\delta>0\) by replacing (36.41) with \(E_0\le\delta\tau_0/(4K_0)\). Hence, in that separately checked regime, the probability that the fixed first's actual tag pair is captured and gives a proper candidate is at most \(\delta\), apart from the declared implementation errors. This refers to the actual captured pair, not to accidental first retention with a different second coordinate. It does not exclude useful behavior at an intermediate height or for a different observable.

### An affine correction containing every unary shortest word

For an integral ideal \(I\subset R=\mathbb Z[\zeta_{2n}]\) with the coefficient metric, there is an input-derived family of corrections containing **every** first. The unknown integral map in the return is essential. In the unary cyclic presentation let \(F\) be multiplication by the compiling field element. From an ordinary basis \(b_1,\ldots,b_n\) of \(I\), form the integral matrix \(S\) with rows \(z\mapsto \operatorname{ct}(b_i z)\), where \(\operatorname{ct}\) takes the constant coefficient in the power basis. For a positive integer \(t\) set \(c(t)=-tS F^{-1}1\). For each \(0\ne w\in I\) the map \(T=tS m_{1/w}\), with \(m_a\) denoting multiplication by \(a\), satisfies \(TF^{-1}w+c(t)=0\). Testing its rows on the power-basis monomials shows that \(T\) is integral exactly when \(tI\subseteq wR\). Thus the least positive parameter for this factorization is the exponent of the finite group \(I/wR\).

At a first \(w\), Parseval and AM–GM give \(|N_{K/\mathbb Q}(w)|\le \mu^{n/2}\). Minkowski's cube bound gives \(\mu\le n\operatorname{covol}(I)^{2/n}\). Consequently
\[
 \exp(I/wR)\mid [I:wR]=|N_{K/\mathbb Q}(w)|/\operatorname{covol}(I)
             \le n^{n/2}.
\]
The family has a parameter bound of polynomial binary length. At a named \(t\), the remaining problem is to find a shortest factor with \(tI\subseteq wR\subseteq I\). The product \(T m_w=tS\) is already known and has full rank. For readout it suffices that the primitive integral direction of some \(b_i/w\) at a first has squared coefficient norm at most \(H\). Try the indices and nonzero integral vectors \(a\) through \(H\), at most \(n(2n+1)^{\lfloor H\rfloor}\) trials. Saturate each rational line \(\mathbb Q(b_i/a)\) in \(I\) and retain the least original grade. On the successful line a primitive generator is a first. Removing scalar content matters. By AM–GM the actual row satisfies \(q_0(t b_i/w)\ge t^2([I:b_iR]/[I:wR])^{2/n}\ge t^2/n\).

The parameter required by a numerical scan grows as \(\exp(\Omega(n\log\log n))\) for every first in almost every ideal class. More precisely, the following count works with any fixed \(0<c<1/8\) and \(Y=\exp(cn\log\log n)\). Outside a fraction \(\exp(-\Omega_c(n\log\log n))\) of classes as the dyadic degree grows, every integral representative and every coefficient-metric first have \(\operatorname{rad}([I:wR])>Y\), where \(\operatorname{rad}\) is the product of distinct rational prime divisors. A finite abelian group has the same prime divisors in its order and its exponent. Indeed \(J=wR I^{-1}\) is integral of norm at most \(X=n^{n/2}\), and all its prime factors lie over divisors of \(t=\operatorname{rad}([I:wR])\). For fixed \(t\le Y\) its \(s\) odd prime divisors satisfy \(s!\le t\), hence \(s=O_c(n\log\log n/\log n)\). Each has residue degree \(f\), and the distinct norms \(p^f\) are \(1\bmod 2n\). For \(2c<a<1/4\) put \(\sigma=1/2-a\log\log n/\log n\). The number of eligible ideals for this \(t\) is at most
\[
 X^\sigma(1-2^{-\sigma})^{-1}\prod_{p\mid t,\ p\text{ odd}}
                  (1-p^{-f\sigma})^{-n/f}.
\]
The \(i\)-th smallest odd norm is at least \(1+2ni\), so the logarithm of the odd product is \(O(n^{1-\sigma}s^{1-\sigma})=o(n)\). Sum over \(t\le Y\) and divide by the lower bound \(n^{n/4}\exp(-O(n))\) on the number of classes. This also proves the fraction estimate within the subgroup represented by \(V/\bar V\), using its class count. The estimate applies to a numerical scan. Some large valid parameters can be computed directly. If \(d\) generates \(I\cap\mathbb Z\) positively and \([I:dR]<(123/100)^n\), the inverse-ideal shell theorem applied to \(I/d=(dI^{-1})^{-1}\) makes \(d\) a shortest word. Smith form of \(I/dR\) gives its least parameter. [Relative class count](../IDEAL_CLASS_MINIMUM.md) · [Inverse-ideal shell theorem](../DENOMINATOR_SHELL_REFINEMENT.md)

## 12. Dependencies, scope and outcome

The canonical input in Section 6 has native rank \(r+1\). Chapter 31's real-field implementation may double this native rank, as explained in Chapter 35; fixed rank and the bound (36.9) are unchanged after enlarging the absolute constants. All sampled lattices and all source preimages are formed directly from the original written data. There is no iteration of output-height exponents.

The cyclic source is supplied by [the deterministic same-rank cyclic-cube reduction](../research-audits/dyadic-single-row/SAME_RANK_CYCLIC_CUBE.md), with reviewed SHA256 4f5ccf2a5666a23dc91a81eb742859828f41d7c49e625ebfc091b697b690c130. Its specified additive generator is enough: Sections 2, 4 and 5 explicitly prove that individual unit coordinates are unnecessary. The exact label and phase conventions were developed in [Coherent periodic carry transfers and orbit mixing](../research-audits/global-unconditional-audit-2026-12-06/COHERENT_PERIODIC_CARRY_TRANSFERS_AND_ORBIT_MIXING.md), published at commit bfa233704b8a460c5c98ec9daa4f9455164d8bb9.

The external finite-transform statement is [Cleve and Watrous, Fast parallel circuits for the quantum Fourier transform, conference Theorem 5](https://cs.uwaterloo.ca/~watrous/Papers/ParallelCircuitsQFT.pdf). It gives an approximate arbitrary-modulus QFT of size polynomial in the modulus bit length and the accuracy bits. The proof of the probability bounds here uses the ideal transforms, and Section 7 accounts for the finite implementation. Chapter 35 supplies the conventions for vector error, statistical distance, bounded clocks and exact uncomputation; it is not being used as a cold-state oracle.

This chapter expands the companion proofs [Fourier carry sampling and a proper native prefix](../research-audits/global-unconditional-audit-2026-12-06/FOURIER_CARRY_SAMPLING_AND_A_PROPER_NATIVE_PREFIX.md), [Cap linearization and original readout](../research-audits/global-unconditional-audit-2026-12-06/CAP_LINEARIZATION_AND_ORIGINAL_READOUT_OF_THE_FOURIER_CUTTER.md), [A classical short-prefix reader](../research-audits/global-unconditional-audit-2026-12-06/CLASSICAL_SHORT_PREFIX_READER_FOR_FOURIER_SECTIONS.md), and [Paired Fourier ideals and measured original descent](../research-audits/global-unconditional-audit-2026-12-06/PAIRED_FOURIER_IDEALS_AND_MEASURED_ORIGINAL_DESCENT.md). The reviewed source-draft hashes, in that order, are cb5b45ed82c02451dca888741dcb7871a523017caeb12f0574789e521ba67795, 19905bec76f10d825274bd92ec17b8c98db9ade7b41a5db3805028d479f9bc2f, 0df46fcaf6d32bd4b0152bed4b58fa5c8e9ae67151a1439a60a55ae97ae42fb7, and dff28d2c50d100129ed5059895f03517fdf161c455ebed52baca519857c72a08. These hashes identify the reviewed drafts before publication metadata changes. The generalization used in this chapter is proved in [Fourier carry sampling with jointly primitive coordinates](../research-audits/global-unconditional-audit-2026-12-06/FOURIER_CARRY_SAMPLING_WITH_JOINTLY_PRIMITIVE_COORDINATES.md), reviewed source-draft SHA256 d657c6cd0d0dc13d82aebf7d0b4a004a8a79059ea1c6d369adc7b6a10ca719fd. Its coordinate-grid argument replaces the stronger individual-unit hypothesis of the earlier forward note and removes the need for rough factoring. The subsequent requirement of a unit first label in one paired properness equivalence remains explicitly separate.

The proved forward operation obtains a nonzero tag of a fixed unknown first in a proper target prefix with constant probability and with all sampling and arithmetic costs paid. It does not select an original shortest label or establish a complete original-word reader. The stronger-height result explains one way in which the target equation becomes an identity on the original cap. Lower-height nonlinear readout, and useful exploitation of the induced metric or finite-index image, remain separate constructive questions.

All derivations use exact arithmetic, finite probability estimates and the cited proved algorithms. No mathematical program, numerical experiment, test or build was used to prepare this chapter.
