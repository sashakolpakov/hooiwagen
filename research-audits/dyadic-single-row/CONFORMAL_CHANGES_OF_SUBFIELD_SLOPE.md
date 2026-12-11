# Finding first vectors with integral Hermitian similarities

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta]\), where \(\zeta\) has order \(2n\) and \(n\) is dyadic. Write \(K=\mathbb Q(\zeta)\) and \(q(w)=\operatorname{av}_K(w^*w)\), with normalized field trace and conjugate transpose. Start from a native coefficient graph of dyadic modulus \(Q\), optionally adjoining \((2QR)^s\) orthogonally. Write \(L\subset R^k\) for the result, with \(k\) fixed. It contains \(2QR^k\). The original graph has a period axis of squared cost \(Q^2\), so every shortest vector of \(L\) has zero auxiliary coordinates. Fix a standard CM subfield \(E=\mathbb Q(\zeta^e)\), \(f=[E:\mathbb Q]=n/e\ge2\); in particular \(i\in E\). A field line in \(K^k\) is called \(E\)-rational when it has a spanning vector in \(E^k\).

### An input-generated search

Choose a positive integral budget \(T\). Enumerate the integral matrices \(C\in M_k(R)\) satisfying
\[
                  C^*C=cI,\qquad 0<\operatorname{av}_K(c)\le T.
\]
Each column has ordinary integral coefficient cost at most \(T\), hence one-norm at most \(T\). Signed coordinate lists, followed by exact matrix multiplication and deduplication, acquire the bank in \((2kn+1)^{O(kT)}\operatorname{poly}(\beta,T)\) bit operations. Here \(\beta\) includes the graph and parameter encodings. The scalar \(c\in R\cap K^+\) is totally positive. Binary quaternion matrices are among the trials. The available nonconstant multipliers matter even for graphs with one input and one output.

For a retained matrix let \(L'=CL\) and \(M=\max_\sigma\sigma c\). The physical energy of \(w'\in L'\) is \(\operatorname{av}_K(w'^*w'/c)\), and decoding uses \(C^*/c\). One may use the integral upper bound \(T^2\) for \(M\): at a place the sum of squared entry magnitudes of one column is bounded by the square of its total coefficient one-norm. A tighter certified rational upper bound may replace it everywhere below.

Expand transformed vectors in the relative power basis, \(w'=\sum_{j<e}\zeta^j w'_j\), \(w'_j\in O_E^k\). On any \(E\)-rational line \(Kv\), scale its direction to \(v\in O_E^k\setminus\{0\}\) and set \(\mathfrak a=(v_1,\ldots,v_k)O_E\). The scalar ideal \(I_v=\{z:zv\in L'\}\) obeys
\[
       (2Qc)\mathfrak a^{-1}R\subseteq I_v\subseteq\mathfrak a^{-1}R.
\]
Indeed \(CC^*=cI\) and \(L\supseteq2QR^k\). Write \(\pi=1-\zeta\), \(\pi_E=1-\zeta^e\). At the unique dyadic prime remove multiples of \(e\) from the relative ideal exponent using \(\pi^eR=\pi_E R\). This gives
\[
 I_v=\pi^s J R\,\mathfrak b,\quad 0\le s<e,\quad
 J=\pi_E^l\mathfrak a^{-1},\quad
 \mathfrak b\mid(c)_{\mathrm{odd}},
\]
with an integral odd ideal \(\mathfrak b\) and \(l\ge0\). All scalar packets of an element of \(I_v\) belong to \(J\). Moreover \(c(1+i)JR\subseteq I_v\), since \(c\) clears the odd factor and \(1+i\in\pi_E O_E\).

Put \(q_E(u)=\operatorname{av}_E((v^*v)u\bar u)\), and denote its minimum on \(J\setminus\{0\}\) by \(m\). Relative trace orthogonality gives the lower bound \(\sum_j q_E(z_j)/M\) on the physical cost of \(zv\). For an element \(u\) attaining \(m\), the feasible parameter \(c(1+i)u\) has physical cost \(2\operatorname{av}_K(c(v^*v)u\bar u)\le2Mm\). Therefore **every minimum on this line has at most \(2M^2\) occupied packets**. Neither the proof nor the search needs the unknown direction, \(J\), its shortest element, or a factorization of \(c\).

For each support of size at most \(s_0=\min(e,\lfloor2M^2\rfloor)\), intersect \(L'\) with that coordinate space by HNF. Solve ordinary nonzero SVP on the intersection in its true rational pullback metric and decode. A support solve may return a cheaper point outside the predicted line, which is useful for the original objective. Maintain the original period axis as an incumbent. Projecting away any auxiliary coordinates of a decoded vector gives a valid original candidate if that projection is nonzero. Thus if **any** acquired matrix sends a global shortest vector to **any** \(E\)-rational line, the least result across the bank is an original shortest vector. A missed line has no such guarantee. Besides bank acquisition the cost per matrix is
\[
      \operatorname{poly}(\beta,T)\sum_{j=1}^{s_0}\binom ej 2^{O(kfj)}.
\]
This charges exact Euclidean SVP after restriction and polynomial-bit field arithmetic and basis changes. For fixed \(k\), \(T^4=O(\log n)\) and \(f=O(\log n)\) give strict quasipolynomial bit cost.

There is also an input-computed **certificate of global coverage**. Project \(L'\) onto one packet to obtain \(P\subseteq O_E^k\) by HNF. The cyclic mark makes all the packet projections identical up to an \(E\)-root. Compute its ordinary coefficient minimum \(m_P\) in dimension \(kf\). Every original word through an incumbent \(B\), viewed in \(L'\), has at most \(\lfloor MB/m_P\rfloor\) occupied packets because its energy is at least \(\sum_j q_0(w'_j)/M\). Searching to this cutoff, capped at \(e\), certifies the actual minimum for every input. Its price may be much greater than the line-specific cutoff. A supplied large gate can be priced by these same measured bounds without enumerating its acquisition budget.

### Constant multipliers with unrestricted prime powers

Take a rational unitary \(U\) with \(C=dU\) integral, \(d\) a positive integer; here \(c=d^2\). If every odd prime ideal above \(d\) is extended from \(E\), then \(\mathfrak b\) is extended as well. The inherited metric is just a rational multiple of the coefficient metric. Absorb \(\mathfrak b\) into \(J\). The [single subfield intersection](SHARED_SUBFIELD_METRICS_FOR_SHORT_LINES.md) now prices the least word on every eligible line collectively by one ordinary SVP on \(L'\cap E^k\). Dyadic \(d\) always qualifies. For \(d=5^j\) at any precision the primes above five are extended from \(\mathbb Q(i)\): the order of five modulo \(2n\) is \(n/2\) for \(n\ge4\).

Given the odd prime support, enlarge \(E\) if needed. For each odd \(p\mid d\), include the standard dyadic subfield of degree \(\min(n,2^{v_2(p-1)-1})\) if \(p=1\bmod4\), or \(\min(n,2^{v_2(p+1)})\) if \(p=3\bmod4\). The decomposition group generated by \(p\) then contains the relative Galois group, by dyadic lifting of exponents applied to \(p\) or \(p^2\), respectively. Each such prime ideal upstairs is the extension of its contraction. The fields are nested and the largest added degree is at most \(\max_{p\mid d}(p+1)\). The one-call search over the enlarged field includes the original eligible lines and can find additional ones. This calculation allows binary-height powers of a prescribed prime. For a bank charged by numerical \(d\), enumerating constant-multiplier matrices through \(d\) costs \((2kn+1)^{O(kd^2)}\operatorname{poly}(\beta,d)\).

### What the bank can change

On \(H=1+2\zeta\), dyadic \(n\ge4\), \(Q\ge8\), the matrix \(\left(\begin{smallmatrix}1&\bar H\\-H&1\end{smallmatrix}\right)\) has \(c=1+H\bar H\), mean six and \(M<10\). It sends every true winner to the first axis. Indeed a word through six satisfies \(|y_j-x_j-2x_{j-1}|\le6<Q\) with the negacyclic seam, hence \(y=Hx\). A root input costs six. An input of coefficient grade two has adjacent correlation at least \(-1\), so costs at least eight; all inputs of grade at least three cost strictly more than six since every eigenvalue of \(1+H^*H\) exceeds two. The search includes this gate at \(T=6\). The [inert-prime obstruction](SUBFIELD_SLOPES_AT_ARBITRARY_INTEGER_MODULUS.md) excludes a rational unitary binary gate at every denominator for proper-subfield slopes on this same example.

There is an intrinsic price on other native graphs. Choose a typical canonical unitary unary ideal class \([I]\) for which **each** proper standard dyadic subfield requires norm at least \(n^{n/8}e^{-O(n)}\) for an integral ideal in \([I]\) modulo extended classes. The cited estimate for \([I]^{-1}\) applies to \([I]\) by inversion of the unitary class group. Small subfields lie in the standard index-two field. A polynomial-bit representative can be used. Clear presentation denominators by a rational integer if necessary; this preserves the ideal class and changes squared grade by a known factor. [Class count](ORTHOGONAL_LINE_LABEL_RANK.md) · [Polynomial-bit class representatives](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)

Apply the [scalar dyadic graph compiler](../../DYADIC_GRAPH_LIFT.md) to that coefficient ideal. Every graph winner belongs to one field line; the *entire saturated section* is isomorphic as an \(R\)-module to \(I\). On the specified graph line \(y=(H-QV)x\), with membership reading \(V\), the congruence says exactly \(Vx\in R\), which defines \(I\) among integral \(x\). Cheap vectors have precisely these coordinates by the compiler's no-wrap bound. Stabilization preserves this line and its saturation. As \(C\) maps \(L\) isomorphically onto \(CL\), its saturated section still has class \([I]\). If the image line is \(E\)-rational, the ideal formula above forces \([I]=[JR][\mathfrak b]\). Thus
\[
       (\operatorname{av}_K c)^n\ge N_K(c)\ge N\mathfrak b
                 \ge n^{n/8}e^{-O(n)} .
\]
This is a lower bound on the mean of every integral conformal gate placing any actual winner on a proper standard subfield line in these polynomial-bit graphs. It leaves selection through other geometric properties, including the independently measured packet projection test, open.
