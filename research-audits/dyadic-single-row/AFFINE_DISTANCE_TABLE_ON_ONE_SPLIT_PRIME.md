# An entire rational distance table on one split prime

Alexander Kolpakov

Let \(R=\mathbf Z[\zeta_{2n}]\) with \(n\ge2\) dyadic. Let \(L\) have fixed \(R\)-rank \(r\), ordinary rank \(N=nr\), a positive rational invariant Gram \(G\) and a written ordinary integral basis \(v_1,\ldots,v_N\). Write \(q\) for its squared norm. Given any positive integer \(d\) in binary, consider the \(d^N\) target classes

\[
           t(k)=d^{-1}\sum_i k_i v_i,\qquad 0\le k_i<d .
\]

A classical zero-error algorithm takes expected polynomial bit time to construct a single split prime \(p\), one \(a\in\mathbf F_p\) of order \(2n\), and one surjection \(\ell:R^r\to\mathbf F_p\), \(\ell(z)=\sum_j c_j z_j(a)\), with all \(c_j\ne0\). It also gives \(N\) steps \(b_i\in\mathbf F_p\). They form a proper generalized arithmetic progression \(b(k)=\sum_i k_i b_i\), so each target has a distinct label. For any \(k\), the least ordinary squared coefficient norm on \(\ell(z)=b(k)\) determines the exact distance squared from \(t(k)\) to \(L\). A closest output word gives a closest original lattice point. Explicit integer cutoffs recover all ties and all through-cap witnesses. The prime, steps and decoding maps have polynomial bit length in the input and \(\log(2d)\). They allow each of the \(d^N\) table entries to be queried individually.

The homogeneous same-rank construction supplies the tall map and its metric estimate on the entire real space. The simultaneous rounding below fixes just one map and one syndrome for every target. A separate result fixes the affine right hand side itself for ramified index-two instances. [Same-rank Euclidean split-prime construction](SAME_RANK_EUCLIDEAN_SPLIT_PRIME_REDUCTION.md) · [Ramified fixed-syndrome result](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)

## A proper progression of target labels

Choose \(h\in\mathbf Z_{\ge1}\) with \(hG\) integral in the written basis, and put

\[
 \Delta=\frac1{hd^2},\qquad
 B=\left\lceil 1+N^2\max_{ij}|G_{ij}|\right\rceil,\qquad
 T=\frac{Nd\sqrt N}{2}.
\]

The squared grades of every \(y-t(k)\), \(y\in L\), lie in \(\Delta\mathbf Z\). The lattice point \(y=0\) bounds every closest grade by \(B-1\). A larger integer \(B\) can be specified if all witnesses through a larger cap are wanted. All these quantities have polynomial bit length.

The same-rank construction, composed with its initial coordinate chart, returns an invertible real-linear map \(A\) induced by a field-linear map on the source, a positive scale \(Y\), and \(\ell\), such that \(AL=\ker\ell\subseteq R^r\) and

\[
    (1-\varepsilon)Y^2q(v)\le \|Av\|_2^2\le(1+\varepsilon)Y^2q(v)
                   \quad(v\in L\otimes\mathbf R).
\]

Use \(\varepsilon\le\Delta/[128(B+1)]\) and enlarge the lower prime cutoff to ensure \(T/Y\le\Delta/(128\sqrt{B+1})\) and \(p>d\). The construction permits this lower bound on \(Y\) at polynomial bit cost. In rank one it uses multiplication on the source ideal by the returned scalar. A positive rational \(S\) with \(|S/Y^2-1|\le\varepsilon\) is available to the same bit precision.

Round each of the \(N\) vectors \(A v_i/d\) to a nearest coefficient vector \(u_i\in R^r\), breaking ties in a fixed way. Set

\[
   u(k)=\sum_i k_i u_i,\qquad b_i=-\ell(u_i),\qquad
   z=Ay-u(k).
\]

Then \(\|u(k)-At(k)\|_2\le T\) simultaneously for every \(k\). The assignment \(y\mapsto z\) is a bijection from \(L\) onto \(\ell^{-1}(b(k))\), with inverse \(A^{-1}(z+u(k))\). Exact rounding on rational coefficient data and arithmetic on binary \(k_i\) take polynomial bit time.

If \(b(k)=b(k')\), take \(y\in L\) with \(Ay=u(k)-u(k')\). Then \(v=t(k)-t(k')-y\) has \(\|Av\|_2\le2T\). Distinct \(k,k'\) in the stated ranges would give a nonzero \(v\in d^{-1}L\) of squared norm at least \(\Delta\). But \(2T/Y<\sqrt{(1-\varepsilon)\Delta}\). Hence \(k=k'\). This proves properness without enumerating the progression; the algorithm constructs only its steps.

## Exact distances, ties and closed cutoffs

Write \(E=q(y-t(k))\), \(E'=\|z\|_2^2/Y^2\), and \(\tau=T/Y\). Expanding the squared norm, or using the triangle inequality, gives both

\[
 |E'-E|\le\varepsilon E+2\sqrt{(1+\varepsilon)E}\,\tau+\tau^2,
 \qquad
 E'\ge\bigl(\sqrt{(1-\varepsilon)E}-\tau\bigr)_+^2 .
\]

The absolute error is \(<\Delta/16\) for \(E\le B+\Delta\). For \(C\in\Delta\mathbf Z\), \(0\le C\le B\), every \(E\ge C+\Delta\), including arbitrarily large \(E\), has \(E'> C+15\Delta/16\). Indeed the lower envelope is increasing there; at \(C+\Delta\) its square is at least \(C+\Delta-\varepsilon(C+\Delta)-2\tau\sqrt{C+\Delta}\), and \(\sqrt{(1-\varepsilon)\Delta}>\tau\).

Replacing \(Y^2\) by the written rational \(S\) yields

\[
 \begin{array}{ll}
 E\le C        &\Longrightarrow\quad \|z\|_2^2/S<C+\Delta/8,\\
 E\ge C+\Delta &\Longrightarrow\quad \|z\|_2^2/S>C+7\Delta/8.
 \end{array}
\]

Here the extra multiplicative error times \(B+1\) is at most \(\Delta/128\). Since output grades are integers, the exact target cutoff is

\[
                         m(C)=\left\lfloor S(C+\Delta/2)\right\rfloor .    \tag{1}
\]

For any closed rational source cutoff \(0\le c\le B\), use \(C=\Delta\lfloor c/\Delta\rfloor\). The bijection carries all and only the points of grade at most \(c\) to output words through (1). Negative cutoffs are empty. A distance-decision cutoff \(c>B\) can always be clamped to \(B\) because of the common incumbent. Listing *every* witness beyond the specified cap requires increasing \(B\) before preprocessing.

Let \(E_k\) be the source minimum for target \(k\). Higher grades are separated from it by the two displayed inequalities. An exact minimizing output always decodes to a source closest point, and its original grade is evaluated in \(G\). Given just the numerical output minimum \(M_k\), recover \(E_k\) by rounding \(M_k/S\) to the nearest multiple of \(\Delta\): a source point of grade \(E_k\le B-1\) has normalized grade within \(\Delta/8\) of \(E_k\), by the two-sided error estimate and \(|S/Y^2-1|\le\varepsilon\). Every tied closest point is recovered by listing the output words through \(m(E_k)\), even if rounding separates their output costs. For a general representative \(t(k)+y_0\) of the same source target class, translate each recovered point by \(y_0\).

For an exact small check take \(R=L=\mathbf Z[i]\), \(x=50000+i\), \(p=2500000001\), \(a=-50000\bmod p\), \(d=4\) and \(B=5\). Here \(S=p\) and \(u(k)=12500(k_1+i k_2)\). Direct modular enumeration of the output words and independent enumeration of the source points agreed for all 16 labels and all 81 cutoffs \(0,1/16,\ldots,5\), covering 249 words at the largest cutoff. The four source points closest to \((1+i)/2\) give four distinct output grades, \(1249950001,1250000000,1250000002,1250050001\). Formula (1) at \(C=1/2\) recovers all four.

## Hardness on principal prime ideals with a supplied generator

In rank one \(\ell(z)=z(a)\). Consider the closed, arbitrary-right-hand-side problem

\[
   \exists z\in R:\quad z(a)=b\bmod p,\qquad q_0(z)\le m,
\]

where \(p\equiv1\bmod 2n\) is prime, \(a\) has order \(2n\), \(q_0\) is the ordinary coefficient norm squared, and a generator \(\gamma\) of \(P=(p,\zeta_{2n}-a)=\gamma R\) is supplied. This problem is NP-hard under a zero-error expected polynomial-time many-one reduction. Its YES certificates have polynomial bit length: check the single modular evaluation and the bound on the sum of the integer coefficient squares. The prime, order and supplied principal ideal equality are also polynomial-bit verifiable on the promised inputs.

Start with the Liu–Feng–Pan reduction from Exact Cover by 3-Sets. It gives a dyadic ring, a nonzero explicit \(g\in R\), an integral target \(T_0\in R\), and an integral squared cutoff. The distance to \(J=gR\) equals that cutoff in a YES instance and exceeds it by at least four in a NO instance. Take the multiplication basis \(v_i=g\zeta_{2n}^{i-1}\) and \(d=|N_{K/\mathbf Q}g|\). The field norm identity gives \(dR\subseteq gR\). Hence every integral target admits the target-independent grid denominator \(d\), with \(\log d\le n\log\max(1,\|g\|_1)\). Rational basis conversion and Euclidean division modulo \(d\) compute \(T_0=t(k)+y_0\), \(y_0\in J\), in polynomial bit time. The narrow prime sampler with source weight one sends \(J\) to \(P=xJ\) and supplies the **actual** generator \(\gamma=xg\in R\). Compute \(b(k)\) and (1). All random outputs satisfy the witness equivalence, and the only randomized work is expected polynomial-time prime construction. [Liu, Feng and Pan, Theorem 1.1 and the power-of-two principal-ideal construction](https://arxiv.org/html/2608.23828v2#S3.SS2) · [Prime sampler with the canonical coefficient objective](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

On this hard family the generator can also be supplied as a known homogeneous shortest vector. In the source construction \(g=2h_0(\zeta^2)+2P_0\zeta\), where \(P_0>9\|h_0\|_1\) by the formula preceding its equation (5), for instances with at least one Boolean variable. Thus \(\max_\sigma|\sigma g|/\min_\sigma|\sigma g|<5/4\). In choosing the scalar \(x\) one can impose \(\max_\sigma|\sigma x|/\min_\sigma|\sigma x|\le\sqrt{1+1/8}\), so the corresponding ratio for \(\gamma\) is strictly below \(\sqrt2\). Every nonzero multiplier in \(R\) other than a signed root has coefficient squared norm at least two. By the embedding bounds its product with \(\gamma\) is longer than \(\gamma\), while the \(2n\) signed rotations of \(\gamma\) have equal cost. This proves that these rotations give precisely the homogeneous shortest shell of the prime. [Source formula and multiplier bound](https://arxiv.org/html/2608.23828v2#S3.SS2) · [Earlier condition estimate](../../PRESCRIBED_RESPONSE.md#where-the-hard-labels-occur)

## Fixed prime before the mask is given

Liu–Feng–Pan's Theorem 4.1 fixes one \(g_m\) for each universe size \(m\) and represents all collections by masks of length \(\binom m3\). Its ring degree is \(\Theta(m^7)\); only the integral source target and cutoff depend on the mask. Take \(d_m=|Ng_m|\) and the common \(B\) above, and compile once. Every successful compilation gives **one** prime, generator, progression and rational scale valid simultaneously for every mask. All their written sizes are polynomial in \(m\); the entries of the progression need not be materialized. Given a mask, compute its integral target and cutoff, reduce the target coordinates modulo \(d_m\), and compute the syndrome and integer cutoff. This online procedure is deterministic polynomial time. [Liu–Feng–Pan, Theorem 4.1 and Corollary 4.2](https://arxiv.org/html/2608.23828v2#S4)

The new family can be generated by zero-error expected polynomial-time preprocessing; alternatively fix any one successful output per \(m\) as nonuniform advice. A polynomial-time exact decision scheme with polynomial-size preprocessing advice for these fixed affine prime problems would put \(\mathsf{NP}\subseteq\mathsf{P}/\mathrm{poly}\). Indeed append the chosen compilation and prime-dependent preprocessing string to the advice for mask length \(\binom m3\), which determines \(m\), and run the online reduction. This argument requires no deterministic polynomial-time rule selecting the particular fixed primes.

### One cutoff and an additive Boolean query

One can fix the norm cutoff too and make the query depend additively on the individual mask bits. Put \(K_m=\binom m3\) and let \(U_m\) be the incidence matrix of all triples. Use the masked Boolean system of Liu–Feng–Pan's Theorem 3.5 with

\[
       D_m=\begin{pmatrix}U_m&0\\0&\mathbf1^{\mathsf T}\end{pmatrix},
       \qquad b_{\rm src}=(\mathbf1_m,0),\qquad
       {\rm mask}=(\mu,\mathbf1-\mu)\in\{0,1\}^{2K_m}.
\]

Here the last row sums all \(K_m\) dummy variables. Their values are nonnegative bits, so its zero target forces every dummy to zero. The first \(K_m\) variables are exactly the original triple choices allowed by \(\mu\). The mask weight is \(K_m\) for every collection. The source theorem permits binary targets with zero entries. In its construction keep \(D_m,b_{\rm src}\) fixed and, if necessary, increase its integer \(P_0\) by one to make it odd. The identity for Boolean multipliers holds for every \(P_0\); the exclusion of other multipliers uses only lower bounds on \(P_0\). This change preserves the polynomial heights and the proved gap. Equations (5)–(10) of the source now give one generator \(g\), one cutoff \(C_m=P_0^2K_m+\nu\) and a varying integral target

\[
 \begin{split}
 T_\mu&=T_*+\sum_{i=1}^{K_m}\mu_i V_i,\\
 T_*&=t_0(\zeta^2)+P_0\sum_{i=1}^{K_m}\zeta^{\,2\alpha_{K_m+i}+1},\\
 V_i&=P_0\bigl(\zeta^{\,2\alpha_i+1}-\zeta^{\,2\alpha_{K_m+i}+1}\bigr).
 \end{split}
\]

Here \(t_0,\nu\) and the increasing exponents \(\alpha_j\) are the fixed ones from that construction, with \(\zeta=\zeta_{2n}\). All \(2K_m\) displayed odd positions are distinct and less than the ring degree, as in the odd block of its Lemma 3.4. The cutoff is attained exactly in YES instances and missed by at least four in NO instances. [Masked systems, equations (5)–(10), Lemma 3.4 and Theorem 3.5](https://arxiv.org/html/2608.23828v2#S3.SS2)

In this specialization round each of \(xT_*,xV_1,\ldots,xV_{K_m}\) once to coefficient vectors \(u_*,u_1,\ldots,u_{K_m}\). Put \(u(\mu)=u_*+\sum_i\mu_i u_i\). The additive rounding bound is \(T'=(K_m+1)\sqrt n/2\). Use the previous sandwich proof with \(T'\) in place of \(T\), spacing \(\Delta=1\) since all differences lie in \(R\), and the common integer cap

\[
 B'=1+C_m+\bigl(\|T_*\|_1+\sum_i\|V_i\|_1\bigr)^2.
\]

All required lower bounds on \(\log Y\) have polynomial size in \(m\). Formula (1) gives a single fixed integer cutoff \(\lfloor S(C_m+1/2)\rfloor\) for every collection. The sole query word is the field residue

\[
                    b(\mu)=-u_*(a)-\sum_i\mu_i u_i(a)\pmod p .
\]

These \(2^{K_m}\) labels are distinct in the actual compiled field. If \(\mu\ne\mu'\), then \(T_\mu-T_{\mu'}\notin2R\): at a differing pair of positions its two coefficients are \(\pm P_0\). Since \(gR\subseteq2R\), the distance from \(T_\mu-T_{\mu'}\) to \(J=gR\) is at least one in ordinary length. Equality of the compiled labels would give \(y\in J\) with \(xy=u(\mu)-u(\mu')\), so the image of the nonzero integral difference \(T_\mu-T_{\mu'}-y\) would have length at most \(2T'<Y\sqrt{1-\varepsilon}\), contradicting the sandwich. Hence on a fixed principal split prime with a supplied homogeneous shortest generator, a single fixed norm ball cuts this Boolean progression precisely at the YES masks. The fixed-family advice conclusion applies with only this residue varying.

## The unary fixed pole in this construction

The arbitrary-\(b\) problem above differs from prescribing \(b=(1-a)^{-1}\). There is an exact restriction on when this rounded assignment can hit that pole. Write \(\pi=1-\zeta_{2n}\) and take \(r=1\). If \(b(k)=(1-a)^{-1}\), then \(\pi u(k)+1\in P\) and \(dAt(k)\in P\). Consequently

\[
                    d\bigl(\pi(u(k)-At(k))+1\bigr)\in P .
\]

Its length is \(\le d(2T+1)\), whereas the homogeneous minimum length of \(P\) is at least \(Y\sqrt{(1-\varepsilon)/h}>d(2T+1)\) under the chosen parameters. The displayed element must vanish, so \(\pi At(k)=\pi u(k)+1\in P=AL\) and \(\pi t(k)\in L\). Also \(t(k)\notin L\), since otherwise \(At(k)\in R\) would imply \(\pi^{-1}=At(k)-u(k)\in R\). Thus the only possible target class for that pole is the unique nonzero class of \(\pi^{-1}L/L\). Here one query with an instance-dependent \(b\) decides the arbitrary-target hard instance. The fixed-pole reduction uses \(nr\) fixed-form queries to select a homogeneous shortest word in rank \(r\). The complexity of the unary fixed pole and of homogeneous exact SVP remains open. [Fixed-pole reduction and its winning-call promise](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md#covering-every-possible-first-word)
