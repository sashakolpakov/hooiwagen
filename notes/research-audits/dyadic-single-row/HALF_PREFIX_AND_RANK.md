# How many low slope bits suffice for exact dyadic SVP?

Let \(R=\mathbb Z[X]/(X^n+1)\) with \(n\) dyadic. Use ordinary squared coefficient length. Write \(Q=SM,\ S=2^s,\ M=2^t\), and assume \(H=1+SK\bmod QR\). These are coefficientwise low bits. A graph word satisfies \(y=Hx\bmod QR\).

* With **one input track and one output track**, all shortest vectors are computable deterministically in \((2n)^{O(1+4^{\max(t-s,0)})}\operatorname{poly}(\beta)\) bit operations for written input size \(\beta\). An additive \(O(\log\log(2n))\) deficit from half the modulus bits is affordable.
* For every fixed \(\delta>0\), the promise \(s/\log_2Q\ge1/2-\delta\) already includes polynomial-time encodings of **every** original rank-one integral invariant SVP instance. Even a fractional deficit \(O(n^{-b})\) suffices for any fixed positive integer \(b\).
* With **two input tracks and one output track**, the known zero-carry branch alone already includes unrestricted unary SVP, even when the known fraction tends to one. For sources of arbitrary fixed rank \(r\), \(r+2\) total tracks suffice.

## Pricing every scalar carry

Put \(z=(y-x)/S\). The exact fiber and energy are
\[
 Kx=z\bmod MR,\qquad q(x,y)=2\|x+Sz/2\|^2+(S^2/2)\|z\|^2 .
\]
The diagonal word \((M,M)\) gives \(\|z\|^2\le4(M/S)^2\) at the minimum. For \(h=\lfloor4(M/S)^2\rfloor\), enumerate sums of at most \(h\) signed units, deduplicate, and check squared energy. An integral \(z\) has \(\|z\|_1\le\|z\|^2\). This charges even infeasible words within \((2n+1)^{O(h+1)}\).

For any given \(z\), HNF solves the congruence or certifies it inconsistent. Its solutions are \(x_0+I\), with \(I=(MR:K)\). Total ramification gives \(I=(1-X)^aR,\ 0\le a\le tn\); its ordinary index is \(2^a\). The unary ideal decoder can price one best lift in polynomial time, including the nonzero restriction for \(z=0\). [Dyadic ideal decoder](../../manuscript/src/dyadic-decoding/ramified.tex)

For **all ties**, put \(j=\lfloor a/n\rfloor\), so \(2^{j+1}R\subseteq I\subseteq2^jR\). Since \(M\in I\), use the sharper diagonal cutoff \(B=2\min(M,2^{j+1})^2\le8\cdot4^j\). Round \(-Sz/2\) coefficientwise to a nearest point \(c\) of the larger grid \(x_0+2^jR\). If the fiber has a lift through \(B\), both it and \(c\) lie within \(2\cdot2^j\) of the center. Every such lift is \(c+2^j w\) with \(\|w\|^2\le16\). Enumerate this polynomial-sized list, check congruence, exclude the zero pair, and recompute each cost. This charges empty branches as well.

For \(S>2M\), every minimizer has zero carry. If \(S=2M\), a nonzero tie forces \(\|z\|^2=1,\ x=-Mz\), hence \(z=0\bmod M\), impossible for \(M\ge2\). At \(S=2,M=1\), \((1,-1)\) ties. At \(S=M=4,H=5\), every nonzero diagonal word costs at least 32, while \((3,-1)\) costs 10.

## Approaching half on arbitrary inputs

Use the same-rank coefficient reduction followed by the matrix graph compiler. In the latter write \(D=[R^r:L]\), take the source coefficient cutoff \(B\ge1\) from a basis incumbent, and use its fractional check matrix \(U\). The earlier precision-scaling argument permits rounding to a prescribed large dyadic residue. Here that residue is the identity, for which the carry decoder applies at rank one. [Graph compiler](../../DYADIC_GRAPH_LIFT.md) · [Earlier precision scaling](../../CYCLOTOMIC_SIMILITUDE.md)

Put \(C_0=rn\), take a dyadic \(16C_0(B+2)\le A<32C_0(B+2)\), and choose \(g\ge1\) with
\[
 2^g>D^{1/n}(1+A+C_0)(1+A)\sqrt{B+1/2}.
\]
The least such \(g\) has polynomial numerical size in the source length and is computable by integer-power comparisons. Choose \(s\) afterward. Round \(QU\) coefficientwise to the identity modulo \(S\); add \(aI\) to the rounded matrix, with \(a=SA,\ C=SC_0,\ Q=S^2 2^g\). Each coefficient error is at most \(S/2\), giving operator error at most \(C\). The compiler's separation test \(Q>D^{1/n}(1+a+C)\sqrt{(1+a^2)(B+1/2)}\) follows from the displayed inequality. Its grade error test \((2aC+C^2)(B+2)<(1+a^2)/4\) follows from the choice of \(A\). Thus every graph minimizer decodes. No minimizing vector is supplied.

Now \(t-s=g\), independently of \(s\), and \(1/2-s/\log_2 Q=g/[2(2s+g)]\). Taking \(s=n^b g\) costs polynomially many bits at fixed \(b\). On unary input the output has just the two tracks of the carry algorithm. Increasing \(s\) dilutes a fraction while leaving the cutoff bound \(4^g\) unchanged. No general \(O(\log\log n)\) bound for \(g\) follows.

## Why a second input track matters

Write \(m=r+1,\ u\in R^m,\ \mathbf1=(1,\ldots,1)^t\). First compile source SVP to a single row \(Fu=0\bmod MR\) in these \(m\) coordinates with the fixed physical metric
\[
 q_*(u)=\|u\|^2+\|\mathbf1^t u\|^2,\qquad B_*=I+\mathbf1\mathbf1^t .
\]
In the single-row construction replace the determinant-one target matrix \(A_1\) by \(D_*A_1\), where \(D_*=(m+1)^{1/(2m)}B_*^{-1/2}\). This fixed real matrix has determinant one and \(D_*^t B_*D_*=(m+1)^{1/m}I\). With that construction's fixed left factor \(C\), prepend unitriangular factors for \(C^{-1}D_* C\) to its decomposition of \(C^{-1}A_1\). The extra matrix is fixed and real algebraic at fixed \(r\); determinant-one elimination applies. Insert identity upper/lower factors as needed to retain alternation starting with an upper factor. Approximate each fixed real entry via its constant coefficient, and round the field factors as before, with the same immediate-diagonal minor requirements on every factor. The cleared product is over \(R\). The unchanged pivot and index argument gives \(F,M\). Decrease the ordinary relative-error allowance by \(m+1\), since its operator norm in the \(B_*\) metric is at most \(\sqrt{m+1}\) times as large. The same integer-grade separation and decoding therefore apply. The extra factors need polynomial precision. All modular calculations use the rounded matrices. [One-row construction](REDUCTION.md)

For decision, the squared physical cutoff before integer rounding gains the common factor \((m+1)^{1/m}\). Integer \(m\)-th-power comparisons compute its floor exactly.

Use the final canonical graph
\[
 e=\sum_{i=1}^m(1+SF_i)u_i\bmod SMR .
\]
If \(e-\sum_i u_i\ne0\), it is a nonzero multiple of \(S\). Cauchy–Schwarz gives energy at least \(S^2/(m+1)\). The word \(u=M e_1,\ e=M\) costs \(2M^2\). At \(S^2>2(m+1)M^2\) every minimum satisfies \(e=\sum_i u_i\) exactly. In precisely that branch, the remaining row is \(Fu=0\bmod MR\) with metric \(q_*\). Every word of that row lifts at its stated cost. Taking \(s=n^b(1+\log_2 M)+O_r(1)\) makes the fraction of known bits tend to one at polynomial written cost. The case \(m=2\) suffices for every unary source.

The scalar algorithm used a unary ideal which, up to rational scaling, lies between \(2R\) and \(R\). With two or more input coordinates the kernel of one congruence can retain the original optimization even when the correct carry is supplied. No arithmetic prime hypothesis enters either direction. The unrestricted scalar optimization outside the proved additive range remains open.

## Changing the marked coordinates

Fix \(d>0\) and \(E=\exp(dn)\). In every sufficiently large dyadic degree there are polynomial-bit scalar graphs on which **every marked scalar presentation**, even up to similarity, has \(\|z\|\ge c_d n^{3/4}\) for every shortest word. A comparison of bounded indices obeys a related bound below. Existence follows from class counting; no sampler is assumed.

Let \(K_n=\operatorname{Frac}(R)\), \(A(w)=n^{-1}\sum_\sigma|\sigma(w)|\). For all but an \(\exp(-Dn)\) fraction of ideal classes, every nonzero value of an integral \(R\)-linear map from an ideal in that class into \(R\) has \(A(w)>c_D n^{3/4}\). The exponent \(D\) can be chosen arbitrarily large by decreasing \(c_D>0\): the absolute number of exceptional classes is at most \(\exp(O(n))[C(1+c_D n^{1/4})]^n\), while the class group has size at least \(n^{n/4}\exp(-O(n))\). [Integral readings and class count](../../IDEAL_CLASS_MINIMUM.md)

The Euler product bounds the number of integral ideals of norm at most \(E\) by \(E^2\zeta_{K_n}(2)\le E^2\zeta(2)^n\). Choose \(D\) larger than that exponential rate. The union bound leaves classes \(c\) for which every \(c[\mathfrak a]\), \(N\mathfrak a\le E\), has the large-reading property. Also discard the \(\exp(O_d(n))\) classes \([\mathfrak b/\mathfrak a]\) with both norms at most \(E\). A proportion \(1-\exp(-\Omega_d(n))\) remains. By Minkowski's ideal bound and HNF there are polynomial-bit integral representatives.

Use the scalar graph compiler on such an integral coefficient ideal, with modulus large enough for the low-line conclusion. All shortest words lie on a common line \(V\); the saturation \(C=\Gamma\cap V\) is isomorphic to the ideal. [Low-line proof](../../DYADIC_GRAPH_LIFT.md) · [Frame indices](../../SCALAR_GRAPH_FRAME_INDEX.md)

Allow any \(K_n\)-linear identification \(T\) with the target rational space. Let \(U=T\Gamma\cap\Gamma'\) have indices at most \(E\) on both sides. The common subline \(J=TC\cap\Gamma'\) has indices at most \(E\) in \(TC\) and in \(\Gamma'\cap TV\), by injection into the ambient quotients. Thus \([J]=c[\mathfrak a]\) with \(N\mathfrak a\le E\). If the carry map vanished on \(J\), then \(TV\) would be the diagonal line, whose target saturation corresponds to the principal dyadic ideal \((QR:H-1)\). Thus \([J]=[\mathfrak b]\) with \(N\mathfrak b\le E\), giving the excluded identity \(c=[\mathfrak b/\mathfrak a]\). Otherwise the carry reading on \(J\) is integral and injective. Each nonzero common word on that line satisfies \(\|z\|\ge A(z)>c_d n^{3/4}\) by Parseval and Cauchy–Schwarz. If its target cost is at most \(\rho\) times the target minimum, the diagonal incumbent gives
\[
       t-s\ge\tfrac34\log_2 n-\tfrac12\log_2\rho-O_d(1).
\]
A marked similarity has both indices one and transports the full shell. For a neighbor, membership of the transported word and the stated target cost are required. The assertion concerns coordinates respecting the given scalar action.

Take the **largest** \(s\) with \(H=1\bmod2^sR\), capped at \(\log_2Q\). The case \(H=1\bmod Q\) contradicts the preceding bound at large \(n\) for a marked similarity. Otherwise \(K\notin2R\). The carry image \(KR+MR\) contains \(2R\), by total ramification and \(v_{1-X}(K)<n\). All \(2^n-1\) nonzero words \(2b,\ b\in\{0,1\}^n\), are feasible carries. Their lengths are at most \(2\sqrt n<c_d n^{3/4}\) for large \(n\). Therefore searching feasible carries by increasing carry norm costs exponentially many trials before **any** winning carry in every marked scalar presentation of these examples. A method using the joint lift costs to discard sets of carries is outside this count.

## One genus and modulus per degree for the unrestricted search

There is also an input-independent normalization for the \(r+1\)-track reduction at fixed \(r\). First apply marked height compression, which bounds the query length by \(O((rn)^8)\) and provides the lift back to the original basis. If its rank dropped, append enough orthogonal copies of \(R\) to restore rank \(r\), assigning each squared scale larger than the squared cost of an available nonzero incumbent in the retained lattice. The full shortest shell is still in the retained space. These copies cost polynomially many bits. [Marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md)

In the one-row construction pad the alternating factor word on the right with identity factors of the required triangularities to a common length \(h_r\) depending only on \(r\). They undergo the same rounding and error accounting as every other factor. The required numerical precision exponent \(k_{\min}\), including the bound on the full padded product, is now bounded by a fixed polynomial \(p_r(n)\): the source has polynomial written length, all factor heights have polynomial written length, and \(h_r\) is constant. Taking \(k\) equal to an integer polynomial majorant, enlarged by \(3+v_2(r+1)\), fixes \(Q_n=2^{(r+1)h_r k}\) in advance. There is also a uniform QP variant avoiding selection of the polynomial's exponent. Set \(k=\lceil2^{(\log_2(n+2))^2}\rceil+3+\lceil\log_2(r+1)\rceil\), computed instead with a rounded-up integer log in the exponent if desired. Test \(k\ge k_{\min}\) on input; exact fixed-dimensional SVP handles failures, which occur only at finitely many degrees for fixed \(r\). Writing the larger modulus costs QP in degree in this variant.

The bottom row of the leftmost cleared upper factor is \(2^k e_{r+1}^t\); the unit minor then gives every slope equal to one modulo \(2^kR\). By the local isometry proof, the resulting lattice for each \(n\) belongs to the marked genus of the **same** all-ones graph at \(Q_n\), whose minimum is two. The local transformations to any requested finite bit precision are computable within polynomial written cost. Thus even supplying those transformations and fixing the genus and modulus per degree leaves every instance of the original search in scope. A global identification with the model does not follow. [Single-genus proof](../../SCALAR_GRAPH_FRAME_INDEX.md)

## Verification

The scalar replay compares complete shortest shells against direct enumeration of original graph residues. On 90 graphs it checks 109,221 residue tuples. The modulus-two exception has four nonzero-carry ties among eight signed minima. The nonconstant quartic example \(S=M=4,\ H=1+4(1+X+X^3)\) has eight signed minima of squared length 14, all with nonzero carry. These finite checks exercise the scalar algorithm. The source compiler and the additional-track construction are proved above. [Replay](../../../code/research-audits/dyadic-single-row/check_half_prefix.py)
