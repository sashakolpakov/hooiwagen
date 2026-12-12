# A single prime cyclic quotient for the canonical first minimum

Alexander Kolpakov

Let \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge2\) dyadic, let \(r\ge1\) be fixed, and put \(D=rn\). Use the Euclidean norm of the ordinary power-basis coefficients in each track, denoted by \(\|\cdot\|\). Given a full integral submodule \(C\subset R^r\) and an integer upper bound \(B\ge\mu(C)=\min_{0\ne w\in C}\|w\|^2\), one can construct a single rational prime \(p\), an element \(\xi\in\mathbb F_p^\times\) of order \(2n\), and \(2r\) nonzero multipliers \(c_j\in\mathbb F_p^\times\) such that the first minimum of
\[
 V=\mathbb Z^{2D}+\mathbb Z\,u/p,\qquad
 u_{j,i}=c_j\xi^i\bmod p,\qquad 0\le i<n,
\]
decodes exactly to the first minimum of \(C\). Every shortest word decodes, and the known integer axes lie strictly above the winning grade. The canonical embedding convention multiplies coefficient squared energies by \(n\) on every track. The algorithm is deterministic in polynomial bit time given any prime and root in the explicit window below. A verified prime and root can be supplied in expected classical polynomial bit time. No factoring, freeness assumption on \(C\), or promise on its shortest word is needed.

For a written rational positive invariant \(G,J\), the existing coefficient reduction gives such a \(C\) at the original ring rank with an exact search and value decoder. Compose the two maps and take the squared norm of any nonzero written coefficient-basis vector for \(B\). The prime construction increases the ring rank from \(r\) to \(2r\). The older same-rank construction gives a general cyclic order. [Coefficient reduction](../../COEFFICIENT_REDUCTION.md) · [Same-rank cyclic quotient](SAME_RANK_CYCLIC_CUBE.md) · [Earlier prime kernel with its supplied-label decoder](ROUGH_PRINCIPAL_QUOTIENT.md)

## A large prime and a high-minimum kernel

The earlier split-prime syndrome theorem also preserves the conductor and uses \(2r\) tracks. Its lattice consists of integral vectors satisfying one congruence. Here the lattice contains the integral cube, and a single field element names the nearest representative of each nonzero coset. Taking ordinary duals interchanges these lattice forms, but exact shortest words require their own decoding argument. [Split-prime syndrome theorem](../../SINGLE_SPLIT_SYNDROME_REDUCTION.md)

For ordinary lattices, Martin's deterministic reduction to simultaneous approximation already gives an objective with a single integer multiplier and centered coordinates. The construction here enforces both a prime denominator and the \(2r\) progressions coming from the scalar action. [Martin, Algorithm 3 and Theorems 4.7–4.8](https://arxiv.org/pdf/2003.12173)

Set \(d=[R^r:C]\), \(H=16D\,2^D\), and choose, for example, the explicit integer
\[
 T=10^5(r+2)!\,8^{r+1}(n+1)^{r+1}(D+1)^2(H+1)(B+1)(d+1).
\]
Take \(p\equiv1\bmod 2n\) and define the integer scale \(t\) by
\[
 X=T^{\,2r(r+1)n},\qquad X\le p\le2X,\qquad t=T^{\,2r+1}.
 \tag{1}
\]
Select any primitive \(2n\)-th root \(\omega\bmod p\), put \(P=(p,\zeta-\omega)\), and let \(b\) be the largest odd positive integer with \(b^D<p\). On a coefficient vector \(w=(w_0,\ldots,w_{r-1})\in C\) use the single module reading
\[
 \chi(w)=\sum_{j=0}^{r-1} b^j w_j(\omega)\bmod p,\qquad K=\ker\chi .
\]
Because \(p>d\), \(C\) surjects onto \(R^r/pR^r\) on reduction, and \([C:K]=p\). A nonzero \(w\) with \(\|w\|\le(b-1)/2\) has nonzero folded polynomial \(Z=\sum b^j w_j(\zeta)\): in each power-basis coefficient this is ordinary balanced-radix encoding. Moreover
\[
 \|Z\|\le (b-1)(1+b+\cdots+b^{r-1})/2=(b^r-1)/2 .
\]
Normalized Parseval and AM–GM give \(|N Z|\le\|Z\|^n<p\). If \(\chi(w)=0\), then \(P\mid(Z)\), contradicting the nonzero integer norm. In particular \(\lambda_1(K)>p^{1/D}/8\), where \(\lambda_1\) is length, and every nonzero source word through \(B\) has a nonzero label. This holds for every eligible prime and root, including ones chosen after seeing \(C\).

All integers in (1) have polynomial bit length. For prime acquisition, uniformly sample integers \(1\bmod 2n\) in \([X,2X]\) and use deterministic primality testing. Siegel–Walfisz in the range \(2n\le\log X\) gives a success probability \(\gg1/\log X\) for sufficiently large \(X\); a finite initial range can be handled by direct search under a fixed enlargement of \(T\). Random powering of nonzero residues to \((p-1)/(2n)\) followed by the test \(\omega^n=-1\) takes two trials on average. Alternatively restrict to \(p=2\bmod3\) as well. Siegel–Walfisz applies to the resulting progression modulo \(6n\); then \(p=5\bmod12\), \(3\) is a quadratic nonresidue, and \(\omega=3^{(p-1)/(2n)}\) works deterministically. A uniform sampler can try \(\lceil\log_2(2X)\rceil^2\) candidates per stage, doubling \(T\) and recomputing (1) upon failure. At sufficiently large scales the chance of a restart is \(\exp(-\Omega(\log X))\), while the bit length grows additively in the stage count. This prices failed trials without needing a numerical threshold for the analytic estimate. The prime is large in numerical value. No scan through all integers up to \(X\) figures in the polynomial expected cost. [Prime sampling estimates and sources](RANDOM_MARKED_SUPERIDEAL.md#prime-supply-and-bit-cost)

The stated \(T\) is the starting scale for the sampler. All the algebraic inequalities hold at every larger scale. The dyadic interval prime count follows by subtracting the estimates at \(X\) and \(2X\). [Montgomery and Vaughan, Corollary 11.21](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf#page=25)

## Exactly \(2r\) short rows, including the approximants

Let \(F=\mathbb Q(\zeta)\) and let \(M=\operatorname{Hom}_R(K,R)\subset F^{1\times r}\) be the row module. Its ordinary coefficient lattice is the complex conjugate of the ordinary Euclidean dual \(K^\#\). Indeed a row is integral on the entire marked module precisely when every coefficient of each of its readings is integral; the constant-coefficient tests on all rotations give those coefficients. Thus \(\operatorname{covol}(M)=(pd)^{-1}\). Compute bases of \(K,M\) by integer normal forms and duality. Transference yields \(\lambda_D(M)\le D/\lambda_1(K)\). Ordinary Gram-LLL on \(M\) gives an ordinary basis of rows of length at most
\[
                       H p^{-1/D}.                                      \tag{2}
\]
Here even a \(2^D\) loss from LLL fits the displayed \(H\). For example each Gram–Schmidt length is at most \(2^{(D-1)/2}\lambda_D(M)\) by the LLL adjacent-length inequality and projecting \(D\) independent short vectors off the preceding span. Size reduction adds a factor at most \(\sqrt D\).

The inclusion \(C^\vee=\operatorname{Hom}_R(C,R)\subset M\) has index \(p\). Take a basis row \(v_1\) outside \(C^\vee\) and extend it by ordinary basis rows to \(r\) field-independent rows. Add \(v_1\) to each of the selected rows in \(C^\vee\). The resulting rows \(v_i\) still form a field basis, have lengths at most \(2H p^{-1/D}\), and are all nonintegral on \(C\). Put \(U=\sum Rv_i\); rotations of these rows are an ordinary basis of \(U\). Hence
\[
              N=[M:U]\le (2H)^D d                                    \tag{3}
\]
by Hadamard and the covolume of \(M\).

Construct \(r\) rows \(y_i\) such that \(U+\sum R y_i=M\). Here are factor-free details. If \(N=1\), take \(y_i=0\). Otherwise enumerate the at most \(D^r\) ordered \(r\)-tuples \(\tau\) of ordinary basis rows of \(M\). At every prime ideal some tuple generates \(M\) locally by local freeness and Nakayama's lemma. Compute
\[
 A_\tau=\operatorname{Ann}_R(M/(U+R\tau))
\]
by integer linear equations. Start with the unassigned ideal \(\mathfrak h=NR\). For each tuple, \(\mathfrak h+A_\tau^e\), \(e=\lceil\log_2(2\operatorname{Norm}(\mathfrak h))\rceil\), retains the full primary powers of \(\mathfrak h\) precisely where that tuple fails. Assign the tuple on the coprime complementary ideal quotient and continue on what remains. Ordinary ideal CRT patches the assigned tuples into \(y_1,\ldots,y_r\) inside \(M\). At primes outside \(NR\) the rows of \(U\) already generate. One may reduce each patched row modulo \(NM\) in the ordinary basis. The norm bounds on the ideals and (3) bound all CRT data in polynomially many bits. [Factor-free local basis patch](SAME_RANK_CYCLIC_CUBE.md#a-pencil-with-a-cyclic-vector-away-from-a-known-integer)

For each \(i\), center the coset \(y_i+U\) near \(e_i/t\) by ordinary coefficient rounding in the basis of rotations of the \(v_i\). The error in Euclidean row length is at most \(DHp^{-1/D}\). If the centered row belongs to \(C^\vee\), add \(v_1\) to it. Denote the final row by \(a_i\). Its distance from \(e_i/t\) is at most \((D+1)Hp^{-1/D}\), and the \(a_i\) together with the \(v_i\) still generate \(M\). This use of the same \(r\) rows for the exceptional-prime patch and the archimedean approximation gives \(2r\) rows in total.

Let \(A\in F^{2r\times r}\) have rows \(a_1,\ldots,a_r,v_1,\ldots,v_r\), and let \(\iota\) append \(r\) zero tracks. Each output coefficient row is a signed rotation of its corresponding field row, up to the fixed reversal in coefficient pairing. The ordinary Frobenius bound and (1) therefore give
\[
 \|tA-\iota\|_{\rm op}\le \sqrt{2D}(D+1)H\,t p^{-1/D}
       \le 1/[100(B+1)]=:\epsilon .                                    \tag{4}
\]
In particular \(A\) has field rank \(r\). All membership tests on rows, rational rounding and integer lattice operations above are deterministic in polynomial bit time at fixed \(r\).

## Saturation and the determinant bound

Form \(\mathcal V=AC+R^{2r}\). Duality of projective modules over the Dedekind ring \(R\) gives \(M^\vee=K\). Because the rows generate \(M\), this says exactly
\[
       Ay\in R^{2r}\quad\Longleftrightarrow\quad y\in K
             \qquad (y\in F^r).
\]
Hence \(\mathcal V/R^{2r}\cong C/K\), and \(\mathcal V\cap A F^r=AC\): an integral translate \(Ax+z\in AF^r\) has \(z=Ay\) with \(y\in K\). To bound every vector off this field subspace, let \(\mathfrak d_K=\bigwedge^r K\) in the standard determinant coordinate. Its norm is \(pd\), and \(\bigwedge^r M=\mathfrak d_K^{-1}\). For \(v=Ax+z\in\mathcal V\), each \((r+1)\)-row minor of \([A\mid v]\) equals the corresponding minor of \([A\mid z]\). Expansion on the integral last column places it in \(\mathfrak d_K^{-1}\). A nonzero such minor \(h\) has
\[
               \|h\|\ge |N_{F/\mathbb Q}h|^{1/n}\ge(pd)^{-1/n}.          \tag{5}
\]
This argument uses the determinant *ideal* also when the original \(C\) is nonfree.

For \(v\) of length at most \(2\sqrt B/t\), every field entry of \(A\) has coefficient norm at most \(2/t\) by (4). The coefficient product inequality \(\|fg\|\le\sqrt n\,\|f\|\|g\|\) bounds each minor by
\[
         (r+1)!\,n^{r/2}2^{r+1}\sqrt B/t^{r+1} < (pd)^{-1/n}.           \tag{6}
\]
Indeed \(t^{r+1}/p^{1/n}\ge 2^{-1/n}T^{r+1}\) by (1), and the chosen \(T\) exceeds the remaining factors. All the minors vanish. Since \(A\) has rank \(r\), \(v\in AF^r\), whence \(v=Ax\) for an actual \(x\in C\). This conclusion includes every rejected direction and every tie under the displayed cap.

## Labels, axes and exact decoding

Compute \(x_0\in C\) with \(\chi(x_0)=1\) by extended gcd in an ordinary basis. Then \(u=pAx_0\) is integral and the ordinary coefficient lattice of \(\mathcal V\) is the asserted \(V\). In fact each coordinate of \(u\) is nonzero modulo \(p\). For each row \(v_i\) or \(a_i\), call it \(a\), its value on \(x_0\) is nonintegral, since \(C=K+\mathbb Z x_0\) additively. Its reduction \(p\,a(x_0)\bmod pR\) is nonzero and is supported just at \(P\): \(PC\subset K\) implies \(P\,a(x_0)\subset R\). The idempotent of this site in \(R/pR\) is
\[
       n^{-1}\sum_{i=0}^{n-1}\omega^{-i}\zeta^i .
\]
Every track is a nonzero multiple of this idempotent, giving the announced progressions with \(\xi=\omega^{-1}\). This proves the unit condition on each of the \(2rn\) actual steps.

A shortest source \(x\) gives \(Ax\) of length at most \((1+\epsilon)\sqrt B/t<1/2\). Its nonzero label gives its centered representative exactly. Conversely every shortest \(v\in V\) lies below this cap, hence (6) gives \(v=Ax\) with \(0\ne x\in C\). Solve the field-linear system and check source membership. By (4),
\[
  (1-\epsilon)^2\|x\|^2\le t^2\|Ax\|^2\le(1+\epsilon)^2\|x\|^2.
\]
The integer source grades through \(B\) are separated at this precision. Comparing with an actual source minimum gives \(\|x\|^2=\mu(C)\), and rounding \(t^2\mu(V)\) returns \(\mu(C)\). If the returned object is a frequency \(k\), take its centered vector \(([ku_{j,i}]_p/p)_{j,i}\) before applying this decoder. For a general invariant metric use the coefficient reduction's final back-map. Neither unknown minima nor a guess of a winning residue enter construction of \(A\).

There is also an unshifted Cayley endpoint corollary on these outputs. For the \(2D\) coordinates put \(\lambda(k)=(2D)^{-1}\sum\cos(2\pi k u_{j,i}/p)\), \(S(k)=\sum([ku_{j,i}]_p/p)^2\), and \(E(k)=2D(1-\lambda(k))/(2\pi^2)\). Then \(4S/\pi^2\le E\le S\) and \(S-E\le(\pi^2/3)S^2\). At a maximizing nonzero frequency, comparison with a true shortest source gives \(S\le3B/t^2\), within (6); moreover \(t^2(S-E)<1/100\). The preceding integer gap therefore still yields the exact source grade or word. Additive eigenvalue accuracy \(1/(32Dt^2)\) suffices for the value. All nonzero frequencies of this graph are units. [Cosine bounds and arithmetic precision](CYCLIC_CAYLEY_SPECTRAL_GAP.md#transferring-the-integer-energy-gap)

**Converse.** For *any* written prime \(p\), common-ratio progressions with \(\xi^n=-1\), and at least one nonzero multiplier, HNF builds the full marked lattice \(\mathbb Z^{hn}+\mathbb Z u/p\) for \(h\) tracks in deterministic polynomial bit time. The negacyclic shift preserves it, and its squared minimum is exactly
\[
             \min\left(1,\ \min_{k\ne0\bmod p}\sum_i([ku_i]_p/p)^2\right).
\]
Multiplication by \(p\) gives an integral coefficient input, with the corresponding squared scale \(p^2\). Thus exact first-minimum search on these prime-quotient lattices is a subclass of the original marked problem, and the forward compiler reduces every fixed source rank \(r\) to this subclass at rank \(2r\). For raw nonzero-frequency minimization the converse via a shortest vector applies when the inner minimum is strictly below one, as certified on the compiled instances. At equality a shortest-vector oracle can return an integer axis; above one all shortest vectors are axes. The ordinary second Cayley eigenvalue is used in the forward direction on the explicitly scaled outputs. This argument gives neither a general converse for exact cosine ordering on arbitrary supplied steps nor a method for selecting a winning frequency in quasipolynomial time.

At source rank one the two output tracks have a particularly simple objective. Normalize the first step to one and put \(h=c_2/c_1\). If \(f(a)\) is the sum of the squared centered distances on one track, the target is \(\min_{a\ne0}(f(a)+f(ha))\). The same label must price both terms. Exact enumeration by increasing \(f\) has an explicit stopping rule, but even on every compiled unary slope it can require more than quasipolynomially many labels. [Two-track selection and cost](PRIME_TWO_TRACK_SELECTION.md)

## An exact four-track check

Take \(R=\mathbb Z[i]\), \(h=16\), \(p=h^4+1=65537\), and define
\[
 U=\begin{pmatrix}1&1\\1&-1\end{pmatrix},\quad
 H_0=\begin{pmatrix}h&-i\\1&h\end{pmatrix},\quad
 C=UR^2,\quad K=UH_0R^2,\quad
 P_0=\begin{bmatrix}U\\I_2\end{bmatrix},\quad A=P_0(UH_0)^{-1}.
\]
This hand-chosen kernel and set of rows exercise the saturation, determinant and decoding arguments at a prime small enough for exhaustive verification. The kernel has index \(p\) in \(C\). The lower two rows generate its entire dual. For \(x=Ue_1\) the four output tracks are
\[
 Ax=(h-1,h+1,h,-1)^T/(h^2+i).
\]
Their coordinate progression has ratio \(256\bmod p\). Since \(P_0^*P_0=3I_2\), the determinant \(\det(A^*A)=9/(4p)\). Every nonzero three-row minor of \([A\mid v]\) for \(v\in AC+R^4\) has squared absolute value at least \(1/(4p)\). The squared exterior norm is at most \(\det(A^*A)\|v\|^2\), so any word off the plane has squared norm at least \(1/9\).

The source squared minimum is \(2\) because \(U^*U=2I_2\). Its eight words have output squared norm \(771/65537\). Any other nonzero on-plane word has the form \(P_0H_0^{-1}w\) with \(\|w\|^2\ge2\), hence costs at least \(6/(h+1)^2>771/65537\). These two bounds certify the eight decoded winners independently of enumeration.

The verifier evaluated all 65,536 nonzero labels in integer arithmetic. It found 16,256 centered representatives on the plane and checked the integrality of every lift there. The least squared cost among centered off-plane representatives was \(22017/65537\). The labels \( \pm1,\pm16,\pm256,\pm4096 \) gave exactly the eight source winners. The run checks this explicit rank-two coefficient example. The general basis construction and its asymptotic time bound are justified by the proof above. [Reproducible verifier](../../../code/research-audits/dyadic-single-row/check_prime_canonical_lift.py)
