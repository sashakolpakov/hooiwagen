# Acquiring arbitrary sparse orbit windows with an exact decoder

An input-built quasipolynomial family of homogeneous half-degree receivers can prescribe a scaled delta pattern on any polylogarithmic subset of positions of an unknown shortest word. Every receiver retains a classical exact inverse for every original word through the acquired cap. The scale can be a nonunit integer.

The subsequent [deterministic catalogue](DETERMINISTIC_SPARSE_WINDOW_CATALOGUE.md)
replaces Gaussian hitting by bounded-minor enumeration and covers every
nonzero capped word. This Gaussian construction remains available for
its smaller geometric bounds; its shortest-word scale is the intrinsic
saturation index. The deterministic catalogue has separate coefficient
and alphabet bounds, with the same exact decoding principle.

The earlier [orbit-orthogonality and half-degree reading construction](../dyadic-single-row/ORBIT_ORTHOGONALITY_AND_HALF_DEGREE_READINGS.md) already supplies short reading lanes, balanced packing, exact inversion, and Gaussian acquisition of a growing **consecutive primitive** window. The new step replaces primitivity by a bounded saturation index, permitting arbitrary sparse positions and repairing the decoder by exact integer division. The [small-span index audit](SMALL_SPAN_INDEX_AND_FIBER_AUDIT.md) contains related saturation/image duality. The [normalized orbit-trace image note](NORMALIZED_ORBIT_TRACE_IMAGE_MODULES.md) already distinguishes consecutive from arbitrary sparse indices and exploits selected strides.

This is unconditional acquisition using the published approximate-minima interface. It does not select a minimum-bearing complete label or join different receivers on the same unknown word. Two independent mathematical reviews were completed before writing. Root and the Socratic peer then completed full saved-text reviews and passed the argument, with the kernel-shift domain in (9) stated explicitly. No experiment, executable import, mathematical replay, or frozen-file change accompanies the note.

## Input and short reading lanes

Let \(L\) have dimension \(D=rn\), positive integral pairing, and an isometric scalar mark \(J\) with minimal polynomial \(X^n+1\), where \(n\ge4\) is dyadic. Set
\[
 m=n/2,\quad T=J^2,\quad E=\mathbb Q[T],\quad
 \mu=\lambda_1(L)^2,\quad c_D=64D.
\]
Geometrically \(J\) also preserves the Euclidean dual \(L^\#\). In integral covector coordinates its action is the inverse transpose of the original scalar matrix.

The published ordered approximate-minima interface on \(L\) and \(L^\#\), with transference, acquires an incumbent and independent dual vectors satisfying
\[
 \mu\le B\le c_D^2\mu,\qquad \|u\|\le c_DD/\sqrt\mu. \tag{1}
\]
No knowledge of \(\mu\) enters the construction. These are the imported bounds used in the earlier reading theorem. [Published boundary](../../PUBLISHED_BOUNDARY.md) · [Formal interface](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

Select \(r\) frame vectors independent over \(\mathbb Q[J]\). Their pairs \(u_i,Ju_i\), denoted \(v_\ell\) for \(0\le\ell<2r\), are independent over \(E\). Their \(T\)-orbits form a rational dual basis. For every \(x\in L\) with \(q(x)\le B\),
\[
 |\langle x,T^a v_\ell\rangle|\le A_0,\qquad A_0=c_D^2D. \tag{2}
\]
The readings are integers. Saturating the ordered dual flag and size-reducing also gives an actual dual lattice basis with maximum Gram--Schmidt length at most \(c_DD/\sqrt\mu\), as in the prior construction. The approximate frame itself need not generate the dual. These operations include nonfree modules and arbitrary invariant integral metrics.

## An unknown saturation index pays for a sparse window

Fix \(S\subseteq\mathbb Z/m\mathbb Z\), with \(0\in S\) and \(|S|=t\). Use representatives in \([0,m)\), and put
\[
 \Delta=S-S\pmod m,\qquad j=|\Delta|\le\min(t^2,m).
\]
For the proof only, fix a shortest word \(w\), and define
\[
 U=\sum_{a\in\Delta}\mathbb ZT^a w,\quad W=U\otimes\mathbb R,\quad
 V=L\cap W,\quad I=[V:U].
\]
These \(j\) rotations are rationally independent: multiplication by the nonzero vector \(w\) embeds \(E\) into the rational module, and distinct powers among \(1,T,\ldots,T^{m-1}\) are independent.

Determinants below mean **covolumes**. Hadamard and the Hermite bound \(\gamma_j\le j\) give
\[
 \det U\le\mu^{j/2},\qquad \det V\ge(\mu/j)^{j/2},\qquad
 I\le j^{j/2}. \tag{3}
\]
There is no sparse-subset primitivity assumption. Let \(u_0\in W\) be coordinate-dual to the zeroth rotation, with zero pairings against the others. The cofactor formula gives
\[
 \|u_0\|\le\mu^{(j-1)/2}/\det U\le j^{j/2}/\sqrt\mu. \tag{4}
\]
Since \(IV\subseteq U\), \(IU^*\subseteq V^*\). Primitivity of \(V\) in \(L\) gives \(\operatorname{proj}_W L^\#=V^*\). Thus
\[
 u=Iu_0\text{ is an attainable dual projection},\qquad
 \|u\|\le j^j/\sqrt\mu. \tag{5}
\]
The algorithm never computes \(w,U,V,I,u\); it enumerates the bounded possible scales.

## A common Gaussian atom

Let \(K_0=L^\#\cap W^\perp\). Its dual in its span is \(\operatorname{proj}_{W^\perp}L\). For \(x\in L\setminus W\), apply the Hermite bound to \(U+\mathbb Zx\):
\[
 \|\operatorname{proj}_{W^\perp}x\|
 =\frac{\det(U+\mathbb Zx)}{\det U}
 \ge\frac{\sqrt\mu}{(j+1)^{(j+1)/2}}. \tag{6}
\]
This uses \(U\) without assuming saturation. The Gaussian-fiber determinant identity instead uses \(V\):
\[
                       \det L^\#=\det K_0/\det V. \tag{7}
\]
Choose public parameters, common to all size-\(t\) patterns,
\[
 J_*=\min(t^2,m),\quad
 A=10^4c_DD^4(J_*+1)^{J_*+1},\quad
 s^2=A^2/B,\quad p_0=\frac1{8A^{J_*}}. \tag{8}
\]
Here \(A\) is an integer and \(A/c_D\le s\sqrt\mu\le A\).
The shifted Poisson estimates implied by (6) give
\[
 \rho_s(K_0+c)\ge \frac{s^{D-j}}{2\det K_0}
 \quad\text{for every shift }c\in W^\perp,\qquad
 \rho_s(L^\#)\le \frac{2s^D}{\det L^\#}. \tag{9}
\]
Indeed a rank-\(d\) lattice of minimum \(\lambda\) has at most \((2k+3)^d\) points in its \(k\)-th minimum-length annulus. The nonzero Poisson sum is below one half when \(s\lambda\ge2\sqrt D\); (8) more than meets this for (6) and for \(L\).

For \(Y\sim D_{L^\#,s}\), orthogonal splitting of the fiber and (7)--(9) yield
\[
 \Pr[\operatorname{proj}_W Y=u]
 \ge\frac{e^{-\pi\|u\|^2/s^2}}{4s^j\det V}
 \ge\frac1{8(s\sqrt\mu)^j}\ge p_0. \tag{10}
\]
The exponential exceeds one half since (5), (8) give \(\|u\|/s<1/(10^4D^4)\). On this atom,
\[
 \langle w,T^aY\rangle=I\text{ at }a=0,\quad
 \langle w,T^aY\rangle=0\text{ on }\Delta\setminus\{0\}. \tag{11}
\]
The signed wrap \(T^m=-I\) is harmless: \(\Delta\) is symmetric modulo \(m\), so reversing a nonzero index only changes a required zero's sign.

## A finite pool covering all minima and patterns

Choose the least integer \(h\) satisfying
\[
 h\ge\log_2(64A^{J_*}),\quad R^2=4s^2(D+h),\quad
 Q=\left\lceil2A\sqrt{D+h}\right\rceil. \tag{12}
\]
Integer bit lengths and squared comparisons suffice to choose these bounds. Discard draws with squared norm above \(R^2\). Width doubling and Poisson summation give
\[
 \Pr[\|Y\|^2>R^2]\le
 2^{D/2}e^{-\pi R^2/(2s^2)}<p_0/8. \tag{13}
\]
Request independent approximate dual-Gaussian draws with total variation error at most \(p_0/8\). The short actual dual basis supports the same broad-width sampler used in the prior window construction. Its finite precision and tail costs are polynomial in written input size and \(\log(1/p_0)\); (8) exceeds its Gram--Schmidt requirement by a polynomial margin. Every retained output is an actual dual lattice point. Any sampler failure flag counts as a discarded draw and is included in its total-variation allowance.

For every fixed \(w,S\), a retained draw satisfies (11) with probability at least \(3p_0/4\). There are at most \(3^D\) shortest words by packing and at most \(m^t\) patterns. Hence
\[
 M=O\!\left(p_0^{-1}
       (D+t\log m+\log(1/\varepsilon))\right) \tag{14}
\]
public draws simultaneously supply a suitable \(y_0\) for **every** shortest word and **every** pattern, with probability at least \(1-\varepsilon\). The pool is constructed once, without testing equations involving an unknown word. Each pair's correct scale is its actual \(I\), so no union over possible scales is needed in this probability bound.

Every retained sample has, uniformly on the entire original cap,
\[
             |\langle x,T^a y_0\rangle|\le\sqrt B\,R\le Q. \tag{15}
\]
The initial published frame acquisition has a separate success budget, included in the final error by splitting that budget.

## Corrections, balanced packing, and exact division

Enumerate patterns, retained \(y_0\)'s, scales
\[
 1\le\delta\le I_{\max}:=\left\lfloor\sqrt{J_*^{\,J_*}}\right\rfloor,
\]
and guesses \(d_{\ell k}\in[-A_0,A_0]\cap\mathbb Z\) for \(0\le\ell<2r\), \(k\in S\). Form
\[
 v'_\ell=\delta v_\ell-\sum_{k\in S}d_{\ell k}T^{-k}y_0. \tag{16}
\]
These are actual integral dual lanes. On correct hypotheses,
\(\delta=I\) and \(d_{\ell k}=\langle w,T^k v_\ell\rangle\).
For \(a\in S\), every difference \(a-k\) lies in \(\Delta\), and the only nonzero correction term in (11) has \(k=a\). Consequently
\[
                   \langle w,T^a v'_\ell\rangle=0
                                  \quad(a\in S). \tag{17}
\]

Choose the least integer \(H\) satisfying the following bound, and the odd radix
\[
 H\ge Q+I_{\max}A_0+tA_0Q,\qquad b=2H+1,
\]
and define the homogeneous receiver
\[
                 y=y_0+\sum_{\ell=0}^{2r-1}b^{\ell+1}v'_\ell. \tag{18}
\]
For **every** hypothesis, (2), (15), and (16) bound all component readings of every capped word by \(H\). Each coordinate of
\[
       a(x)=(\langle x,T^a y\rangle)_{0\le a<m}
\]
is therefore the unique balanced radix-\(b\) packing of its \(2r+1\) lane readings. Its absolute value is at most \((b^{2r+1}-1)/2\).
On the correctly covered \(w,S\),
\[
                            a(w)|_S=\delta e_0. \tag{19}
\]
This known branch scale need not be one.

The decoder works on a proposed **full** label. Unpack each coordinate by centered remainders, rejecting a nonzero final carry. Write \(a_0\) for the unpacked \(y_0\) reading vector and \(a'_\ell\) for the unpacked \(v'_\ell\) readings. Restore the original short-lane readings using
\[
 \delta\langle x,T^a v_\ell\rangle
 =a'_{\ell,a}+\sum_{k\in S}d_{\ell k}a_{0,a-k}. \tag{20}
\]
Apply the signed wrap outside \([0,m)\). Reject any nonintegral division by \(\delta\). The restored \(2rm=D\) readings invert a known rational basis matrix. Check the resulting word's integral original coordinates, original energy at most \(B\), and all supplied readings.

This is a sound exact inverse for every hypothesis, including false ones. It recovers every actual capped word from its label, so each receiver is injective on that ball. No correctness assumption on guessed data is needed for this statement. Imposing (19) excludes zero because \(\delta>0\).

## Cost and remaining selection

The parameters satisfy
\[
 \begin{aligned}
 \log A&=O(\log D+J_*\log(J_*+1)),\\
 \log(1/p_0)&=O(J_*\log D+J_*^2\log(J_*+1)),\\
 \log I_{\max}&=O(J_*\log(J_*+1)),\\
 \log b&=O(\log D+J_*\log(J_*+1)).
 \end{aligned}
\]
Thus the packed alphabet's logarithmic size is
\(O(r(\log D+J_*\log(J_*+1)))\).
The reading guesses cost \((2A_0+1)^{2rt}\), and pattern enumeration costs at most \(m^t\). Samples, discarded samples, scales, false guesses, sampler precision, and explicitly written receivers are all charged in
\[
 \exp O\!\left(
 J_*\log D+J_*^2\log(J_*+1)+rt\log D+t\log m
 \right)
 \operatorname{poly}(\beta,\log(1/\varepsilon)), \tag{21}
\]
where \(\beta\) is original written input length and the polynomial exponent is fixed. This includes exact linear algebra, coefficient heights, all Gaussian draws and hypotheses, and the written bit length of the packed alphabet. It does **not** enumerate that alphabet. Enumerating all its symbols would add the factor \(\exp O(r(\log D+J_*\log(J_*+1)))\), still quasipolynomial in the stated regime. Each proposed-label inverse has polynomial bit cost in its written data.

The published primal/dual frame acquisition is an **additional initial cost**, incurred once and amplified to the requested confidence. It already has quasipolynomial degree dependence and fixed-polynomial original-bit dependence in the fixed or polylogarithmic module-rank regime. Equation (21) prices the subsequent construction; it does not classify that imported quantum call as polynomial time. For \(r,t=\operatorname{polylog}n\), the whole composition is quasipolynomial.

For one specified pattern, its actual \(j=|S-S|\) can replace \(J_*\). Long strides or scattered indices need no diameter bound. The shared pool instead uses \(J_*\) to cover all patterns simultaneously.

There remain \(m-t\) unknown coordinates on a successful branch. A proposed complete label is cheaply invertible, but choosing a minimum-bearing complete label remains unproved. The pool also does not identify which receivers cover the same unknown shortest word. Joining separately guessed windows requires preserving and pricing that common-word compatibility. The result supplies all-input local coherent data; it does not supply a global selector.

## A constant sparse pattern requiring scale two

Let \(n\ge8\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(m=n/2\), and
\[
 z=\zeta_{2n}^{\,n/4}=T^{m/4},\quad R_0=\mathbb Z[z],\quad
 L=(1-z)\mathcal O_K,\quad w=1+z^2.
\]
Use the coefficient metric; \(z\) has order eight. The identity
\[
                         w=(1-z)(z^2+z^3)
\]
puts \(w\) in \(L\), with energy two. Every coefficient-energy-one word is a signed root of unity, hence a unit excluded from this proper ideal. Thus \(\mu=2\) and \(w\) is shortest.

Take \(S=\{0,m/4,m/2\}\). Its difference set is the four quartic positions. Their orbit lattice and saturation are
\[
 U=(1+z^2)R_0,\qquad V=L\cap\mathbb Q(z)=(1-z)R_0.
\]
The intersection follows from the free relative power basis of \(\mathcal O_K\) over \(R_0\). The quartic ideal norms are \(\mathrm N(1+z^2)=4\) and \(\mathrm N(1-z)=2\), so \(I=2\). In coordinates,
\[
                 \frac{1-z}{1+z^2}=\frac{1-z-z^2+z^3}{2}.
\]
The four rotations \(w,zw,z^2w,z^3w\) are orthogonal and have squared length two. Their zeroth coordinate-dual vector is \(u_0=w/2\), which pairs to \(1/2\) with \(1-z\in V\). A delta-one target on \(\Delta\) therefore cannot come from \(L^\#\).

The delta-two target is attained by \(y_0=w\): the coefficient lattice is self-dual and contains \(L\), so \(w\in L^\#\), and its four readings are \((2,0,0,0)\). This exact analytic example requires no enumeration. It shows why this difference-set construction allows a scaled target and exact division in (20), even for a fixed sparse pattern in a principal rank-one family. It does not rule out a different receiver construction with unit selected readings.
