# Joint determinant and Hermitian readings from an acquired probe

Alexander Kolpakov

This audit checks what can be acquired from a supplied probe without assuming a minimum-bearing determinant value. The joint readings are an exact polynomial-bit change of coordinates. In a prime numerator lattice, an explicit determinant test can acquire a saturated line containing every minimum. On the unrestricted unary compiler this line still carries the original unary optimization problem. On the native dyadic family, every capped probe instead has a large orthogonal glue index. Neither statement is an unrestricted algorithmic lower bound.

Throughout, \(R=\mathbb Z[\zeta_{2n}]\), \(n\ge2\) is dyadic, \(K=\mathbb Q(\zeta_{2n})\), and squared coefficient norms are normalized traces. All ideal norms below are absolute norms.

## The exact joint image, including nonprimitive probes

Let
\[
 \Gamma=\{(x,y)\in R^2:y=Hx+Qt,\ t\in R\},
 \qquad w=(a,b)\in\Gamma\setminus\{0\}.
\]
Put \(c=(b-Ha)/Q\), \(h=a\bar a+b\bar b\), and use the readings
\[
 s=\bar a x+\bar b y,\qquad d=(ay-bx)/Q.
\]
In the free graph parameters \((x,t)\), the readout matrix is
\[
 \begin{pmatrix}\bar a+\bar bH&Q\bar b\\-c&a\end{pmatrix},
 \qquad \det=h.
\]
The separate image ideals are
\[
 I=(a,c),\qquad J=(\bar a+\bar bH,Q\bar b),
 \qquad d\in I,\quad s\in J.
\]
They must retain the coupled conditions
\[
 x=\frac{as-Q\bar b d}{h}\in R,\qquad
 t=\frac{cs+(\bar a+\bar bH)d}{h}\in R. \tag{1}
\]
These are sufficient as well as necessary. The physical metric is exactly
\[
 \|(x,y)\|^2=\operatorname{av}_K
                  \frac{s\bar s+Q^2d\bar d}{h}. \tag{2}
\]
The formulas follow by inverting the displayed matrix, or by the field identity \(|\bar a x+\bar b y|^2+|ay-bx|^2=h(|x|^2+|y|^2)\) at every embedding.

The joint image has covolume \(N(h)\) in the coefficient coordinates \((s,d)\). Its index in the independent-image product \(J\oplus I\) is
\[
                         \frac{N(h)}{NI\,NJ}. \tag{3}
\]
For a named attainable \(d\), its \(s\)-fiber is a translate of \(hI^{-1}\). HNF computes the image, a representative or emptiness, and its kernel in polynomial bit time. Optimizing the whole fiber still requires its induced unary affine optimization. Minimizing only the real Hermitian cost drops (1) and recovers the existing Schur lower bound. [Exterior fibers](../../NATIVE_EXTERIOR_DONORS.md) · [Measured exterior search](GAUSSIAN_EXTERIOR_FIBER_SEARCH.md) · [Schur audit](RATIONAL_CARRY_SCHUR_AUDIT.md)

Let \(S=\Gamma\cap Kw\), and let \(T=\Gamma\cap(Kw)^\perp\), where orthogonality is Hermitian over \(K\). Their readout images are \(hI^{-1}\oplus0\) and \(0\oplus hJ^{-1}\). Therefore
\[
                    [\Gamma:S\oplus T]=\frac{N(h)}{NI\,NJ}. \tag{4}
\]
When \(I=R\), choose any integral graph vector with \(d=1\), of reading \(s_0\). The full image is simply \(s=s_0d\pmod{hR}\). Primitivity is needed for this particular cyclic presentation, not for (1)--(4).

For a second original probe with profile \(g\), the transition between complete joint readouts has field determinant \(g/h\). Both readouts preserve the same physical lattice after transporting their metrics. Keeping both pairs gives redundant linear data. A decrease in the mean physical profile is not by itself a decrease of its geometric mean. The transition does not supply an inclusion or an integer-index descent. These identities provide no contracting two-probe rule.

## A large glue index for every native capped probe

Take \(Q=n^2\), \(H\equiv1+2\zeta\pmod{4R}\), and \(B=1.8nQ/(\pi e)\). On the established common random-input event,
\[
 \mu(\Gamma)>nQ/(\pi e),\qquad
 v_{1-\zeta}(a)<n
 \quad\hbox{for every nonzero }(a,b)\in\Gamma\hbox{ through }B.
\]
The failure probability is \(O(n^{-3/2})\). The stronger valuation bound in the cited proof is unnecessary here. [Native minimum](NATIVE_GRAPH_HALF_PROJECTIONS.md) · [Capped valuation event](PENULTIMATE_BIT_WINNING_FAMILIES.md)

Fix any such probe and write \(j=v_{1-\zeta}(a)<n\). If \((x,y)\in T\), then reduction of its zero Hermitian pairing modulo \(Q\) gives
\[
                  (1+H\bar H)\bar a x=0\pmod{QR}.
\]
The factor \(1+H\bar H\) has valuation exactly \(n\): after division by two its reduction at \(\zeta=1\) in characteristic two is \(1+1+1=1\). Hence
\[
 v_{1-\zeta}(x)\ge n\log_2Q-n-j>n(\log_2Q-2).
\]
Both \(x\) and \(y\) are divisible by \(Q/4\). A nonzero word in \(T\) consequently has squared norm at least \(Q^2/16\).

The ordinary rank-\(n\) Hermite bound \(\mu(\Lambda)\le n\operatorname{covol}(\Lambda)^{2/n}\) yields
\[
 \operatorname{covol}(S)\ge(Q/(\pi e))^{n/2},\qquad
 \operatorname{covol}(T)\ge(Q^2/(16n))^{n/2}.
\]
The two sections are Euclidean orthogonal and \(\operatorname{covol}(\Gamma)=Q^n\). Thus (4) obeys
\[
 [\Gamma:S\oplus T]
 \ge\left(\frac{Q}{16\pi e n}\right)^{n/2}
 =\left(\frac{n}{16\pi e}\right)^{n/2}. \tag{5}
\]
This holds simultaneously for every capped probe, including probes acquired from the entire multiplier. It prices a procedure that enumerates the whole glue group. It does not count how many glue labels are affordable, prevent a minimum from already lying in \(S\), or exclude implicit joint optimization.

## An input-only line test in the prime numerator lattice

Let \(N=pR^2+Ru\subset R^2\), with \(|N/pR^2|=p\), as in the prime cyclic compiler. Then \([R^2:N]=p^{2n-1}\), and the determinant ideal \(\bigwedge_R^2N\) has absolute norm \(p^{2n-1}\). For any two \(K\)-independent words \(v,w\in N\), field Hadamard and arithmetic--geometric mean give
\[
 p^{2-1/n}\le |N_K\det(v,w)|^{1/n}\le\|v\|\,\|w\|. \tag{6}
\]
Consequently a supplied nonzero probe satisfying the exact integer test
\[
                            q(v)^n<p^{2n-1} \tag{7}
\]
certifies that **every** global minimum lies in \(Kv\): a minimum has cost at most \(q(v)\), contradicting (6) if independent. Ordinary integer kernels and HNF recover the saturated unary section \(N\cap Kv\) in polynomial bit time. This genuinely acquires a minimum-bearing submodule without naming a determinant value.

For the unrestricted unary-to-prime compiler, take a written nonzero source basis word \(w_0\), set its permitted input bound to \(B=q(w_0)\), and use the integral probe \(v=pAw_0\). This requires no shortest-word oracle. The compiler has \(t=T^3\), \(p\le2T^{4n}\), and \(q(v)\le p^2(1+\epsilon)^2B/t^2\). Its stated scale makes \((1+\epsilon)^2B p^{1/n}<t^2\), so (7) holds. The saturated section is precisely \(pAC\), with the compiler's controlled metric and exact source decoder. For this supplied probe \(v=pAw_0\), the determinant \(\det(v,w)\) vanishes for every winning word \(w\) on every compiler output. Probes outside this field line need not have that property. The recovered unary problem still encodes the arbitrary original unary source. [Prime compiler, saturation and exact grade transfer](PRIME_CANONICAL_FIRST_MINIMUM.md)

On the determinant-zero branch, \(s=h\lambda\) and the unknown word is \(\lambda v\). A supplied exact Hermitian cross-entry identifies this scalar, but the determinant data do not supply it. The line test is a useful exact reduction, not a solver for that remaining full-degree optimization.

## Audit status

Two independent algebraic reviews checked the joint readout and the prime-line test; the native glue estimate uses the separately checked valuation/minimum event. No new numerical experiments were needed. These operations clarify both what the probe acquires and what remains to be priced. No bounded-cost rule selecting a winning window or a shortest unary word from the full input is established here.
