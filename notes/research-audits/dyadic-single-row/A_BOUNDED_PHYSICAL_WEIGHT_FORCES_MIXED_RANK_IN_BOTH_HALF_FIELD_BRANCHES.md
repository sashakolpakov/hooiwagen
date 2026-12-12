# A bounded physical weight excludes rank one in both half-field branches

Let \(K=\mathbb Q(\zeta)\), \(\zeta=\zeta_{2n}\), with \(n\) dyadic, and put \(c\zeta=\zeta^{-1},\ \tau\zeta=-\zeta\), \(F=K^\tau\), \(E'=K^{c\tau}\), \(H=F\cap E'\), \(\pi=1-\zeta\). For a totally positive real field weight \(w\), write \(q_w(y)=\operatorname{av}(w|y|^2)\); denote the coefficient norm by \(q_0\) (weight one). Start with a canonical unitary ideal \(I\) whose coefficient minimum is \(E_0\), and suppose one of its coefficient firsts lies, up to a root rotation, in the standard subfield \(K_d\) with \(e=n/d>50\). The explicit example below uses the guarded split-prime ideals \(M_S\). We put a **new** positive rational invariant metric on the same ideal. All initial decomposition and transport claims refer to the canonical \((I,q_0)\); all assertions about the final shortest words use the new metric.

At a place \(\zeta=e^{i\phi}\) set \(x=\cos\phi\) and \(z=\cos(3\phi)\); these are real field elements in their rational power-basis descriptions. Define the odd polynomial and weight
\[
 B(z)=z\sum_{k=0}^{7}\binom{2k}{k}\frac{(1-z^2)^k}{4^k},\qquad
 f=\frac{1023}{1024}\left(\frac{7-x^2}{8}B(z)-\frac{x}{4}\right),
 \qquad \gamma=1+f .
\]
Then \(\tau f=-f\). On \([-1,1]\), \(|B(z)|\le1\): for \(z\ne0\) extend the sum by its nonnegative tail in the binomial expansion of \((1-(1-z^2))^{-1/2}=1/|z|\), and \(B(0)=0\). The inequality \(1+x^2\ge2|x|\) gives \((7-x^2)/8\le1-|x|/4\), so \(|f|\le1023/1024\). For \(x\ge0\) the unscaled expression is at most \(1-x/2\), and \(2x(1-x/2)\le1\). Reflect \((x,z)\mapsto(-x,-z)\) for \(x<0\). Thus
\[
      1/1024\le\gamma\le 2047/1024<2,\qquad (\zeta+\bar\zeta) f\le1.
\]
Both inequalities hold at every embedding and the displayed weight has fixed rational coefficient height.

**The actual cheaper word.** Rotate the lower first to \(v\in I\cap K_d\), \(q_0(v)=E_0\). The word \((1-\zeta^3)v\) belongs to \(I\). On every fiber above any complex \(K_d\)-embedding, the upper choices are a full coset of the \(e\)-th roots of unity. Consequently the average of every Laurent polynomial of maximum absolute frequency less than \(e\) is its constant coefficient. For \(f\cos(3\phi)\) this maximum is at most \(3(2\cdot7+2)+2=50\). The nonconstant frequencies in \(zB(z)\) are multiples of six; \(x^2\) has only frequencies zero and two in absolute value and \(xz\) has zero constant term. The constant coefficient of \((7-x^2)/8\) is \(13/16\). Writing \(s_k=4^{-k}\binom{2k}{k}\), the constant term of \(\cos^2 t\sin^{2k}t\) is \(s_k-s_{k+1}=s_k/[2(k+1)]\). Hence on every lower fiber
\[
  \operatorname{av}(f\cos(3\phi)\mid K_d)
   =\frac{1023}{1024}\frac{13}{16}
      \sum_{k=0}^7\frac{\binom{2k}{k}^2}{2(k+1)16^k}
   =\frac{550701283275}{1099511627776}
   =\frac12+\frac{945469387}{1099511627776}.
\]
The averages of \(f\) and \(\cos(3\phi)\) each vanish. Since \(|v|^2\) is constant on each fiber, expanding \(\gamma(2-2\cos(3\phi))\) gives
\[
 q_\gamma((1-\zeta^3)v)
    =\frac{548810344501}{549755813888}\,E_0<E_0 .
\]
The gap is absolute, independent of the split prime, the lower first, its local energies and the upper degree.

**All norm-one presentations.** In every canonical factorization \(I=u R P\) with \(u\bar u=1\) and \(P=C_F C_{E'}\) the additive product of the two lower ideals, there is an isomorphism of field spaces \(F\otimes_H E'\simeq K\). The integral cover is \(I=u(P\cup\zeta P\cup\pi P\cup\zeta\pi P)\). Multiplication by \(\zeta\) preserves the new metric too, giving the two actual homogeneous objective functions on \(P\). If a nonzero \(y\in P\) has tensor rank one, then \(y=ab\) with \(a\in F\), \(b\in E'\), so \(|y|^2\in H\). Indeed \(\tau a=a\) and \(\tau b=\bar b\), and their squared absolute values are also fixed by conjugation. Since \(uy\in I\) and \(u\bar u=1\), \(q_0(y)\ge E_0\). The two new prices of this pure tensor are
\[
 q_\gamma(uy)=q_0(y),\qquad
 q_\gamma(u\pi y)=\operatorname{av}\big[(2-(\zeta+\bar\zeta)f)|y|^2\big]
                       \ge q_0(y).
\]
Here the first equality averages over \(\tau\); the second expands \((2-\zeta-\bar\zeta)(1+f)\) before the same average. Therefore no global shortest word has a rank-one representation in either branch or its root rotation, in **any** of these norm-one presentations. Every representation of a global first in a branch containing it has rank exactly two as a binary-by-binary tensor over \(H\). A branch need not itself contain a global first. This statement does not assert the same rank conclusion after a nonunitary refactorization of the weighted metric or a change of the named generator in \(\pi\). [Canonical norm-one two-factor construction, index-two order and exact branch cover](../../HALF_FIELD_PRODUCT_ORDER.md)

**Actual exact search on growing minima.** Use the recovered split-mask model with a fixed dyadic lower degree \(d\), split prime \(p\le n^L\), degree-one prime \(Q\subset R_d\), and the two certified positive/negative Fourier runs. On its guarded canonical ideal \(I=M_S\), all coefficient firsts are rotations of lower firsts of \(Q\), and \(p^{2/d}\le E_0=\mu(Q)\le d p^{2/d}\). The mixed-sibling theorem acquires the model from its ordinary class whenever its displayed local budgets and terminal tests pass. For the explicit multilevel family take \(d>8L\), and the run length there at its fixed mean-to-minimum constant \(H_0=1024\). In the present weight \(\operatorname{av}\gamma=1\) and \(\min\gamma\ge1/1024\). The recovered-chart search therefore covers every first: its weighted one-packet incumbent is at most \(dH_0(\min\gamma)E_0\), the run excludes every word outside \(QR_n\) at that cap, and the survivors occupy at most \(\lceil dH_0\rceil\) lower packets. In fact all one-packet prices here equal their coefficient prices, but this equality is unnecessary for the search. Restricted ordinary SVP and complete tied-shell enumeration in each such support, with the **full original weighted Gram**, return all ties. At fixed parameters this retains bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) cost on an input in any marked scalar chart, even without the model, scalar or first. The accepting chart and support tests certify the output. The canonical determinant scale is one, and in the new metric the squared scale equals \(\operatorname{GM}\gamma<2\). Hence the weighted squared minimum at its own determinant scale is at least \(E_0/2048\to\infty\). Clearing denominators in the weighted Gram rescales both grades and the determinant scale; the final Gram need not be unimodular. [Recovering the mask and searching the original metric](DECODING_SPLIT_PRIME_MASKS_BY_SUCCESSIVE_MIXED_SIBLINGS.md) · [Positive weighted chart acquisition and support test](PERTURBED_METRICS_ON_RECOVERED_SPLIT_MASK_IDEALS.md) · [Original coefficient shell](CANONICAL_SHORTEST_PROFILE_WITH_MANY_ALLOCATIONS.md)

**The two integral matrix objectives.** In the oriented half-ideal bases from equation (3) of the [two-factor construction](../../HALF_FIELD_PRODUCT_ORDER.md#an-integral-two-by-two-matrix-problem), write \(y=\sum X_{ij}f_i e_j\), where \(X\in M_2(O_H)\), \(\theta=\zeta+\bar\zeta\), \(s=\zeta^2+\bar\zeta^2\), and \(b_0=f/\theta\in H\) since both numerator and denominator are real and \(\tau\)-anti-invariant. Put \(A_X=\operatorname{tr}(G_F X G_{E'}X^{\mathsf T})\), \(D_X=(s^2-4)\det X\). Pointwise in \(H\), the normalized relative traces of \(|y|^2\) and \(\theta |y|^2\) are respectively \(A_X,D_X\). For the second identity the construction gives \(|y|^2-\tau |y|^2=2(\zeta-\bar\zeta)^2\theta\det X\) before tracing, and \((\zeta-\bar\zeta)^2\theta^2=s^2-4\). Expanding the two weights then gives the exact original objectives
\[
 \operatorname{av}_H(A_X+b_0D_X),\qquad
 \operatorname{av}_H\big((2-f\theta)A_X+(2b_0-1)D_X\big).
\]
The exclusion above says that \(\det X\ne0\) whenever either objective attains the original minimum. It does not assume the entries, sign, size or an embeddingwise lower bound on that determinant.
