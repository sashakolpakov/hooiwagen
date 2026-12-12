# Computing a scalar multiplier menu at full conductor

Use the setup of the [exact subfield menu for homogeneous and affine caps](HOMOGENEOUS_SUBFIELD_LINE_LISTS_FOR_AFFINE_CAPS.md). Here the subfield degree \(m\) may equal the entire dyadic degree. Exact scalar shortest-vector separation costs \(2^{O(m)}\). There is a quantum algorithm of expected cost \(2^{O(\log^2(2m))}\operatorname{poly}(\beta)\) which computes at most \(d=m/2\) nonzero \(a_j\in D\) and nonnegative rational weights of sum one with
\[
      \sum_j\lambda_j\tau a_j\bar a_j=s\,1,
      \qquad 0<s\le28(16m)^2 g_D,\qquad
      g_D=(ND)^{2/m}\operatorname{GM}(\tau).
      \tag{1}
\]
The field identity is exact. One can verify all outputs by rational arithmetic. The price is for the multiplier construction alone and applies to every written ideal and positive weight irrespective of their condition numbers. A homogeneous large-dimensional list to which the divisions will be applied is a separate cost.

The only quantum subroutine is the existing unary approximate short-vector algorithm: in any positive rational invariant metric on the given ideal it produces a nonzero scalar of squared cost at most \((16m)^2\) times the squared determinant scale. The norm and membership test is exact and unsuccessful calls can be repeated. The construction below only changes the unary metric in these calls. [Unary short-vector contract, failure and height accounting](../global-unconditional-audit-2026-12-06/BALANCED_DYADIC_TOWER_BASES_WITH_SHORT_PRIMAL_AND_DUAL.md)

## Balancing costs at the real places

Index the real places of \(E^+\) by \(i=1,\ldots,d\). Write \(u_i(a)=\tau_i|a_i|^2\). Choose a positive dyadic rational \(F\) between \((16m)^2g_D\) and twice that number by rational determinant comparison. For any requested rational probability vector \(p\), compute \(t\in E^+\) whose values differ from \((1+d p_i)/2\) by at most \(1/8\) at every place. The normalized Fourier inversion on the dyadic power basis does this: extend the desired real values to both members of each complex pair, invert the normalized embedding transform, project to its real-field subspace and round the real power-basis coefficients with total forward error at most \(1/8\). The transform before coefficient rounding has bounded operator norm in normalized Euclidean coordinates. The real power-basis elements \(1,\zeta^j+\zeta^{-j}\) have absolute values at most two. Dyadic coefficient and trigonometric approximations of polynomial bit length suffice throughout.

The ideal with metric of weight \(t\tau\) has squared determinant scale \(g_D\operatorname{GM}(t)\le(9/8)g_D\). Use the unary oracle to obtain \(a\in D\setminus0\) such that \(d^{-1}\sum_i t_i u_i(a)\le2F\). As \(t_i\ge3/8+d p_i/2\), we have
\[
       p\cdot u/F\le4,\qquad 0\le u_i/F\le (16/3)d.
\]
Take integers \(v_i=\lceil u_i/F\rceil\) by exact cyclotomic real-algebraic comparison. With \(W=8d+1\), every \(v_i\) lies in \([0,W]\) and \(p\cdot v\le5\).

Initially give every place weight one. At each round normalize the weights to obtain \(p\), call the subroutine and multiply each weight by \(1+v_i/W\). After \(T=W\lceil\log_2(2d)\rceil\) rounds, the sum of all weights is at most \(d\exp(5T/W)\). For each individual weight, the inequality \(\log(1+x)\ge x/2\) on \([0,1]\) gives \(\exp(\sum_{j\le T}v_{ji}/(2W))\) as a lower bound. Hence the uniform average \(\bar u=T^{-1}\sum_j\tau a_j\bar a_j\) has every real value at most \(12F\). The rational weights are products of \(T\) fractions of small integer size, and each oracle input is formed afresh from \(D,\tau,p\). The norm bound and \(t_i\ge3/8\) bound the coordinate bits of every returned scalar via the inverse of the original ideal Gram. No oracle output becomes the next ideal basis.

## Obtaining an exact identity

Put \(h=14F-\bar u\), totally positive. The element \(w=h/\tau\in E^+\) is positive at every place. Multiplication by \(w\) has rational symmetric positive definite matrix \(M_w\) in the normalized coefficient metric. Let \(e=(1,\zeta,\ldots,\zeta^{m-1})^t\). In the field,
\[
                       e^t M_w\bar e=mw.
\]
Indeed \(e^tM_w=w e^t\) by the definition of the multiplication matrix, and \(e^t\bar e=m\). Rational symmetric elimination factors \(M_w=U\operatorname{diag}(p_j)U^t\) with \(p_j>0\). Its columns are rational coordinates of nonzero elements \(b_j\in E\). This gives \(w=\sum_j(p_j/m)b_j\bar b_j\). A known positive integer multiplies all \(b_j\) into \(D\), for example their joint denominator times \(ND\). Divide the new coefficients by its square. Thus \(h\) is an explicit positive rational combination of actual terms \(\tau a\bar a\), \(a\in D\). This step is classical; it only uses positivity, rational field arithmetic and the given ideal basis. Some added scalars can have large individual energies.

Adding the combination to the previous average gives \(14F\,1\), with total coefficient mass at least one. Normalize by this mass. To compress, use a rational LP on the resulting finite scalar list, imposing unit mass and vanishing of the \(d-1\) nonconstant power coordinates of the combination. Minimize the constant coordinate. A basic optimum uses at most \(d\) positive coefficients and has constant at most \(14F\). Every nonzero summand is totally positive. This proves (1), with \(s\) and its identity independently checkable. Computing the coordinates of \(M_w\), elimination, and the final LP all have polynomial original bit cost. Repeating a recognized-failure unary call until success gives the expected bound. To obtain a bounded-time version, budget \(O(\log(2T))\) attempts per round and return a failure flag if exhausted. A union bound gives constant success for the whole computation.

The construction also gives a computable two-way affine threshold at full degree. Run it once with \((D,\tau)\) and once with \((O_E,\tau^{-1})\), obtaining the measured scalar constants \(s,s'\). The second identity, applied to a shortest tilted word in the tilted metric, gives \(\mu\le s'\mu_\tau\). Thus direct division of one homogeneous list through \(C ss'\mu_\tau\) recovers every word through \(C\mu\) in \(D^{-1}L\). Always \(ss'\le28^2(16m)^4(ND)^{2/m}\). Smaller constants found by these checks can be used as computed. For small subfields the classical optimum gives a stronger factor, and a packet with expensive homogeneous lists can still exceed the target running time even when these identities are available.
