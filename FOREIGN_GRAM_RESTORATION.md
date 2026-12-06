# Native words from a foreign Gram matrix

Two tests use a kernel on physical words and an exact rational residue filter. The first compares spectra before and after restoring the weights of a block of words. A positive result prepares a state supported entirely on native words. The second fits one polynomial at the root. A sufficiently small measured residual gives exact native counts at every physical prefix and prepares the uniform native state. Both tests work with kernels whose feature coordinates would be too numerous to write down.

Let \(X\) be a positive energy shell given by a layered graph with one path per physical word. A native word passes the original modular check. Take a rational-valued filter on records \(K_x\) equal to one on native words and in \([0,\epsilon]\) on foreign words, with \(0\le\epsilon<1\) and \(g=1-\epsilon\). We use filters that are priced weighted sums of small graph tests. For instance, on the coefficient shell with \(|a(x)|\le pB\), average the tests \(a(x)\equiv ps\pmod q\) for *some* \(-B\le s\le B\), over distinct small primes \(q\). For foreign \(x\) each accepting prime divides the nonzero integer \(\prod_{s=-B}^B(a(x)-ps)\). Taking more than \((2B+1)\log_2(2pB+1)/\epsilon\) primes suffices for positive \(\epsilon\). This filter needs one small modular counter per term. [Rational filter and cyclic contraction algorithm](CYCLIC_KERNEL_TENSOR_STATE.md)

Choose a rational positive semidefinite pair kernel \(\kappa_0\) whose values can be contracted on two paths. Use
\[
  \kappa(x,y)=\mathbf 1_{x=y}+\kappa_0(x,y)=\langle v_x,v_y\rangle.
\]
The equality term compares simultaneous physical digits. The record Gram \(\kappa_X\succeq I\) on every subset of distinct words. This makes the feature vectors independent. All operators below can be considered on their common finite span and evaluated through the pair kernel. Define
\[
  G=\sum_x v_xv_x^{\mathsf T},\qquad
  F=\sum_x(1-K_x)v_xv_x^{\mathsf T},\qquad
  D=G-F=\sum_x K_x v_xv_x^{\mathsf T}.
\]
The range of \(F\) is exactly the span of all foreign vectors. Write \(D_\pi\) for the sum in \(D\) restricted to a physical prefix \(\pi\).

## Restoring weights one physical interval at a time

Fix a lexicographic order on the physical digits. Start with the weights \(1-K_x\) of \(F\), and restore each weight to one in this order. Let \(A_\pi\) and \(B_\pi\) be the operators immediately before and after the contiguous block with prefix \(\pi\). The empty prefix gives \(A=F, B=G\). A lexicographic comparator in each path decides whether to use weight one or \(1-K_x\) for either endpoint. There is no need to visit earlier records.

At every intermediate endpoint the strictly positive weights are at least \(g\). If \(J\) is their support and \(W\) their diagonal matrix, the nonzero spectrum of the operator is that of \(W^{1/2}\kappa_J W^{1/2}\succeq gI\), by the common nonzero eigenvalues of \(TT^{\mathsf T}\) and \(T^{\mathsf T}T\). Its rank equals \(|J|\). Consequently \(A_\pi\preceq B_\pi\), and their rank difference is exactly the native count \(N_\pi\). Each restored native weight goes from zero to one, and every foreign weight was positive already.

For one such pair \(A,B\), put
\[
  \xi(s)=\#\{\lambda(B)>s\}-\#\{\lambda(A)>s\},\qquad
  h_j=\frac{\operatorname{tr}B^{j+1}-\operatorname{tr}A^{j+1}}{j+1}
      =\int_0^\infty s^j\xi(s)\,ds .
\]
Eigenvalues are counted with multiplicity. Eigenvalue monotonicity gives \(\xi\ge0\). The spectral gap gives \(\xi(s)=N_\pi\) throughout \(0<s<g\). For a nonzero real polynomial \(q\) let \(P(0)=0\) and \(P'(s)=(g-s)q(s)^2\). Then
\[
 T_\pi=\operatorname{tr}P(B_\pi)-\operatorname{tr}P(A_\pi)
       \le N_\pi\int_0^g(g-s)q(s)^2\,ds .
\]
The integrand outside the gap is nonpositive. Its integral inside the gap is a strictly positive multiple of \(N_\pi\). In the other direction \(\int_0^\infty q(s)^2\xi(s)\,ds\) divided by \(\int_0^g q(s)^2\,ds\) is an upper count bound.

For degree at most \(d\), the quadratic form giving \(T\) at the root has matrix \([g h_{i+j}-h_{i+j+1}]_{0\le i,j\le d}\). Exact rational symmetric elimination tests positive inertia and returns coefficients giving \(T>0\) when possible. This uses traces through order \(2d+2\). Keep that polynomial fixed. Consecutive child blocks share their intermediate endpoint, so \(\sum_i T_{\pi i}=T_\pi\) exactly. From a positive node, following any positive child reaches a native leaf. Alternatively, choose each child with conditional probability proportional to \(\max(T_{\pi i},0)\). The sum in the denominator is positive at every reached node. Conditional rotations on the physical prefix prepare the pure state with these path probabilities, and every word in its ideal support is native. The child distribution need not be uniform.

The same spectral shift explains what a determinant evaluation would buy. For \(z>0\) put
\[
  L(z)=-\frac{d}{dz}\log\frac{\det(zI+B)}{\det(zI+A)}
      =\operatorname{tr}\big((zI+A)^{-1}-(zI+B)^{-1}\big).
\]
Integrating \(z\xi(s)/(s+z)^2\) gives \(zL(z)\). Separating the gap from the tail proves
\[
 |zL(z)-N_\pi|
 \le \frac{zN_\pi}{g+z}
   +\frac{z\operatorname{tr}(B-A)}{(g+z)^2}.
\]
Thus a sufficiently small rational \(z\) needs only logarithmically many bits in bounds for \(|X|,\operatorname{tr}G,1/g\) to put the right side below \(1/4\). A separately priced evaluation of \(zL(z)\) to absolute error below \(1/4\) would yield the exact count by rounding. The polynomial test above prices its own traces and uses no resolvent oracle.

## One polynomial for all prefix counts

Let \(Q(0)=1\), and use the root operator \(F\) at every prefix. Compute
\[
 W_\pi=\operatorname{tr}\big(D_\pi Q(F)^2\big),\qquad
 E_\pi=g^{-1}\operatorname{tr}\big(D_\pi F Q(F)^2\big).
\]
Both quantities are nonnegative and additive over children. At the root, minimize \(E\) over rational polynomials of degree at most \(d\) with constant coefficient one. This is a positive semidefinite rational least-squares problem with Gram entries \(g^{-1}\operatorname{tr}(D F^{i+j+1})\). It attains a rational minimum, including when the normal equations are singular.

Write \(P_0\) for the orthogonal projector onto \(\ker F\) in feature space. By the spectral gap, for every prefix
\[
 0\le W_\pi-\sum_{\substack{x\text{ native}\\x\succeq\pi}}\|P_0 v_x\|^2
    \le E_\pi .
\]
Indeed \(Q(F)P_0=P_0\), every foreign vector lies in \(\operatorname{im}F\), and the squared norm of the remaining component is bounded by its \(F\)-energy divided by \(g\). Each native carries weight \(K_x=1\). If \(0\le\kappa_0(x,x)\le b\) throughout the graph, then each native residual satisfies
\[
  1\le \|P_0v_x\|^2\le 1+b .
\]
For the lower bound, subtract any linear combination of foreign vectors from \(v_x\). The coefficient at the distinct native record is one, and \(\kappa_X\succeq I\) bounds the squared norm below by the squared Euclidean coefficient norm. The upper bound is the original diagonal entry. We therefore obtain computable bounds
\[
       \frac{W_\pi-E_\pi}{1+b}\le N_\pi\le W_\pi .
\]
If \(W>0\), the state prepared from these \(W_\pi\) has native probability at least \(1-E/W\), since foreign mass is part of the component bounded by \(E\).

For exact counts choose a known upper bound \(N\ge\max(1,|X|)\), for instance from depth and alphabet. Rescale the written positive kernel before fitting so \(b\le1/(4N)\). The zero kernel is also allowed. A bound on its unscaled diagonal follows by multiplying the local diagonal bounds of a product kernel, or the norm and branching bounds of a written linear transfer. Only the logarithm of \(N\) enters the rescaling bit cost. If the measured root residual satisfies \(E<1/4\), then
\[
            N_\pi\le W_\pi\le N_\pi+bN_\pi+E_\pi<N_\pi+1/2
\]
for every prefix. Round to recover each exact count, including zero. Ordinary rank/unrank or conditional rotations give the uniform native state on an occupied grade. The residual condition is checked on the kernel actually used after rescaling.

There is an exact criterion for zero residual. It suffices and is necessary that at most \(d\) distinct strictly positive eigenvalues \(\lambda\) of \(F\) satisfy \(\operatorname{tr}(D P_\lambda)>0\), where \(P_\lambda\) is the spectral projector. Indeed the objective is a sum of \(g^{-1}\lambda Q(\lambda)^2\operatorname{tr}(D P_\lambda)\). The polynomial must vanish at every such value, and their normalized product of linear factors gives a real witness. Rational elimination on the moment Gram finds a rational witness under the same condition. The rest of the spectrum of \(F\) can have arbitrary rank and arbitrarily many distinct values. Zero residual and an occupied grade give a native word without scaling by \(1/N\), since the prefix weights then vanish on every foreign word. Zero root weight certifies an empty grade.

## A separation from the ordinary signed moment test

Fix any attempted degree \(d\). Consider one native record of squared feature norm one, and \(M\) distinct foreign records in each of \(d+1\) classes of squared norm \(b_j=j+1\), \(0\le j\le d\). Use mutually orthogonal record features and give the native record filter value one and the foreign records zero. A synthetic graph realizes this exact filter by scoring the native record zero and every other record one modulo two. The equality kernel times the class weight realizes the required diagonal Gram with \(\kappa_X\succeq I\). A binary record index realizes arbitrarily high rank with \(O(\log M)\) index bits.

For the ordinary centered operator \(C=D-G/2\), the degree-\(d\) signed test uses
\[
  2\operatorname{tr}(C Q(C)^2)
  = Q(1/2)^2-M\sum_{j=0}^{d}b_j Q(-b_j/2)^2 .
\]
Let \(\ell_j\) be the Lagrange cardinal polynomials at \(-b_j/2\). Interpolation and weighted Cauchy--Schwarz show that any integer
\(M>\sum_j\ell_j(1/2)^2/b_j\) makes this expression strictly negative for every nonzero \(Q\) of degree at most \(d\). The threshold has \(O(d+\log(d+2))\) bits, since \(|\ell_j(1/2)|=(d+1)(d+2)\binom dj/(j+2)\). In the restoration test all foreign eigenvalues agree in \(G\) and \(F\). Hence \(\xi=\mathbf1_{(0,1)}\) up to endpoints. Using \(\epsilon=1/4\) and \(q=1\) gives \(T=g-1/2=1/4\) at order two, independently of \(M,d\). In the second test \(DF=0\), so \(Q=1\) already gives zero residual. This example distinguishes the certificates algebraically. The modular check on these synthetic records is inexpensive in its own right.

## Contraction cost and optimization scope

A trace of a product of \(j\) record operators is a cyclic product of \(j\) pair kernels, summed over \(j\) physical paths with their indicated record weights. Each term of a rational filter contributes its small test. Restoration adds one lexicographic comparison per copy. The first certificate uses at most \(2d+2\) copies, as does the second including its marked \(D_\pi\) copy. With \(S\) bounding the written graph, filter and pair-transfer resources, input bit lengths and \(d\), the cost per pinned contraction is \(S^{O(d+1)}\). Products have bit lengths polynomial in depth, number of copies and written coefficient size, and sums add the logarithm of the number of paths. Exact rational elimination takes place on matrices of size \(d+1\). One witness descent or coherent prefix preparation adds at most a depth times alphabet factor in calls. Positive rational branch weights have the same polynomial bit bounds, so conditional rotations can reach prescribed state accuracy with polynomial overhead in the working precision. Exact integer counts are independent of circuit synthesis precision.

These conclusions hold on the specified grade before a winning word is known. To certify a minimum, an algorithm must also exclude every smaller tested grade or supply a separate lower certificate. The identity kernel term and the spectral gap are available on every canonical native shell. A bound on the required fitted degree or a preserving cut after both tests fail is still needed for an unrestricted quasipolynomial optimizer.
