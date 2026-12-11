# Weak half-field directions of small index are conductor flips

Use the unary marked input \(I,\alpha,K,\tau,E\) of the [orthogonal half-field direction theorem](ALL_SMALL_GLUE_ORTHOGONAL_HALF_FIELD_DIRECTIONS_AND_THE_MIXED_PARITY_MINIMUM.md), with dyadic degree \(n\ge4\). Let \(P\) be any rational \(E\)-linear rank-one projector on \(K\), with reflection \(S=2P-1\). Write
\[
 j=[I:(I\cap\operatorname{im}P)+(I\cap\ker P)],\qquad
 Q=n^{-1}\operatorname{Tr}_{\mathbb Q}(S^\dagger S).
\]
The dagger is the adjoint in the original physical Gram. The hypothesis \(Q\le5/3\) allows nonorthogonal eigenspaces. For example it holds if the absolute cosine between the two lines is at most \(1/2\) at each complex place of \(E\): in a two-dimensional Hermitian space \(\|P\|_{\rm HS}^2=1/(1-\cos^2\theta)\) and \(\|2P-1\|_{\rm HS}^2=4\|P\|_{\rm HS}^2-2\).

Every such \(P\) with \(j\le2^{3n/40}\) has \(S=c\tau\). All those \(P\) are acquired in two fixed-rank canonical filtration calls with polynomial-bit arithmetic. This covers all candidates on the input irrespective of which orientations a catalogue supplied. If the invariant ideal \(\mathcal V=(\alpha)I\bar I\) is \(\tau\)-stable and \(j<\exp(n/300)\), they are in fact exactly isometric. The latter condition holds for every canonical unitary input and every quasipolynomial index budget in sufficiently large degree. It concerns any split passing the cost and index tests, rather than asserting existence of such a split.

## The scalar term and physical mean square

Write \(S=t+c\tau\) in the crossed-product coordinates. Both eigenspaces have rank one, so \(c\ne0\) and \(S^2=1\) gives \(\tau t=-t\), \(c\tau c=1-t^2\ne0\). As in the orthogonal calculation, \(P+JPJ^{-1}-1\) is multiplication by \(t\), and each projector domain has index \(j\). Hence \(N_K\operatorname{den}(t)\le j^2\).

In the two slots above each \(E\)-place, express \(S\) in orthonormal physical embedding coordinates by rescaling the two coordinate axes by their positive square roots of weights. Its diagonal entries are \(t_\nu,-t_\nu\), and its off-diagonal entries have product \(1-t_\nu^2\). Summing squared absolute values gives
\[
                     q_0(t)+\operatorname{av}_K|1-t^2|\le Q ,
\]
where \(q_0(t)=\operatorname{av}_K|t|^2\) is the coefficient squared norm. The second summand is positive, including at every place. In particular \(q_0(t)<5/3\). If \(t\) were nonintegral, the sharp denominator inequality \(q_0(t)\log_2 N_K\operatorname{den}(t)\ge n/4\) would apply, since \(1<N_K\operatorname{den}(t)\le 2^{3n/20}\le2^n\). Its left side would be strictly less than \(n/4\). Thus \(t\in O_K\). [Sharp denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

An integral \(t\) of coefficient squared norm less than two is zero or a signed monomial. In the latter case \(\tau t=-t\) makes its exponent odd. Thus \(t^2\) is a primitive \(n\)-th root and \(|N_K(1-t^2)|=4\). Its norm mean gives \(Q\ge1+4^{1/n}>2\), a contradiction. This proves \(S=c\tau\). In particular the two lines are exchanged by \(J\), even on the allowed nonorthogonal inputs.

## A common coefficient lattice for the unknown Hermitian sizes

Set \(C=I/(\tau I)\), \(b=(\tau\alpha)/\alpha\), and write \((c)/C=D_+ /D_-\) in coprime integral parts. As \(c\tau c=1\), \(D_-=\tau D_+\), the ideals are odd and \(ND_-=a\) is the domain index of \(S\), bounded by \(j\). At the dyadic prime there are just two possible residues of \(c\) modulo 2 by the quotient argument in the preceding note. For each one take a global lift \(r\in C\). Form \(\Gamma=\bigoplus_{i=0}^k(2C)^{-i}(Z-r)^i\), using unshifted coefficient squared weights \((k+1)b^i\). Its squared determinant scale is \((k+1)2^{-k}\). The evaluation ideal is contained in \(D_-^{-k}\).

Put \(h=c\bar c/b\). Physical mean-square distortion gives \(\operatorname{av}_K h=Q\); this is the trace of the weighted off-diagonal map \(c\tau\). Also \(h>0,\ \tau h=1/h\). The local squared evaluation norm with coefficient metric \(\Gamma\) and unweighted target is
\[
                 e_\nu=\frac{1}{k+1}\sum_{i=0}^k h_\nu^i
                     \ \le\ \max(1,h_\nu)^k .
\]
Pairing the conjugate logs under \(\tau\) gives \(\operatorname{av}\log^+ h=(1/2)\operatorname{av}|\log h|\). Jensen for \(\cosh\) gives \(\cosh(\operatorname{av}|\log h|)\le\operatorname{av}\cosh(\log h)=Q\). Hence \(\operatorname{GM} e_\nu\le\exp((k/2)\operatorname{arcosh}(5/3))=3^{k/2}\). In the proof of evaluation vanishing, give the target local weights \(1/e_\nu\). This makes evaluation contractive and gives a nonzero rank-one integral evaluation image squared scale at least \(a^{-2k/n}3^{-k/2}\). The source Gram and its first canonical term use only \(C,b,r\); the hypothesized value of \(c\) enters only the proof of this lower bound.

The first semistable term must vanish at every passing \(c\) as soon as
\[
               (k+1)\left(2^{3/20}\frac{\sqrt3}{2}\right)^k<1 .
\]
Some absolute \(k\) works since the base is below one (\(3^{10}<2^{17}\)). Compute a nonzero polynomial from each of the two first terms, factor, verify \(c\tau c=1\), the original \(Q,j\) tests, and form the actual eigenspaces from the verified maps. This gives all the requested orientations in bounded-error \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) time, independently of numerical \(j\). Root and constant-polynomial cases are checked as in the previous note. For an acquired oblique cut the parent energy can have a cross term. Earlier weak-split algorithms describe the pure-child rule on a literal direct product and separate treatment of the remaining affine cosets. [Weak projectors after product restrictions](OBLIQUE_PROJECTORS_AFTER_HALF_FIELD_PRODUCTS.md) · [Finite-defect affine recursion](ALL_COSETS_IN_A_FINITE_DEFECT_HALF_FIELD_RECURSION.md)

## Forcing exact isometry from a small mean distortion

The relative square \(h\) has principal ideal
\[
       (h)= \frac{\mathcal V}{\tau\mathcal V}
                   \frac{D_+\bar D_+}{D_-\bar D_-}.
\]
Put \(\Delta=N_K\operatorname{den}(\mathcal V/\tau\mathcal V)\), where the denominator means the coprime negative ideal part. Then \(N_K\operatorname{den}(h)\le\Delta a^2\); its numerator has the same norm. If \(h\ne1\), set \(T=h+1/h-2\). It is strictly positive everywhere and \(T\ne1\), since \(h+1/h=3\) would put \(\sqrt5\) in \(K\). The denominator ideals of \(T,T-1\) both have norm at most \((\Delta a^2)^2\).

For \(x>0,\ x\ne1\),
\[
              x-\frac78\log x-\frac38\log|x-1|\ \ge\ \frac{27}{20}.
\]
The function tends to infinity at the endpoints of both intervals. Its respective minima are at \(1/2\) and \(7/4\) by differentiation. At the first, the value is \(1/2+(5/4)\log2>27/20\). At the second it is \(7/4-(7/8)\log(7/4)+(3/8)\log(4/3)>27/20\); elementary bounds \(\log2>0.69,\ \log(7/4)<0.57,\ \log(4/3)>0.28\) follow, for example, from the convergent \(2\operatorname{artanh}((x-1)/(x+1))\) series. Take the mean over the embeddings of \(T\). Nonzero integral numerators give
\[
     2(Q-1)=\operatorname{av}T
       \ \ge\ \frac{27}{20}
                -\frac{\tfrac52\log\Delta+5\log a}{n}.
\]
Since \(Q\le5/3\), this excludes \(h\ne1\) whenever \((5/2)\log\Delta+5\log j<n/60\). In particular for \(\Delta=1\) it suffices that \(j<\exp(n/300)\). This condition implies the earlier small-index bound for semilinearity. With \(h=1\) the map \(S\) is an isometry of the physical quadratic space, so the small-glue uniqueness and parity readout of the orthogonal theorem apply. No upper bound on any single conjugate of the putative \(h\) is needed. This differs from correcting a supplied phase by bounding the squared coefficient norm of \(h-1\). [Earlier pointwise and squared-moment conditions](MINIMUM_INDEX_ISOMETRIC_PHASES_IN_THE_OTHER_HALF_FIELD.md#replacing-a-general-involution-on-the-same-domain)
