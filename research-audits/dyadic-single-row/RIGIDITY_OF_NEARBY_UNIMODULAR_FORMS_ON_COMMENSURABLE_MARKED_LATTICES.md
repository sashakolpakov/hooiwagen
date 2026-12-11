# Rigidity of nearby unimodular forms on commensurable marked lattices

Let \(L,E\) be full lattices in the same rational vector space of dimension \(N=rn\). Put \(C=L\cap E\), \(a=[L:C]\), \(b=[E:C]\). On the common space let \(H_0,H_1\) be positive rational symmetric forms, respectively integral unimodular on \(L,E\). The squared determinant scale of the **original** form \(H_0\) on \(E\) is \(g=(a/b)^{2/N}\). Suppose the original form, normalized on the comparison lattice, satisfies
\[
            (1-\epsilon)H_1\preceq H_0/g\preceq(1+\epsilon)H_1,
            \qquad 0\le\epsilon<1.                                      \tag{1}
\]
When using a mark, assume both forms are invariant under the same rational action \(J\) with minimal polynomial \(X^n+1\), for dyadic \(n\). Marked ideal and module neighbors satisfy this when their forms are invariant under the common scalar. The index and rank estimate itself allows arbitrary commensurable ordinary lattices.

## The determinant test

Set \(k=\operatorname{rank}_{\mathbb Q}(H_1-H_0)\) and let \(w=\|H_0^{-1/2}(H_1-H_0)H_0^{-1/2}\|_{\rm op}\) in any real coordinates. If \(k>0\), then
\[
                  1\le a^2 w^k,\qquad
 w\le\max\left(\left|g^{-1}/(1+\epsilon)-1\right|,
                \left|g^{-1}/(1-\epsilon)-1\right|\right).               \tag{2}
\]
Indeed, in an integral basis of \(C\) the polynomial \(\det(tH_0+H_1-H_0)\) has integral coefficients and \(\det H_0=a^2\). Dividing gives the characteristic product \(\prod_{i=1}^N(t+\lambda_i)\) of the real eigenvalues of \(H_0^{-1}(H_1-H_0)\). Its coefficient of \(t^{N-k}\) is nonzero, has absolute value at least \(a^{-2}\), and is bounded above by \(w^k\). The eigenvalue interval follows directly from (1). In particular for a certified \(w\le w_*<1\), a genuinely changed ordinary form has \(k\le 2\log a/\log(1/w_*)\). This concerns the actual rank of the difference on the same physical space.

In the marked case \(H_0^{-1}(H_1-H_0)\) commutes with \(J\). Its image is a \(\mathbb Q(\zeta_{2n})\)-space, so a nonzero difference has \(k\ge n\). Put \(U=\max(a,b)^{2/n}\); both \(a^{2/n}\) and \(a^{2/n}g^{-1}=a^{2(1-1/r)/n}b^{2/(rn)}\) lie in \([1,U]\). Hence
\[
 a^{2/n}w\le\max\{U-1/(1+\epsilon),\ U/(1-\epsilon)-1\}.
\]
If
\[
      \max(a,b)<\left[\min\{1+1/(1+\epsilon),\ 2(1-\epsilon)\}\right]^{n/2},       \tag{3}
\]
then \(a^{2/n}w<1\); (2) rules out every positive marked rank difference. Thus \(H_1=H_0\) on the entire rational space and \(a=b\) by unimodularity on both lattices. For \(\epsilon\le1/5\), indices strictly below \((8/5)^{n/2}\) suffice. When \(a=b\) one can instead use \(g=1\) in (2): a change at \(0<\epsilon<1/2\) requires \(a\ge((1-\epsilon)/\epsilon)^{k/2}\). Along a chain, either directional intersection index of the endpoints is bounded by the product of the corresponding directional indices of consecutive pairs, by intersecting at each intermediate lattice.

For a canonical unitary ideal \(I\) and an ideal neighbor \(E\) this also has a direct scalar description. Write \(C=AI=BE\) for integral ideals \(A,B\) of norms \(a,b\). A marked unimodular form on \(E\) has weight \(\beta>0\) with \((\beta)=(E\bar E)^{-1}=B\bar B/(A\bar A)\). Unless \(\beta=1\), the nonzero integral ideal \((\beta-1)A\bar A\) has norm at least one, reproducing the rank-\(n\) bound. At the indices (3), any nearby marked unimodular metric yielding a split therefore yields the same split of the neighbor in the original coefficient metric. This still allows exact orthogonal neighbors. Earlier results bound indices in terms of the original minimum and the largest block, and give an average ideal-class obstruction even to a single marked split. The present estimate addresses whether a nearby *different* unimodular form can produce the split, for each input and without a minimum hypothesis. [Exact commensurable search and its index bounds](../../COMMENSURABLE_ORTHOGONAL_SVP.md) · [Acquisition of a nearby form on a fixed lattice](FINDING_A_NEARBY_INTEGRAL_MARKED_GRAM_AT_CONSTANT_RELATIVE_ERROR.md)

## A common approximate input

Let an arbitrary positive physical form \(G\) admit two such marked unimodular models \((L_i,H_i)\), with \(g_i=\det(G|_{L_i})^{1/N}\) and \((1-\epsilon)H_i\preceq G/g_i\preceq(1+\epsilon)H_i\). For the pair \(L_0,L_1\) use its actual intersection indices \(a,b\). Then \(g_1/g_0=(a/b)^{2/N}=g\). With \(\gamma=(1+\epsilon)/(1-\epsilon)\), the eigenvalues of \(H_0^{-1}H_1\) belong to \(g^{-1}[1/\gamma,\gamma]\). The same computation bounds \(a^{2/n}w\le\max\{U-1/\gamma,\gamma U-1\}=\gamma U-1\). If \(U<2/\gamma\), all positive-rank changes are excluded. In particular if both models are found within directional indices \(h\) of the same reference lattice, \(h^{4/n}<2(1-\epsilon)/(1+\epsilon)\) guarantees that their forms coincide. This uniqueness condition selects no comparison lattice and supplies no shortest word by itself.

## Exact and asymptotic size checks

* In unary degree \(n\ge2\) let \(L\) be any canonical unitary ideal, \(E=(1+i)L\), and \(H_1=H_0/2\). This comparison is exactly unimodular on \(E\), with \(a=2^{n/2}, b=1, g=2\), and (1) holds with \(\epsilon=0\). The forms differ at the equality endpoint of (3), even if the input's normalized squared minimum is linear in \(n\). Here the change is an overall scalar.
* A genuinely nonscalar unary example at any fixed \(0<\epsilon<1/2\) uses even \(d\ge2\) with \(((d+1)/(d-1))^2\le1+\epsilon\), \(s=(d+\zeta)/(d-\zeta)\), \(E=sL\), \(H_1=q_0/(s\bar s)\) in the notation of weights. More explicitly \(H_1[x]=q_0(x/s)\). The two numerator and denominator ideals are coprime: any shared prime divides \(2\zeta\) and their norms \(d^n+1\) are odd. Thus \(a=b=d^n+1\). At every embedding \(|s|^2\in[(1+\epsilon)^{-1},1+\epsilon]\), so (1) holds with \(g=1\). For \(n\ge4\), \(s\bar s\) varies with the conjugates of \(\zeta+\zeta^{-1}\). These changed metrics exist already at indices exponential in \(n\) at fixed tolerance. Their integral isometry back to \(L\) preserves its minimum and decomposition type.
* In rank two take the coefficient cube \(L=R^2\) and the rational shear \(S(u,v)=(u+v/m,v)\) for an integer \(m\ge2\). Set \(E=SL\), \(H_1[x]=H_0[S^{-1}x]\). Then \(C=R\oplus mR\), \(a=b=m^n\). The two local eigenvalues of \(H_0^{-1}H_1\) are reciprocal and their sum is \(2+m^{-2}\). Thus (1) holds whenever \(m^{-1}\le\epsilon/\sqrt{1+\epsilon}\). The difference has ordinary rank \(2n\); the product of its nonzero eigenvalues in absolute value is \(m^{-2n}=a^{-2}\), attaining the denominator bound in (2). Its operator norm is \((m^{-2}+m^{-1}\sqrt{4+m^{-2}})/2\), so the norm side in (2) is also asymptotically tight as \(m\to\infty\) at fixed dimension. Using the same single plane shear on an ordinary cube and extending by the identity gives the rank-two version without a mark.
