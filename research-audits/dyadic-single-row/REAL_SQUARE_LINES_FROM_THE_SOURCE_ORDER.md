# Listing real square lines from the original unary ideal

Alexander Kolpakov

Let \(K=\mathbb Q(\eta)\) with \(\eta\) a primitive \(2N\)-th root, \(N\ge4\) dyadic. Write \(E=K^+\), \(m=[E:\mathbb Q]=N/2\), choose \(\xi^2=\eta\), and put \(F=\mathbb Q(\xi)^+\), of degree \(N\). The input is a fractional \(O_K\)-ideal \(I\) in the physical metric \(q(Y)=\operatorname{av}_E(\alpha Y\bar Y)\), \(\alpha\in E\) totally positive. A unary marked Gram suffices by scalar-orbit and trace-pairing coordinates. Use \(g(P)=\operatorname{covol}(P)^{2/\operatorname{rank}_{\mathbb Z}P}\) and \(g_I=(N_K I)^{2/N}\operatorname{GM}_E(\alpha)\).

Compute \(H=[I+\bar I:I]\). Fix a rational \(c<2\cdot3^{8/27}\), \(c>0\). The algorithm acquires a list of original **\(E\)-lines** from the input in bounded-error expected quantum \(2^{O_c(\log^2(2N))}\operatorname{poly}(\beta)\) bit time. For any nonzero \(Y\in I\), put \(t(Y)=\operatorname{GM}_E(\alpha Y\bar Y)/g_I\). The list contains the line of at least one original rotation \(\eta^jY\) whenever
\[
 \frac{3\sqrt3}{2}\,2^{-3/N}(1+3^{-m})^{2/m}
             H^{2/N}t(Y)^2\ \le\ c .                                      \tag{1}
\]
The algorithm does not need \(Y\), \(t(Y)\), a center, or a prescribed magnitude profile. Optimization on the resulting lines has a separate cost given below. Prior phase decoders also find small-cofactor original lines. The criterion here uses the actual additive lattice of squares and a real rank-two projective list. It does not improve the earlier general cofactor threshold. [Earlier phase-based line acquisition](REAL_CUT_PHASE_AND_CIRCLE_DESCENT.md#the-actual-real-line-and-two-ways-to-find-its-phase) · [Real projective list and its cutoff](REAL_PROJECTIVE_FROBENIUS_CIRCLE_DESCENT.md)

## The additive lattice used for the search

Write \(s=\xi+\xi^{-1}\), \(d=2+s\), \(A=T(I)\), where
\[
     T(Y)=\frac{Y+\xi\bar Y}{1+\xi},\qquad W(Y)=d\,T(Y)^2 .
\]
Here \(T:K\longrightarrow F\) is \(E\)-linear and carries \(O_K\) bijectively to \(O_F\). Multiplication by \(s\) corresponds to \(Y\mapsto (1+\eta)\bar Y\). Since \(O_F=O_E+s O_E\), the \(O_F\)-ideal \(J=O_F A\) equals \(T(I+\bar I)\). Indeed \(1+\eta\) is a unit away from two and \(I,\bar I\) agree locally at the dyadic prime. Thus \([J:A]=H\), \(N_F J=(N_K I)/H\), and \(N_F d=2\). These identities apply to fractional ideals. [Realification, integrality and original norm](ONE_MAGNITUDE_PROFILE_FOR_THE_ORIGINAL_WORD.md#direct-recovery-up-to-sign)

Use the smaller lattice
\[
     D=dV,\qquad V=\operatorname{span}_{\mathbb Z}\{a^2:a\in A\}.
\]
An ordinary integral basis \(a_i\) gives generators \(a_i^2,2a_i a_j\) for \(V\). HNF constructs it without factoring. In fact \(V\) is stable under \(O_E\), and
\[
                          [J^2:V]=2^m H .                                \tag{2}
\]
At an odd prime of \(E\), polarization gives \(V=A^2\) locally, where \(A^2\) denotes the additive span of all products. Divide by a local generator of \(J\). The resulting module in \(O_F\) contains a unit. In a split fiber each of the two residue-coordinate kernels is a proper subspace, and the union of two proper subspaces cannot cover the reduction of the module. In a field fiber generation of \(O_F\) already gives a unit. Divide by this unit as well. The module now contains \(O_E\), and projecting onto the second coefficient in the basis \(1,s\) shows it is \(O_E+\mathfrak q^e s O_E\) locally for some \(e\ge0\). This is an order, so the local index of \(A^2\) in \(J^2\) equals the local index of \(A\) in \(J\). At two, \(A=J\) locally, and one can remove a local generator. The square span contains \(2O_F\) by polarization. In \(O_F/2=\mathbb F_2[s]/(s^N)\), squares form precisely the image of \(O_E/2=\mathbb F_2[s^2]/(s^N)\). Its index is \(2^m\) and its inverse image is \(O_E\)-stable. This proves (2) and the claimed stability at every prime.

## One rotation with a short square line

At a real embedding of \(E\), denote the two values of \(v\in F\) by \(v_+,v_-\). Give \(D\) the normalized trace of the binary forms
\[
    Q_\sigma(v)=\frac{\alpha_\sigma^2}{32}
                   \big((v_++v_-)^2+3(v_+-v_-)^2\big).
\]
The sums and squared differences are in \(E\); the Gram is rational and computed by trace. Relative to the unweighted local form \((v_+^2+v_-^2)/2\), its determinant square root is \(\sqrt3\,\alpha_\sigma^2/8\). In normalized trace, the real dyadic ring of degree \(a\) has squared scale \(2^{1-1/a}\), from its orthogonal basis of \(1\) and paired powers. Consequently \(g(O_F)/g(O_E)=2^{1/N}\). Combining these factors with \(N_F d=2\), (2), and \(N_FJ=N_KI/H\) gives
\[
                 \frac{g(D)}{g(O_E)}
                     =\frac{\sqrt3\,2^{3/N}}{4H^{2/N}}\,g_I^2.          \tag{3}
\]

For \(h=Y\bar Y\), the two real values of \(W(\eta^jY)\) are \(2h_\sigma(1\pm\cos\theta_{\sigma,j})\). As \(j\) ranges over \(0,\ldots,m-1\), the phases \(e^{2i\theta_{\sigma,j}}\) are a fixed unit scalar times all \(m\)-th roots of unity, since \(\eta^4\) has order \(m\) at every embedding. Thus
\[
 Q_\sigma(W(\eta^jY))=\tfrac12(\alpha_\sigma h_\sigma)^2
                                    (1+3\cos^2\theta_{\sigma,j}).
\]
The identity \(1+3\cos^2\theta=|(3+e^{2i\theta})/2|^2\) bounds the geometric mean of the last factor over \(j\) by \((9/4)(1+3^{-m})^{2/m}\). Average logarithms over both \(j\) and \(\sigma\). At least one common \(j\) gives this bound on its geometric mean over the real places. The saturated line of \(W_j=W(\eta^jY)\) contains \(O_EW_j\), whose squared scale is \(g(O_E)\operatorname{GM}_E Q_\sigma(W_j)\). Dividing by (3) proves (1). All rotations still lie in \(I\) and have the original grade.

## Lifting the lines and paying for their minima

Run the cited real projective algorithm on the constructed \(O_E\)-module \(D\) of rank two, retaining all saturated lines of squared scale at most \(c\,g(D)\). For a returned line \(\rho E\) with \(\rho\ne0\), put \(a=\rho/d\) and let \(\tau\) be the nonidentity element of \(\operatorname{Gal}(F/E)\). If \(T(Y)^2\in aE\), then \(\theta=T(Y)/\tau T(Y)\) satisfies \(\theta^2=a/\tau a\). Factor this quadratic over \(F\). For each of its at most two roots, solve \(v=\theta\tau v\) by rational linear algebra. A nonzero solution space is one \(E\)-line since the ratio of two solutions is fixed by \(\tau\). Apply \(T^{-1}\), intersect with the original \(I\) by HNF, and retain the original Gram. The degree, field operations, intersections, and bit heights incur polynomial cost per returned line.

Let \(P=I\cap Ey\) be such a section and write \(J_y=\{b\in E:by\in I\}\). Its intrinsic real scale is
\[
   g^*(P)=g(P)/g(O_E)=(N_E J_y)^{2/m}\operatorname{GM}_E(\alpha y\bar y)
             \ \ge\ g_I ,
\]
because \((y)J_y O_K/I\) is integral. At any supplied cap \(B\le c' g^*(P)\) with fixed rational \(0<c'<2\cdot3^{8/27}\), the real unary algorithm lists the whole physical section through \(B\) in expected quantum quasipolynomial time. For an unrestricted section one may instead compute its least nonzero word by exact ordinary SVP in \(2^{O(m)}\operatorname{poly}(\beta')\) time for its written bit length \(\beta'\). Charge either call for each attempted section, including false ones. Exact original repricing gives a global minimum whenever (1) holds for a shortest word and its resulting section is solved. Skipping expensive sections preserves this guarantee only if a winning section still passes the chosen budget. [Real unary completion](REAL_PROJECTIVE_FROBENIUS_CIRCLE_DESCENT.md#tower-cost-and-a-fixed-sequence-of-conjugates) · [Exact ordinary SVP](https://doi.org/10.1137/100811970)

## A nonprincipal case

Take \(N=4096\), \(p=65537\), \(P=(p,\eta-6561)\), and \(I=P^{-1}\) with \(\alpha=1\). The split prime is distinct from its conjugate and the earlier norm-one gap proves \(P\) nonprincipal. Each nonzero residue of \(I/O_K\) has distinct positive absolute centered coefficient numerators, by the exact order \(2N\) of \(6561\bmod p\). Its squared coefficient cost is at least \(N(N+1)(2N+1)/(6p^2)>5\). The roots in \(O_K\) therefore give precisely the first shell of grade one. [Prime, order, nonprincipality and residue argument](NEARBY_NORM_ONE_GENERATORS_AND_THE_RADIUS_TWO.md#a-nonprincipal-example-beyond-the-earlier-cutoff)

Here \(H=p\), \(g_I=p^{-2/N}\), and \(t(Y)=p^{2/N}\) for each first word. The left side of (1) is less than \(2.65\). For instance \(3\sqrt3/2<2.6\), \(p^{6/N}<1.018\), and \((1+3^{-2048})^{2/2048}<1.001\). Choose \(c=8/3\), which lies below \(2\cdot3^{8/27}\). The input contains \(1\), giving cap \(B=1\); every returned section has \(B/g^*(P)\le p^{2/N}<1.006\). Thus the unseeded line search and all terminal searches have the stated quasipolynomial cost on this example. Multiplying the ideal by any nonzero \(\gamma\in O_E\) and replacing the weight with \(\gamma^{-2}\) preserves \(H,t,\mu,g_I\) and the class. This allows dense coefficients for the first words, with the same cap and the same analysis. The example does not supply a bound on (1) or on terminal costs for arbitrary ideals and metrics.
