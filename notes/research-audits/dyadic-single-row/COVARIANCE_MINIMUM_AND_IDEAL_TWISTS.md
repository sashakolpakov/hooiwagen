# What the Hermitian covariance minimum measures

Let \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge2\) dyadic. A full projective \(R\)-module \(L\subset K^r\) carries a positive invariant metric \(q(x)=\operatorname{av}(x^\dagger Hx)\). Here \(\operatorname{av}\) is the average over embeddings. Write \(\mu(L)\) for its squared minimum and \(\tau(C)=\operatorname{av}\operatorname{tr}(HC)\) for the cost of a Hermitian matrix. A vector \(x\) gives \(C=xx^\dagger\) at cost \(q(x)\).

Consider two lower bounds on \(\mu(L)\).

* \(m_{\rm psd}\) minimizes \(\tau(C)\) over nonzero totally positive semidefinite Hermitian tensors in \(L\otimes_R\bar L\), in the matrix representation \(u\otimes\bar v\mapsto uv^\dagger\).
* \(m_{\rm loc}\) also imposes field rank one and requires a factor \(C=x_vx_v^\dagger\) in the actual module at every finite place of \(F\) and in the ambient space at infinity.

Both minima exist. The tensor lattice is discrete, and positivity and the trace bound bound all its entries in each embedding. The determinant argument below extends the quartic proof to arbitrary projective modules. [Quartic precursor](../../QUARTIC_HERMITIAN_TRACE.md)

## A sharp worst-case bound independent of module rank

Let \(s\) be the field rank of an eligible tensor, \(W=\operatorname{im}_K C\), and \(V_W\) the real covolume of \(L_W=W\cap L\) in its induced metric. Then
\[
 \tau(C)\ge sV_W^{2/(ns)},\qquad
 \mu(L)\le\frac{\gamma_{ns}}s\,\tau(C),
\]
where \(\gamma_d\) is the ordinary Hermite constant. Consequently
\[
 m_{\rm psd}\le m_{\rm loc}\le\mu(L)
 \le\max_{1\le s\le r}\frac{\gamma_{ns}}s\,m_{\rm psd}\le n\,m_{\rm psd}.
\]
For \(m_{\rm loc}\) the upper factor can be taken to be \(\gamma_n\).

Choose a field basis \(E\) for \(W\), written as a column matrix. Put \(B=E^\dagger H E\) and let \(J=\bigwedge_R^s(E^{-1}L_W)\) be the determinant ideal, where \(E^{-1}\) denotes inverse on the image. The normalized coefficient metric gives \(R\) covolume one. Changing the coordinate lattice contributes \(N_K(J)\), and each conjugate pair of embeddings contributes the volume factor \(\det B_\sigma\). Hence \(V_W=N_K(J)N_F(\det B)\).

Write \(C=EAE^\dagger\). Since \(L_W\) is saturated and \(R\) is Dedekind, it is a projective summand of \(L\). Applying a retraction on both tensor factors fixes \(C\). In every local basis of \(E^{-1}L_W\), the coefficient matrix of \(A\) is therefore integral. Taking determinants gives \(\det A\in J\bar J\), so \(N_F(\det A)\ge N_K(J)\).

At each complex place, the \(s\) positive eigenvalues of \(H_\sigma^{1/2}C_\sigma H_\sigma^{1/2}\) have product \(\det A_\sigma\det B_\sigma\). Arithmetic–geometric mean on these eigenvalues and across the \(n/2\) places yields the lower bound for \(\tau(C)\). Hermite's inequality on \(L_W\) gives a word of squared length at most \(\gamma_{ns}V_W^{2/(ns)}\). Minkowski's cube bound gives \(\gamma_d\le d\). A supplied tensor determines \(W,L_W\) by field and integer linear algebra. Finding the Hermite-bounded word there still incurs the search cost.

The order \(n\) is attained already on free canonical two-track dyadic graphs with polynomial written input length. Their true minimum can be \(\Omega(n)\) times the trace of a supplied rank-one tensor with integral factors at every finite place. Some have \(2^{\Omega(n)}\) such tensors strictly below the first shell, all on its actual field line. The matching lower and upper bounds thus apply to both relaxations. [Construction and exact degree-32 replay](HERMITIAN_COVARIANCE_GAP.md)

## Exact description using ideal twists

Call a fractional ideal \(U\) unitary if \(U\bar U=R\). Keep the metric fixed when replacing \(L\) by \(UL\). The set of rank-one locally factorizable tensors is exactly
\[
        \{xx^\dagger:0\ne x\in UL,\ U\bar U=R\}.
\]
Consequently \(m_{\rm loc}=\min_{U\bar U=R}\mu(UL)\).

Locally choose a norm-one generator of \(U\). At conjugation-fixed primes its valuation is zero, so choose one. At a split pair choose generators with opposite conjugate valuations whose product after conjugation is one. Dividing \(x\in UL\) by these generators gives local factors in \(L\).

Conversely, write \(C=tww^\dagger\) with \(w\in K^r\) and \(t\in F\) totally positive. Local solubility implies that \(t\) is a norm everywhere from the quadratic extension \(K/F\). The Hasse norm theorem gives \(z\in K^\times\) with \(z\bar z=t\). Put \(x=zw\). At every finite place a given integral factor differs from \(x\) by a norm-one local scalar \(s_v\), by comparison of a nonzero diagonal entry and its column. This works also in the split product algebra. Almost everywhere \(x\) is already integral in \(L\), so take \(s_v=1\) there. The ideals \(s_v^{-1}R_v\) give a unitary fractional ideal \(U\), and \(x\in UL\). [Hasse norm theorem for cyclic extensions](https://doi.org/10.1112/blms.12978)

There is an explicit operation for a **supplied** locally factorizable tensor. Compute \(I=\{a\in K:aw\in L\}\) and factor the integral ideal \(D=(t)/(I\bar I)\). Choose an integral ideal \(J_0\) satisfying \(J_0\bar J_0=D\), by choosing one side of each split pair and half the exponent at every fixed prime. The local factor hypothesis guarantees the requisite even exponents there. With \(B_0=I J_0\), one has \(B_0\bar B_0=(t)\) and \(B_0w\subseteq L\). The module \(B_0^{-1}L\) with metric \(tH\) contains the explicit word \(w\) of cost \(\tau(C)\). Multiplication by \(z\) identifies this output with \(UL\) for \(U=(z)B_0^{-1}\). Constructing the output only needs ideal arithmetic and quantum factoring, with polynomial bit cost. The isometry used in the proof need not be computed.

For every field subspace the covolume of its saturated lattice is unchanged under \(L\mapsto UL\), since \(N_K(U)=1\). The canonical filtration's field subspaces and slopes therefore agree throughout the twist family: its extremal subspaces are scalar-stable by uniqueness and the root-of-unity isometry. For \(L=A/\bar A\) with coefficient metric, \(m_{\rm loc}=1\): its twist by \(L^{-1}\) is \(R\), and every such twist has integral Hermitian values of positive integer mean on nonzero words. Some original \(L\) have minimum of order \(n\). [Class and minimum bounds](../../IDEAL_CLASS_MINIMUM.md)

## Factoring a supplied real tensor

Restrict scalars to \(F\) in the actual lattice and retain its integral membership conditions. Its field rank is \(2r\). For a supplied nonzero totally positive semidefinite symmetric \(F\)-matrix \(D\) of rank one, choose a nonzero diagonal entry \(a\). Dividing its column by \(a\) gives \(u\) with \(D=a uu^{\mathsf T}\). Factor \(Z^2-a\) over \(F\). If it has roots, the only field vectors with this outer product are \(\pm\sqrt a\,u\). Check lattice membership in the written basis. This decides the global integral lift of a supplied real tensor in polynomial bit time. Local factors at all places imply success: a nonsquare defines a quadratic extension with a nonsplit finite prime, and when \(a\) is a global square the local choices differ only by signs. [Number-field polynomial factorization](https://ir.cwi.nl/pub/2541/2541D.pdf) · [Chebotarev's theorem](https://www.jmilne.org/math/CourseNotes/ANT.pdf)

The complex covariance \(xx^\dagger\) loses the common phase of the coordinates of \(x\). Its restriction as a linear operator has real-field rank two. A real rank-one outer product retains enough information to determine the word up to sign. Acquiring those entries for an actual minimum remains open. Lifting an arbitrary prescribed complex moment can entail a hard ideal allocation under polynomial advice; the known reduction uses profiles above the shortest range. [Two-orbit allocation and its cofactor limit](../../TWO_ORBIT_PRESCRIBED_NORM_HARDNESS.md)
