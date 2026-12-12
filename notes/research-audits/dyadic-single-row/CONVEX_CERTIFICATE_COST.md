# The cost of certifying an empty Euclidean ball by convex leaves

Let \(L\subset\mathbb R^D\) be a full-rank lattice, \(\det L\) its covolume, \(g=(\det L)^{2/D}\), and \(\mu=\lambda_1(L)^2\). A convex set is *exterior* at radius \(r\) if it is disjoint from the open ball \(B(0,r)\). Throughout, a leaf pays for the lattice points it represents in the original Euclidean space. All logarithms are natural.

**Convex cover bound.** If \(0<r\le\sqrt\mu\), every cover of \(L\setminus\{0\}\) by exterior convex sets has at least
\[
                    \tfrac12\exp\!\left(\frac{\pi r^2}{2^{2/D}g}\right)
                    \tag{1}
\]
members. For \(D\ge2\), one may require the cover only for \(0<\|x\|\le 2^{1/D}\sqrt{Dg}\) and replace \(1/2\) by \(1/4\).

Let \(\rho_s(A)=\sum_{x\in A}\exp(-\pi\|x\|^2/s^2)\) for a discrete set \(A\), and draw \(X\) from \(L\) with probabilities proportional to these weights. Poisson summation gives
\[
 \rho_s(L)=\frac{s^D}{\det L}\rho_{1/s}(L^*),\qquad
 \rho_s(L-h)\le\rho_s(L).
\]
Indeed translation multiplies dual summands by phases of modulus one. With \(s=2^{1/D}\sqrt g\), the zero dual summand gives \(\rho_s(L)\ge2\). Hence \(\Pr[X\ne0]\ge1/2\). For a unit vector \(u\) and \(t\ge0\), completing the square gives
\[
 \mathbb E e^{t\langle u,X\rangle}
 =e^{s^2t^2/(4\pi)}
   \frac{\rho_s(L-s^2tu/(2\pi))}{\rho_s(L)}
 \le e^{s^2t^2/(4\pi)} .
\]
Putting \(t=2\pi r/s^2\) in Chernoff's inequality bounds the mass of \(\langle u,X\rangle\ge r\) by \(e^{-\pi r^2/s^2}\). Separation from the open ball puts every nonempty exterior convex set in one such closed halfspace, including lower-dimensional and nonclosed sets. A union bound proves (1).

For the finite version, Poisson summation gives \(\rho_{\sqrt2s}(L)/\rho_s(L)\le2^{D/2}\). This ratio is \(\mathbb E\exp(\pi\|X\|^2/(2s^2))\), so the mass outside radius \(s\sqrt D\) is at most \(e^{-(\pi-\log2)D/2}\). The bounded nonzero points have mass at least \(1/4\) for \(D\ge2\).

### Adaptive branching and prior bounds

A tree of adaptive linear splits can choose a different functional at every node. The count still applies if the lattice points to be covered are routed to leaves whose physical convex cells are exterior. A zero leaf may be discarded when it represents no nonzero point in the domain. One can also first exclude zero by the usual signed coordinate disjunction. If a bounding box is given, the finite conclusion applies when it contains the stated finite domain. A proof that fathoms a cell meeting the real ball by a congruence test or by reusing another proof needs a separate accounting. Dadush and Tiwari study branching proofs of integer infeasibility and give other families of bounded polytopes with exponentially large proofs. [Dadush–Tiwari, *On the Complexity of Branching Proofs*](https://arxiv.org/abs/2006.04124)

For a length-approximation factor \(a\ge1\), a purely convex certificate of emptiness at radius \(\lambda_1(L)/a\) costs at least \(\tfrac12\exp(\pi\mu/(2^{2/D}ga^2))\) leaves. On high-minimum unimodular inputs this is exponential in \(D/a^2\), even if the candidate vector is supplied. This statement concerns the lower-bound certificate.

The exponential order in (1) also follows from a classical slab-volume inequality. Given \(M\) exterior sets, take their unit separating normals \(u_i\). The symmetric intersection \(P=\{x:|\langle x,u_i\rangle|\le r\ \forall i\}\) has no nonzero lattice point in its interior. Minkowski's theorem bounds its volume by \(2^D\det L\), using bounded truncations if needed. In particular the normals span and \(M\ge D\). Theorem 1 in Ball–Pajor, attributed there to Carl–Pajor and Gluskin, gives \(\operatorname{vol}(P)^{1/D}\ge c r/\sqrt{1+\log(M/D)}\). Consequently \(M\ge D\exp(c' r^2/g-1)\) for an absolute \(c'>0\). The Gaussian proof gives the explicit exponent in (1) and the finite-domain version. Another consequence of (1) is a lower bound on the number of facets of the Euclidean Voronoi cell. The exterior halfspaces of the facets of \(2\operatorname{Vor}(L)\) avoid \(B(0,\lambda_1(L))\) and cover \(L\setminus\{0\}\), since \(x/2\) ties \(0\) and \(x\) for every lattice point \(x\ne0\). [Ball–Pajor, *Convex bodies with few faces*, Theorem 1](https://arxiv.org/pdf/math/9201203#page=2)

### Depth of ordinary sphere enumeration

Fix any ordered basis and enumerate all suffix assignments whose projected norm is less than \(R\). At depth \(k\) the assignments correspond bijectively to points in the rank-\(k\) lattice \(\Lambda=\pi_W L\), with \(W\) the orthogonal complement of the first \(D-k\) basis vectors. Then \(\Lambda^*=L^*\cap W\). Averaging an open \(k\)-ball of radius \(R/2\) over translated fundamental domains gives a translate with at least \(V_k(R/2)^k/\det\Lambda\) points, where \(V_k\) is the unit ball volume. Subtract any one of those points from the others, including itself, to get that many distinct points of length strictly less than \(R\). Also, balls of radius \(\lambda_1(L^*)/2\) around points of \(\Lambda^*\) have disjoint interiors. Hence
\[
 N_k(R)\ge V_k^2\left(\frac{R\lambda_1(L^*)}{4}\right)^k
          \ge \left(\frac{R\lambda_1(L^*)}{k}\right)^k .
 \tag{2}
\]
The second inequality uses the cube inscribed in the unit \(k\)-ball. The node identity and translated-ball bound appear explicitly in Laarhoven. Hanrot–Stehlé prove stronger worst-case bounds for Kannan's algorithm on particular bases. The project's earlier projection result uses the same translated-ball argument and a different dual determinant estimate for split prime ideals. [Laarhoven, §§3.1–3.2](https://arxiv.org/html/2610.15265v1#S3.SS2) · [Hanrot–Stehlé](https://perso.ens-lyon.fr/guillaume.hanrot/Papers/kannan-final.pdf) · [Earlier projection-enumeration proposition](../../manuscript/src/dyadic-decoding/projection-enumeration.tex)

For \(R\le\lambda_1(L)\), write \(T=R\lambda_1(L^*)\le D\), by Minkowski's cube bound applied to \(L,L^*\). Every integer \(T/4\le k\le T/2\) costs at least \(2^k\) nodes. Thus grouping \(o(T)\) successive coordinates still leaves an exponentially wide boundary if the algorithm explicitly visits every surviving tuple there. For integral selfdual \(L\), the last empty squared grade \(R^2=\mu-1\) gives \(T=\sqrt{\mu(\mu-1)}\). When \(\mu=\Omega(D)\), the conclusion applies to every sublinear block width. Counting nodes here concerns full enumeration, including nodes with no completion.

### Leaves with simultaneous geometric and arithmetic restrictions

Assume \(L=L^*\) and \(\mu\ge\alpha D\) for fixed \(0<\alpha\le1\). Fix an integer \(1\le d\le D\) and set
\[
 m=\max\{2,\lceil(D/d)^{1/4}\rceil\},\qquad
 s=2m/\sqrt\alpha,\qquad
 \varepsilon=\sum_{j\ge1}(2j+3)^D e^{-4\pi D j^2}<1 .
\]
For example \((2j+3)^D\le5^{Dj}\), so the series is bounded by a geometric sum with ratio \(\exp[-D(4\pi-\log5)]\). Let \(\Gamma\le L\) be any additive subgroup, let \(a\in L\), and let \(C\) be exterior at \(r_i>0\), or unrestricted when \(r_i=0\). For the centered Gaussian of width \(s\),
\[
 \Pr[X\in(a+\Gamma)\cap C]\ \le\
 \frac{(1+\varepsilon)\exp(-\pi r_i^2/s^2)}
      {[L:\Gamma+mL]} .
 \tag{3}
\]

To prove (3), put a disjoint open packing ball of radius \(\sqrt\mu/2\) around each point of the shell \(j\sqrt\mu\le\|z\|<(j+1)\sqrt\mu\) in \(L^*=L\), and one more around the origin. All these balls lie inside the ball of radius \((j+3/2)\sqrt\mu\). Volume comparison gives at most \((2j+3)^D-1\) shell points. With \((s/m)^2\mu\ge4D\), Poisson summation on \(mL\) now gives, for every translate \(h\in\mathbb R^D\) and residue \(b\bmod mL\),
\[
 \rho_s(b+mL-h)\le (s/m)^D(1+\varepsilon).
 \tag{4}
\]
After division by \(\rho_s(L)\ge s^D\) each shifted residue has mass at most \((1+\varepsilon)/m^D\) in the normalization needed to complete the square.

The same bound holds even if the shifted weights are normalized by their own total \(\rho_s(L-h)\). To see the difference explicitly, put \(t_j=e^{-4\pi D j^2}\). The relative error in the numerator of (4) is at most \(\varepsilon-\sum_j t_j\) by the packing estimate with the origin removed. The relative error in \(\rho_s(L-h)/s^D\) is at most \(\delta=\sum_j(2j+3)^D t_j^{m^2}\). Since \((1+\varepsilon)(2j+3)^D t_j^{m^2-1}\le1\) termwise for \(m\ge2\), one has \((1+\varepsilon)\delta\le\sum_j t_j\). Dividing the two estimates proves the normalized claim at every shift.

The image of \(a+\Gamma\) in \(L/mL\) occupies exactly \(m^D/[L:\Gamma+mL]\) residues. Complete the exponential square as in (1), retain just those residues, and use (4) at the resulting shift. This bounds the restricted exponential moment by \(e^{s^2t^2/(4\pi)}(1+\varepsilon)/[L:\Gamma+mL]\). Chernoff and separation prove (3), also for \(r_i=0\) by taking \(t=0\). The product in (3) holds without independence of the two restrictions.

**Mixed leaf count.** Suppose a family of leaves covers \(L\setminus\{0\}\). Each leaf either lies in an exterior convex set at \(r^2=\mu-1\), or lies in a coset of a subgroup of rank at most \(D-d\). An affine real subspace of dimension at most \(D-d\) has the latter property on its lattice points. For all sufficiently large \(D\) the number of leaves is
\[
                       \exp\!\big(\Omega_\alpha(d\log(1+D/d))\big).
 \tag{5}
\]
Indeed the Gaussian assigns mass at least \(1-s^{-D}\ge1/2\) to nonzero vectors. A rank-\((D-d)\) subgroup has at most \(m^{D-d}\) residue classes, whether or not it is saturated. Its leaf costs at most \((1+\varepsilon)m^{-d}\). For an exterior leaf use (3) with \(\Gamma=L\). With \(x=D/d\ge1\), one has \(m\le2x^{1/4}\), \(\log m\ge\frac18\log(1+x)\), and \(\sqrt{x}\ge\log(1+x)\). For \(\alpha D\ge2\) these give
\[
 \pi r^2/s^2\ge \pi\alpha^2 d\sqrt{x}/32
       \ge(\pi\alpha^2/32)d\log(1+x).
\]
Summing the two types of leaf mass proves (5). As in the finite-core proof, it already suffices to cover nonzero lattice points of length at most \(s\sqrt D\) at this new width. A finite group of equivalent leaves may be charged by its multiplicity; a description representing unboundedly many leaves in one operation requires its own cost analysis.

### Dyadic examples

For a positive proportion tending to one of the unitary dyadic ideal classes, the canonical lattice has \(\det L=1\), \(L=L^*\), and \(\mu\ge\alpha D\) for a uniform \(\alpha>0\). Thus (1), (2), and (5) apply in the original marked rank-one problem. A different explicitly constructed family of canonical selfdual dyadic ideals has \(\mu\ge D^{c_\epsilon}\) and an exact quantum quasipolynomial algorithm based on two lower-field factors and joint valuation constraints. On that same latter family (1) and (2) force exponentially many leaves or nodes in a positive power of \(D\), even though the arithmetic algorithm finds a shortest vector. The linear-minimum hypothesis for (5) comes from the first family. [Ideal class minimum](../../IDEAL_CLASS_MINIMUM.md) · [Half-class theta coupling and its acquisition algorithm](HALF_CLASS_THETA_COUPLING.md)

### Granting class norms and small-rank integer minima on each branch

Consider one of the canonical selfdual unary ideals \(I=J/\bar J\) with squared minimum \(\mu\ge\alpha D\), satisfying the distance-from-proper-subfields conclusion of the [ideal-class theorem](../../IDEAL_CLASS_MINIMUM.md#distance-from-every-proper-cm-subfield). These properties hold simultaneously outside a proportion \(e^{-\Omega(D)}\) of the unitary classes for large dyadic \(D\). Let \(m_c\) be the least norm of any integral ideal in the inverse ordinary ideal class. Grant its exact value to the algorithm. There is an absolute \(\delta>0\) on these classes such that
\[
                    m_c^{2/D}\le (1-\delta)\mu.                     \tag{6}
\]
Choose a shortest \(x\), put \(h=x\bar x\) and average over embeddings. The distance theorem applied to the rational center \(\mu\) gives \(\operatorname{av}|h-\mu|\ge cD\), while \(\operatorname{av}h=\mu\le D\). The relative entropy of the uniform law with respect to the probabilities \(h_i/(D\mu)\) is \(\log(\mu/\operatorname{GM}(h))\). Pinsker's inequality bounds this below by \(\tfrac12(\operatorname{av}|h-\mu|/\mu)^2\ge c^2/2\). Finally \((x)I^{-1}\) is an integral ideal in the requisite class and \(NI=1\), so \(m_c^{2/D}\le |N x|^{2/D}=\operatorname{GM}(h)\).

Write \(G\) for the physical Gram and \(\mu^\#\) for the squared minimum of its dual. A homogeneous measurement of rank \(j\) has the form \(Q=B^{\mathsf T}AB\), where \(B L=\mathbb Z^j\) in a basis of the image and \(A\) is positive definite. Its nonzero integer floor is \(t=\min_{0\ne z\in\mathbb Z^j}z^{\mathsf T}Az\). Allow the leaf the full floor whenever the measurement is nonzero on the lattice points it covers. All nonzero integer combinations of the rows of \(B\) are dual vectors. If \(\gamma_j\) is the ordinary Hermite constant, the Hermite bound applied twice gives
\[
 (\det A)^{1/j}\ge t/\gamma_j,\qquad
 \det(BG^{-1}B^{\mathsf T})^{1/j}\ge\mu^\#/\gamma_j.
\]
Taking the arithmetic and geometric means of the eigenvalues of \(A^{1/2}BG^{-1}B^{\mathsf T}A^{1/2}\) gives
\[
            t\le\frac{\gamma_j^2}{j\mu^\#}
                      \operatorname{tr}(G^{-1}Q).                  \tag{7}
\]
The cube bound gives \(\gamma_j\le j\). The inequality applies to arbitrary rational kernels and any integral change of coordinates.

A scalar invariant summand of the canonical metric has form \(S_\beta(x)=\operatorname{av}(\beta x\bar x)\) with positive real embedding weights respecting conjugation. Its class-norm floor is \(m_c^{2/D}\operatorname{GM}(\beta)\). This is at most \(m_c^{2/D}\operatorname{tr}(G^{-1}S_\beta)/D\), since the trace ratio is the sum of the embedding weights. Suppose the sum of all the scalar summands and all rank-at-most-\(k\) measurement forms, with arbitrary nonnegative coefficients absorbed into the forms, is bounded above by \(G\) in positive-semidefinite order. By (7) and the shared trace budget their combined floor \(F\) is at most
\[
                     \max\{m_c^{2/D},\,Dk/\mu^\#\}.                \tag{8}
\]
The leaf can choose its forms after seeing the input and the branch. With \(\mu^\#=\mu\), take \(k\le\alpha^2D/2\). Then \(F\le (1-\delta')\mu\) for \(\delta'=\min(\delta,1/2)>0\). In particular, even an unbounded supply of exact small-rank homogeneous SVP values and the true class-norm floor leaves a linear gap below \(b=\mu-1\).

If the remainder of a leaf's lower bound is a floor \(a\) of a residual positive-semidefinite form \(H\) on its whole real convex region \(C\), then \(a+F\ge b\) forces \(q(x)\ge H(x)\ge b-F\) throughout \(C\). The convex bound (1) holds at this smaller common radius regardless of how \(H\) varies across leaves. This applies to the indicated additive certificate and does not assume the computations providing the floors are efficient.

There is also a quantitative test for stronger conditional floors. Allocate another positive-semidefinite form \(S\) to arbitrary sign or congruence restrictions. Only the actual lattice points of the leaf need to satisfy \(S(x)\ge f\). Suppose \(a+f+F\ge b\), all budgets together stay below \(G\), and \(a,f\ge0\). Use physical orthonormal coordinates. When \(a>0\), the convex set \(H^{1/2}C\) avoids the open ball of radius \(\sqrt a\). Its separating unit normal gives \(v\) with \(vv^{\mathsf T}\preceq H\) and \(\langle v,x\rangle\ge\sqrt a\) on \(C\). For \(a=0\) choose \(v=0\). Each covered lattice point satisfies
\[
 X^{\mathsf T} A X\ge b-F,\qquad A=vv^{\mathsf T}+S\preceq {\rm Id},
 \qquad \operatorname{tr} A\le1+\tau,\quad \tau=\operatorname{tr}(G^{-1}S)
\]
where the last trace uses the original basis. For a centered lattice Gaussian of width \(s\) and an independent standard normal \(Z\), the identity
\[
 e^{\pi X^{\mathsf T}A X/(2s^2)}
 =\mathbb E_Z e^{(\sqrt\pi/s)\langle A^{1/2}Z,X\rangle}
\]
and the linear exponential-moment bound used in (1) imply
\[
 \mathbb E_X e^{\pi X^{\mathsf T}A X/(2s^2)}
 \le \det({\rm Id}-A/2)^{-1/2}\le 2^{\operatorname{tr}(A)/2}.
\]
The last inequality follows from convexity of \(-\log(1-t/2)\) on \([0,1]\) and its endpoint values. Hence the probability of a leaf is at most
\[
              2^{(1+\tau)/2}\exp(-\pi(b-F)/(2s^2)).               \tag{9}
\]
Use \(s=2^{1/D}\) on the selfdual inputs. If the conditional forms have \(\tau=o(D)\) on every leaf, the explicit leaf count remains exponential. This includes arbitrary conditional floors of joint rank \(o(D)\). Large-rank conditional forms can also enter (9), which charges their trace. An individual rank-one floor for an affine residue can be arbitrarily larger than its homogeneous nonzero floor, so (7) cannot be used for that purpose. A full-dimensional arithmetic computation can escape the bounds above. In particular they neither decide the minimum nor give a complexity lower bound for general marked-Gram algorithms.

### Low-rank measurements conditioned on a common finite-index coset

The integer floors of many measurements may use the same congruence, even when their images together see all \(D\) coordinates. Let one leaf use the guard \(t+K\), where \(K\subseteq L\) has index \(H_0\). Put
\[
 j=1+\lceil\log_2 H_0\rceil,\qquad \ell^2=\mu^\#/(4j),\qquad j\le D.
\]
In physical orthonormal coordinates write each conditioned measurement as \(Q_i=T_i^{\mathsf T}T_i\), of rank at most \(k\), with its nonnegative weight absorbed into \(T_i\). Its kernel is rational with respect to \(L\). Grant the exact squared-norm floor \(m_i\) on \(T_i(t+K)\), optionally excluding zero if \(T_ix\ne0\) on the covered points. Any lower bound valid on this whole image under the same convention also suffices.

**A common exceptional subspace.** There is a space \(F\) of dimension less than \(j\), spanned by vectors of \(K^*\), such that for \(U=F^\perp\) every nonzero vector in \((K\cap U)^*\) has length at least \(\ell\). Here the dual is taken in \(U\). Start with \(F=0\). Whenever the projection of \(K^*\) onto \(F^\perp\) has a nonzero vector shorter than \(\ell\), take a lift in \(K^*\) and adjoin it to the span. These projected groups are lattices because \(F\) is spanned by vectors of \(K^*\). If \(j\) lifts were taken, their integer span would have covolume less than \(\ell^j\) by Gram–Schmidt. Its intersection with \(L^*\) has index at most \([K^*:L^*]=H_0\), rank \(j\), and squared minimum at least \(\mu^\#\). Hermite's bound gives covolume at least \((\mu^\#/\gamma_j)^{j/2}\), contradicting \(\gamma_j\le j\) and \(H_0<2^j\). At termination \((K\cap U)^*=\pi_U K^*\) by duality of rational sections and projections. Only existence of \(F\) is used.

**Pricing an image of the fiber.** Write \(Y_i=T_iU\), let \(P_i\) be orthogonal projection onto \(Y_i\), and set \(D_i=(1-P_i)T_i\). For a covered point \(x\), the entire fiber \(x+(K\cap U)\) lies in the guard. Each image in that fiber has component \(D_ix\) in \(Y_i^\perp\). Its varying component runs over a translate of \(M_i=T_i(K\cap U)\), a full lattice in \(Y_i\) by rationality of the kernel. If \(Y_i\ne0\) and \(0\ne z\in M_i^*\), the adjoint \((T_i|_U)^{\mathsf T}z\) is nonzero and lies in \((K\cap U)^*\). Euclidean covering transference therefore gives
\[
 \rho(M_i)\le\frac{\dim Y_i}{2\lambda_1(M_i^*)}
            \le\frac{k\|T_i|_U\|_{\rm op}}{2\ell},
\]
where \(\rho\) denotes covering radius. [Banaszczyk, Theorem 2.2](https://doi.org/10.1007/BF01445125)

Round the varying component to length at most \(\rho(M_i)\). If the full image is then zero and zero is forbidden, \(D_ix=0\) and the translate in \(Y_i\) equals \(M_i\). Use a shortest nonzero point of \(M_i\), of length at most \(2\rho(M_i)\) by the midpoint bound. If \(Y_i=0\), the fixed image \(D_ix=T_ix\) itself satisfies the applicable convention. Orthogonality gives, for every covered \(x\),
\[
 m_i\le\|D_ix\|^2+\frac{k^2}{\ell^2}\operatorname{tr}Q_i .       \tag{10}
\]
The rounded lattice point may be different for each \(i\). It supplies an upper bound on that individual floor.

**Combining the floors.** The form \(S_{\rm low}=\sum_i D_i^{\mathsf T}D_i\) has rank less than \(j\) because every \(D_i\) vanishes on \(U\), and \(S_{\rm low}\preceq\sum_iQ_i\). Suppose the leaf earns a real floor \(a\ge0\) on its whole convex region from a positive-semidefinite residual form, homogeneous and class-norm floors as in (8), and the conditioned floors just described. All allocated forms together, including the residual, must be bounded above by the physical identity. If the homogeneous measurements have rank at most \(k_0\), every leaf certifying \(b\) satisfies
\[
 a+x^{\mathsf T}S_{\rm low}x\ge b-F_{\rm eff},\qquad
 F_{\rm eff}=\max\{m_c^{2/D},\ Dk_0/\mu^\#,\ 4Dk^2j/\mu^\#\}
 \tag{11}
\]
on its covered lattice points. Omit the first or second entry in the maximum if that type of floor is absent. Indeed (8) and (10) each charge the scalar part of their bound to the trace of their own forms, and those traces sum to at most \(D\). The residual and \(S_{\rm low}\) remain within the same positive-semidefinite budget. Equation (9), with \(\tau=\operatorname{tr}S_{\rm low}\le j-1\), bounds the mass of this leaf by \(2^{j/2}\exp[-\pi(b-F_{\rm eff})/(2s^2)]\). On the high-minimum selfdual inputs of (6), exponentially many leaves are required at \(b=\mu-1\) if \(k_0=o(D)\) and \(k^2(1+\log H_0)=o(D)\) uniformly across leaves.

The coset may have any translate. A further restriction on the real convex region can contribute to the real residual floor. To use (10) for arithmetic pricing, the eligible image must still contain the image of the full common coset, subject to the stated possible removal of zero. A minimum computed only on the intersection with an additional affine slice, or on an arbitrary narrower image, needs a separate bound. A prescribed sign on a rank-one measurement can be kept directly as a convex restriction. For \(Q_i(x)=a_i\lambda_i(x)^2\) on sign \(\epsilon_i\), an earned floor is exactly the halfspace \(\epsilon_i\sqrt{a_i}\lambda_i(x)\ge\sqrt{m_i}\) on the covered points. Intersecting these halfspaces with the real leaf makes all such floors valid throughout the refined region.

Allowing arbitrary indices and arbitrary exact linear equalities also admits a bound. On each leaf with an unrestricted-index common coset, exact squared-norm minima of all its rank-at-most-\(k\) linear images still require \(\exp(\Omega(D/(k+1)))\) leaves in this certificate model on the same high-minimum ideals. A proof uses the mass of the coset together with an error bound for simultaneous accounting of the separate minima. [Arbitrary-index affine guards](AFFINE_GUARD_FLOORS.md)
