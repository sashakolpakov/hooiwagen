# Rational carry projections of a dyadic graph

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\), with dyadic \(n\ge2\), and let \(K\) be its fraction field. Write \(q_0\) for squared coefficient norm, \(i=X^{n/2}\), and \(q_w(v)=n^{-1}\sum_\sigma w_\sigma|\sigma v|^2\). In the scalar graph \(y=Hx\bmod QR\) the input consists of integral \(H\) and binary-written dyadic \(Q\ge2\); the physical cost is \(q_0(x)+q_0(y)\). The following algorithm searches the true first grade on any input. At a prescribed spherical search budget \(k\ge1\) it also **acquires every qualifying direction at its own line incumbent**, up to the choices of unit and common scaling described below. Both operations allow nonprincipal ideals. At the end we give inputs on which no rational direction meets logarithmic budgets, even at the true first grade.

## Exact projection and integral completion

Choose \(D,P\in R\), \(D\ne0\), and a fixed integral representative of \(H\). Set \(E=DH-QP\), \(A=D\bar D+E\bar E\). For \(z=(Hx-y)/Q\), the integral carry is \(c=Dz-Px\). Its full image is the ideal \(I=DR+PR\), and the possible first coordinates above \(c\) satisfy \(Px+c\in DR\). When this condition is soluble, the fiber is \(x_c+J\) with \(J=(DR:PR)\cap R\). Indeed the condition uniquely determines integral \(z\) and hence \(y\). HNF computes both ideals, tests a proposed carry, and finds a particular lift. The physical energy, by complex completion of the square at each embedding, is exactly

\[
       q_{A/(D\bar D)}\!\left(x-\frac{Q\bar E c}{A}\right)
           + Q^2 q_{1/A}(c).
\]

Let \(\alpha,\beta\in\mathbb Z[i]\) generate the Gaussian coefficient contents of \(I,J\), respectively, using the basis \(1,X,\ldots,X^{n/2-1}\) over \(\mathbb Z[i]\). Compute them by Euclidean gcd on integral bases, without principal generators of the ideals. At physical cap \(B\), put

\[
 k_c=\frac{B\max_\sigma A_\sigma}{Q^2|\alpha|^2},\qquad
 k_x=\frac{4B}{|\beta|^2}\max_\sigma\frac{|\sigma D|^2}{A_\sigma}.
\]

Enumerate \(c/\alpha\in R\) with \(q_0(c/\alpha)\le k_c\), testing actual membership in \(I\). Given one integral \(x_c\), round every ordinary coefficient of \((Q\bar E c/A-x_c)/\beta\) to its nearest integer, forming \(v\in R\). Every affordable solution has \(x=x_c+\beta(v+u)\), \(q_0(u)\le k_x\). This follows from \(|u_j|\le2|u_j+v_j-t_j|\) at the rounded target \(t\). Enumerate these corrections, including both tied choices through the bound, check the actual congruence, remove the zero pair, and reprice. The combined true ellipsoid also gives \(q_0(c/\alpha)/k_c+q_0(u)/k_x\le1\) for \(B>0\). Positive spectral extrema and their comparison to rational bounds are computable by rational matrix algebra and univariate real-root isolation in polynomial bit cost. Constant-factor rational overbounds suffice for enumeration. All origins and centers have polynomial bit size in the written data and cap.

The work is \((2n+1)^{O(1+k_c+k_x)}\operatorname{poly}(\mathrm{bits})\), including rejected fibers: integer words of squared coefficient norm at most \(s\) are sums of at most \(\lfloor s\rfloor\) signed coordinate units. The word \((D,E)\) supplies a squared line incumbent \(B_0=q_0(D)+q_0(E)=\operatorname{av}_\sigma A_\sigma\). A smaller checked incumbent can be used. For a supplied direction one can instead double the integral cap from one until finding a nonzero word, then take the least returned cost. All such caps are at most \(2\mu\), where \(\mu\) is the true first grade. Earlier determinant searches used Gaussian divisibility and bounded corrections on a named direction. The two spectral factors above keep the projection and physical completion scales separate even for a dense residual multiplier. [Exterior fiber search](GAUSSIAN_EXTERIOR_FIBER_SEARCH.md) · [Best Gaussian rows](BEST_GAUSSIAN_ROWS_ON_DYADIC_MODULES.md)

## Recognizing small budgets without scanning numerical denominators

Normalize \(D,P\) by their common Gaussian coefficient content, which is exactly \(\alpha\) since ring rotations only permute and rotate the Gaussian coefficient sites. This leaves the line, \(J\), and the two budgets at a fixed cap unchanged; it reduces the line incumbent by \(|\alpha|^2\). Below \(\alpha=1\) and \(B_0\) denotes this normalized incumbent. Assume some direction satisfies \(k_c,k_x\le k\) at \(B_0\). If \(Q\le4\sqrt{k}\), the ordinary axis of cost \(Q^2\le16k\) already gives a complete signed-coefficient search. Take \(Q>4\sqrt k\).

If the small-modulus branch also requires the directions themselves, a qualifying normalized pair satisfies \(B_0^2\le Q^2 k_c\le Q^2k\), since \(\operatorname{av} A\le\max A\). Hence \(Q\le4\sqrt k\) gives \(B_0\le4k\). Enumerate \((D,E)\) through that squared coefficient cap, compute \(P=(DH-E)/Q\) when integral and test the budgets. This costs the same order as the direct search.

Because \(D\in J\), write \(D=\beta d\) with \(d\in R\). From the second radius,

\[
 q_0(d)\le (\operatorname{av} A)\max_\sigma |\sigma d|^2/A_\sigma=k_x/4.
\]

Enumerate all such sparse \(d\), allowing the larger bound \(k\). Gaussian scaling cannot remove an occupied Gaussian site, so a genuinely dense denominator cannot pass a small correction budget at this incumbent. Its binary coefficient heights can nevertheless be arbitrarily large. The numerator \(P\) can be dense.

For the correct \(d\), write the \(n/2\) Gaussian coefficients of \(dH/Q\) as \(h_j\), and those of \(P\) as \(p_j\). The minimal common Gaussian denominator of the vector \((p_j/\beta)_j\) is \(\beta\), up to a unit: any common Gaussian prime divisor of \(\beta\) and all \(p_j\) would contradict normalization of \(D,P\). Since \(q_0(D)\ge|\beta|^2\) and \(B_0^2/Q^2\le k_c\), every coefficient satisfies

\[
  |\beta|^2 |h_j-p_j/\beta|
       \le |\beta|\sqrt{q_0(E)}/Q\le B_0/(2Q)\le\sqrt{k}/2.
\]

Here is a deterministic simultaneous denominator list. For any \(C\ge1\), list a superset of the minimal Gaussian denominators of simultaneous approximations with error at most \(C/|\beta|^2\) per coordinate. A nonexact coordinate forces \(|\beta|\le CQ\) by the nonzero Gaussian integer \(Q(\beta h_j-p_j)\); for an exact vector its minimal common denominator divides \(Q\). For each dyadic \(L\le |\beta|<2L\), list at each coordinate all distinct reduced Gaussian fractions of denominator magnitude at most \(2L\) in the disk of radius \(C/L^2\) about \(h_j\). Distinct such fractions are separated by at least \(1/(4L^2)\), giving \(O((1+C)^2)\) per disk.

The disk lists can be constructed in polynomial bit time in \(C,\log Q\) and the given rational arithmetic. In the ordinary rank-four lattice of pairs \((b/(2L),2L(h_jb-a))\), \(a,b\in\mathbb Z[i]\), every required fraction has a representative in the ball of radius \(R_0=1+4C\). The complex determinant of two lattice vectors is a Gaussian integer. Find a shortest nonzero lattice vector by fixed-dimensional SVP. If its length is less than \(1/R_0\), every vector in the ball is complex proportional to it. Reduce the resulting single fraction by Gaussian gcd and test the disk and denominator, discarding a vertical line. Otherwise balls of radius \(1/(2R_0)\) around lattice points have disjoint interiors, so the ball contains \(O((1+R_0)^8)\) points. They can be enumerated in polynomial time at this fixed dimension. For example, bisect an integer coordinate box from the inverse Gram, using fixed-dimensional convex integer feasibility on each half intersecting the ball. Each output then pays at most polynomially many feasibility tests in the bit lengths, including empty siblings. Reduce, filter and deduplicate the fractions.

Reject a bin with an empty disk list. If all lists are singletons, try the Gaussian lcm of their denominators. If some list contains two or more distinct fractions, each denominator \(b\) in that list obeys \(|b|\ge L/(4C)\): its distance to any other fraction is at least \(1/(2L|b|)\) and at most \(2C/L^2\). The minimal common denominator is a multiple of one such \(b\); try every \(ub\) with \(u\in\mathbb Z[i]\), \(0<|u|\le8C\). This prices every rejected bin and candidate without taking a Cartesian product of coordinate lists.

Apply the list with \(C=1+\lceil\sqrt k\rceil\). For each candidate set \(D=\beta d\) and obtain \(P\) by nearest Gaussian-integer rounding of \(DH/Q\) coefficientwise. This recovers the qualifying numerator even at small \(\beta\): \(q_0(E)\le B_0\le Q\sqrt k<Q^2/4\), so both real components have rounding error strictly below \(1/2\). Try units consistently or enumerate the four choices. Normalize, recompute the two budgets and keep only qualifying directions. A surviving direction gives the complete minimum through its actual incumbent. Total discovery and search cost is \((2n+1)^{O(1+k)}\operatorname{poly}(\mathrm{bits},k)\). At \(k=O(\log n)\) this gives the target quasipolynomial bound on the recognized family. For a smaller external cap the two favorable radii alone do not imply this recognition proof: the averaging and simultaneous precision bounds use \(B_0\).

## Optimizing integral lifts at the unknown first grade

For denominator one a race between two exact searches attains the best spherical estimate over all integral lifts at the **true minimum**. This works for any binary-written integer \(Q\ge2\) and rectangular integer systematic matrix \(H\). Let \(d\) be the sum of its ordinary input and output dimensions. Define
\[
 k_*=\min_{H'\equiv H\bmod Q}\max\{\mu(1+\|H'\|_{\rm op}^2)/Q^2,\
                   4\mu/\lambda_{\min}(1+{H'}^{\mathsf T}H')\}.
\]
The deterministic bit cost is \((2d+1)^{O(1+\min\{\mu,k_*\})}\operatorname{poly}(\text{input bits})\). The minimum over lifts is attained because a bound on the first term bounds all entries. One may also restrict the minimization to structured lifts containing the centered representative.

Run ordinary coefficient-ball enumeration and the carry search with the centered multiplier in parallel. Center the ring coefficients before extending by signed shifts in a negacyclic block. Both searches double the integral cap from one and return the least nonzero cost and a witness at the first successful cap, which is at most \(2\mu\). For \(y=H'x+Qz\), Cauchy bounds \(\|z\|^2\) by the first term with the working cap in place of \(\mu\). At fixed \(z\) complete the square about \(-(1+{H'}^{\mathsf T}H')^{-1}{H'}^{\mathsf T}Qz\). Rounding gives the second term as a bound on the squared integral correction.

If \(\mu\le4k_*\), ordinary enumeration suffices within the claimed budget. Otherwise every optimizing lift has \(\|H'\|_{\rm op}<Q/2\). Each entry is then the unique centered representative of its residue, so the carry search reaches its first successful cap with budget at most \(2k_*\). Thus any integral lift with logarithmic estimates at the true first grade suffices, without a supplied lift or cap.

For a Gaussian-content-normalized scalar direction, \((D,E)\) is itself a nonzero graph word. Hence \(k_c(\mu)\ge\mu B_0/Q^2\ge(\mu/Q)^2\). On the native high-minimum ensemble this particular spherical parameter is at least quadratic in degree for every direction. [Native graph projections](NATIVE_GRAPH_HALF_PROJECTIONS.md)

## A separation and a limit at the true first grade

For \(n\ge4\), take a power of two \(t\ge32n\), \(Q>32t^2\) dyadic, and

\[
 H=(2t+1)+(t+2)X+4\sum_{j=2}^{n-1}\epsilon_jX^j,\qquad \epsilon_j\in\{-1,1\}.
\]

This multiplier has the prescribed prefix \(H\equiv1+2X\pmod{4R}\), which also gives the Hadamard condition modulo two. With \(D=1,P=0\), the triangle and reverse triangle inequalities give \(0.8t\le|\sigma H|\le3.3t\). The line incumbent is \(B_0=1+q_0(H)=5t^2+8t+16n-26<6t^2\), so \(k_c<1\) and \(k_x\) is absolutely bounded. All minima are in this line and \(\mu\ge(0.8t)^2\).

Every primitive Gaussian row \(a x+bX^j y\) has image containing \(4R\). Primitivity puts \(QR\) in the image ideal, so only its valuation at the unique prime \(\pi\) over two matters. If \(1+i\mid b\), then \(a\) is a dyadic unit and so is \(a+bX^jH\). Otherwise \(b\) is a unit modulo \(4\). In the Gaussian basis the two sites \(0,1\) of \(H\) are nonzero modulo \(4\): their real coefficients are \(1,2\pmod4\), respectively. They remain distinct and nonzero after multiplication by \(bX^j\), which permutes the sites up to Gaussian units and the unit \(b\). Adding \(a\) can cancel at most one of them. Thus the image contains an element outside \(4R\), proving the claim. Its projected ball of squared coefficient radius \((|a|^2+|b|^2)\mu\) contains \(4\{-1,0,1\}^n\), since these vectors cost at most \(16n\). Even the best Gaussian-row projected list has at least \(3^n\) actual projections, whereas the present algorithm has polynomial cost on all choices of signs. An integral completion of a counted projection can cost more than the physical cap. [Gaussian-row cost](BEST_GAUSSIAN_ROWS_ON_DYADIC_MODULES.md)

One can also prescribe \(Q=n^2\) at every dyadic \(n\ge2^{18}\). Set \(t=n/16\), and take the signs from the Rudin–Shapiro recursion \(P_1=Q_1=1\), \(P_{2s}=P_s+X^sQ_s\), \(Q_{2s}=P_s-X^sQ_s\). These polynomials have sign coefficients, and on the unit circle \(|P_{2s}|^2+|Q_{2s}|^2=2(|P_s|^2+|Q_s|^2)\), giving \(|P_n|\le\sqrt{2n}\). After removing its first two terms the tail has magnitude at most \(\sqrt{2n}+2\). Hence \(t-4\sqrt{2n}-9\le|\sigma H|\le3t+4\sqrt{2n}+11\), still within \([0.8t,3.3t]\) at the stated degrees. Here \(Q=256t^2\), \(B_0<6t^2\), and \(16n\le(0.8t)^2\). The same Gaussian-site argument and polynomial exact search hold at this common precision and fixed low prefix.

For an opposing result use an integral ideal \(J_0\) from a dyadic ideal class in which every integral representative with the coefficient metric has nonzero squared minimum \(>c_0 n\). Such classes occupy a proportion \(1-e^{-\Omega(n)}\) for sufficiently large degrees. The unrestricted scalar graph compiler, padded to its short-line regime, gives a graph with all actual first words on \(y=\rho_0 x\) and with the full integral line parametrized exactly by \(x\in J_0\). The line itself can be recovered by classical rational reconstruction. [Ideal-class minimum, Theorem 1](../../IDEAL_CLASS_MINIMUM.md) · [Scalar graph compiler](../../DYADIC_GRAPH_LIFT.md) · [Classical rational-line recovery](../../DYADIC_GRAPH_RATIONAL_LINE.md)

Fix any trial \(D,P\), allowing arbitrary coefficient size, and take \(B=\mu\). Along the true line \(c=ux\), \(u=(E-D\rho_0)/Q\). If \(u\ne0\), then \((u/\alpha)J_0\subset R\) is an integral representative of the same class, because all carries on the full integral line belong to \(I\subseteq\alpha R\). The carry of every actual winner therefore satisfies \(q_0(c/\alpha)>c_0n\), forcing \(k_c>c_0n\). If \(u=0\), the trial and true lines coincide, \(J=J_0\), and \(J_0/\beta\subset R\) is an integral representative. With \(W=A/(D\bar D)=1+\rho_0\bar\rho_0\), we have \(\mu\ge(\min_\sigma W_\sigma)\mu_0(J_0)\). Consequently \(k_x/4\ge\mu_0(J_0/\beta)>c_0 n\). The alternatives exhaust all rational slopes simultaneously. This rules out uniform logarithmic spherical budgets for the two lists, including after adaptive slope selection. It leaves open a method that optimizes a large carry image or a hard unary fiber implicitly.
