# The cost of choosing a label from one orthogonal half of a cyclotomic ideal

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) with dyadic \(n\ge8\), let \(E\) be any index-two subfield, and put \(m=n/2\). Equip a fractional ideal \(I\) with \(q(x)=\operatorname{Tr}_{K/\mathbb Q}(\alpha x\bar x)/n\) for totally positive \(\alpha\in K^+\). Write \(\mu=\min_{0\ne x\in I}q(x)\) and \(g=\operatorname{covol}(I)^{2/n}\) in this metric. The following estimates hold for **every** physical orthogonal pair of \(E\)-lines, including pairs chosen using the input Gram and ideal. They concern the actual cheapest energy of each shared residue label.

## From a field line to an integral ideal

For \(U=uE\), let \(S=I\cap U=uJ\), where \(J\) is a fractional \(O_E\)-ideal, and set \(D_U=(u)JO_K I^{-1}\). This is integral since the entire extension of \(S\) lies in \(I\). Its class modulo extended ideals is \([I]^{-1}\). Let \(c_E\) be the covolume of \(O_E\) in the normalized coefficient metric. It is at least one since a basis consists of independent integer vectors in the coefficient cube of \(K\). For the standard subfield \(\mathbb Q(\zeta_{2n}^2)\), \(c_E=1\).

Put \(h=\operatorname{Tr}_{K/E}(\alpha u\bar u)/2\). The restricted norm on \(uJ\) is the normalized trace form on \(J\) with weight \(h\). Thus
\[
 \operatorname{covol}(S)=c_E N_E(J)\sqrt{N_E(h)}
 \ \ge\ c_E\sqrt{N_K(D_U)\operatorname{covol}(I)} .
\]
Use the arithmetic and geometric means on the two embeddings over each place of \(E\), with \(\operatorname{covol}(I)=N_K(I)\sqrt{N_K(\alpha)}\) and \(N_K(D_U)=|N_K(u)|N_E(J)^2/N_K(I)\). Fractional norms are positive rationals.

Let \(V=U^\perp\) and \(T=I\cap V\). The orthogonal complement is a rational \(E\)-line since the adjoint of a field scalar is its conjugate. Write \(M_E(I)\) for the least norm of an integral ideal in \([I]^{-1}\) modulo extension from \(E\). Multiplying the two line covolumes gives
\[
 H=[I:S\oplus T]
   \ge c_E^2\sqrt{N_K(D_U)N_K(D_V)}\ge c_E^2 M_E(I).
\]
This includes unequal line metrics and nonscalar changes of the two \(E\)-coordinates. For a named rational line, ordinary projection, intersection and determinant give the actual index. If \(I\) is self-dual, \(\pi_U I=S^\#\), \(\pi_V I=T^\#\), and \(H=\operatorname{covol}(S)^2=\operatorname{covol}(T)^2\). In general \((\pi_U I)^\#=I^\#\cap U\), and \(\operatorname{covol}(\pi_U I)=\operatorname{covol}(I)/\operatorname{covol}(T)\).

For the canonical self-dual representatives of a proportion \(1-e^{-\Omega(n)}\) of unitary classes, \(\mu\ge cn,\ g=1\) and \(M_E(I)\ge n^{n/8}e^{-O(n)}\) simultaneously for the three quadratic cuts. Indeed \((1-\tau)[D_U]=-(1-\tau)[I]\) for the involution \(\tau\) fixing \(E\). Its class difference map has image of size at least \(n^{n/8}e^{-O(n)}\) on the unitary classes, and at most \(Xe^{O(n)}\) integral ideals have norm at most \(X\le n^{n/2}\). For \(E=K^+\) conjugation acts by inversion on the odd-order unitary class group, yielding the stronger exponent \(n/4\) in \(M_E\). Earlier index results cover scalar-stable comparison lattices or special split-prime sources. Here the extended ideal of each individual line supplies the bound even when their orthogonal sum fails to be \(O_K\)-stable. [Canonical class minima](../../IDEAL_CLASS_MINIMUM.md) · [Three simultaneous class estimates](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor) · [Finite-index comparisons](../../COMMENSURABLE_ORTHOGONAL_SVP.md) · [Split-prime calculation](../../ORTHOGONAL_CONDUCTOR_INDEX.md)

## Individually affordable labels on both halves

The shared label group \(I/(S\oplus T)\) maps isomorphically to each of \(\pi_U I/S\) and \(\pi_V I/T\). Define the cost of a label on each side to be the least squared norm of its representatives there. Any representatives of corresponding labels combine to a word in \(I\), since they differ from the projections of one integral lift by elements of \(S\) and \(T\). At a nonzero label its exact minimum joint cost is the sum of the two least arm costs. At zero the shortest nonzero pure word is considered separately.

For \(0<b\le\sqrt\mu/2\), average the number of points of \(\pi_U I\) in translates of the open \(m\)-ball of radius \(b/2\). Some translate contains at least its volume divided by \(\operatorname{covol}(\pi_U I)\). Subtract one of its points from all the points. The results have lengths and pairwise distances strictly below \(b\). They have distinct labels since every nonzero element of \(S\) has length at least \(\sqrt\mu\). Each is the unique shortest representative of its label by the triangle inequality. Inscribing a cube in the ball gives at least
\[
        (b/\sqrt m)^m\,/\,\operatorname{covol}(\pi_U I)
\]
labels, counting zero. With \(b=\sqrt\mu/2\), this gives at least \(c_E\sqrt{M_E(I)}(\mu/(4mg))^{m/2}\) labels of cost strictly below \(\mu/4\) on **each** side. On the canonical typical classes this is at least \(n^{n/16}e^{-O(n)}\). The intersection at these quarter caps is exactly zero. At separate caps \(\mu,\mu\), each common label gives an integral word of squared norm at most \(2\mu\). Packing balls of radius \(\sqrt\mu/2\) bounds their number by \((1+2\sqrt2)^n\). Therefore a uniform label from either full marginal list through \(\mu\) has probability at most \(n^{-n/16}e^{O(n)}\) of even passing the other side's \(\mu\)-cap. An implicit search can use the common integer constraint. [Translated-ball method for physical labels](PHYSICAL_GLUE_TREE_COST.md#affordable-states-in-every-rational-orthogonal-frame)

## What a successful one-sided search must acquire

Take a canonical typical representative and a shortest word \(w\). If its label is nonzero, then both components are cheapest representatives. Define its strict rank on each side as one plus the number of labels with strictly smaller cost. This permits any order within ties. One component has squared length at least \(\mu/2\), so on that side the strict rank is at least \(n^{n/16}e^{-O(n)}\), for every cut.

Suppose the label does appear among the first \(T_0=\exp(O(\log^2 n))\) ranks on the other side, say \(U\). Write \(r=\|\pi_U w\|\). If \(r\ge\sqrt\mu/2\), the same count already exceeds \(T_0\). Otherwise set \(b=r\) in the open-ball argument. All the resulting labels are strictly cheaper and \(\operatorname{covol}(\pi_U I)=H^{-1/2}\). Thus
\[
    r\le\sqrt m\,(T_0/\sqrt H)^{1/m},\qquad
    \frac{\operatorname{dist}(w,V)}{\|w\|}
       \le \sqrt{m/\mu}\,(T_0/\sqrt H)^{1/m}=O(n^{-1/8}).
\]
The fraction on the left is the sine of the physical angle with the complementary \(E\)-line. For the real child it is \(O(n^{-1/4})\). Thus even with free fiber optimization, searching a quasipolynomial prefix of each marginal list requires a cut this close to some shortest direction. A pure winning word has angle zero.

For the standard half-field \(E=\mathbb Q(\zeta^2)\), fix a nonzero \(E\)-linear map \(K\to E\). Write \(\Pi\) in orthonormal physical input coordinates and an integral basis of its image on \(I\). Use a positive semidefinite price \(H\) whose rotation average \((2n)^{-1}\sum_{j=0}^{2n-1}H[\Pi(\zeta^jx)]\le q(x)\) for all \(x\). For \(1\le s\le n\), let \(d\) range over the \(C=2^s\binom ns\) signed sums of \(s\) distinct powers among \(1,\zeta,\ldots,\zeta^{n-1}\). Averaging the signs cancels cross terms, so for \(q(x)\le B\) the mean price of \(\Pi(dx)\) is at most \(sB\). If every set of \(C\) distinct nonzero integer readings has larger mean, two readings coincide (a zero reading repeats at \(-d\)). Enumerate \((d-d')^{-1}\ker\Pi\) for every \(d\ne d'\) and solve their intersections with \(I\) at the original grade. Already at \(s=1\), take \(I=(1-\zeta)O_K\), \(q(z)=\|z\|^2-\langle z,\zeta z\rangle/100\), \(n\ge16\), and the even coefficient projection in its power basis. The incumbent \(1+\zeta\) costs \(1.99\). The price \(1.98\|\cdot\|^2\) has rotation average \(0.99\|z\|^2\le q(z)\). At most \(2m\) of any \(C=4m\) distinct nonzero readings have squared norm one, so their mean price is at least \(2.97\).

On the canonical family above, the dual rows of \(\Pi\) span \(I^\#\cap(\ker\Pi)^\perp\) integrally, so \(D=\Pi\Pi^{\mathsf T}\) satisfies \(\det D\ge M_E(I)\). Take \(b\ge1\) such prices \(H_i\) on this same image. Taking traces gives \(\operatorname{tr}V_i\le n\) for \(V_i=D^{1/2}H_iD^{1/2}\). For \(u\sim N(0,\sigma^2 I_m)\), \(\sigma^2=\mu/(16n\log(4b))\), the Gaussian integral gives \(\mathbb E\exp(V_i[u]/(4\sigma^2n))=\det(I_m-V_i/(2n))^{-1/2}\le\sqrt2\). Hence all \(V_i[u]\le\mu/4\) with probability greater than \(1/2\). By the maximum Gaussian density, the image of this event under \(u\mapsto D^{1/2}u\) has volume at least \(\sqrt{\det D}(2\pi\sigma^2)^{m/2}/2\). Translate this region and subtract one integer point as above. For \(b=\exp(O(\log^2 n))\), at least \(n^{n/16-o(n)}\) distinct nonzero projected integer vectors pass every price at \(\mu\). Packing bounds the number of original words through \(\mu\) by \(3^n\), so even deleting a quasipolynomial list of named vectors leaves the same asymptotic excess on this projection.
