# A conductor split coupled at one complex embedding

For the split-prime coefficient lattice one can remove the congruence between the two half-degree children and concentrate their metric interaction at a chosen complex embedding. At integer energy cap \(B\), a supplied child target then has a deterministic polynomial-time decoder for its integral lift. Choosing a target that contains a shortest lift still has a cost.

Let \(n=2m\), with \(m\ge4\) a power of two, \(p\) an odd prime, and \(\omega\) of order \(2n\) modulo \(p\). Write \(Y=X^2\), \(F=\mathbb Q(Y)\), \(S=\mathbb Z[Y]\), with \(Y^m=-1\), and \(Q=(p,Y-\omega^2)\) in \(S\). The coefficient norm is \(q(v)=m^{-1}\sum_\sigma |\sigma v|^2\) on \(S\). We seek nonzero \(a+Xb\) with \(a,b\in S\), \(a(\omega^2)+\omega b(\omega^2)=0\bmod p\), and \(q(a)+q(b)\le B\), for an integer cap \(B\ge1\).

Fix one pair of conjugate embeddings, represented by \(\tau\). For any integer \(k\ge1\) there is a deterministic algorithm, polynomial in \(m,k,\log p\), constructing \(w\in S\) with
\[
 w(\omega^2)=\omega\bmod p,\qquad
 |\sigma w|<2^{-k}\quad(\sigma\notin\{\tau,\bar\tau\}).
\]
Its coefficients have \(O(m^2+mk+m\log(m+1)+\log p)\) bits. Then \(z=a+wb\) ranges freely over \(Q\), and \(b\) ranges freely over \(S\). The inverse is \(a=z-wb\).

## Constructing the lift

Let \(P_\tau\) denote orthogonal projection in the real coefficient coordinates onto the plane of the selected pair. For \(\tau(Y)=\exp(i j\pi/m)\), its entry in position \(s,t\) is \(2\cos(j(s-t)\pi/m)/m\). For dyadic \(T\ge2\), choose an integer matrix \(C\) within two in every entry of \(T(I-P_\tau)\). Interval evaluation to \(O(\log T+\log m)\) bits suffices. Compare the two lengths
\[
    \|Ev\|^2=\|v\|^2+\|Cv\|^2,\qquad
    \|v\|_T^2=\|v\|^2+T^2\|(I-P_\tau)v\|^2 .
\]
Both ratios of lengths are at most \(1+2m\) by the triangle inequality. The ideal \(Q\) has covolume \(p(1+T^2)^{(m-2)/2}\) in the second metric. Its signed cyclic rotation is an isometry in that metric. The rotations of any nonzero point span \(F\) over \(\mathbb Q\), so all its successive minima equal the first. Minkowski's convex body theorem on a cube in Euclidean orthonormal coordinates gives
\[
 \lambda_m(Q,\|\cdot\|_T)\le 2\sqrt m\,p^{1/m}T^{1-2/m}.
\]
Reduce the integral graph \(EQ\) by LLL, keeping its basis transformation. Every resulting basis vector has length at most \(2^{2m}\lambda_m(EQ)\). Indeed, with Lovász parameter \(3/4\) and size reduction at most \(0.51\), squared Gram–Schmidt lengths drop by a factor less than three per step. For each prefix of the reduced basis, one of \(m\) independent vectors of length at most \(\lambda_m\) has a nonzero last coefficient beyond that prefix. Projection at that last coefficient and chaining the length inequalities bound each Gram–Schmidt length by \(3^{(m-1)/2}\lambda_m\). Size reduction gives the stated conservative bound for the basis vectors.

Express \((\omega,0,\ldots,0)\) in the resulting basis of \(Q\) and subtract its rounded integral coordinates in that basis. The remainder \(w\) has the required residue and \(\|Ew\|\) at most \(m/2\) times the largest reduced graph basis length. At every other embedding,
\[
 |\sigma w|\le \sqrt m\,\|(I-P_\tau)w\|
 \le 2^{2m} m^2(1+2m)^2\,p^{1/m}T^{-2/m}.
\]
For instance take \(\log_2 T=m(2m+6\lceil\log_2(m+1)\rceil+k+8)+\lceil\log_2(p+1)\rceil\). The displayed bound is strictly less than \(2^{-k}\). Also \(\|w\|\le\|Ew\|\), giving the claimed bit length. The replay tries smaller precisions and checks the resulting conjugate bounds with interval arithmetic.

## Recovering a short lift from a target

In the exact energy \(E(z,b)=q(z-wb)+q(b)\), keep the shear only at the selected conjugate pair. The resulting quadratic is
\[
 \widetilde E(z,b)=\frac{1}{m}\sum_{\sigma\notin\{\tau,\bar\tau\}}
 (|\sigma z|^2+|\sigma b|^2)
 +\frac{2}{m}\bigl(|\tau z-\tau w\,\tau b|^2+|\tau b|^2\bigr).
\]
Its coupling between the two independent child ideals has real rank at most two. Put \(\epsilon=2^{-k}\). At the other places substitute \(z=a+wb\) and use \(2|a||b|\le |a|^2+|b|^2\). This gives \(|\widetilde E-E|\le(\epsilon+\epsilon^2)E\) for every pair. If \(\epsilon+\epsilon^2<1/(2(B+1))\), the test \(\widetilde E\le B+1/2\) is equivalent to \(E\le B\), since \(E\) is integral. The exact cost of a true word through the cap is the nearest integer to \(\widetilde E\).

Take \(k=4m+2\lceil\log_2(B+1)\rceil+8\). For a supplied \(z\in Q\), use the integral lattice of pairs \(\Gamma_w=\{(u,wu):u\in S\}\) and target \((0,z)\). Its squared distance from a pair is exactly the physical energy. Since \(w\ne0\) is integral, \(|\tau w|\ge\epsilon^{-(m-2)/2}\) by the product of its conjugates. For nonzero \(u\), arithmetic–geometric mean gives
\[
 q(u)+q(wu)\ \ge\ |N u|^{2/m}\,N(1+w\bar w)^{1/m}
 \ \ge\ \epsilon^{-2(m-2)/m}.
\]
For an LLL basis as above every Gram–Schmidt length is at least \(\lambda_1(\Gamma_w)/3^{(m-1)/2}\), by chaining from the first row. Hence every length exceeds \(2\sqrt B\). Nearest-plane rounding recovers every lattice point within \(\sqrt B\) of the target. At the last coordinate its rounding error is strictly less than one half, and after subtracting that coefficient the same argument applies sequentially. Verify the residual squared length. A residual above \(B\) certifies the whole fiber is empty through \(B\). At \(z=0\) only the zero word can pass. The basis reduction is shared by all target queries, and each query takes polynomial bit time in the data and the target length.

## Pricing a disk without knowing the ideal element

There is also an oracle whose input is just a rational complex center \(t\). Put \(K=2^{m(m+6+\lceil\log_2(B+1)\rceil)}\). It decides whether any affordable word has \(|\tau z-t|\le1/K\), and returns that word if present. The zero word is reported separately and can be discarded for nonzero search. This requires polynomially many bits of absolute precision.

To prove this, give \(Q\) the length \((q(z)+K^2|\tau z|^2)^{1/2}\). Its squared length weights the two chosen embeddings by \(1+mK^2/2\), and each other embedding by one. Every nonzero \(z\in Q\) has \(|N z|\ge p\), so arithmetic–geometric mean bounds the first minimum in length below by \(p^{1/m}(1+mK^2/2)^{1/m}\). Use instead an integral graph \(E'v=(v,C'v)\), with two rows \(C'\) formed by rounding the real and imaginary parts of \(K\tau(Y^i)\) to within two. The ratio of the graph length and the displayed length, in either direction, is at most \(1+3\sqrt m\). The LLL Gram–Schmidt lengths of \(E'Q\) are therefore at least
\[
 \frac{p^{1/m}(1+mK^2/2)^{1/m}}{(1+3\sqrt m)\,3^{(m-1)/2}} .
\]

Let \(v_t\) have embedding \(t\) at \(\tau\), its conjugate at \(\bar\tau\), and zero elsewhere, in the real coefficient space. An affordable \(z\) in the disk has good-place coefficient length at most \((1+\epsilon)\sqrt B\). Its distance to \(v_t\) in the unrounded weighted metric is at most \(3\sqrt B\), using \(K|\tau z-t|\le1\). Compute the graph target \(E'v_t\) to Euclidean error at most one by rational interval arithmetic. The nearest-plane decoding radius, half the previous Gram–Schmidt bound, exceeds \(3(1+3\sqrt m)\sqrt B+1\) for \(m\ge4\). Thus nearest plane returns this \(z\) whenever one exists. Test the disk and the integral fiber. For the exact disk-boundary check, \(\mathbb Q(i)\subseteq F\), so the squared-distance comparison is the sign at \(\tau\) of a real algebraic element. Equality is a rational coefficient test in \(F\). A nonzero sign can be determined in polynomial bit precision by its field norm and a bound on the other conjugates. The operation has polynomial cost in \(m,\log p,\log B\) and the bit length of \(t\).

For a true word, the disk centers need only cover \(|\tau z|\le(1+|\tau w|)\sqrt{mB}\). The logarithm of this radius is polynomial in the input. A uniform grid covering the whole region can require a number of disks proportional to its area times \(K^2\). Even the number of lattice targets admitted by the continuous lower bound can be large. The exact real minimum over \(b\) for a given \(z\) is \(m^{-1}\sum_\sigma |\sigma z|^2/(1+|\sigma w|^2)\). The covolume of \(Q\) in this metric is \(p/\sqrt{N(1+w\bar w)}\le p\epsilon^{m-2}\). A ball of radius \(\sqrt B\) in this metric contains at least the volume of the Euclidean \(m\)-ball of radius \(\sqrt B/2\) divided by this covolume. Average the count in translates of the smaller ball and subtract one of the points from the others. Thus making the lift easy to decode can greatly increase the number of projected candidates. The time for selecting the disks must be included in any total bound. If an input procedure produces \(N\) rational centers of at most \(H\) bits in time \(T_0\), and their disks include a shortest word through the cap, the complete selection takes \(T_0+N\operatorname{poly}(n,\log p,\log B,H)\). One tests every center, discards zero, and takes the least verified energy. Replacing the coverage hypothesis by an input-only guarantee remains open.

## One query for a grid of disks

The disk query can be extended to a family with exponentially many centers at the same resolution. Keep the previous \(K\), set \(H=2^{\lfloor3m/16\rfloor}\), and supply one rational complex number \(t\). A deterministic polynomial-time computation decides the entire union
\[
     |\tau z-t-\sqrt3(j_1+i j_2)|\le1/K,
       \qquad j_1,j_2\in\mathbb Z,\quad |j_1|,|j_2|\le H .
\]
It returns any affordable word and its indices, distinguishing zero. There are \((2H+1)^2\ge2^{3m/8}\) disks. The computation works directly with the original prime condition.

Choose \(J\in\mathbb Z[i]\subset S\) with \(\tau J=j_1+ij_2\). On \(Q\oplus\mathbb Z[i]\) use the real linear map
\[
   E(z,J)=\big((I-P_\tau)z,\ (j_1,j_2)/H,
            K(\operatorname{Re},\operatorname{Im})(\tau z-\sqrt3\,\tau J)\big).
\]
For a nonzero difference of length \(R=\|E(z,J)\|\), the algebraic integer \(z^2-3J^2\) is nonzero. Indeed \(\sqrt3\) is outside the dyadic cyclotomic field, since \(\mathbb Q(\sqrt3)\) is ramified at three and the larger cyclotomic field is unramified there. At the chosen pair the two factors have magnitudes at most \(R/K\) and \((1+2\sqrt3H)R\). At the other places, \(|\sigma z|\le\sqrt m R\) and \(|\sigma J|\le HR\). Taking the field norm gives
\[
 1\le K^{-2}(1+2\sqrt3H)^2 (m+3H^2)^{m-2}R^{2m},
 \qquad R\ge K^{1/m}/\sqrt{m+3H^2}.
\]
Here \(1+2\sqrt3H\le m+3H^2\). Since \(\sqrt{m+3H^2}\le4\cdot2^{3m/16}\), the first minimum is at least \(2^{13m/16+4}(B+1)\).

Approximate \(E\) by a rational matrix \(E'\) with entry errors at most \(1/(20H(m+4))\). For any real input, \(|J|\le HR\), \(|\tau z|\le R/K+\sqrt3HR\), and \(\|z\|^2\le R^2+2|\tau z|^2/m\), so \(\|(z,j_1,j_2)\|\le5HR\). The operator rounding error is at most \(1/(20H)\), and the two lengths differ by a factor between \(3/4\) and \(5/4\). Apply LLL in rank \(m+2\) after clearing denominators. The nearest-plane radius in the unscaled graph is at least
\[
 (3/8)\,2^{13m/16+4}(B+1)\,3^{-(m+1)/2}>3(B+1).
\]
The last inequality holds at \(m=4\) and its left-to-right ratio increases because \(2^{13/16}>\sqrt3\).

The target is \(E'(v_t,0)\), computed to error at most one. Any affordable word and allowed indices in the union have original graph distance at most \(\sqrt{(1+\epsilon)^2B+3}\) to \((v_t,0)\). The rational target is therefore within the guaranteed decoding radius. Recover one pair, verify the indices, compare the disk distance exactly in \(F(\sqrt3)\), and call the fiber decoder. Distinct pairs cannot both satisfy the cap and the disk conditions. The number of disks does not enter the runtime as an enumeration factor.

For example, a grid centered at zero contains the zero word and hence excludes every nonzero affordable word. Choosing a translation \(t\) that covers a shortest nonzero word is still a substantive condition. A quasipolynomial-time procedure producing a quasipolynomial number of such translations, with guaranteed coverage, would solve this native family by running the union queries and comparing the verified energies.

### Indexing the centers by the actual child residue

To cover all \(p\) residues, take \(H'=2^{\lceil\log_2(p+1)\rceil}\) and \(K'=K(H'+1)^m\). The lower bound \((K')^{1/m}/\sqrt{m+3(H')^2}\) is at least \(K^{1/m}/\sqrt{m+3}\), which suffices for the same nearest-plane argument. The extra precision has \(O(m\log p)\) bits. Given an integer multiplier \(\kappa\), center the residue \(g=\kappa b(\omega^2)\bmod p\) in \([-(p-1)/2,(p-1)/2]\). There is a single polynomial-time query for
\[
         |\tau z-t-\sqrt3\,g|\le 1/K'
\]
with this tag taken from the recovered physical word. Decode the enlarged square grid and then require its returned index to be \((g,0)\). Uniqueness for the whole grid makes a tag mismatch a certificate of emptiness for the tagged query. Thus the operation tests all possible odd-child residues simultaneously. It still needs a translation \(t\) for which the stated inequality holds.

## Excluding regions of translations

There is a cut around each proposed odd component \(b_0\in S\), even when its complex coordinate is large. Write \(A=\sqrt{mB}\), \(C_0=(\sqrt B+\sqrt{q(b_0)})^2\), and \(V=A+\sqrt6H+1/K\), using the parameters of the grid being tested. Every hit satisfies \(|\tau(wb)-t|\le V\). For \(b\ne b_0\), the nonzero integral element \(b-b_0\) has absolute field norm at least one and energy at most \(C_0\). Arithmetic–geometric mean at the other \(m-2\) embeddings gives
\[
       |\tau(b-b_0)|\ \ge\ \left(\frac{m-2}{m C_0}\right)^{(m-2)/4}.
\]
Set \(S_0=|\tau w|[(m-2)/(m C_0)]^{(m-2)/4}\). Within \(|t-\tau(wb_0)|< S_0-V\), only \(b=b_0\) can occur. The open annulus
\[
                     V<|t-\tau(wb_0)|< S_0-V
\]
is empty whenever \(S_0>2V\). In the inner disk of this nonempty-annulus regime, a word through the cap must solve the lower-field affine condition \(a(\omega^2)=-\omega b_0(\omega^2)\bmod p\) with \(q(a)\le B-q(b_0)\). The cut can be repeated at another proposed child. Each such cut can isolate one child while leaving many other child components possible. Its cost does not control how many children must be proposed.

A second certificate checks a whole diamond of translations against all Gaussian rational approximants at once. Put \(L=K^{1/m}/\sqrt{m+3H^2}\) and assume \((1+\epsilon)^2 B<(1-2/m)p\). Supply a rational complex center \(t\) and an \(\ell_1\)-radius \(r\ge0\). For \(D\ge1\) and \(T=P+iQ_0\) with integer \(P,Q_0\), define
\[
   C(D,T)=\left(\tfrac54\lceil\sqrt B\rceil+2+Kr\right)D
            +|P|+|Q_0|+K\|Dt-T\|_1 .
\]
If \(C(D,T)<L\), **no translation in the diamond can return an affordable nonzero word**. Represent \(T\) in \(\mathbb Z[i]\subset S\) at the chosen place. At any hit, \((Dz-T,DJ)\) has graph length at most \(C(D,T)\) on the ambient \(S\oplus\mathbb Z[i]\). The good-place length of \(z\) is at most \((1+\epsilon)\sqrt B\), the two normalized indices have joint length at most \(\sqrt2\), and the weighted disk error is at most one. Translation contributes at most \(|T|+K\|Dt-T\|_1+KDr\) by the triangle inequality. The separation bound \(L\) also holds on this ambient module. Hence \(J=0\) and \(z=T/D\). Since \(z\in Q\cap\mathbb Q(i)\), it is a Gaussian integer and \(p\) divides its Gaussian norm. The good-place energy of a nonzero such \(z\) is at least \((1-2/m)p\). The zero fiber contains only zero at this cap.

The best certificate of this form is computable in polynomial bit time. Allow signed \(D\) and find a shortest nonzero vector in the one-norm of the rational rank-three lattice with coordinates
\[
 ((\tfrac54\lceil\sqrt B\rceil+2+Kr)D,\ P,\ Q_0,\
             K(D\operatorname{Re}t-P),\ K(D\operatorname{Im}t-Q_0)).
\]
A vector below the strict cutoff has \(D\ne0\), since \(K>L\). Clear denominators, reduce the three rows by LLL, and enumerate through the first reduced vector's one-norm. There are a constant number of branches in rank three. The Euclidean search radius is at most \(\sqrt5\) times the first row length, and each Gram–Schmidt length is at least one third of that length. Orienting the sign of \(D\) recovers the certificate. Enlarging \(r\) gives a monotone test for how far a cut extends.

For \(r=0\) the excluded translations lie within distance \(L/(KD)\) of \(T/D\), with \(D\le L\) and \(|T|<L\). For \(L\ge1\) there are at most \((2L+1)^2\) possible numerators, so the union has area \(O(L^4/K^2)\) by summing \(D^{-2}\). Thus the diamond certificates can eliminate many low-height candidate translations while occupying little area. A uniform covering argument would need information about which translations contain actual shortest words.

## Replay

The exact fiber decoder recovered all 16 nonzero words through energy four at \((n,p,\omega)=(8,97,8)\) and all 352 through energy four at \((16,97,19)\). The second experiment used the conjugate pair represented by place three. Each case also checked an empty fiber and the zero fiber. [Point decoder](../code/experiments/archimedean_conductor_shear.py)

The complex disk replay recovered the same 16 words at degree eight and all 64 nonzero words through energy three at degree sixteen. Each of the 80 shifted test disks was empty. The checks include exact equality at the disk boundary. In both replays, exhaustive enumeration in the original coordinates supplied the positive test targets after the shear was built. [Disk decoder](../code/experiments/archimedean_target_disk.py)

An exactly orthogonal half-degree change of coordinates on the native split-prime interval retains a compatibility group of order at least \(p\). The shear removes that group by allowing the two children to interact in the energy. [Orthogonal index calculation](ORTHOGONAL_CONDUCTOR_INDEX.md)


The square-grid replay recovered all 80 positive test words at hidden nonzero grid indices and rejected the 80 shifted grids. At degree eight the residue-indexed version covered 97 possible residues per query. It recovered all 16 test words and rejected all 16 queries with the wrong multiplier. These positive translations were constructed using the independently listed words. A separate input-derived translation at degree eight and prime 17 produced a nonzero word of energy 17. That word is an upper bound for the minimum. [Grid and residue replay](../code/experiments/archimedean_target_grid.py)

At degree 64, the optional reference replay tries all 67,073 tagged centers in a single query. It recovers the known energy-four word at tag 23,082 and rejects the opposite multiplier. Its translation was built from that word. Run the grid replay with the option `--reference64`.

At degree 64 and cap four, one certificate excluded the whole diamond of radius \(2^{25}/K\) around \(1/2\) in the ordinary grid. A diamond of radius one was undecided. The exact rational test also left a genuine winning degree-eight translation undecided, as required by soundness. Independent exhaustive checks matched all 24 small one-norm minimizations. [Region-cut replay](../code/experiments/archimedean_rational_cut.py)
