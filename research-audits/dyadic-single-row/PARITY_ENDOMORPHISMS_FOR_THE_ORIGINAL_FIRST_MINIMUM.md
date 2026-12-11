# A parity endomorphism detects a shortest half-field line in the original lattice

Alexander Kolpakov

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\), let \(E=\mathbb Q(\zeta_{2n}^2)\), and write \(\tau(\zeta_{2n})=-\zeta_{2n}\). A unary marked Gram supplies a fractional \(O_K\)-ideal \(I\) and a positive weight \(\alpha\), with \(q(x)=\operatorname{av}_K(\alpha x\bar x)\). Write \(\mu\) for its squared minimum. The following test uses only this input. It can succeed at arbitrarily large \(\mu/g(I)\), including a linear normalized minimum at a single cut.

Seek \(a,b\in K,\ b\ne0\), and \(t\in[-1,1]\) such that the \(E\)-linear map
\[
 U(x)=ax+b\tau x,\qquad (U-1)I\subseteq2I,\qquad
 C_t=a\bar a+\frac{\tau(\alpha b\bar b)}{\alpha}+2t\operatorname{Re}(a)<3           \tag{1}
\]
satisfies the last inequality at every archimedean place. The algorithm lists **every** passing pair \(a,b\) in bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) bit time, for written input length \(\beta\). For any one passing pair, each orbit of shortest words under multiplication by \(\zeta=\zeta_{2n}\) meets one of the two sections \(I\cap\ker(U\pm1)\). These sections have rank at most one over \(E\). Solving their original-metric minima gives an actual parent minimum and hence its Hermitian value. No candidate profile or hidden scalar line is required. An empty catalogue certifies failure of this test with the stated success probability.

Earlier two-child reductions give original-metric certificates in supplied relative coordinates, and conductor folding tests signed-root expansions of the cross term. Condition (1) acquires the endomorphism and its sections directly, allowing their weights to have arbitrary degrees in \(K^+\). The coefficient catalogue uses the full unary ball algorithm at a fixed normalized radius. [Two-child minima](TWO_CHILD_MINIMA_IN_A_RAMIFIED_FOLD.md) · [Conductor fold](../../CONDUCTOR_FOLD.md) · [Full unary ball through \(5g/2\)](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

## The test acts on the original first shell

For a shortest \(w\) put \(v_j=\zeta^j w\), \(0\le j<n\). Both \((v_j+Uv_j)/2\) and \((v_j-Uv_j)/2\) are in \(I\). If both are nonzero, weighting their grades by \((1+t)/2,(1-t)/2\) gives
\[
       \mu\le \big(\mu+q(Uv_j)+2t\langle v_j,Uv_j\rangle_q\big)/4 .
\]
If this held for all \(j\), averaging would give \(3\mu\le\operatorname{av}_K(\alpha w\bar w\, C_t)\). The cross terms involving \(w\,\overline{\tau w}\) cancel since \(\tau(\zeta^j)=(-1)^j\zeta^j\). This contradicts (1). The zero half-sum gives \(Uv_j=\pm v_j\). For \(b\ne0\), a nonzero eigenspace is a line over \(E\), since two nonzero solutions of the same semilinear equation have ratio fixed by \(\tau\).

Compute the kernels by rational linear algebra. For a line \(zE\) the actual child ideal is \((I/z)\cap E\), found by saturated intersection. Its metric is the relative average \(\alpha_z=\operatorname{Tr}_{K/E}(\alpha z\bar z)/2\). This formula uses the entire physical quadratic form even if \(\alpha z\bar z\notin E\). Multiply child outputs by \(z\), reprice in the original Gram, and, for complete first-shell readout on a strict branch, restore all \(2n\) signed rotations of the attaining children.

## Acquisition of the two coefficients

Let \(J=I/\tau I\), \(\gamma=\alpha/\tau\alpha\), \(B=q_\gamma(b)\). The squared determinant scale of \((J,\gamma)\) is one because \(NJ=\operatorname{GM}(\gamma)=1\). Separating the two terms of \((U-1)/2\) using its values on \(x\) and \(\zeta x\) gives \(a-1\in O_K,\ b\in J\). For example their sum after multiplying the second output by \(\zeta^{-1}\) equals \((a-1)x\); the difference equals \(b\tau x\). Since \((b)/J\) is integral, AM–GM gives \(B\ge |Nb|^{2/n}\ge1\). Write \(a_0\) for the constant coefficient of \(a\) in the integral power basis. The mean of (1) implies
\[
 B+q_0(a)-2|a_0|<3,\qquad
 (|a_0|-1)^2+\sum_{j=1}^{n-1}|a_j|^2<3.                               \tag{2}
\]
Thus \(|a_0|\le2\) and at most two other coefficients occur, each a sign. Enumerate all such \(a\).

In fact \(B<5/2\). Otherwise (2) forces the integer \(q_0(a)-2|a_0|\) to be at most zero. The possibilities are \(0,\pm1,\pm2,\pm1+r\), for a signed nonconstant power root \(r\). For \(a=\pm1\) the original congruence forces \(b\in2J\), inconsistent with \(B<4\). For every passing pair there is an eigen sign \(\epsilon\), by the original-word argument. Therefore
\[
    b\,\tau b=(\epsilon-a)(\epsilon-\tau a),\qquad
    |Nb|=|N(\epsilon-a)|.                                                \tag{3}
\]
For \(a=\pm2\), the opposite sign has \(|\epsilon-a|=3\). For \(a=\pm1+r\), the wrong sign gives \(|N(\epsilon-a)|^{2/n}=(2^l+1)^{2/l}>4\), with \(l=[\mathbb Q(r):\mathbb Q]\ge2\), by the cyclotomic polynomial \(X^l+1\). Both contradict \(B<4\), which follows from (2). Every surviving case, including \(a=0\), thus has \(\epsilon-a\) a root of unity. The numbers \(R_\sigma^2=\sigma(\gamma b\bar b)\) then form reciprocal pairs under \(\tau\) by (3). From (1) each is strictly below four, since \(a\bar a+2t\operatorname{Re}a\ge-t^2\). Thus \(B<(4+1/4)/2=17/8\), contradicting \(B\ge5/2\).

Use the complete unary list through \(5/2\) on \(J,\gamma\). For every listed \(b\) and enumerated \(a\), verify \((U-1)I\subseteq2I\) by HNF. The remaining inequalities in (1) are linear in the single real variable \(t\). Isolate the place values of the real field elements and intersect the resulting intervals with \([-1,1]\), handling zero slopes directly. For strict feasibility one may choose a rational point of polynomial bit length by algebraic root separation. All place values lie in the same explicitly given real field; field arithmetic, isolating intervals and their endpoint comparisons have polynomial bit cost.

For each tested node there are only polynomially many passing pairs. Here is a direct bound. For fixed \(a,\epsilon\) let \(g=(\epsilon-a)(\epsilon-\tau a)\ne0\). If \(b_i\) is a passing coefficient for this sign, the integral ideal \(D_i=(b_i)/J\) satisfies \(D_i\tau D_i=(g)\). Hence \(g b_1/b_2\in O_K\). Its absolute value at \(\sigma\) is \(R_\sigma(b_1)R_{\sigma\tau}(b_2)<4\). The integer coefficients of this element have squared sum \(<16\), giving \(n^{O(1)}\) possibilities after fixing one \(b_2\). This argument allows different odd prime allocations. There is also a count before any coefficient tests. A determinant-one unary ideal in its invariant metric is weakly stable: the first ordinary destabilizing sublattice would be invariant under the irreducible rational action of \(\zeta\). Lemma 4.3 of Letwin, Reis and Rothvoss then bounds its entire radius-\(\sqrt{5/2}\) ball by \(n^{O(1)}\). The effective acquisition still uses the complete list algorithm above. [Weakly stable lattice count, Lemma 4.3](https://arxiv.org/html/2610.29238v2#S4.SS4)

One can also accept \(C_t\le3\) at every place with one strict inequality. The first profile \(\alpha w\bar w\) is positive at every place, so its averaged bound remains strict. In the catalogue proof the strict mean is unchanged, and the paired place bounds \(R_\sigma^2\le4\) suffice. The one-dimensional interval may now consist of a single algebraic endpoint. Test that endpoint by exact place comparisons and verify at least one strict inequality.

## Equality at every place

For \(n\ge8\) every identical equality \(C_t=3\) with \(-1<t<1\) gives **one** parent minimum in the two eigensections. Write \(S=(1+U)/2\). If the entire first shell misses both eigensections, then \(S\) and \(1-S\) take every shortest word to a nonzero word. Their strictly positive weighted average over each rotation orbit has grade exactly \(\mu\). Thus every image of a shortest word under either map is itself shortest.

If either map is singular, its image is an \(E\)-line containing a shortest word. On that line \(S\) and \(1-S\) act by scalars \(z,1-z\in E\). Their iterates on this word belong to the finite nonzero shell, so both scalars are roots of unity. The equations \(|z|=|1-z|=1\) require a primitive sixth root, which the dyadic field \(E\) does not contain. If both maps are invertible, they permute the first shell. This finite shell spans \(K\) over \(\mathbb Q\) by rotating one word, so both maps have finite order. Every eigenvalue \(z\) of \(S\) again satisfies \(|z|=|1-z|=1\). Diagonalizability gives \(S^2-S+1=0\), hence \(U^2=-3\).

Comparing the Galois coefficients of \(U^2\) gives \(\tau a=-a\) and \(b\tau b=-3-a^2\). Multiplying the two equality constraints at paired places gives
\[
     |3+a^2|^2=(3-|a|^2)^2-4t^2(\operatorname{Re}a)^2 .
\]
The left side exceeds \((3-|a|^2)^2\) by \(12(\operatorname{Re}a)^2\). Thus \(a+\bar a=0\) and the mean identity is \(B+q_0(a)=3\), giving \(q_0(a)\le2\). At grade one a purely imaginary power root is \(\pm i\), fixed by \(\tau\). At grade two \(B=1\) forces \(\gamma b\bar b=1\) by AM–GM, giving \(a\bar a=2\) and \(a=\pm\sqrt{-2}\), also fixed by \(\tau\) for \(n\ge8\). At grade zero \(b\tau b=-3\) has odd valuation at a prime over 3, although \(\tau\) fixes each such prime and 3 is unramified. Indeed \(\tau\) is a power of the Frobenius 3. This excludes the remaining case.

At \(t=\pm1\), let \(S_t=(1+tU)/2\) be the half-map of weight one. If it is singular, its kernel or its image contains a shortest word. Indeed, when the kernel misses the entire shell, applying the orbit average to any first word puts its image on the first shell. In the invertible case \(S_t\) is a physical isometry. To see this, average \(q(S_t\zeta^j x)\) over all \(j\) for arbitrary \(x\). Identical equality makes the average exactly \(q(x)\). Taking the operator trace in the original metric gives \(\operatorname{tr}(S_t^*S_t)=n\). Its determinant is an integer square at least one because \(S_t I\subseteq I\). AM–GM therefore makes every singular value one. The section algorithm includes the singular cases and can discard an invertible one-sided equality. The headless dialogue identified the one-sided isometry case while testing coverage in rounds 130–135.

For example \(I=O_K,\ \alpha=1,\ t=1,\ U=-1+2\zeta\tau\) gives \(C_1=3\) and \(S_1=\zeta\tau\). For \(n\ge4\), \(S_1^2=-\zeta^2\ne1\). Both eigensections of \(U\) vanish and the weighted image is the whole lattice.

For acquisition replace both strict inequalities in (2) by weak ones. This adds only \(n^{O(1)}\) integral \(a\)'s. If \(B\ge5/2\), the same classification gives \(a=0,\pm1,\pm2,\pm1+r\) and \(B\le4\). The case \(a=\pm1\) forces \(B\ge4\) by the congruence. Equality then requires \(t=-a=\pm1\), when \(S_t=tb\tau/2\) is invertible. For the remaining cases an eigen sign exists by the interior theorem or the singular one-sided test. Equation (3) and the strict wrong-sign norm lower bound \(>4\) force \(\epsilon-a\) to be a root. Reciprocal pairing with \(R_\sigma^2\le4\) gives \(B\le17/8\), a contradiction. Thus the complete \(5/2\) bank finds every map used here. The strict branches retain their guarantee for every rotation orbit.

## Search cost across the tree

Take a public rational cap \(B_*\ge\mu(I)\), for example a rational ceiling of \(n\,g(I)\) by the Hermite bound. Refresh every new section \(zF\) in the original \(K\), with \(F\) the current standard subfield. A qualifying vector of grade at most \(B_*\) has coefficient length at most \(\sqrt{B_*/\lambda_{\min}}\), where \(\lambda_{\min}\) is the smallest eigenvalue of the original Gram on the power basis. Choose an integer \(D_0\) clearing the original \(I\). All \([F:\mathbb Q]\) independent \(F\)-root rotations of the cleared word belong to \(R\cap zF\). A covolume larger than \((D_0\sqrt{B_*/\lambda_{\min}})^{[F:\mathbb Q]}\) proves that section empty through the cap. Use rational outer bounds derived from the written determinant and Gram. For each retained saturated section take a nonzero LLL vector as its refreshed frame, and compute the fractional ideal and relative-trace metric directly from the original \(I,\alpha\). This bounds every child and every failed trial by a fixed polynomial in the original bit length per step.

At a node use an exact ordinary solve in any terminal degree \(O(\log^2(2n))\). Otherwise try all passing maps. A strict or interior equality map certifies the minimum when its nonzero kernel sections are solved through the cap. A singular one-sided equality uses its weighted half-map's kernel and image. A child certified empty can be dropped. A complete tree of such reductions and terminal solves proves the original minimum by exact grade comparison. If no such tree is found the algorithm can decline. This searches an **unknown** successful proof tree, charging failed maps and children too. Each node has \(n^{O(1)}\) choices, each map has at most two children, and the depth is at most \(\log_2 n\). The complete tree and its \(2^{O(\log^2 n)}\)-time per-node searches still have total cost \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\). Amplify the bounded-error list calls over all trials. The same bound covers restoring rotations on a strict tree, including across all levels. A successful one-step test on its own reduces to at most two actual unary subproblems.

## A mixed certificate at a high normalized minimum

Write \(\pi=1-\zeta\), \(x=(\zeta+\bar\zeta)/2\), and take \(I=\pi A O_K\) for a fractional \(O_E\)-ideal \(A\). Set \(\alpha=\beta(1+x/2)\) with any totally positive \(\beta\in E\). The map
\[
                         U=\zeta+(1-\zeta)\tau
\]
passes the balanced strict test. Indeed \((U-1)=(1-\zeta)(\tau-1)\), and \((\tau-1)I\subseteq2 A O_K\) follows in the extended \(O_E\)-ideal from \(\tau\zeta=-\zeta\). The averaged multiplier is \(C_0=3-2x^2/(2+x)<3\). The eigenspaces are \(E\) and \(\zeta(1-\zeta)E\). With \(\lambda=1-\zeta^2\), the ideal sections and their weights in these two frames are, respectively,
\[
               (\lambda A,\beta),\qquad
               \big(A,\beta(2-x^2)\big).                                \tag{4}
\]
The first intersection uses \((\pi)\cap O_E=(\lambda)\); the second frame generates \((\pi)\) up to a unit. The weights follow by averaging the original metric separately on each line.

At \(n\ge16\) no pure \(b\tau\) passes (1) on this example. Such \(b\in O_K\) must satisfy \(b\equiv(1-\zeta)/(1+\zeta)\pmod 2\), by using a dyadic generator of \(A\) from \(E\). In the power basis the right side is \(\sum_{j=1}^{n-1}(-1)^j\zeta^j\). This forces \(q_0(b)\ge n-1\), while \(C_t<3\) for a pure map would give \(q_0(b)<9\) from the ratio of the extremal weights of \(1+x/2\). The map and the search transport under arbitrary changes of cyclic chart.

Choose \(A\) with canonical \(\mu(A)/g(A)\) linear in \(n\), and take \(\beta=1\). The extension \(A O_K\) is the orthogonal sum of two copies of \(A\) in the canonical coefficient metric. The inclusion \(I\subset A O_K\) and the uniform bounds \(1/2<\alpha<3/2\) imply \(\mu_\alpha(I)/g_\alpha(I)\ge (3\cdot2^{2/n})^{-1}\mu(A)/g(A)\). Thus the single acquired cut applies at a linear parent ratio for these inputs. The lower arbitrary \(A\) still has to be solved. [Canonical unitary classes of linear minimum](../../IDEAL_CLASS_MINIMUM.md)

### A complete recursive example

Put \(x_d=\operatorname{Re}\zeta_{2d}\) for compatible roots, and let
\[
   I=(1-\zeta_{2n})O_K,\qquad
   \alpha_n=\prod_{d=n,n/2,\ldots,4}(1+x_d/2).
\]
This family has a successful strict tree down to the Gaussian field, also in a hidden cyclic chart. On the first child of (4) the same input repeats one level down. On the second child \(I'=O_E\) and the extra factor multiplying \(\alpha_{n/2}\) is \(2-x_n^2=(3/2)(1-x_{n/2}/3)\). More generally a pure child has weight \(\alpha_d A_0(1-rx_d)\) for rational \(A_0>0,\ 0\le r\le1/3\). Use \(U=\tau_d\). The two factors \((1+x_d/2)(1-rx_d)\) at \(x_d,-x_d\) have ratio and reciprocal strictly below 3. For \(0\le x<1\) the larger-to-smaller ratio is at most \((1+x/2)/(1-x/2)<3\), since \(0\le r<1/2\). Both eigenspaces have isometric sections in \(O_{K_d}\), and their relative-trace metric has extra factor
\[
       A_0(1-r/4)\big(1-[r/(4-r)]x_{d/2}\big)
\]
by \(x_d^2=(1+x_{d/2})/2\). The new coefficient remains in the allowed range. Finite terminal degrees may use ordinary exact SVP.

For the pure \(O_K\) input with weight \(\alpha_n\), this recursion at \(r=0\) gives minimum one. Hence the displayed \(I\) has minimum at least one and at most two, using \(1+i\in I\). The geometric mean of every factor \(1+x_d/2\) is at most \(e^{-1/36}\): \(x_d/2\) has mean zero and second moment \(1/8\), and \((\log u)''\le-4/9\) for \(1/2\le u\le3/2\). Since \(g_\alpha(I)=2^{2/n}\operatorname{GM}(\alpha_n)\), the normalized minimum is at least \(2^{-2/n}\exp(\log_2(n/2)/36)\).

The exact minimum of this tower for \(n\ge4\) is \(4/3+8/(3n^2)\), and the entire shell consists of the signed rotations of \(1-\zeta\). Indeed a pure correction \(A-Bx\) descends to \((A-B/4)-(B/4)x_{d/2}\). Starting with \(A=3/2,\ B=1/2\), after \(\log_2(n/4)\) steps the Gaussian cost is \(4/3+(1/6)4^{-\log_2(n/4)}\). This is strictly below the positive eigensection's grade at \(n/2\) (base grade two); the pure recursion recovers exactly the lower power roots. Restoring rotations of the negative section gives the asserted shell. Direct enumeration with the integer-scaled original Gram in degrees \(4,8,16,32\) gave \(3/2,11/8,43/32,171/128\), with respectively \(8,16,32,64\) signed words.

One can also give the top relative cross term unbounded coefficient one-norm while keeping the entire successful tree. For large \(n\), write \(x=x_n,\ v=x_{n/2}=2x^2-1\), and choose a real \(W\in E\) negated by \(\tau_{n/2}\) with house at most one. Change only the top factor to
\[
  1+h,\qquad h=x/2+x^2z/16,\qquad z=x(1-v/2)(1-v)^2W/6 .
\]
Here \(\tau z=-z,\ |z|\le1\) at every place. For the same mixed \(U\), the strict test is \(x/(2+x)<h<x/(2-x)\). The distance of \(x/2\) to either endpoint is at least \(x^2/6\), and \(x\ne0\), proving the claim. The positive child stays the same, and the negative child's extra factor becomes \(2-x^2-x^3z/8\). Its change has magnitude at most \(1/8\) relative to the old factor, which is at least one. On its next pure cut the larger-to-smaller paired ratio of \((1+v/2)(3-v)\) is at most \(3/2\), as seen from \((6+v-v^2)/(6-v-v^2)\). The change raises this bound by at most \(9/7\), so the pure test still applies. Its next trace removes the change exactly: \((1+v/2)x^3z\) equals a rational constant times \((1-v^2/4)(1-v^2)^2W\), which is negated by \(\tau_{n/2}\). All subsequent children coincide in metric with the preceding recursion. The top weight stays within fixed positive factors of the original, so the normalized minimum still grows. The obstruction to every pure top map also persists, since the ratio of the extreme values of \(1+h\) is at most \(25/7\).

For an explicit dense choice, let \(\eta=\zeta^2\). Take \(M=n/1024\) for dyadic \(n\ge2^{12}\). Choose a length-\(M\) Rudin–Shapiro polynomial \(S_M\) with signs as coefficients and house at most \(\sqrt{2M}\). Put
\[
 W=\frac{\eta^{33}S_M(\eta^{32})+\eta^{-33}S_M(\eta^{-32})}{2\lceil\sqrt{2M}\rceil}.
\]
All support exponents are odd in \(\eta\); the two bands and their coefficient packets stay disjoint after multiplying by the fixed Laurent polynomial \(x^3(1-v/2)(1-v)^2\). Indeed the packet radius in \(\zeta\) is at most \(3+2\cdot3=9\), while the spacing is 64, the first center is 66, and the highest positive center is less than \(n/4\). Their coefficient one-norms add without wrap or cancellation, and the unperturbed coefficients at \(\pm1\) are separate. Thus the conductor-fold cross term \(\zeta h\) has coefficient one-norm \(\Omega(\sqrt n)\) in this chart. The price above uses the mixed parity certificate, including its input-only search. [Conductor-fold comparison](../../CONDUCTOR_FOLD.md) · [Earlier dense normalized Rudin–Shapiro weights](TWO_CHILD_MINIMA_IN_A_RAMIFIED_FOLD.md#a-dense-relative-weight-and-the-large-coupling-boundary)

## A limit on general first-shell coverage

The coefficient acquisition gives a test on the source ideal class. For any passing \(b\), the integral ideal \((b)/(I/\tau I)\) has norm at most \((5/2)^{n/2}\) and represents the inverse of \((1-\tau)[I]\) in additive class notation. There are at most \((5/2)^n\zeta_K(2)\le\exp(O(n))\) integral ideals up to this norm. On the canonical unitary class group the image of \(1-\tau\) has size at least \(n^{n/8}\exp(-O(n))\), and its fibers all have equal size. Therefore at most \(n^{-n/8}\exp(O(n))\) of these classes can pass even a single standard half cut, for any allowed weight. The successful high-normalized families above and this count refer to the actual first-shell operation. A uniform algorithm for all high-minimum classes still needs another way to select a minimum-bearing subspace. [Size of the involution image](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

## Using scalar competitors of the unknown shortest word

The headless interlocutors suggested using \(q(uw)\ge\mu\) for a shortest \(w\) and a trial unit \(u\). One can acquire the entire positive cone of these tests at a specified margin, for all nonzero algebraic integers \(u\). Let \(0<\eta\le1\) be rational. Suppose \(t\in[-1,1]\), nonnegative \(c_u\) of finite support, and a nonscalar \(U\) with the same congruence satisfy at every place
\[
        C_t+\sum_{0\ne u\in O_K}c_u(u\bar u-1)\ \le\ 3-\eta.          \tag{5}
\]
The rotation-orbit conclusion follows as before. Multiplication by \(u\ne0\) preserves nonzeroness and ideal membership, so each extra term has nonnegative pairing with the first profile \(\alpha w\bar w\). Weak inequalities with at least one strict also suffice when verifying an individual certificate, since that profile is positive at every place.

Delete the power roots from (5), since their terms vanish. All remaining \(q_0(u)\) are integers at least two. Averaging (5) adds \(\sum c_u(q_0(u)-1)\) to the left side of the first inequality in (2). This sum is less than four, using \(B\ge1\) and \(q_0(a)-2|a_0|\ge-1\). The same \(a\) catalogue suffices. The bound \(B<5/2\) also survives. If \(B\ge5/2\), the previous classification leaves \(a=0,\pm2,\pm1+r\), each with \(q_0(a)-2|a_0|=0\). The cases \(a=\pm1\) stay impossible since the averaged bound gives \(B<4\). Thus \(\sum c_u\le3-B\le1/2\). The norm and eigen-sign argument still forces \(\epsilon-a\) to be a root since \(B<4\). Each \(R_\sigma^2\) is at most \(4+\sum c_u\le9/2\), using \(u\bar u-1\ge-1\) pointwise. Pairing reciprocals gives \(B\le(9/2+2/9)/2<5/2\), a contradiction. Hence the preceding unary list covers all maps passing (5).

Take \(K_0=\lceil1+8/\eta\rceil\). Dropping all \(u\) with \(q_0(u)>K_0\) worsens each place inequality by at most their total weight, at most \(4/(K_0-1)\le\eta/2\). All remaining \(u\) are sums of at most \(K_0\) signed power roots, since \(\sum_j|u_j|\le q_0(u)\). Generate these sums, filter by coefficient norm and remove duplicates. The \(n^{O(1/\eta)}\) columns retain a certificate of margin \(\eta/2\) whenever (5) holds. This requires neither a proposed list of units nor the unknown first profile.

For each acquired \(a,b\), solve a rational LP in \(t\) and the retained weights, including \(\sum c_u\le4\). Approximate every place coefficient, including the constant term and the slope in \(t\), within \(\eta/100\) by certified field arithmetic. Require the rounded left sides to be at most \(3-\eta/4\). The error per constraint is at most \(6\eta/100\), which preserves every promised certificate and makes every solution strictly valid. Check the resulting rational certificate in \(K^+\). The LP and the bit sizes of a feasible basic solution are polynomial in the written catalogue size and input height. This costs \(2^{O(\log^2(2n))} n^{O(1/\eta)}\operatorname{poly}(\beta)\) for one node and for the successful-tree search. Only the pairs \(a,b\) branch, so the LP cost is charged per node. The full search stays strict quasipolynomial for \(\eta^{-1}=O(\log(2n))\). At smaller margins any separately priced finite scalar catalogue can still be used with exact witness verification.

There is an exact zero-margin test for any acquired finite catalogue. If the corrected left sides are all at most three and some non-root \(u\) has \(c_u>0\), the two eigensections contain **one** parent minimum, even for \(t=\pm1\). Otherwise every rotation of every shortest word would have both half-sums nonzero. The orbit inequality, followed by the nonnegative scalar pairings, then forces \(q(uw)=\mu\) for every shortest \(w\). Multiplication by \(u\) would permute a finite nonzero set. This forces \(u\) to be a root of unity. The weak version of (2) and the same \(5/2\) list suffice. In the sole possible \(B=4\) case, \(a=\pm1\), the positive non-root weight contradicts the weak mean bound.

The closed test has polynomial bit cost in the written catalogue and input. Delete all roots and put \(\sum c_u\le4\). If a closed feasible vertex has positive total weight, its total weight exceeds a computable \(2^{-L}\) for polynomial \(L\). Such a vertex exists whenever any feasible point has positive weight. In a basic solution at most the number of place rows plus four variables can be positive. Its nonzero minors lie in the common real field of degree at most \(n\). Clear their denominators, bound every conjugate by Hadamard and use the nonzero integer norm to obtain \(L\). Impose \(\sum c_u\ge2^{-L}\) and maximize the least place margin over the rational box in \(t,c\) with these two rational sum bounds. The same minor estimate separates a nonzero optimum from zero. Approximating the place coefficients and solving the rational LP to less than one quarter of this separation, including the factor six for the bounded variables, decides its exact sign. No weight witness is needed to price the original eigensections. In particular the exact closed test on all \(q_0(u)\le K_0\) has the stated quasipolynomial cost for \(K_0=O(\log(2n))\).

For example take \(I=O_K,\ \alpha=\beta(1+11x/20)\) with \(x=\operatorname{Re}\zeta\) and \(\beta\) a positive lower-field factor. The pure map \(U=\tau\) has uncorrected \(C_t=(1-11x/20)/(1+11x/20)>3\) at a place for \(n\ge8\). The scalar \(u=1+\zeta,\ c_u=2/3\) gives
\[
       \frac{1-11x/20}{1+11x/20}+\frac23(1+2x).
\]
This is convex on \([-1,1]\); its maximum there is \(25/9\), giving margin \(2/9\). Such factors may be iterated with pure children. The example separates the tests for the **same** physical endomorphism. The mixed map \(\zeta+(1-\zeta)\tau\) also works on this source under (1) with \(t=1/10\). The new guarantee is acquisition over the full scalar-competitor cone at a controlled margin. The source-class obstruction persists, since \(B<5/2\) still holds.
