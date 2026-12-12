# Acquiring conductor directions with few attainable targets

Let \(L\) have rank one over \(\mathbb Z[\zeta_{2n}]\), with \(n=2m\) dyadic and a positive rational invariant metric. Fix the half-field \(F=\mathbb Q(\zeta_{2n}^2)\). For an \(F\)-line \(W\), put \(C=L\cap W\), let \(\pi\) be real orthogonal projection away from \(W\), and write \(Q=\pi L\) in its induced metric. The attainable target count is
\[
 N_Q(B)=\#\{y\in Q:\|y\|^2\le B\}.
\]
Each counted target has an original integral lift and a real lift through the radius. Its cheapest integral lift may exceed that radius. This is precisely the first-edge count after both the joint real ellipsoid and the integral image test. Any surjective \(F\)-functional with kernel \(W\), priced with its induced quotient metric, gives the same count. [Affine conductor targets](RELATIVE_AFFINE_CHILDREN.md)

**High-ratio direction list.** For all sufficiently large \(n\), if \(B\ge .032n\,g(L)\), every \(W\) with \(g(C)\ge1.64g(L)\) has \(N_Q(B)\ge \exp(cn)\) for an absolute \(c>0\). Here \(g(M)=\operatorname{covol}(M)^{2/\operatorname{rank} M}\). One quantum quasipolynomial first-edge calculation produces \(O(\log n)\) lines including every direction whose width is below this threshold. The algorithm works with nonprincipal modules and requires no preselected defining row, ideal class, or generator-height bound. A list member can still have exponentially many targets. Testing its width, finding its targets and optimizing in the surviving affine fibers have separate costs.

## Counting at a translate

In a rank-\(m\) Euclidean lattice \(Q\) choose \(x>1/2\) and put \(r=\sqrt{xB}\). Some translate of the closed ball of radius \(r\) contains at least \(\operatorname{vol}(B_m(r))/\operatorname{covol}(Q)\) lattice points, by averaging over a fundamental domain. Subtract its center and send every resulting \(u\) to
\[
 \frac{1}{r}\bigl(u,\sqrt{r^2-\|u\|^2}\bigr)\in S^m.
\]
Take an inclusion-maximal subset with pairwise inner products at most \(s=1-1/(2x)\). Its cardinality is at most the spherical code bound \(A(m+1,s)\). Assign every point to a center at squared chord distance at most \(2(1-s)\), including each center itself. Differences from the busiest center are distinct **centered integral** targets of squared norm at most \(2r^2(1-s)=B\). In particular
\[
 N_Q(B)\ge \frac{\pi^{m/2}(xB)^{m/2}}{\Gamma(m/2+1)\,g(Q)^{m/2} A(m+1,s)}.                 \tag{1}
\]
No location of the translate is needed to apply this lower bound.

Take \(x=5/6\), \(s=2/5\), \(\rho=23/500\), and \(u(\rho)=(1+\rho)\log(1+\rho)-\rho\log\rho\), using natural logarithms. The finite harmonic bound gives \(\log A(m+1,s)\le m u(\rho)+o(m)\) since \(2\sqrt{\rho(1+\rho)}/(1+2\rho)>.4017>s\). More explicitly, at \(D=m+1\), \(t=\lceil\rho D\rceil\), \(w=\lfloor\sqrt t\rfloor\ge2\), check the last-\(w\) tridiagonal lower bound in the cited proof against \(s+1/1000\). When it passes one may use \(A(D,s)\le2000(1-s){D+t\choose t}\) in (1). It passes for all sufficiently large \(D\). Thus the error in
\[
 \frac1m\log N_Q(B)\ \ge\ \frac12\log\left(\frac{2\pi e B}{m\,g(Q)}\,x e^{-2u(\rho)}\right)-o(1)            \tag{2}
\]
depends only on \(m\). [Finite harmonic bound and its finite-size test](FINITE_HARMONIC_JOIN.md)

An integral basis adapted to the primitive sublattice \(C\) gives \(g(Q)g(C)=g(L)^2\). In (2) the quantity inside the logarithm is therefore at least \(2\pi e\cdot 2\cdot .032\cdot1.64\,x e^{-2u(\rho)}>1\) on the excluded directions. The numerical inequality is strict. On the remaining directions \(g(C)<1.64 g(L)\) and \(1.64<\sqrt e\). The intrinsic binary-form construction on the rank-two \(O_F\)-module \(L\) gives a nonzero homogeneous form of degree \(O(\log n)\) vanishing on all such saturated lines. Factoring its binary specialization names the directions without choosing a short point on any of them. This uses just the auxiliary approximate-vector call and rational-root extraction of the cited theorem. It does not require \(B\le1.64g(L)\). Clear metric denominators before invoking the construction. [Intrinsic direction bound](BINARY_FORM_DESCENT.md)

For an affine parent, split out its real perpendicular offset and use the remaining cap \(b\) in its homogeneous space. Its projected targets form a translated lattice \(y_0+Q\). If any attained target \(y\) in this affine image satisfies \(\|y\|^2\le b\), at least half of the centered \(v\in Q\) with \(\|v\|^2\le b-\|y\|^2\) give \(\|y+v\|^2\le b\), pairing \(v,-v\). Inequality (1) then bounds the whole affine target count from below with budget \(b-\|y\|^2\) and a factor one half. For example, a subexponential-width affine projection forces the slack above **every** named target to be at most \((1+o(1))m g(Q)/(2\pi e x e^{-2u(\rho)})\) along growing-degree sequences. The centered high-ratio list directly applies at a homogeneous root. A fixed nonzero translation can place all candidates close to the boundary.

## A native family with an exponential frontier in every half-dimensional projection

The scalar root acts irreducibly over \(\mathbb Q\) and is an isometry. The first canonical minimum-slope sublattice is preserved by this action, so it has full rank. Thus \(L\) is Euclidean semistable: every nonzero sublattice \(C\) has \(g(C)\ge g(L)\). For **any rational subspace of dimension \(m=n/2\)**, the determinant identity for its saturated kernel gives \(g(Q)\le g(L)\). This applies even to projections chosen with full knowledge of a shortest word and to rational subspaces without a field structure. [Rank-one semistability proof](BINARY_FORM_DESCENT.md)

In (2), if \(B\ge .053n\,g(L)\), the quantity inside the logarithm is at least \(4\pi e\cdot .053\,x e^{-2u(\rho)}>1.034\). Hence every such projection has \(\exp(\Omega(n))\) distinct attainable targets. More generally any fixed positive margin over \(B/(n g(L))=1/(4\pi e x e^{-2u(\rho)})\) suffices. The error term is independent of the subspace.

For a concrete family at its first shell, take \(2^{2n}\le p<2^{2n+1}\), \(p=1\bmod 2n\), and the usual coefficient lattice of index \(p\). Set \(z=14/25\). The theta estimate for \(.86n\) has exponent
\[
 \log_2(1+2z+2z^4/(1-z^5))-.86\log_2 z<1.939.
\]
Each nonzero word through that cap has nonzero integral norm of magnitude at most \((.86n)^{n/2}\), so it can vanish at a split root in this interval for only \(O(\log n)\) primes. The split-prime count is \(2^{2n-o(n)}\) by the same Siegel–Walfisz argument, with \(2n=O(\log p)\). For all but an exponentially small proportion of these primes, \(\mu>.86n\) simultaneously for all their primitive roots. Since \(g(L)=p^{2/n}\le16\cdot2^{2/n}\) and \(.86/16>.053\), every rational half-dimensional projection on every such input has exponentially many attained targets through the **true minimum**. The inputs have polynomial bit length in \(n\). This excludes a quasipolynomial algorithm that explicitly lists the entire honest projected frontier at this threshold, even at its first cut. The statement leaves open a minimum-specific target selector or a joint price that skips most of the frontier.

Splitting a preselected half-dimensional quotient into smaller fixed reading blocks has the same full-prefix obstruction. Every integral target of the cumulative quotient with a real preimage through \(B\) has an integral preimage and a real preimage for every prefix. Thus exhaustive prefix search using both of those necessary tests retains every such terminal tuple. More generally for a rational projection of rank \(d\), semistability and \(g(Q)^d g(C)^{n-d}=g(L)^n\) imply \(g(Q)\le g(L)\). Applying (2) in dimension \(d\) at \(B\ge.053ng(L)\) gives \(\log N_Q(B)\ge(d/2)\log(1.034n/(2d))-o(d)\) for growing \(d\). This covers any fixed flag reaching total rank \(n/2\). The [adaptive projection bounds](ADAPTIVE_PROJECTION_WIDTH.md) cover small rank increments on arbitrary prefixes and large increments along the zero path of a short tower.

## A second congruence at smaller native primes

In the coefficient lattice write \(Y=\zeta^2\), \(S=\mathbb Z[Y]\), \(\theta=\omega^2\), \(\mathfrak q=(p,Y-\theta)\). The native ideal in \(S^2\) consists of \((u,v)\) satisfying \(u(\theta)+\omega v(\theta)=0\bmod p\), with \(\omega\) of order \(2n\). Consider an arbitrary \(F\)-linear output \(au+bv\), \(D=aS+bS\), \(h=a\bar a+b\bar b\). The induced projected norm at \(y\) is \(\operatorname{Tr}_{F/\mathbb Q}(y\bar y/h)/m\). Its image ideal is \(D\) or \(\mathfrak qD\). The latter occurs when the locally normalized projective row agrees with \((1,\omega)\) at \(\mathfrak q\). This is what it means for that projection to absorb the native check. The saturated coefficient row in \(S^2\) consists of all \((az,bz)\) with \(z\in D^{-1}\). Its squared normalized covolume is
\[
 H=\left(\frac{N(h)}{(ND)^2}\right)^{1/m}.
\]
The kernel in \(S^2\) has the same value by replacing \((a,b)\) by \((-b,a)\). For an absorbed projection this kernel already lies in the native lattice and the projected \(g(Q)=p^{2/m}/H\). A full projection contains a nonzero projected coefficient monomial of cost at most one. Its \(m\) lower-field rotations are independent, and signed sums of a small linear number give exponentially many affordable targets at linear \(B\). [Orthogonal projection indices and the full-image count](ORTHOGONAL_CONDUCTOR_INDEX.md)

Take \(2^{n/4}\le p<2^{1+n/4}\). For all but an exponentially small fraction of such split primes, simultaneously for every choice of root, the native minimum exceeds \(.0343 n\). At \(z=1/57\),
\[
 \log_2(1+2z+2z^4/(1-z^5))-.0343\log_2 z < .249822.
\]
The number of coefficient words through this energy is at most \(2^{.249822n}\); each nonzero word's absolute field norm admits only \(O(\log n)\) primes in the interval. The split-prime count used in the native test gives the assertion. At \(B\ge .0343n\), using \(p^{2/m}\le 2\cdot2^{2/m}\) in (2), every absorbed row with \(H\ge2.995\) has exponentially many attainable targets. Indeed \(2\pi e\cdot .0343\cdot2.995\,x e^{-2u(\rho)}>1.0025\). [Native prime count and norm test](RAMIFIED_BLOCK_TRANSFER.md)

Suppose both this row and its orthogonal sibling \((-\bar b,\bar a)\) absorb the native check. Then \(r=b/a\) satisfies
\[
 r(\theta)=\omega,\qquad r(\theta^{-1})=-1/\omega .
\]
Interpret these as projective reductions, dividing out any common local factor first. The second equality follows by conjugating the sibling's normalized row. Impose these two homogeneous projective conditions on a variable pair in \(S^2\) to form a module \(L_2\). The two distinct places \(\mathfrak q,\overline{\mathfrak q}\) give independent conditions by CRT. Thus \([S^2:L_2]=p^2\) and \(g(L_2)=p^{2/m}\). On every row line meeting the two reductions, all its integral points belong to \(L_2\), so its squared normalized covolume in \(L_2\) is still \(H\). Since \(p^{2/m}\ge2\), all rows of \(H<2.995\) on this chart have \(H<1.5g(L_2)\). The first binary auxiliary-form step applies to a projective rank-two \(S\)-module in an invariant metric: its determinant identity and intrinsic direction proof both use just that module and its \(F\)-Hermitian metric. This step outputs all exceptional row lines, and hence all their kernel lines. It makes no descent assumption on \(L_2\) as an upper-field module.

This gives input-only acquisition of every both-absorbed chart of subexponential width at the true minimum on the stated native primes. More generally a written quasipolynomial list for the second projective reading gives all low-width charts with that reading by trying the corresponding \(L_2\) modules. There are two arithmetic supplies for these values. For \(A=(a)D^{-1}\), \(A'=(b)D^{-1}\), the generalized Hölder inequality yields
\[
 (NA)^{2/m}+(NA')^{2/m}\le H.
\]
For a mixed row of \(H<2.995\) both positive integral norms are strictly less than \(p\). Hence \(r\) is finite and nonzero at every \(p\)-site. If \((r)\) is conjugation-stable, \(r/\bar r\) is an integral unit of modulus one at every embedding and thus one of the \(2m\) roots of unity of \(F\). Trying their evaluations supplies \(r(\theta^{-1})\) from \(r(\theta)=\omega\). Alternatively, if \(r\bar r\) has degree at most \(e=\operatorname{polylog}(n)\), its absolute multiplicative Weil height is at most \(H\): the projective sup-norm height of \([a:b]\) is at most \(\sqrt H\), and heights are submultiplicative. Enumerate primitive integer polynomials of degrees \(j\le e\) with coefficients bounded by \(2^j H^j\) using \(2.995\) for the unknown \(H\). This contains the minimal polynomial by the Mahler coefficient bound. Factoring modulo \(p\) supplies every possible finite reading of \(r\bar r\) at \(\mathfrak q\), hence the conjugate reading on division by \(\omega\). There are \(\exp(O(e^2))\) polynomials and at most \(e\) roots per polynomial. No primitive polynomial reduces identically to zero.

For arbitrary single absorption, low \(H\) alone has supplied no list for the missing conjugate reading. When the sibling is unabsorbed its full image \(\bar D\), with weight \(1/h\), is isometric via conjugation to the dual of the native homogeneous kernel with coefficient norm. One projected coefficient of this image has squared length at most \(1/2\) because the two costs add to one. The kernel dual therefore has Hermite ratio at most \(H/2<1.5\) in this range. This prices exact dual SVP on an already known kernel by binary descent; it does not identify the kernel or an admissible affine target.

At the higher native rate \(2^n\le p<2^{n+1}\), the ordinary one-flag direction list already suffices on almost all split primes. The same theta estimate at \(z=1/8\) has exponent below one for \(B=.15n\). Thus \(\mu>.15n\) typically, while \(g(L)=p^{2/n}\le 4\cdot2^{2/n}\). The general \(.032n g(L)\) theorem applies at the minimum for large \(n\), including charts where the second reading is unknown.

## Finite arithmetic check

On \(n=64,p=4481,\omega=3107\) take \(a=1\), \(b=1-Y\). At the two primes the readings are \(\omega\) and \(-1/\omega\). Here \(H^{32}=N(3-Y-Y^{-1})=23725150497409\). Integer arithmetic gives \(H>(5/3)p^{1/32}>\sqrt e\,p^{1/32}\), while \(H<(41/25)p^{2/32}<\sqrt e\,p^{2/32}\). Thus this specific line qualifies under the two-flag intrinsic threshold. Its kernel contains \(\zeta^2+\zeta-1\) of energy three, the minimum since distinct signed monomials have distinct evaluations. This prime is outside the asymptotic interval at degree 64. The replay checks the root, both orientations, the exact norm and determinant comparisons, and the numerical inequalities used above. It does not run the quantum binary auxiliary-form solver. [Exact arithmetic replay](../code/experiments/attained_projection_width.py)
