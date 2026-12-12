# Short-word lists through small-index defects in dyadic towers

Alexander Kolpakov

Let \(I\) be a rank-\(r\) lattice over \(O=\mathbf Z[\zeta_{2n}]\), where \(n\) is dyadic. Its written rational positive Gram \(G\) defines squared length \(q\), and its mark is an isometry. Write \(\mu(I)\) for the first positive squared length and \(g(I)=\det(G_I)^{1/(rn)}\) in an integral basis. A verified sequence of quadratic splits of an overmodule \(L\supset I\) yields the **complete list** through \(T\mu(L)\). At index \([L:I]\le n^c\) for fixed \(c,r\), an input-computable constant \(T\) suffices to recover the original minimum and all its ties. This includes hidden unary binomial and cubic towers with nonprincipal ideal defects, and a separate deterministic Gram test at higher rank.

The four-reading construction for binomials, the signed-rotation linear program and the small-index application arose in the two independent acquisition and global-search dialogues, rounds 35–37. Earlier results supply the ideal chart recognizers, the overideal scan, and list decoders for individual readings. [Hidden factors in dyadic towers](BLIND_BINOMIAL_TOWERS_AND_SHORTEST_WORDS.md) · [Small-index overideal enumeration](../../HIDDEN_DIAGONAL_DOMINANCE.md) · [Decoding from integral readings](ARCHIMEDEAN_LIST_DECODING_OF_INTEGRAL_READINGS.md)

## A verified split

At a quadratic step suppose the integral parent is \(U\oplus XU\), where \(U\) lies over the lower dyadic field \(E=\mathbf Q(Y)\), \(Y=X^2\). Identify a word with \((u,v)\in U^2\). Let \(H\) be the positive child Gram on one arm. Take distinct signed powers \(R\) of \(Y\), acting as field scalars on every track. Test the exact rational identity
\[
 q(u,v)=\rho\big(H[u]+H[v]\big)+\sum_R w_R H[u+Rv],\qquad
 w_R\ge0,\quad\sum_Rw_R=1-\rho,\quad w_R\le\rho,\quad \rho\ge1/3.       \tag{1}
\]
Here \(R\) preserves \(U,H\). In matched integral arm bases the diagonal blocks must both equal \(H\), and the upper off-diagonal block must equal \(\sum_R w_R HR\). A rational linear program checks the constraints and supplies weights of polynomial bit length. Omit zero weights. To require at most \(M_0\) mixed readings, try all subsets of at most \(M_0\) candidate rotations at each level for \(n^{O(M_0)}\) times polynomial work. The next child Gram is the diagonal block itself and is independent of the weights.

The readings \(u,v\) have weight \(\rho\), and \(u+Rv\) has weight \(w_R>0\). Total weight is \(1+\rho\); the largest weight is at most \(\rho\). Any two readings determine both vectors. For two mixed readings, invert the nonzero field scalar \(R-R'\) on all tracks. A nonzero parent therefore has at most one zero reading. The other readings have weight at least one in total, so \(\mu(q)=\mu(H)\), attained at \((u,0)\) for shortest \(u\). The equality uses the actual restricted Gram including its inherited scale.

Normalize grades by this common minimum. If a word of grade \(t>0\) has a zero reading, some remaining reading has grade at most \(t\). These two readings reconstruct the parent using one nonzero recursive record. Otherwise let \(a\le b\) be the two cheapest reading grades and \(w\) the weight of the first. Then
\[
                  t\ge wa+(1+\rho-w)b\ge b+\rho a.                    \tag{2}
\]
Fix a common verified lower bound \(\rho_0\) on \(\rho\), and put \(p=\log 2/\log(1+\rho_0)\). For \(0\le z\le1\), convexity gives
\[
 (1+z^p)^{1/p}\le1+(2^{1/p}-1)z=1+\rho_0z.
\]
Use \(z=a/b\) to get \(t^p\ge a^p+b^p\). Each nonzero leaf grade is at least one. Thus every word through relative cap \(T\) has a reconstruction with at most \(T^p\) nonzero leaves, including seam cancellations and ties. Universally \(p\le\log 2/\log(4/3)<5/2\); \(T^3\) is a simpler bound.

## Pricing every reconstruction and every rejection

Suppose there are \(l=\log_2(n/s)\) quadratic levels, bottom field degree \(s\), and at most \(R_0\ge2\) positive readings per split including both arms. At each depth compute just one complete list at the **same** normalized cap \(T\ge1\). At a parent try every pair of distinct readings with two values from the child list, including zero. Invert the two equations, test the reconstructed \(u,v\) for membership in \(U\), and check their actual parent grade. Deduplicate in ordinary rational coordinates. Equation (2) and the zero-reading branch prove by induction that the list is exact.

A reconstruction with at most \(T^p\) nonzero leaves has at most \(1+lT^p\) nodes. One can specify the ordered tree by a constant number of symbols per node, and the reading choices by \(O(\log(2R_0))\) bits per node. The bottom list in dimension \(rs\) contains at most \((1+2\sqrt T)^{rs}\) points by packing. Thus the logarithm of every list size is
\[
             O\!\left(T^p[(1+l)\log(2R_0)+rs\log(2+T)]\right).          \tag{3}
\]
Obtain the bottom minimum by exact SVP. For the least integer \(b>2\sqrt T\), take a closest representative to zero in each class modulo \(bU\) in the bottom lattice. Two affordable representatives of the same class would differ by a nonzero vector of length at least \(b\sqrt{\mu(U)}\), exceeding their combined lengths. Hence this gives all affordable records using \(b^{rs}\) exact ordinary CVPs. At each subsequent step even the rejected reconstructions require at most \(O(R_0^2)\) times the **square** of the child list size trials. The total cost is the exponential of (3) times polynomial bit work. [Deterministic single-exponential CVP and SVP](https://doi.org/10.1137/100811970)

The Gram, lattice and field tests use exact rational arithmetic. In an integral basis the determinant of a positive rational Gram divided by a bound on its other eigenvalues gives a lower bound on its smallest eigenvalue. Every retained word therefore has polynomial bit height in the dimension, the written Gram and the binary cap. A proposed pair requires one inverse matrix for known scalar readings applied to bounded child coordinates; determinants give the same polynomial bit bound even for rejected pairs.

## Reaching the input's first grade

Write \(h=[L:I]\), an index of ordinary additive lattices. The \(n\) rotations \(w,Xw,\ldots,X^{n-1}w\) of any nonzero \(w\in L\) are rationally independent at every positive \(K\)-rank. A polynomial of degree less than \(n\) cannot annihilate a nonzero field coordinate. For the proof choose \(w\) shortest in \(L\). If \(\binom nk>h\), two distinct \(k\)-subset sums agree modulo \(I\), giving a nonzero difference of grade at most \(4k^2\mu(L)\).

On a fixed \(k\)-subset, independent uniform signs give expected grade \(k\mu(L)\) by cancellation of cross terms. At least half of all \(2^k\binom nk\) distinct signed sums have grade at most \(2k\mu(L)\). Whenever \(2^{k-1}\binom nk>h\), a collision between two such sums improves the available cap to
\[
                         \mu(L)\le\mu(I)\le8k\mu(L).                    \tag{4}
\]
Use the smaller applicable bound. The algorithm needs neither these sums nor a collision search. Filter the complete tower list by original membership, remove zero, and compare original grades. Every shortest word of \(I\) survives, including any word imprimitive in \(L\).

For \(h\le n^c\) with fixed \(c\), \(k=\lfloor c\rfloor+1\) succeeds for all sufficiently large \(n\) because \(\binom nk\ge(n/k)^k\). The finitely many smaller degrees depending only on \(c\) use ordinary exact SVP in dimension \(rn\); all ties, when desired, follow from at most one affordable vector in each residue class modulo \(3I\) at the attained minimum. For varying index, compute the smallest \(k\le n\) meeting the relevant numerical test or decline this certificate.

## Acquiring a unary tower with an unknown defect

Given a written marked unary lattice, choose a nonzero rational field generator and convert the lattice to a fractional ideal \(I\) using its mark orbit. Transport the actual form in the same chart. Every \(O\)-overideal of index at most \(H_0\) is \(L=A^{-1}I\) for an integral ideal \(A\) with \(NA\le H_0\), including nonprincipal \(A\). There are \(O(H_0^2)\) such ideals uniformly in \(n\), by the bounded Euler product for \(\zeta_K(2)\). List prime ideals of norm at most \(H_0\) by deterministic Berlekamp over rational primes through \(H_0\), treating the sole dyadic prime separately. Enumerate ordered products in nondecreasing prime order through the norm cutoff. This takes \(\operatorname{poly}(H_0,n,\beta)\) including all rejected candidates. The physical metric on \(L\) is the rational extension of the given Gram. [Complete overideal scan](../../HIDDEN_DIAGONAL_DOMINANCE.md)

For a directly presented canonical binomial or cubic tower, use conjugate-ideal sums, planar or four-dimensional shortest vectors, and verified extension of the residual ideal to recover the integral blocks. For arbitrary marked-Gram presentations of those towers, apply the Gram-only shape recognizer to each \(L\). In any temporary chart \(q(x)=\operatorname{av}_K(\alpha x\bar x)\), the ideal \(\mathcal H=\alpha L\bar L\) is intrinsic. The ratio to the sum with its half-conjugate isolates the orbit's common real curvature ideal up to the dyadic power trial. The real linear or cubic shape is recovered by lattice reduction in coefficient dimension two or four, with the small-coefficient and small-degree cases of the recognizer. Try each accepted sequence of entirely positive curvatures down to the chosen bottom degree. Divide the Gram by their product, obtain an ordinary orthogonal decomposition, and group its cyclic orbit under the given mark into relative-power blocks. On a true tower the indecomposable summands refine its hidden blocks.

Verify the integral direct sums, scalar rotations and identity (1) on the **original physical** Gram and every inherited diagonal block. A wrong shape or an incomplete decomposition succeeds only by passing these direct checks. A constant menu of shape types and dyadic trials per level yields \(n^{O(1)}\) paths. Calling decomposition once per path suffices for the time bound. At an accepted step the residual curvature ideal is the conjugate sum divided by at most \(\pi^2\), where \(\pi=1-X\). A sandwich \(DO\subseteq\mathcal H\subseteq D^{-1}O\) therefore continues with \(2D\) at the next level. The trial curvature ideal contains \(2D^2 O\), bounding the binary heights of its shortest polynomial representatives in the coefficient planes. Products through \(\log_2 n\) levels and the corrected Grams retain polynomial bit length. [Recognition from the Gram and mark](RECOGNIZING_TWISTED_TOWERS_FROM_A_MARKED_GRAM.md) · [Orthogonal decomposition and the marked orbit](../../INDECOMPOSABLE_REDUCTION.md) · [Decomposition complexity and amplification](AMPLIFICATION_AND_HIGH_MINIMUM_SEARCH_AUDIT.md)

For a binomial \(a+bX\) in a quadratic split, put \(D=(|a|-|b|)^2,\ u_0=|ab|,\ C=D+2u_0\). In the tower coordinates the actual restricted Gram \(H\) is \(C\) times the unscaled child Gram. The two mixed rotations are \(\operatorname{sign}(ab)\) and \(\operatorname{sign}(ab)Y\), each with weight \(u_0/C\), and the arm weight is \(D/C\). Thus \(D\ge u_0>0\) suffices. A unit factor has no mixed readings. This includes the \(3+X\) tower at all depths and imposes no numerical height bound on the safe binomial coefficients.

For \(f=M^2+MX+X^2-MX^3\) with \(M\ge10\) even and \(M\equiv1\bmod3\), put \(C=(M^2+1)^2\). The identity
\[
                   f\bar f=C+M^3(X+X^{-1}-X^3-X^{-3})
\]
makes the upper cross operator in normalized child units multiplication by \((M^3/C)(1+Y-Y^2-Y^{-1})\). Use the four rotations \(1,Y,-Y^2,-Y^{-1}\), each with weight \(M^3/C<1/10\), and arm weight \(1-4M^3/C>3/5\). The rotations are distinct at the blind cubic degrees. Thus the list argument applies to mixtures of the binomial and cubic layers. For the fixed-parameter examples over a fixed bottom field, the tower minima have \(\mu(L)/g(L)=n^{\Omega(1)}\). Every polynomial-index defect retains polynomial growth since \(\mu(I)\ge\mu(L)\) and \(g(I)/g(L)=[L:I]^{2/n}=1+o(1)\).

## A deterministic chart at any fixed rank

Choose \(r\) vectors independent over \(K\) from the input basis, using exact rational rank tests on their mark orbits. These orbits give a rational field chart in \(K^r\). For each standard bottom field \(F=\mathbf Q(X^{n/s})\) being tested, project \(I\) to its \(n/s\) relative-power coefficient positions and take the sum \(U_0\) of the projected \(O_F\)-modules in \(F^r\). Form the explicit overmodule
\[
                         L=\bigoplus_{j<n/s}X^j U_0 .
\]
It is mark-stable, has rank \(rn\), and contains \(I\). Compute the ordinary index by HNF and enforce the index budget. In each aligned quadratic split test (1) on the actual transported Gram and recurse on its common diagonal block. This requires only ordinary integral bases of \(U_0\), including when it is nonfree over \(O_F\). There are \(O(\log n)\) possible bottom fields. Rejected index and unrestricted LP checks use polynomial bit time in the written chart. The positive guarantee is for the computed index and LP tests in this chart. [Earlier two-child Gram tests](TWO_CHILD_MINIMA_IN_A_RAMIFIED_FOLD.md)

For fixed \(c,r\), bottom degree \(s=O(\log^2 n)\), and index \(H_0=n^c\), (3) is \(O_{c,r}(\log^2 n)\), even for \(R_0=O(n)\). Include every overideal, curvature candidate, LP and off-cap pair rejection. The unary marked-Gram recognizer uses a bounded-error quantum ordinary decomposition, amplified across the bounded number of trials to any specified fixed success probability. Every returned answer is exact; randomized recognition can decline. The direct rank-\(r\) chart and the directly presented canonical ideal recognizer are deterministic. In the merely promised hidden-chart case the existential input condition is a passing tower in an index-bounded overideal, with detection at the stated success probability. All variants use a fixed polynomial exponent on the written data.

With a constant-size alphabet of readings and \(rs\log(2+T)=O(\log n)\), equation (3) allows \(T=O((\log n)^{1/p})\). Even \(H_0=n^{O((\log n)^{1/p})}\) then fits the unary scan. Indeed \(k=O(1+\log H_0/\log n)\) suffices in (4) in this range by the binomial estimate above. The ideal enumeration is polynomial in \(H_0\), and the list operation remains within \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\). When a constant-size alphabet must be discovered in the direct chart, the support search after (1) provides it. The universal exponent \(1/p=\log_2(4/3)\) for \(\rho_0=1/3\) is greater than \(1/3\).

## The normalized radius of a passing frame

At a split let \(d\) be the ordinary child rank and \(Z=\sum_R w_RR\) the cross operator in the \(H\) inner product. Every rotation is an isometry, so \(\|Z\|_{\rm op}\le W=1-\rho\). The Schur determinant in the **actual integral bases** gives
\[
             \det G=(\det H)^2\det(1-Z^*Z)
                  \ge(\det H)^2(2\rho-\rho^2)^d .
\]
Together with \(\mu(G)=\mu(H)\), this bounds the per-step inflation of \(\mu/g\) by \((2\rho-\rho^2)^{-1/2}\le3/\sqrt5\).

For the signed field rotations, normalized ordinary traces vanish except at \(1,-1\), as seen from the dyadic power basis; each field embedding occurs with multiplicity \(r\). Consequently
\[
 d^{-1}\operatorname{tr}(Z^*Z)
   =\sum_{R\bmod\{\pm1\}}(w_R-w_{-R})^2
   \le\sum_R w_R^2\le\rho(1-\rho)\le1/4 ,
\]
with missing weights zero. All singular squares \(x\) of \(Z\) are at most \(4/9\). Convexity gives \(-\log(1-x)\le (9/4)\log(9/5)\,x\) on that interval. Thus the inflation is at most \((9/5)^{9/32}\) per step. With \(\gamma_{rs}\) the ordinary Hermite constant in the base dimension,
\[
            \frac{\mu(I)}{g(I)}
              \le 8k\,\gamma_{rs}\,(n/s)^{(9/32)\log_2(9/5)} .         \tag{5}
\]
Here \(k\) satisfies (4) and \(g(I)=[L:I]^{2/(rn)}g(L)\). The exponent in (5) is below \(0.239\). For polylogarithmic \(s,k\), inputs with normalized minimum \(\Omega(n)\) cannot pass (1), regardless of how their charts and overmodules are obtained.

There is a weaker dimension-uniform check even if the fixed lower bound \(1/3\) is relaxed to \(\rho>0\). For signed field rotations, \(-\log(1-x)\le x/(1-W^2)\) and the trace bound give per-step log inflation at most \(\rho W/[2(1-W^2)]\le1/4\). More generally take any integral child isometries with pairwise full-rank differences. The identity
\[
 I-ZZ^*=(1-W^2)I+\sum_{i<j}w_iw_j(R_i-R_j)(R_i-R_j)^*
\]
and Minkowski's determinant inequality imply
\(\det(I-ZZ^*)^{1/d}\ge1-W^2+\sum_{i<j}w_iw_j\ge 1-W/2\ge1/2\). Indeed each difference has nonzero integral determinant, and \(\sum_iw_i^2\le\rho W\). These estimates concern the verified reading identity. The unrestricted shortest-word problem remains open.

## Sharp determinant bound from the parent mark

In the actual relative-power split, \(X(u,v)=(Yv,u)\). Since \(X\) preserves \(G\), its cross scalar \(z=\sum_R w_RR\in E\) satisfies \(z=Y\bar z\). Indeed \(H(Yv,zu)=H(u,Y\bar z v)\), using the bilinear form of \(H\). Cancel opposite signed roots in \(z\), leaving the unique nonnegative oriented masses of its ordinary power coefficients, with total \(W'=\|z\|_1\le1-\rho_0\). The signed-permutation involution \(R\mapsto Y/R\) preserves these masses. It has no fixed root because \(Y\) generates a cyclic group of even order. In child degree one it exchanges opposite signs, forcing \(z=0\).

For \(W'>0\) put \(A=W'/2\). By collecting pairs, \(z\) is a real convex combination of scalars \(A(R+Y/R)\). The function \(-\operatorname{av}_\sigma\log(1-|\sigma z|^2)\) is convex on the product of open unit disks, by convexity of squared modulus and monotone convexity of \(-\log(1-x)\). Consequently its value is at most its largest value on one such pair. Every pair has the same list of squared absolute values at the embeddings since \(Y/R^2\) is an odd power of the primitive dyadic root \(Y\). Write \(s'\) for the child field degree, \(\omega=Y/R^2\), and
\[
  \sqrt c=\frac{1+\sqrt{1-4A^2}}2,\qquad t=\frac{A^2}{c}.
\]
Then \(0\le t<1\) and \(1-A^2|1+\omega|^2=c|1-t\omega|^2\). On taking the geometric mean over the embeddings, the last factor contributes \((1+t^{s'})^{2/s'}\ge1\) by the dyadic cyclotomic polynomial. The singular squares of the cross operator are precisely \(|\sigma z|^2\), each repeated \(r\) times. Hence
\[
 \frac{\mu(G)/g(G)}{\mu(H)/g(H)}
 \ \le\ \frac{2}{1+\sqrt{1-(1-\rho_0)^2}}
 \ \le\ \frac{6}{3+\sqrt5}.
\]
This strengthens the exponent in (5) to \(\log_2(6/(3+\sqrt5))=0.19647867\ldots\) for all passing marked frames. The simpler determinant estimates above also cover settings that do not provide this parent-mark identity.

The exponent is sharp already in rank one. On the ordinary ring start with a fixed bottom field and recursively give the parent the invariant weight \((3+X+\bar X)\alpha_{\rm child}(X^2)\). These weights are totally positive. Each actual split has \(\rho=w_1=w_Y=1/3\), \(z=(1+Y)/3\), and attains the pair formula with \(A=1/3\). The product of the finite-degree corrections \((1+t^{s'})^{-1/s'}\) is bounded below by a positive constant as \(s'\) doubles, since \(t<1\). This gives \(\mu/g=\Theta((n/s)^{\log_2(6/(3+\sqrt5))})\) with a rational input Gram of polynomial bit height.

Canonical coefficient ideals give the same asymptotic sharpness. At level \(j\) counted upwards from the bottom, take a binomial with primitive integers \(a_j,b_j>0\) whose ratio is \(\lceil 2^j(3+\sqrt5)/2\rceil/2^j\), reduced to lowest terms. The safe inequality \((a_j-b_j)^2\ge a_jb_j\) holds. At degree \(n_j\) the relative inflation of \(\mu/g\) equals
\[
 \frac{1+(b_j/a_j)^2}{(1+(b_j/a_j)^{n_j})^{2/n_j}}.
\]
Its logarithm differs from \(\log(6/(3+\sqrt5))\) by a summable error as \(j\) grows. All factors are of polynomial bit height. Thus the upper exponent is attained within the same unknown-factor ideal class covered by the recognition procedure, even with defect index one.
