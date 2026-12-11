# Many attainable pivot prefixes at the true first radius

Alexander Kolpakov

Let \(n\) be dyadic, \(X=2^{n^2}\), and \(2\le S_0\le n/8\). Choose a prime \(p\in[X,2X]\) congruent to \(1\bmod 2n\), a root \(\xi\) of order \(2n\), and a unit \(c\bmod p\). Write \(a_i=c\xi^i\), \(0\le i<n\), and
\[
 \Lambda_S=\mathbb Z^S+\mathbb Z(a_i/p)_{i\in S},\qquad
 R=\lambda_1(\Lambda_{[n]}),\qquad
 H=\left\lfloor X^{1/(3(S_0+1))}\right\rfloor .
\]
Use centered representatives for all coordinates. For a fraction \(1-o(1)\) of the split primes, simultaneously for every such \(c,\xi\), the following holds. Choose any \(k\ge1\) pivot sites \(P\) and any \(b\ge1\) further sites, with union \(S\) of size \(s=k+b\le S_0\). Represent each further tap by an arbitrary fixed integral combination of the pivot taps modulo \(p\). Then the centered joint prefix through radius \(R/\sqrt n\) contains at least
\[
               (RH/n^{O(1)})^{b}=\exp(\Omega(nb))
                                                               \tag{1}
\]
distinct tuples of wrap integers. Each tuple is attained by a nonzero label of the **full** prime line. Even requiring the chosen pivots to be the \(k\) smallest absolute coordinates of this full label preserves (1). The full label can have energy above \(R^2\). The result prices methods that explicitly visit all prefixes surviving these tests. Counting them, seeking one winner, and testing the remaining physical energy jointly are separate operations. [Integral pivot-prefix search](CYCLIC_PIVOT_PREFIX_SEARCH.md)

## A prime good for all small projections

Put \(m=S_0+1\). There are at most \((m+1)(3n)^m X^{1/3}\) nonzero integral polynomials \(f\) of degree below \(n\), support size at most \(m\), and coefficient height at most \(H\). Irreducibility of \(Z^n+1\) gives \(N(f(\zeta_{2n}))\ne0\). Parseval and AM–GM give \(\lvert N(f(\zeta_{2n}))\rvert\le(\sqrt m H)^n\). Hence at most \(n\) rational primes in the interval divide each norm, for all sufficiently large \(n\). Discard their union. Siegel–Walfisz gives \(\gg X/(n\log X)\) split primes in the interval, since \(2n\le\log X\); the discarded fraction is \(\exp(-\Omega(n^2))\). At each retained prime, no such polynomial vanishes at **any** root of \(Z^n+1\bmod p\). This also permits signed or permuted native coordinates and a choice of sites depending on the prime and the root. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chap-errorbounds2.html)

For \(1\le |T|\le m\) the projected lattice has covolume \(1/p\). Its dual consists of integral rows \(h\) with \(\sum_{i\in T}h_i a_i=0\bmod p\). Thus its dual minimum exceeds \(H\) and its Euclidean covering radius is at most \(|T|/(2H)\) by transference. [Banaszczyk's transference bound](https://doi.org/10.1007/BF01445125)

The full first radius has the scale
\[
                         p^{-1/n}\le R\le \sqrt n\,p^{-1/n}<1/2.       \tag{2}
\]
The upper bound follows by applying Minkowski to a cube. For the lower bound, take \(x=z/p\in\Lambda_{[n]}\) with nonzero label. Modulo \(p\), the coefficient polynomial \(z(Z)\) evaluates to zero at all \(n\) roots except \(\xi^{-1}\), by summing the geometric progression with ratio \(\xi Z\). The \(n-1\) distinct primes dividing \(z(\zeta_{2n})\) give \(|N(z(\zeta_{2n}))|\ge p^{n-1}\). The same Parseval bound gives \(\|z\|_2^n\ge p^{n-1}\). The zero-label fiber is integral and its first nonzero length is one, so it supplies no word at the first radius in (2). Every coordinate of a nonzero label is nonzero. In particular an implementation that excludes a zero first pivot still faces (1). [Prime-line conventions and enumeration](PRIME_TWO_TRACK_SELECTION.md)

## A volume bound for fixed prefix sheets

Write \(r=R/(3\sqrt n)\), \(\rho=s/(2H)\). By (2), \(RH\ge 2^{5n/3-O(1)}\) uniformly in \(S_0\). Every point of the Euclidean ball \(B_s(r)\) is within \(\rho\) of a point \(y\in\Lambda_S\). These nearest points have norm at most \(r+\rho<R/\sqrt n<1/2\). Each is centered, passes the full prefix energy test, and has a unique full residue label since any one selected tap is a unit.

Write \(A\) for the chosen matrix of tap representations. A fixed wrap tuple \(z\in\mathbb Z^b\) places the prefix on the affine sheet \(y_{S\setminus P}=A y_P-z\), of dimension \(k\), regardless of the height of \(A\). Within \(B_s(r)\) the \(\rho\)-neighborhood of any such plane has volume at most \(v_k r^k v_b\rho^b\), by integrating orthogonal slices; \(v_j\) denotes unit ball volume. The product of balls of radii \(\sqrt{k/s}\) and \(\sqrt{b/s}\) fits in the unit \(s\)-ball, giving \(v_s/(v_kv_b)\ge(k/s)^{k/2}(b/s)^{b/2}\ge(b/(es))^{b/2}\). Covering \(B_s(r)\) therefore requires at least
\[
           \left(\frac{2RH\sqrt b}{3\sqrt e\,s^{3/2}\sqrt n}\right)^b
\]
attained tuples. Removing the tuple containing the origin loses at most one.

## Retaining globally smallest pivots

Use the uniform radius \(\rho_*=(s+1)/(2H)\) and set \(a=16s\rho_*\). In \(B_s(r)\) the chamber where the designated \(k\) coordinates are the \(k\) least absolute values has volume fraction \(1/\binom{s}{k}\) by symmetry. Retain centers \(z\) whose absolute-coordinate gaps across the two sets exceed \(4a\). Each discarded comparison lies in the union of two slabs of width \(O(a)\), against the hyperplanes \(z_i=\pm z_j\). Its volume relative to the ball is \(O(\sqrt s\,a/r)\) by slicing. The total loss is at most \(O(s^{5/2}a/r)\), smaller than \(1/(2\binom{s}{k})\) by (2) and \(s\le n/8\). At least half the original chamber remains.

For each retained center, the coordinate box \(z+[-a,a]^s\) contains at least \(p[2(a-\rho_*)]^s\) projected lattice points: their Voronoi cells cover the box eroded by \(\rho_*\) on each face. For a particular unseen coordinate \(j\), the number of those labels with its absolute centered reading at most \(r+a\) is at most
\[
              p[2(a+\rho_*)]^s\,2(r+a+\rho_*).
\]
This time use the disjoint interiors of the Voronoi cells on \(S\cup\{j\}\) and enlarge the box by \(\rho_*\). All boxes stay inside the centered coordinate cube, so their points count labels without multiplicity. The ratio of the sum over unseen sites to the lower count is at most
\[
      2n(r+a+\rho_*)\left(\frac{a+\rho_*}{a-\rho_*}\right)^s=o(1).
\]
Here \(nr=o(1)\) follows from the upper half of (2). Thus each center has a nearby actual label for which all unseen coordinates exceed all the prefix coordinates in absolute value. Its prefix has norm at most \(r+\sqrt s\,a<R/\sqrt n\), and the pairwise gaps enforce the specified order across the pivot boundary. It is nonzero since every unseen coordinate is nonzero. Distinct sites of a nonzero unary label have different absolute values by the order \(2n\) of \(\xi\). The pivot set minimizes its squared norm among its rotations.

Apply the same tube bound to the remaining chamber, replacing \(\rho\) by \(\sqrt s\,a\). The chamber fraction costs at most \(2\binom{s}{k}\le2s^b\). One can also fix the usual signed orientation that places the smallest absolute coordinate at a designated pivot with positive sign. Before eroding, take the corresponding subchamber of additional fraction \(1/(2k)\); remove the same thickness of ties with that pivot and of the hyperplane where it is zero. The slab loss is still negligible. This fixes the signed rotation even when a nonidentity rotation preserves the pivot set. All losses fit the polynomial in (1). The argument is uniform in the written pivot rows and native order. It uses one fixed sheet map per prefix test; a search that changes that map separately for each unknown label or chooses among tied pivot sets using the unseen energies requires its own analysis.

## Fixed integral lookahead

Fix \(k\) pivots, \(b\ge1\) committed sites and \(\ell\) further sites, all disjoint, with \(s=k+b+\ell\le S_0\). Accept a committed wrap tuple only if **one common integral label** passes the joint energy cap on all \(s\) sites. The lookahead need only answer this existence question. A fixed tuple still imposes the \(b\) equations \(y_{\rm committed}=A y_P-z\), while its \(\ell\) lookahead coordinates are free in the containing affine plane. This plane has dimension \(k+\ell=s-b\). The ball-cover argument with \(\rho=s/(2H)\) gives at least
\[
        \left(\frac{2RH\sqrt b}{3\sqrt e\,s^{3/2}\sqrt n}\right)^b-1
\]
distinct nonzero-label **committed** tuples surviving the common lookahead, without listing any lookahead wraps. The uniform prime sieve permits choosing all three site sets from the written input. If the pivots must also be the globally least coordinates, the chamber fraction is now \(1/\binom{s}{k}\ge2^{-s}\). This still gives \(\exp(\Omega(nb))\): the tube contributes \((RH/n^{O(1)})^b\), whereas \(s\le n/8\) and \(\log_2(RH)\ge5n/3-O(1)\). The result concerns a fixed lookahead set for each input and order.

## Testing only the pivots on a compiled cube

There is a separate all-primes statement when the search enumerates full wrap sheets after checking only the pivots. Take the prime compiler on the rank-\(r\) coefficient cube, whose output has \(D'=2rn\) ordinary coordinates. For every accepted prime and all choices of compiler rows, its parameters give \(p\ge T^{2r(r+1)n}\), \(T\ge2^{rn}\), and true first length \(0.99T^{-(2r+1)}\le R<1/2\). [Prime compiler, equations (1), (4) and (6)](PRIME_CANONICAL_FIRST_MINIMUM.md)

The projection on any \(k\) taps has covolume \(1/p\). A translated ball of radius \(R/2\) contains at least \(p(R/\sqrt k)^k\) points by averaging and the inscribed cube. Subtracting one point gives that many distinct actual labels satisfying the joint pivot cap. On a fixed full wrap sheet their centered full words lie in a \(k\)-plane inside a ball of radius \(\sqrt{D'}/2\). Their pairwise distances are at least \(R\) by the full minimum. Packing in that plane bounds its label count by \((1+\sqrt{D'}/R)^k\). Thus at least \(p[R^2/(2\sqrt{kD'})]^k\) full sheets meet the attained pivot cap, including the possible zero sheet. For \(k\le n/2\) this is \(\exp(\Omega_r(n^2))\), since the exponent of \(T\) is at least \(2r(r+1)n-(4r+2)k\). This counts complete sheets admitted by the pivot-only budget; the native unary theorem above already counts distinct partial sheets after scoring the additional \(b\) sites.

## Actual failed edges of a minimum-weight pair forest

In a prime-line endpoint take the shortest nonzero integral relation \(u a_i=v a_j\bmod p\) for each two taps, with edge weight \((|u|+|v|)^2\). A Euclidean-shortest relation or an \(\ell^1\)-shortest relation works below. A forest with \(k\) components has minimum total weight among all such spanning forests. The question here is how many edges must be deleted before the *centered lift* of a shortest word satisfies every retained equality over the integers. [Earlier Gauss acquisition of individual binomial relations](PATH_RADIX_COMPLEMENT.md)

**Three tracks.** Take \(p\equiv1\bmod 2n\) in \([2^{n^3},2^{n^3+1}]\), \(M=\lfloor p^{2/(5n)}\rfloor\), \(A=M,\ B=M+1,\ L=A+B\), and track multipliers \(1,A/B,h\). The \(n\) disjoint pairs of corresponding sites of the first two tracks have the relation \(A x_i=B y_i\). At such a site any other relation with both coefficients of magnitude at most \(L\) has determinant of magnitude \(<p\) against \((A,B)\), and hence is proportional. For different sites an alleged relation with coefficients of magnitude at most \(L\) would give a nonzero binomial vanishing at \(\xi\) with coefficient norm \(O(M^2)<p^{1/n}\), after clearing the denominator \(B\). Its field norm rules this out, including within the third track where \(h\) cancels. A cross edge involving \(h\) and one other track of weight at most \(L^2\) excludes just one \(h\) per nonzero coefficient pair and lag, costing \(O(nL^2)\) slopes in total. Thus these \(n\) matches are the only edges of weight at most \(L^2\) on all other slopes. They all belong to every minimum-weight forest with \(k\le2n\), by the greedy forest algorithm.

Set \(R_3=\sqrt{3n}\,p^{-1/(3n)}\). Minkowski gives a full word through \(R_3<1/2\) below the integral axes. The first two tracks alone form a lattice of covolume \(1/p\) and covering radius \(\rho\le n/M\). Indeed a dual pair \((u,v)\) of length \(<M\), in coefficient notation, would make \(Bu+Av\) vanish at \(\xi\bmod p\); its coefficient norm is \(O(M^2)<p^{1/n}\). Hence \(Bu+Av=0\) in the field and \((u,v)=(A t,-B t)\) for integral \(t\), by coprimality. No nonzero such pair has length \(<M\). The unary third-track lattice, with its label normalized independently, has covering radius at most \(n p^{-1/n}/2\) by the rotation bound in [prime two-track selection](PRIME_TWO_TRACK_SELECTION.md).

Fix one matching edge. The centered first-two-track points of length at most \(R_3\) satisfying that edge lie in a hyperplane. Thickening by their Voronoi cells gives at most \(2p\rho\,v_{2n-1}(R_3+\rho)^{2n-1}\) labels. The unary ball likewise contributes at most \(p v_n(R_3+n p^{-1/n}/2)^n\) labels. Two nonzero labels determine \(h\). Multiplying, dividing by \(p-1\), and summing over edges gives an exceptional fraction at most \(n^{O(n)}p^{-1/(15n)}=o(1)\), since \(\rho/R_3\le O(\sqrt n)p^{-1/(15n)}\). For every remaining \(h\), **all \(n\) matching edges fail** at every nonzero centered word through \(R_3\), in particular on every rotation of every actual shortest word.

**Two and four tracks.** For the preceding interval \(X=2^{n^2}\), use instead \(M=\lfloor\sqrt X/n^{10}\rfloor\), \(A=M,\ B=M+1\), and track multipliers \(1,A/B\). Exclude primes dividing a norm of any of the off-matching binomials in the first paragraph, for all nonzero coefficient pairs bounded by \(A+B\) and all nonzero lags. Each norm excludes \(O(n)\) primes in \([X,2X]\), costing \(O(n^2M^2)=o(X/(n\log X))\) primes altogether. At lag zero the determinant argument still works since \(O(M^2)<p\). Thus the \(n\) disjoint matching edges dominate every minimum forest with \(k\le n\).

Suppose matching held at sites \(i\) and \(i+n/2\). The centered integer numerators on the first track there must equal \(Bz,Bz'\). For a nonzero label, \(z'\equiv\xi^{n/2}z\bmod p\), hence \(p\mid z^2+z'^2>0\). But through the full Minkowski radius \(R_2=\sqrt{2n}\,p^{-1/(2n)}\) their length satisfies \(\sqrt{z^2+z'^2}\le pR_2/B<\sqrt p\). At least \(n/2\) matching edges fail. For four tracks use \(1,A/B,h,hA/B\). Avoid the \(O(n(A+B)^2)=o(p)\) values of \(h\) admitting a cheap edge between the two copies. Every minimum forest with \(k\le2n\) contains both complete matchings. The same square argument in both blocks applies with \(R_4=\sqrt{4n}\,p^{-1/(4n)}\), forcing at least \(n\) failed edges on every centered winner. These are native fixed-rank prime endpoints. The bounds concern covering the winning centered lift itself; an uncentered word in a retained section could still yield a winning label after recentering.
