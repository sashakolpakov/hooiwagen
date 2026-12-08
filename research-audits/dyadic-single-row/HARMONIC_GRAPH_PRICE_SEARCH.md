# Searching graph prices in physical energy units

Alexander Kolpakov

Let \(G\) be a rational positive Gram on \(L=\mathbb Z^D\), let \(J\) be its dyadic mark of degree \(n\ge2\), and let \(\mu\) denote the first nonzero squared length. One can construct a same-lattice graph metric whose price row closely follows a chosen complex harmonic. A second operation retrieves every physical word in a price band by graph closest-vector search and a polynomial list at the first energy scale. A third computes a winning-price bound using all rotated graph closest-vector inequalities. Searching the certified range costs one band per unit of \(\sqrt{\mu}\) in its length, independently of the rational price spacing.

## Following one harmonic with the actual graph price

Fix an odd \(k\), an incumbent \(B_0\ge\mu\), and rational \(0<\epsilon<1/4\). Write \(\zeta=\exp(\pi i/n)\). Pick an integral row \(d\) that never vanishes on the punctured ball through \(8B_0\), using consecutive powers of an integer larger than twice the Cauchy coordinate bound plus two. Define
\[
 A(x)=\sum_{j=0}^{n-1}dJ^jx\,\zeta^{-kj},\qquad
 h(x)=\operatorname{Re}A(x)+\sqrt3\,\operatorname{Im}A(x).
\]
The powers form a rational basis of the dyadic field, so \(A(x)\ne0\) throughout this punctured ball. It satisfies \(A(Jx)=\zeta^k A(x)\). The real and imaginary parts lie in the maximal real subfield, which excludes \(\sqrt3\) because the cyclotomic field is unramified at 3. Consequently \(h(x)\ne0\) there. If all the integral readings have absolute value at most \(H\ge1\), every conjugate of the nonzero algebraic integer \(2h(x)\) has absolute value at most \(8nH\) in a field of degree at most \(n\). Thus \(|h(x)|\ge(8nH)^{1-n}/2\). The bound on \(H\) follows from the written basis and the invariance of the ball. These bounds have polynomial bit length. [Earlier Fourier sector and sign-rounding construction](INTEGER_DEFECT_SECTOR.md)

Compute a scaled primitive integral row \(s\nu\), \(s>0\) rational, approximating \(h\). Use enough binary places to preserve all the preceding signs and to make the relative error in \(G^{-1}\)-norm at most \(\epsilon/8\). The coordinate bounds and a rational upper bound on \(\|G^{-1}\|_{\rm op}\) suffice. One nonzero coefficient of \(h\), bounded below by the same algebraic norm argument on a basis word, gives a polynomial-bit lower bound on \(\|h\|_{G^{-1}}\). The coefficients can be approximated by rational isolating intervals in the specified algebraic embedding. Only polynomially many accuracy bits in the input and \(\log(1/\epsilon)\) are used.

Start the unanchored graph construction in a unimodular basis with last coordinate \((-1)^{D-1}\nu\), using Smith operations. Use cap \(2B_0\). It yields a rational row \(v\), strictly positive in its final basis, and an obtuse superbase on the same lattice for \(Q=G+v^{\mathsf T}v\). It can further enforce
\[
                  \|v/c-h\|_{G^{-1}}\le\epsilon\|h\|_{G^{-1}}
                        \qquad(c>0).                                      \tag{1}
\]
Use the notation \(m=D-1,Z,C,\beta_i,u,L_0\) of the construction. Its backwards recurrence in the starting coordinates gives
\[
     u=(-T)^m\Big(\prod_{i=1}^m C_{ii}\Big)e_D^*+O(T^{m-1}),
                   \qquad \beta_i=O(T^{m-i}).
\]
A diagonal multiplication advances the degree by one. Every off-diagonal jump skips at least one index, and each rounding error has absolute value at most one. Expanding the triangular paths bounds the constants in the remainders by \([4D(1+\max |C_{ij}|)]^{2D}\) for \(T\ge1\). In \(v/(L_0+\sum_{i\le m}v_i)\) the row \(u\) has coefficient one and the \(\beta_i\) have coefficients in \([0,1]\). Dividing further by \(T^m\prod C_{ii}\) gives \(\nu+O(1/T)\) in original coordinates after the starting sign is included. The coordinate conversion, the error constants, and \((\prod C_{ii})^{-1}\) have polynomial bit lengths. Doubling \(T\) therefore reaches (1) at polynomial bit length. For rational normalization, use the signed last starting coefficient to normalize to \(s\nu\). It has the same leading term and the same relative error bound. [Unimodular construction and coefficient recurrence](SINGLE_MONOTONE_GRAPH_PRICE.md#constructing-the-chart)

When \(k=1\), every capped word has a rotation such that all of \(x,Jx,\ldots,J^{n-1}x\) have strictly positive coordinates. Indeed, the \(2n\) boundary-free samples of the cosine \(h\) have exactly \(n\) consecutive positive values, and the chart preserves their signs. For another odd \(k\) take the order given by \(J^{k^{-1}\bmod 2n}\). Denote this ordered marking again by \(J\). The homogeneous rational cone \({\cal C}=\{x:J^jx\ge0,\ 0\le j<n\}\) in the final coordinates thus contains a representative of every capped orbit.

Let \(\tau=\|v\|_{G^{-1}}\), and let \(e\) be the fraction of this norm in the component perpendicular to the real dual plane spanned by \(h\) and its quadrature. Equation (1) gives \(e\le\epsilon/(1-\epsilon)\). For any \(x\ne0\), let \(p\) be the fraction of \(G[x]\) carried by the corresponding primal plane. Choose a rotation nearest a zero of the planar sinusoid, and apply Cauchy–Schwarz on its orthogonal complement. This gives
\[
 \frac{\min_j|vJ^jx|}{\tau\sqrt{G[x]}}
 \le\sqrt{1-e^2}\sqrt p\,\sin(\pi/(2n))+e\sqrt{1-p}.                    \tag{2}
\]
Maximizing in \(p\) gives \(\sqrt{\sin^2(\pi/(2n))+e^2\cos^2(\pi/(2n))}\). For a shortest word this plane mass is at most its entire harmonic mass, which is at most \(1/2+O(n^{-2/3})\). The finite inequality gives an explicit certified bound in (2). Multiple charts require paying for all their actual values of \(\tau\) and all their preparation. [Finite shortestness bound and sharpness example](SHORTEST_ORBIT_HARMONIC_MASS.md)

## Retrieving an entire band

This operation only requires a supplied graph majorant \(Q=G+v^{\mathsf T}v\). At threshold \(b>0\), a rational center \(r\) requests all physical words with \(G[x]\le b\) and \(|vx-r|\le\sqrt b\). Put \(c_r=rQ^{-1}v^{\mathsf T}\). Each requested word satisfies
\[
             Q[x-c_r]=G[x]+(vx-r)^2-r^2/(1+\tau^2)\le 2b .
\]
Find a \(Q\)-closest word \(z_r\) to \(c_r\). If its squared distance exceeds \(2b\), the band is empty. Otherwise enumerate the centered \(Q\)-ball through \(8b\) once and inspect \(z_r+d\) for each listed \(d\). This covers the band by the triangle inequality. Check nonzeroness, original energy and band membership exactly. For \(b\le2\mu\), the list and its deterministic construction cost \(D^{O(1)}\operatorname{poly}(\text{bits})\), since \(\mu_Q\ge\mu\) and \(8b/\mu_Q\le16\). The graph cut-layer enumeration charges rejected branches as well. All centers reuse that same list. [Graph-ball enumeration](../../MIDPOINT_FACET_SEARCH.md) · [Graph closest-vector algorithm](https://arxiv.org/abs/1405.7014)

Suppose \(R_b\) bounds the smallest absolute price of some winning orbit whenever \(\mu\le b\). Search \([0,R_b]\) at spacing a dyadic \(h_b\) between \(\sqrt b/2\) and \(\sqrt b\), including enough centers to cover the endpoint. This requires \(O(1+R_b/\sqrt b)\) centers regardless of the lattice spacing of \(vL\). Sign symmetry accounts for negative prices. Start from a rational lower bound on \(\mu\), such as \(\det G/(D\max_{ij}|G_{ij}|)^{D-1}\), double the threshold, and stop at \(B_0\) if it comes first. Complete the first successful stage and return its cheapest recovered word. Every stage used has \(b\le2\mu\), and the number of stages is polynomial in the bit length. For example, multiplying the normalized bound in (2) by \(\tau\sqrt b\) gives such a radius with safe upward rounding on the scale of \(h_b\).

For an exact finite check take the ordinary marked four-dimensional cube and \(v=(9+2^{-128},9+2^{-128},9+2^{-128},9)\). The path superbase \(e_i-e_{i+1}\), \(e_4\), \(-e_1\) remains obtuse for \(Q\). The rational grid spacing is \(2^{-128}\). At \(b=1\), the 19 half-integer centers from \(1/2\) to \(37/2\) cover the Cauchy interval. An exact integer replay tested all 19 closest points by cut descent and checked each returned band against the full coefficient ball. The centered \(8b\) list had 49 words. Only \(17/2\) and \(19/2\) gave nonempty bands. They recovered all four positively oriented shortest words even though neither center is a winning price. This verifies the distinction between a named price and a complete band on this cube.

## Computing a winning-price bound from shortestness

Choose a finite bank of rational centers \(r\), charging their selection, and search those bands first at each stage. A stronger endpoint for the remaining search uses all lattice competitors. Write \(y=J^j x\) and impose
\[
             2\langle y,z\rangle_G\le G[z]+(vz-r)^2
       \qquad(z\in L,\quad 0\le j<n,\quad r\text{ in the bank}).          \tag{3}
\]
For a shortest \(y\), the inequality already holds without the square term for every \(z\ne y\), because \(G[y-z]\ge G[y]\). At the exception \(z=y\), failure implies \(|vy-r|<\sqrt\mu\). Thus, whenever the threshold reaches \(\mu\), either a pretested band recovers a shortest rotation or every inequality holds on a winning orbit. Zero can be included as a bank center.

For each rotation and center, minimize \(Q[z]-2(Gy+rv^{\mathsf T})^{\mathsf T}z+r^2\) over \(L\) by graph CVP at the corresponding \(Q^{-1}\)-translated target. A negative minimum supplies the actual separating word. The zero-center constraints are equivalently \(Q^{-1}GJ^jx\in\operatorname{Vor}_Q(L)\) for all \(j\).

Use the rational Cauchy coordinate box of the original ball through \(b\), rounding radii upward to integers, and require \(x\in{\cal C}\). In this box maximize \(t\) subject to \(0\le t\le vJ^j x\) for every \(j\) and to (3). The box supplies polynomial-bit bounds on \(x,t\), hence also an upper bound \(M\) for \(G[x]\). Cauchy–Schwarz implies that any lattice inequality cutting this box has \(G[z]\le4M\), since its square penalty is nonnegative. There is therefore a finite rational description with polynomial facet bit length, including in lower dimension. Strong separation gives the exact linear-program maximum \(R_b\) in polynomial bit time for a polynomial-size bank. Together with the pretested bands it certifies coverage. One may take the smaller of this endpoint and (2). [Rational optimization from strong separation](https://www.zib.de/userpage/groetschel/pubnew/groetschel-nesetril.pdf)

The cost per stage is \(O(1+\#\text{bank}+R_b/\sqrt b)\,D^{O(1)}\operatorname{poly}(\text{bits})\), plus the cost of choosing the bank and solving the linear program. All competitor tests share a common real \(x\) across the rotations. Every band is checked using the full integral source energy.

Exact lattice translations and measured approximate returns can also share work across bands, including minimization on the full original line of returned words. The first-scale analysis limits what a single period can save on the complete Cauchy interval. [Period batching, acquisition and total cost](GRAPH_PRICE_PERIOD_BATCHES.md)

## Scaled Voronoi relevant words that survive the real tests

On almost all canonical unitary unary classes there are exponentially many lattice words through \(b_*=7\mu/4\). The preparation cap \(2B_0\) covers them. The following bound applies to every same-lattice graph majorant with a rational rank-one correction and a homogeneous positive rotation cone covering that shell. [Actual shell count below twice the minimum](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#exponentially-many-profiles-pass-the-voronoi-relevance-test-below-twice-the-minimum)

Any band of width \(\sqrt\mu\) contains only \(n^{O(1)}\) of those words. Subtract one member. All differences have \(Q\)-energy at most \(4b_*+\mu=8\mu\). The preceding graph ball bound applies. Signed rotations multiply this count by at most \(2n\). Hence some \(y\) through \(b_*\) has every rotated absolute price greater than \(\exp(cn)\sqrt\mu\) for a fixed \(c>0\), by covering the interval of that radius with bands and taking \(c\) below the shell count exponent. Rotate \(y\) into the cone.

Take \(x=y/2\). For \(z\ne0,y\),
\[
             G[z]-2\langle x,z\rangle_G
                   =\tfrac12(G[z]+G[y-z]-G[y])\ge\mu/8 .
\]
At \(z=y\) there is equality. Thus \(x\) and all its rotations satisfy even the true \(G\)-Voronoi inequalities with zero added penalty, independently of \(v\) and \(r\). Its squared length is at most \(7\mu/16\). It lies in the cone and in the true energy ellipsoid at every \(b\ge\mu/2\); its smallest rotated price is still exponentially large in units of \(\sqrt\mu\). The endpoint obstruction persists even if the relaxation uses the energy ellipsoid and all real centers at once. The surviving witnesses are real half-words. Integer feasibility or an algorithm that acquires a few specifically winning bands remains open.

## Enforcing the complete integral image of selected readings

Choose any rational matrix \(A\) and require \(Ax\in AL\) in the endpoint optimization. Write \(s=\operatorname{rank}A\). This includes exact correlations and divisibility in the whole projected lattice. It can be applied to any chosen stack of rotated readings, charging the rank of the assembled stack.

The version with the rational box and finite bank in (3) has an expected \(2^{O(s\log(2+s))}\operatorname{poly}(\text{input and bank bits})\) endpoint algorithm. Write \(Ax\) in a computed lattice basis of \(AL\). For a rational objective threshold project the continuous feasible polytope onto these \(s\) coordinates. Optimize a linear functional on the projection by lifting it to the previously priced linear program. Its bounded rational vertex complexity is polynomial by Cramer's rule in the original dimension, and so is its facet complexity. Optimization therefore gives a strong separation oracle for the projection. Compute its affine hull by rational linear queries and handle any proper affine hull by intersecting it with the integer lattice using Smith operations. In the resulting dimension, bounded convex integer feasibility with a strong separation oracle has the stated expected cost. Threshold bisection to an additive error below \(h_b\) already suffices for the band count. Exact recovery is also possible since, for every feasible bounded integer reading tuple, the remaining rational linear program has a uniform polynomial bound on the bit length of its vertex values. This argument applies to the finite-bank polyhedral operation, irrespective of the numerical sizes of the individual readings. [Dadush–Peikert–Vempala, Theorem 4.7](https://web.eecs.umich.edu/~cpeikert/pubs/svp-anynorm.pdf#page=19)

Alternatively, Reis and Rothvoss give a randomized $(\log(2+s))^{O(s)}\operatorname{poly}(\text{bits})$ integer-feasibility algorithm in the separation-oracle model. Amplifying each decision used in bisection gives the endpoint to the required precision with high probability. A returned lattice image and a feasible fiber can be checked directly; the high-probability qualification applies to a negative answer. [Reis–Rothvoss, Theorem 5](https://arxiv.org/pdf/2303.14605#page=5)

For the aligned charts there is a limit on this stronger endpoint procedure even when the rows depend on the entire input. Use a self-dual canonical unary source with \(g=(\det G)^{1/n}=1\) and \(\mu\ge c_0 n\). Choose the precision in the harmonic construction such that each chart coordinate row and the price row, normalized by its own positive dual norm, is within \(1/(100n^2)\) in dual norm of \(\widehat h=h/\|h\|_{G^{-1}}\). This costs polynomial bits: each coordinate row is \(u+\beta_i\), or \(u\), and therefore has the same nonzero leading term in the expansion used for (1). In this chart, for every \(A\) of rank \(s=o(\sqrt n)\) there is an \(x\) obeying simultaneously
\[
 \begin{gathered}
     Ax\in AL,\quad x\in{\cal C},\quad 0<G[x]\le\mu/4,\\
     2\langle J^j x,z\rangle_G\le G[z]\quad(0\le j<n,\ z\in L),\\
     G[f(J)x]\ge G[x]\quad(0\ne f\in\mathbb Z[X]/(X^n+1)),\\
     \min_{0\le j<n} vJ^j x\ \ge\ c_1\,\tau\sqrt\mu\,n^{-3/2}
 \end{gathered}                                                        \tag{4}
\]
for an absolute \(c_1>0\) and all sufficiently large degrees. Thus adding even the stated inequalities for all scalar multiples of the *same* \(x\) cannot give a small endpoint in this test.

To see the joint rounding, give the target conjugate plane squared weight \(n^2\) in an auxiliary metric \(G'\), leaving every other plane unchanged. Identify dual covectors with physical dual words using \(G\). For every nonzero \(\ell\in L^\#=L\), choose an odd \(a\) so that \(ka=1\bmod 2n\). Then \(1-J^a\) sends \(\ell\) to a nonzero lattice word. Its norm on the target plane is at most \(\pi/n\) and its norm on the complement is at most two. Hence
\[
             \sqrt\mu\ \le\ \|(1-J^a)\ell\|_G
                        \le\pi\|\ell\|_{(G')^\#}.
\]
In this formula the last norm is the dual norm of the original covector \(G\ell\). The projection of \(L\) perpendicular in \(G'\) to \(\ker A\) is a discrete rank-\(s\) lattice, since it is linearly identified with \(AL\). Its dual consists of the covectors in \(L^\#\) annihilating \(\ker A\), with the induced dual norm. Its dual minimum length is at least \(\sqrt\mu/\pi\). Euclidean covering-radius transference shows that every real \(x_0\) has a correction to \(x\) with \(Ax\in AL\) of \(G'\)-length at most \(\pi s/(2\sqrt\mu)\). In particular the change *on the target plane* in the original metric is at most \(\pi s/(2n\sqrt\mu)\). [Euclidean transference inequality](https://doi.org/10.1007/BF01445125)

Choose \(x_0\) with \(G[x_0]=\mu/16\) divided equally among the \(n/2\) conjugate planes. On the target plane put its phase at the midpoint of the interval where all \(n\) ordered samples of \(h\) are positive. Each normalized sample is at least \(\sin(\pi/(2n))\sqrt{\mu/(8n)}\). The rounding above changes any such sample by \(o(\sqrt\mu/n^{3/2})\). The additional error from any normalized chart coordinate or the normalized price is at most \(\|x\|_G/(100n^2)\). This proves the signs and the price margin. In the full metric the change is \(o(\sqrt{\mu/n})\), so all individual plane energies of \(x\) are still uniformly \(1+o(1)\) times \(\mu/(8n)\). In particular \(0<G[x]\le\mu/4\), which proves all rotated Voronoi inequalities by Cauchy–Schwarz. For an integral scalar \(f\), Parseval gives
\[
            G[f(J)x]/G[x]\ \ge\
             \frac{1-o(1)}{1+o(1)}\,\|f\|_{\rm coeff}^2 .
\]
Every nonzero scalar other than a signed monomial has coefficient energy at least two. The signed monomials act isometrically. This proves (4).

Finally \(\tau\) itself is large on these inputs. For a graph superbase the graph minimum cut equals \(\mu_Q\). A partition into \(p\ge2\) components has crossing capacity at least \(p\mu_Q/2\), so fractional spanning-tree packing has mass at least \(\mu_Q/2\). A rooted unit tree Laplacian has determinant one. Monotonicity and concavity of the determinant to the power \(1/n\) give \((\det Q)^{1/n}\ge\mu_Q/2\). Since \(\det Q/\det G=1+\tau^2\) and \(\mu_Q\ge\mu\), one has \(\sqrt{1+\tau^2}\ge(\mu/(2g))^{n/2}\). The last line of (4) therefore forces a superexponential normalized endpoint on this family. The result allows unrestricted heights for the selected integral rows. It concerns a radius bound obtained by maximizing over partially integral witnesses; checking full source integrality, imposing a nonconvex lower bound near \(\mu\) on \(G[x]\), or directly selecting a winning band is a different operation. [Packing and determinant comparison](SIGNED_ROW_SEARCH_AUDIT.md)

## Even at the exact grade for a subexponential bank

For \(s=o(\sqrt n)\) one can impose \(G[x]=\mu\) in the obstruction if the bank contains \(\exp(o(n))\) center tests. Each may use its own same-lattice rank-one graph majorant. The matrix \(A\) and the whole bank may depend on the source. The target price and cone are those of the aligned chart. This version gives (3) for the specified bank in place of the all-centers Voronoi assertion in (4).

At grade \(\mu\), a competitor \(z\) violating a test at \(r,v\) must have \(G[z]\le4\mu\) and \(|vz-r|\le\sqrt\mu\), since \(2\sqrt{\mu G[z]}-G[z]\le\mu\). There are only \(n^{O(1)}\) such words per entry. Subtract one, giving differences through \(20\mu\) in its graph metric. Take the union of these words and their rotations. Its size is \(\exp(o(n))\).

Give \(x_0\) energy exactly \(\mu\), divided equally over the \(n/2\) Fourier planes. Center the target phase as above and take independent uniform phases elsewhere. For fixed nonzero \(z\), the target contribution to \(\langle x_0,z\rangle_G\) has absolute value at most \(\sqrt{2\mu/n}\|z\|_G\). The other independent summands have mean zero and absolute bounds \(\sqrt{2\mu/n}\|\Pi_i z\|_G\). The sum of their squared bounds is at most \(2\mu G[z]/n\). Hoeffding's inequality and a union bound allow a single \(x_0\) satisfying
\[
               |\langle x_0,z\rangle_G|\le 0.35\sqrt\mu\,\|z\|_G
\]
on the entire union. At the same time its projection onto \(W=\ker A\cap(\text{target plane})^\perp\) can have length at least \(\sqrt\mu/2\). Indeed the second-moment operator in orthonormal physical coordinates is at most \((2\mu/n)I\), including the fixed phase. The expected squared norm on \(W^\perp\) is at most \(2(s+2)\mu/n\), and Markov's inequality bounds the excluded probability by \(o(1)\).

Apply the \(G'\)-projection rounding to get \(y\) with \(Ay\in AL\). Its displacement from \(x_0\) is \(o(\sqrt{\mu/n})\) in the full metric, and \(o(\sqrt\mu/n^{3/2})\) on the target plane. Restore the exact grade by changing only the length of \(\operatorname{proj}_W y\). This preserves \(Ay\) and the target-plane component. The perpendicular component still has squared norm below \(\mu\) by a constant fraction of \(\mu\), and the additional change has length \(O(\|y-x_0\|_G)\) by the difference of squares. The result \(x\) has \(G[x]=\mu\). The uniform plane estimates preserve the angular margin, price floor, and all scalar-multiple inequalities. On the competitor union, for large \(n\),
\[
             2|\langle x,z\rangle_G|\le 0.8\sqrt\mu\,\|z\|_G
                                                   \le 0.8G[z].
\]
Outside that union the bank inequalities hold by the grade bound alone. This proves the exact-grade version simultaneously for every rotation. The phases give a real witness for a bank fixed before that witness is chosen. A full-rank integral image or branching on additional information specific to a survivor is outside this argument.

## Exact grade with up to \(c n/\log n\) joint readings

A stronger class count gives an absolute \(c_0>0\) for which the preceding exact-grade conclusion holds for \(s\le c_0n/\log n\), on all but an exponentially small fraction of the canonical unitary classes. Write \(m=n/2\) and \(R=\sqrt{\mu/m}\). On these classes every nonzero physical dual word has sum of plane lengths \(\Omega(n)\), even with the target-plane contribution discounted by a factor \(n\). For any fixed sufficiently small \(\delta>0\), reducing \(c_0\) as needed gives a correction to \(Ax\in AL\) bounded by \(\delta R\) on *each* plane and \(\delta R/n\) on the target. This follows from covering-radius transference in the projected product of discs. [Uniform dual count and projected product-disc correction](FOURIER_DUAL_MINIMUM_AND_INTEGER_READINGS.md)

Use the same random phases and fixed target phase, starting with plane lengths \((1-3\delta)R\). The finite competitor union again has squared-length-test margin \(2|\langle J^j x_0,z\rangle_G|\le0.7\sqrt{\mu G[z]}\) with positive probability. Correct to \(y\) in the prescribed integral image using the product discs. Then
\[
            (1-4\delta)\sqrt\mu\le\|y\|_G\le(1-2\delta)\sqrt\mu .
\]
To reach the exact grade without concentrating the correction on a few planes, work in orthonormal real coordinates grouped by the Fourier pairs. Let \(d\) be a vertex of \(W\cap[-R/\sqrt2,R/\sqrt2]^n\), where \(W=\ker A\cap(\text{target plane})^\perp\). At least \(\dim W\ge n-s-2\) coordinates are at their bounds: otherwise a nonzero direction in \(W\) preserves every active coordinate and the point is not a vertex. Therefore \((n-s-2)R^2/2\le G[d]\le\mu\), each plane length of \(d\) is at most \(R\), and its target-plane component is zero. Choose its sign so \(\langle y,d\rangle_G\ge0\). For large \(n\), \(G[y+4\sqrt\delta\, d]\ge\mu\). Continuity supplies \(0\le t\le4\sqrt\delta\) with \(G[y+td]=\mu\) exactly.

The final change preserves \(Ay\) and the target phase up to the prior \(\delta R/n\) error. The per-plane lengths remain within \((4\delta+4\sqrt\delta)R\) of \(R\). The total distance from the initial witness is at most \((\delta+4\sqrt\delta)\sqrt\mu\). Taking, for example, \(\delta=10^{-6}\) leaves strict margins in every bank test and every scalar comparison other than the isometric signed roots. This proves the same large-price bound as (4) at the exact grade for any fixed subexponential bank. The rank bound concerns the combined ordinary rank of all required integral readings. The shared real witness depends on that bank and those readings. No assertion that it belongs to \(L\) is used.

There are genuinely nonlattice witnesses at this exact grade. In the last construction the chosen $t$ is positive, and $\langle y+td,d\rangle_G>0$. Hence the grade sphere in the affine space $y+W$ has positive radius and positive dimension for large $n$. A sufficiently small open patch around the constructed point preserves the finite-bank margins, target price, coordinate signs, and the uniform per-plane margin for all scalar comparisons. Every point of the patch has the same integral image under $A$. The source lattice is discrete.

At the opposite rank extreme, a single complete marked row on a unary input already gives the full lattice. For a nonzero rational row \(a\), the \(n\) rows \(aJ^j\), \(0\le j<n\), are independent by irreducibility of the dyadic field action on the dual. Their stacked matrix \(A\) is invertible, so \(Ax\in AL\) implies \(x\in L\). In the prepared chart take \(L_0>\sqrt{2B_0}\) as in the monotone construction. The decision problem with this full image, \(x\in{\cal C}\), \(G[x]\le b\le B_0\), all zero-center inequalities (3), and all \(vJ^j x\ge\delta_v\) for \(vL=\delta_v\mathbb Z\), is exactly the original unary shortest-vector decision at \(b\). A shortest orbit has a strictly positive representative throughout the half-turn. Its integer final coordinates make every price at least \(L_0\), so the exceptional comparison at the word itself also passes. Conversely any feasible point is a nonzero source word through \(b\). This identifies the work that a solver exploiting one full marked row would have to perform.
