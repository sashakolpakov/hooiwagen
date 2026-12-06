# Norm transfer on a window graph by assigning split sites

On an exact coefficient-energy shell, a zero of the norm modulo the split prime gives a native word at the same energy. The zero can occur at any split site. The transfer below retains actual paths of an input window graph. It recovers such a path if one unknown probe separates its projective norm response from sufficiently few foreign directions. The work depends on a width computed from that graph. The width, the probe condition and coverage of the minimizing shell are separate requirements.

## Graph and cost

Let \(n\) be dyadic, \(R=\mathbb Z[X]/(X^n+1)\), and \(p\equiv1\bmod 2n\) prime. Fix a nonempty set \(S\) of \(m\) split sites and their lifted roots \(\alpha_j\) to the required precision. Use \(H=1\) over \(\mathbb F_p\), or \(Q=p^H\) over \(\mathbb Z/Q\). A written acyclic graph with a start and a sink emits additive integer coefficient increments along its edges. A complete path represents the sum \(f\) of its increments. Thus each edge also emits its vector of \(m\) evaluations. Remove vertices outside all start-to-sink paths. Distinct paths may represent the same word.

For a complete evaluation vector \(u=(f(\alpha_j))_{j\in S}\), put
\[
 A(u)=\prod_{j\in S}u_j,\qquad
 D_\theta(u)=\prod_{j\in S}\bigl(u_j+g_j(\theta)\bigr).
\]
Here \(g_j\) are written affine forms in **the same** \(d\) probe parameters. Their coefficients may depend on the input and the site. For example, the forms can evaluate a probe from a specified affine span in \(R\). With all \(n\) sites, \(A\) is the field norm modulo \(Q\). With selected sites it detects any zero in \(S\). For integer \(k\ge1\), keep the joint response
\[
 \mathcal P(u,\theta)=\bigl(A(u)^hD_\theta(u)^{k-h}\bigr)_{0\le h\le k}.
\]

There is a deterministic transfer in
\[
  (m(k+1)+r+d+H+2)^{O(r+d+H+1)}
    \operatorname{poly}(\lvert G\rvert,n,H\log p,\text{written input bits})
\]
bit operations. It returns literal complete paths whose responses span those of all paths, with the coefficients in the base ring and \(\theta\) kept formal. It can also contract the response sum with given multiplicative edge weights in the base ring. The parameter \(r\) is the maximum of the following minimum over the reached vertices. A prescribed width cap can be tested at the same cost with that cap in place of \(r\).

## Acquiring nested site assignments

At a vertex \(v\), let \(X_v,Y_v\subseteq\mathbb F_p^S\) be the direction spaces of the affine hulls of all attained prefix and suffix evaluations, respectively. Store one attained origin for each hull. To form a prefix hull, translate each predecessor hull by its edge and span the union using the differences of the translated origins. The reverse operation forms suffix hulls. This prices both hulls from the graph without listing its paths. Along an edge \(u\to v\) one has \(X_u\subseteq X_v\) and \(Y_v\subseteq Y_u\).

For \(Z\subseteq\mathbb F_p^S\) write \(r_Z(I)=\dim(\operatorname{pr}_I Z)\). At \(v\) minimize
\[
 F_v(T)=r_{X_v}(S\setminus T)+r_{Y_v}(T),\qquad T\subseteq S .
\]
Use the inclusion-maximal minimizer \(T_v\) and set \(J_v=S\setminus T_v\). The first rank is the number of prefix readings needed on \(J_v\), the second the number of suffix readings needed on \(T_v\). The function is submodular, since each term is the rank of coordinate functionals or its composition with complementation. Unions and intersections of minimizers remain minimizers, which gives the unique maximal choice.

These choices satisfy \(T_u\subseteq T_v\) on every edge. For spaces \(Z\subseteq Z'\), the gain \(r_{Z'}(I)-r_Z(I)\) increases under inclusion of \(I\). It is the dimension of the kernel of restriction to \(Z\) on the span of the selected coordinate functionals on \(Z'\). Hence \(F_v-F_u\) is decreasing under inclusion. Put \(T=T_u\), \(U=T_v\). Submodularity of \(F_u\) and the optimality of \(T\) give \(F_u(T\cup U)\le F_u(U)\). Adding the decreasing difference gives \(F_v(T\cup U)\le F_v(U)\). Maximality of \(U\) proves the inclusion.

A narrow minimum can be found by enumerating two sets of row pivots at increasing total size. Each site must have its coordinate functional in the span of the left pivots on \(X_v\) or in the span of the right pivots on \(Y_v\). For each passing pair assign **all** right-spanned sites to \(T\). At the first passing budget each resulting \(T\) minimizes \(F_v\). Every minimizer is contained in one such \(T\), by taking bases of its two assigned restrictions. The union of the resulting sets therefore gives \(T_v\). This takes \((m+1)^{O(r+1)}\) field operations per vertex through width \(r\).

## Computing the response rows over the field

Fix a vertex and abbreviate \(J=J_v,T=T_v\). On \(J\) write an attained prefix as \(x_j=L_j(s)\) using affine forms in \(r_L=r_{X_v}(J)\) pivot coordinates. Enlarge the suffix domain on \(J\) to independent indeterminates \(Y_j\). On \(T\) use its actual projected affine hull \(y_i=M_i(t)\), in \(r_R=r_{Y_v}(T)\) variables. Here \(r_L+r_R=F_v(T)\). Every true suffix is in this enlarged domain.

For a fixed prefix \(x\) and component \(h\), regard \(\mathcal P_h(x+y,\theta)\) as a polynomial on the enlarged suffix domain. Its \(J\)-site factor at \(j\) is
\[
  (L_j(s)+Y_j)^h
  (L_j(s)+Y_j+g_j(\theta))^{k-h}
       =\sum_{\nu=0}^{k}a_{j,\nu}(s,\theta)Y_j^\nu .
\]
Each coefficient in all the independent \(Y_j\)'s is a product of one \(a_{j,\nu}\) per site, times the entire \(T\)-site factor. Compute a basis of the span of the coefficient products **before** substituting the prefix. Start with \(1\), multiply the retained basis successively by each choice from the next site, and row-reduce after each site. All these are ordinary polynomials in \(r_L+d\) variables of total degree at most \(mk\). Their coefficient vectors have length at most \(\binom{mk+r_L+d}{r_L+d}\), including when \(J\) is empty.

For each retained polynomial \(b(s,\theta)\) and actual prefix \(x\), form
\[
 b(s(x),\theta)\,
 \prod_{i\in T}(x_i+M_i(t))^h
             (x_i+M_i(t)+g_i(\theta))^{k-h}.
\]
Write its monomial coefficients in \(t,\theta\) into the row for \(x\), for every \(b\) and every \(h\). The second monomial array has at most \(\binom{mk+r_R+d}{r_R+d}\) entries. A linear combination of rows vanishes **if and only if** the corresponding combination of full response polynomials on the enlarged domain vanishes. In one direction each \(b\) is a linear combination of original coefficient products. In the other direction those products are spanned by the \(b\)'s. Both changes of spanning set use constants independent of \(x,t,\theta\).

Along an edge \(u\to v\) with increment \(a\), translating the enlarged suffix domain at \(v\) by \(a\) puts it inside the domain at \(u\), by a formal affine substitution. Indeed, \(T_u\subseteq T_v\), and the projected affine hull of \(a+\text{suffix}(v)\) on \(T_u\) is contained in the corresponding hull at \(u\). Every other source coordinate is free. Consequently any row identity at \(u\) for prefixes \(x\) holds at \(v\) for the extended prefixes \(x+a\). This uses identities of formal polynomials and also works when their degrees exceed the characteristic.

Start with the empty prefix. At every vertex extend just the predecessor representatives along their outgoing edges, compute the new rows and keep an independent subset of actual prefixes. Induction with the substitution proves that the retained rows span those of all reachable prefixes. At the sink, specialize the suffix to zero. The representatives are complete graph paths and span the required joint responses. For an exact weighted sum keep its coordinates on the retained rows, multiply by each traversed edge weight and express the accumulated vector in the next spanning set. This contraction includes path multiplicities.

## Precision \(p^H\)

The same assignments computed modulo \(p\) suffice. Lift the origins and affine forms by any integer representatives. Allow suffixes on \(T_v\) of the form \(M_i(t)+pV_i\) with independent \(V_i\), and keep suffixes on \(J_v\) free. For an attained prefix write \(x_j=L_j(s)+pE_j\) on \(J_v\). Choose any actual lifts of \(s,E_j\) giving these identities modulo \(p^H\).

The enlarged domains still nest formally. For every edge, on \(T_u\) the known affine substitution modulo \(p\) into the source pivot coordinates lifts to an integral affine substitution. Its discrepancy in every site coordinate has coefficients divisible by \(p\), and the independent source \(pV_i\)'s absorb that discrepancy as well as the target noise. Coordinates outside \(T_u\) impose no equations.

In the coefficient-product calculation use \(L_j(s)+pE_j\) in place of \(L_j(s)\). Every coefficient of a monomial of total \(E\)-degree \(a\) is divisible by \(p^a\). Terms of noise degree at least \(H\) vanish. The previous monomial bound is multiplied by at most \(\binom{m+H-1}{H-1}\), the number of noise monomials of total degree below \(H\) on at most \(m\) sites. On the suffix side use \(M_i(t)+pV_i\) and the identical bound for the \(V\)'s. Compute module generators with integer Hermite or Smith operations modulo \(p^H\). They span all coefficient products and are themselves constant combinations of those products. Thus the equivalence between a compressed row identity and a formal polynomial identity still holds.

The coefficient-product generators can be arbitrary module generators. For the path rows keep **actual paths** by processing candidate rows in order and retaining a row whenever it lies outside the module accumulated so far. In an ambient module with \(D\) entries each strict increase multiplies its size by at least \(p\). At most \(HD\) rows are retained. Modular membership and decomposition use integer linear algebra including the relations \(p^H I_D\), with cost polynomial in the array sizes and \(H\log p\). This proves the claimed cost and gives exact contractions over the ring. Extraction of distinct projective labels below uses the field case.

## Projective readout on the original coefficient shell

Over \(\mathbb F_p\) suppose one represented word \(f_*\) has \(A(f_*)=0\). Suppose that **some** \(\theta\in\mathbb F_p^d\) gives \(D_\theta(f_*)\ne0\), and that all records with \(A\ne0\) have at most \(k\) distinct directions \([A:D_\theta]\) in the projective line. They may have arbitrarily many distinct numerators, denominators and nonzero scale factors. This condition refers to all paths in this particular graph.

For each such direction take a homogeneous linear form vanishing on it. Every one of these forms is nonzero at \([0:1]\), including the form for the point at infinity if needed. Multiply them and pad to degree \(k\) with powers of the second coordinate. The resulting polynomial vanishes on every \(A\ne0\) record and is nonzero at \(f_*\). Specializing the formal response at this \(\theta\) and applying the coefficients of the polynomial is a linear functional on the terminal rows. Since the retained rows span all responses, at least one **retained path** has \(A=0\). The algorithm need only test the paths. It need not obtain \(\theta\), the directions or their polynomial. A path with both coordinates zero also has \(A=0\).

For a physical nonzero word with \(A=0\), inspect the \(m\) sites to find a zero \(\alpha_j=\omega^a\bmod p\). Then \(f(X^a)\bmod (X^n+1)\) lies in the original prime \((p,X-\omega)\). The exponent \(a\) is odd, so this substitution permutes the integer coefficients with signs and preserves their squared length. With an exact physical grade \(e\), every returned word has that grade. A list of \(L\) representatives therefore gives a preselected uniform trial over path indices with success probability at least \(1/L\) on a covered minimum grade. The same list can be scanned deterministically. Window acquisition, all tried grades and all failed windows must be charged separately. If an outer graph mixes energies or includes invalid physical records, a zero on such a record can occupy a retained row. The minimum-grade conclusion requires the exact-shell or corresponding validity guarantee.

There is also an input-tested exclusion. At each fixed constant probe \(c\in\{0,\ldots,m\}\), take the span of the specialized terminal vectors \((D_c^k,AD_c^{k-1},\ldots,A^k)\). This can use one symbolic constant-shift transfer followed by specialization. If the first standard vector lies outside the span, that graph has no \(A=0\) path with \(D_c\ne0\). Since \(p>m\) for the split prime here, the \(m+1\) shifts are distinct. For each path \(D_c=\prod_{j\in S}(u_j+c)\) is monic of degree \(m\), so exclusion at all shifts proves absence of every \(A=0\) path. Membership in a linear span alone does not certify an attained path.

## Width on the unconditioned native chart

For independent ordinary coordinate increments and all \(n\) sites, partition the physical coordinate columns into a prefix set \(I\) and its complement. Assume each coordinate varies nontrivially modulo \(p\), independently on its side. The prefix evaluation matrix has columns \((\alpha_j^i)_{j\in S}\) for \(i\in I\). Its row matroid is transitive under cyclic rotation of the split roots, since a rotation rescales each column. Averaging the intersections of a rotated row basis with any site set \(J\) gives \(r_X(J)\ge |I||J|/n\). The suffix satisfies the analogous inequality with \(n-|I|\). It follows that the minimum assigned width is exactly \(\min(|I|,n-|I|)\), with the upper bound attained by assigning all sites to one side.

Thus the transfer prices an actual window with a measured small width and a separating probe, or certifies a specified exclusion. A uniform quasipolynomial result still requires a rule that furnishes covering windows or bounds the total residual work after exclusions. Accurate lists of shifted norms, when acquired separately, admit a different absolute tower readout. [Shifted norm tower readout](SHIFTED_NORM_TOWER_READOUT.md)
