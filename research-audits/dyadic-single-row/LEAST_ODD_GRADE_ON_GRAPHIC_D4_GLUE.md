# Least odd norm on graphic glue of \(D_4\) root lattices

Alexander Kolpakov

There are indecomposable integral unimodular lattices of fixed cyclotomic ring rank eight on which the even minimum is \(2\), the least odd squared norm is \(\sqrt n+1\), and the index above the norm-two root lattice is \(2^{2n}\). The least odd grade and a word attaining it can nevertheless be recovered from the original Gram matrix and the mark in bounded-error quantum quasipolynomial time. After acquisition of the roots the computation is deterministic and polynomial. It applies to **any one supplied linear character** \(\chi:M/2M\to\mathbb F_2\) on the class described below. The usual odd-norm character is \(\chi(x)=q(x)\bmod2\). An empty fiber is reported. [Odd decision reduction](SHORTEST_WORD_SEARCH_FROM_ONE_ODD_NORM_DECISION.md)

## Exact physical cost from the glue

Suppose a verified full-rank sublattice of \(M\) has an orthogonal description \(Q=\perp_{i=1}^h D_4\), where \(D_4=\{z\in\mathbb Z^4:\sum z_i=0\bmod2\}\) has its coefficient norm. Integrality gives \(Q\subset M\subset Q^\#\). Each local discriminant group \(D_4^\#/D_4\) is \(\mathbb F_2^2\), and its three nonzero symbols all have least squared norm one. Representatives are \((1,0,0,0)\), \((1,1,1,1)/2\), and \((-1,1,1,1)/2\). A symbol has even pairing with itself in the binary discriminant bilinear form \(2\langle\ ,\ \rangle\bmod2\), and the pairing of any two distinct nonzero symbols is one.

Choose an ordered pair of distinct nonzero symbols at each component. Suppose the computed image of \(M\) in \(Q^\#/Q\) in the resulting coordinates is
\[
                  C=\{(u,v):u\in U,\ v\in U^\perp\}
\]
for a binary linear code \(U\) on the \(h\) components. This is checked by linear algebra. Conversely the preimage of any such \(C\) is integral and unimodular. Every two glue words are orthogonal for the discriminant pairing, and the index \(2^h\) cancels the Euclidean covolume \(2^h\) of \(Q\).

The least grade on the glue class \((u,v)\) is exactly \(|\operatorname{supp}(u)\cup\operatorname{supp}(v)|\). Sum the local minimum representatives to attain it. All lifts have the same grade parity because \(Q\) is even and pairs integrally with \(Q^\#\). As \(u\cdot v=0\), this parity equals \(\operatorname{wt}(u)+\operatorname{wt}(v)\bmod2\).

Given an arbitrary \(\chi\), first inspect all norm-one candidates. A cost-one word of \(Q^\#\) is supported on a single component; each component has 24 such potential words in its dual. Test membership in \(M\) and the character. If \(\chi\) is nonzero on \(Q\), one of its generating norm-two roots has \(\chi=1\). Thus after checking cost one, that root is optimal. Otherwise \(\chi\) descends to \(C\). Compute binary vectors \(a,b\) representing \(\chi(u,v)=a\cdot u+b\cdot v\), by solving the linear equations on images of the written basis of \(M\). Then
\[
 \min_{\chi(x)=1} q(x)=
 \min\left\{
       \min_{\substack{u\in U\\a\cdot u=1}}\operatorname{wt}(u),
       \min_{\substack{v\in U^\perp\\b\cdot v=1}}\operatorname{wt}(v)
      \right\}.
\]
At least one pure word has the required character whenever a mixed word does, and that pure support has no higher cost. Either attaining pure class lifts by the given local norm-one choices. Empty minima are \(+\infty\). For the odd-norm character one may take both test vectors to be the all-ones vector.

## Acquisition and computation on general graphs

Let \(M\) have an integral isometry \(J\) with \(J^n=-1\) for dyadic \(n\), and ordinary dimension \(rn\). The existing reflector algorithm finds the norm-two roots from the written marked lattice in bounded-error quantum quasipolynomial time at fixed \(r\). Group mutually nonorthogonal roots into components. An integral recognition of \(D_4\) in each component takes polynomial work: test simple-root tuples of four returned roots for the standard Gram with one central simple root, use HNF to check their lattice equals the component lattice, and check full rank and orthogonality of the resulting \(Q\). Require \(J\) to permute the components as verified in their written bases. All accepted full-rank descriptions are valid even when the initial root list is incomplete. Tests of membership and lifting use exact original coordinates. [Reflector acquisition](../../REFLECTIVE_VECTORS.md) · [Earlier reflection-span ball algorithms](../../REFLECTION_SPAN_SVP.md)

For each orbit of components choose an ordered pair of local discriminant symbols at one component in six ways. Propagate the pair by \(J\) through the other components of that orbit. The sum of the rational spaces in any one orbit is a nonzero \(\mathbb Q[X]/(X^n+1)\)-space. There are at most \(r\) orbits, hence at most \(6^r\) trials. The class covered by this acquisition has some such choice for which \(C=U\times U^\perp\) and \(U\) is graphic. A supplied arbitrary component labelling can be verified in the same way. The single pass around an orbit just defines a basis at every site; the final glue equality is tested on the entire original lattice. This procedure does not assert that every graphic presentation can be recovered by propagating site bases.

On a successful trial derive a parity-check matrix for \(U\). Polynomial-time graphic matroid realization supplies an edge-labelled graph with cycle space \(U\), if one exists. Verify that its incidence kernel is exactly \(U\). A disconnected graph can be treated componentwise; loops and parallel edges retain their labels. [Bixby–Wagner, graph realization](https://repository.rice.edu/bitstreams/569d6b41-6112-48f8-976a-565ff44a743e/download#page=1)

For the first minimum use the graph with two copies of each vertex, in which edge \(e\) switches the sheet by \(a_e\). The least distance from \((i,0)\) to \((i,1)\) over all \(i\) is the least size of an \(a\)-odd cycle. Projection of a path is a closed walk; edges used an odd number of times yield a feasible even subgraph of at most that size. Conversely some cycle of any \(a\)-odd even subgraph is \(a\)-odd and gives such a path. For the cut code write \(v=\partial S\), meaning the cut of the vertex set \(S\), and let \(T\) be the vertices of odd degree in the edge subset selected by \(b\). Then \(b\cdot v=|T\cap S|\bmod2\). The minimum \(T\)-cut algorithm finds a cheapest feasible cut, or reports an empty branch when \(T\) is empty. Both optimizers retain the edge support; the local lift gives an actual word which is checked in the source. [Padberg–Rao, odd minimum cut-sets](https://doi.org/10.1287/moor.7.1.67)

The classical work is \(6^r\operatorname{poly}(rn,\beta)\) with supplied roots, where \(\beta\) includes all original basis, metric, mark and character bits. The only bounded-error step on an uncharted input is root acquisition. On the recognized class, repetition followed by the exact chart checks gives the stated output with high probability. The method neither enumerates the full discriminant group nor requires a bound for the gap above the even minimum. The earlier planar lift algorithm prices an affine binary parent with additional odd-order hashes. The present character acts on the whole physical lattice, and the graph used for the independent cycle and cut computations can be nonplanar. [Earlier planar lift problem](SIGNED_ODD_HASHES_ON_PLANAR_LIFTS.md)

## A fixed-rank family with growing odd minimum

Let \(s\ge4\) be a power of two and \(n=s^2\). On vertices \(\mathbb Z/n\mathbb Z\) take the \(2n\) undirected edges \(\{i,i+1\}\) and \(\{i,i+s\}\), indexed by their type and \(i\). These edges are distinct and the graph is simple and connected. Put one \(D_4\) at each edge and take the above \(M\) for its cycle space \(U\). Numeric dimension is \(8n\). The signed shift in each edge type sends block \(i\) to \(i+1\), with a minus sign at the seam. It preserves \(M\), since minus identity acts trivially on the binary discriminant and simultaneous rotation preserves cuts and cycles. Its \(n\)th power is minus identity, so the cyclotomic rank is eight. An ordinary basis and marked Gram are computable with polynomially many original bits via HNF of root generators and binary cycle and cut lifts.

Every cut has even weight because each vertex has degree four. Thus the first odd grade is the odd girth, exactly \(s+1\). Walking \(s\) consecutive unit steps and returning by one long edge attains this length. Conversely for an odd closed walk let \(a,b\) be its signed numbers of unit and long steps. We have \(a+sb=0\bmod n\), \(s\mid a\), and \(b\) odd since \(a\) is even. If the length were at most \(s\), then \(|a|+|b|\le s\) and \(b\ne0\) would force \(a=0\); then \(s\mid b\), which contradicts its parity.

There are no extraneous root components. A nonempty cycle codeword has at least three edges by simplicity. A nontrivial cut uses at least two edges of the unit cycle. If the entire cut had size two, the cut set of vertices would be \(s\)-periodic because no long edge crosses. Its binary sequence around the unit cycle consists of \(s\) repeated nonconstant length-\(s\) blocks, giving at least \(2s\) unit boundaries. Therefore every nonzero cut has weight at least four. A nonzero glue word costs at least three, so all norm-two roots lie in \(Q\), the even minimum is two, and there are exactly \(2n\) intrinsic \(D_4\) components. Their two orbits admit the propagated bases used above. Despite the index \([M:Q]=2^{2n}\), the graph algorithm computes the exact odd minimum on presentations after any integral basis change.

The lattice is ordinarily indecomposable. In an orthogonal decomposition of \(M\) each root of squared norm two lies in one summand because the minimum squared norm of \(M\) is two. The nonorthogonality in a \(D_4\) component then places the entire component in that summand. Full rank gives a partition of all edges. Orthogonal projection onto either part must preserve the glue, hence also preserve its pure cycle code. The unit \(n\)-cycle is a simple circuit, so all its edges belong to one part; otherwise its nonempty proper restriction is not a cycle. Each long edge together with \(s\) unit edges is another simple circuit, forcing every long edge into that same part.

Every attaining odd cycle in this family is one of the \(n\) chord-and-arc cycles just exhibited. At length \(s+1\) the signed counts must satisfy \(|a|=s\), \(|b|=1\), with no cancellation. Removing the resulting circuit leaves the graph connected: the remaining unit edges form one path through all vertices outside the interior of the arc, and each interior vertex has a long edge to that path. A nonzero cut therefore cannot be supported on an attaining cycle. Any mixed tie would require exactly that inclusion, so every least odd class is pure. Each of its \(s+1\) nonzero local symbols has eight minimum representatives, giving precisely \(n\,8^{s+1}\) physical odd minimizers.

## Exact finite checks

For \(n=16,s=4\), independent binary enumeration of all \(131072\) cycle words and \(32768\) cut words gave respective nonzero minimum weights \(4,4\), precisely 16 cycles of least odd weight five, and zero odd cuts. This prices the pure candidates; the union identity proves their equality with the minimum of the \(2^{32}\) combined glue classes. As a separate direct test of the union identity, at \(n=4,s=2\) retain both parallel edges of each long pair. Exhausting all \(256\) glue words gives the following counts by minimum coset grade:
\[
  (0,1),\ (2,2),\ (3,8),\ (4,20),\ (5,48),\ (6,78),\ (7,72),\ (8,27).
\]
The least odd grade is three, with eight pure odd cycles. This smaller control has norm-two glue, so the intrinsic-root argument for \(s\ge4\) applies to the larger control only.

Both checks use the following binary bases. For cuts take all but one vertex incidence row. For cycles take the unit \(n\)-cycle and for every \(i\) the long edge at \(i\) plus the \(s\) unit edges starting at \(i\). Independently take all XOR sums in each basis. For the smaller check use the population count of the bitwise union on every pair. These are counts of discriminant classes at their least physical grade, before multiplicities of local lifts.

For the \(n=4\) control, we also enumerated all 256 characters on this glue in the indicated independent bases. Direct comparison against every combined class for each character agreed with the two pure minima in all 256 cases. Of these characters 192 attain grade two, 56 attain grade three, seven attain grade four, and the zero character has no word in its one-fiber.
