# Quotient cuts on a whole anchor family

Let \(P\) be the native prime ideal in the ordinary coefficient metric \(q\). A finite layered graph presents trial pairs \(x,y\), one digit of each at every coordinate. The actual pair is admissible only if \(\sigma(x)=\sigma(y)\), its difference \(f=x-y\) is nonzero, and \(q(f)\le B\). Per-half energy, pivots, and other written graph constraints may also be required. An upper bound on the graph's width and on the product of its additional counter ranges is part of the cost. In particular it can represent exponentially many physical anchors with no individual key yet selected.

Suppose \(\mu_0>0\) is a certified lower bound on the least nonzero energy in \(P\), with \(\mu_0\le B\). The procedure uses a collection of written short-dimensional sublattices \(M_i\subseteq P\). Exact verification of the supplied basis rows at the prime costs one native evaluation per row.

## Compile the useful part of each translate test

For each \(M_i\) enumerate its actual vectors of squared length at most \(4B\). Jointly call the resulting list \(D\), including zero. Each individual list has at most \((1+4\sqrt{B/\mu_0})^{\operatorname{rank}M_i}\) points by the separation and volume bound inside its span. To enumerate it, use an LLL basis of \(M_i\) followed by backwards Gram–Schmidt enumeration. With LLL parameter \(3/4\), each Gram–Schmidt square is at least \(2^{-(\operatorname{rank}M_i-1)}\mu_0\). This bounds the tree by \((1+4\sqrt{2^{\operatorname{rank}M_i}B/\mu_0})^{\operatorname{rank}M_i}\) nodes. Basis reduction, tests and reconstruction are exact in polynomial bit work per node.

Candidates in \(\bigcup_i M_i\) already lie in the sublist of \(D\) through \(B\). If their attainability in the original trial graph matters, test each by fixing the emitted difference digits, checking the remaining graph constraints in the resulting graph. This price does not require a specified anchor key. For all other native candidates and every \(g\in D\), \(f-g\) is nonzero and in \(P\), so
\[
                 q(f)-\bigl(2\langle g,f\rangle-q(g)\bigr)\ge\mu_0.           \tag{1}
\]
Every \(g\) capable of violating (1) has \(\|g\|<\sqrt B+\sqrt{\mu_0}\le2\sqrt B\). The truncated list therefore applies the exact translate test against each complete \(M_i\). At grade \(\mu_0\), the resulting restriction is exactly the closed Voronoi cell of the origin relative to these translates. At a higher grade, (1) keeps its actual additive slack.

Take a maximal independent subset \(b_1,\ldots,b_k\) of \(D\) over \(\mathbb Q\). Compute the rational coordinates of every \(g\in D\) in this basis. Its gain \(2\langle g,f\rangle-q(g)\) is then an affine function of the \(k\) integer readings \(t_j=\langle b_j,f\rangle\). Thus the state cost depends on the rank of the short moves in the combined list. The number of moves enters only as a polynomial factor after enumeration. This lets a large collection of written sublattices share one counter system when their active moves span few directions.

## Price all surviving anchors together

Choose centered integer \(w_i\equiv\omega^i\bmod p\) and an auxiliary integer \(A>1\). An admissible \(f\) has \(w\cdot f=hp\) for some integer
\[
  |h|\le H=\left\lfloor
     \max_i|w_i|\min(B,\lfloor\sqrt{nB}\rfloor)/p\right\rfloor .
\]
Thus the transfer can retain only terminal residues in \(\{hp\bmod A:|h|\le H\}\). One can use several original-prime multipliers and several auxiliary moduli by paying their product of counter sizes. The original prime membership stays in every final lattice search.

Track the difference energy, the residue counter, and the \(k\) readings along the digit graph. Every partial reading is between \(-2B\) and \(2B\) by Cauchy–Schwarz, since \(q(b_j)\le4B\) and the partial difference cap is at most \(B\). The extra number of states, beyond written graph guards, is at most \((B+1)A(4B+1)^k\). At each terminal check (1) for all \(g\), which depends only on the terminal state. This is a polynomial transfer for bounded rank and polynomial coefficient cap, and a quasipolynomial transfer for polylogarithmic rank and quasipolynomial total counter range.

In each state retain a spanning set of actual augmented partial outputs \((1,f_{<i})\) over \(\mathbb Q\), or the integer lattice they generate. Appending a digit \(d\) sends \((u,v)\) to \((u,v,du)\), so both aggregations commute exactly with the transfer. Rational bases keep at most \(n+1\) witness paths per state. HNF gives the exact integer module if an integral cut is desired. The bit sizes are polynomial in the graph input and cap, since all aggregate modules or subspaces have generators with a leading one and physical coordinates bounded by \(\sqrt B\).

Let \(L_*\) be the final HNF span from the surviving terminal states. Every unknown admissible \(f\) outside \(\bigcup_i M_i\) belongs to the affine section \((1,f)\in L_*\) and still obeys \(\sigma(f)=0\). If this integral affine intersection is empty, the whole graph is rejected after the known sublattice charts are handled. If the rational affine dimension is \(r\), choose \(r\) independent physical coordinate pivots and try their bounded integer values. Solve the other coordinates by rational linear algebra, then test original membership, energy and attainability in the graph. This step takes \((2\lfloor\sqrt B\rfloor+1)^r\) queries. More generally any proper affine hull or integral submodule supplies a preserving cut before naming the shared residue. An unchanged hull provides no rank guarantee. [Projected quotient cut for a named anchor](ANCHOR_QUOTIENT_FIBER_CUT.md) · [Center-based named pricing](CENTERED_NATIVE_FIBER_PRICING.md)

## Acquire and intersect many affordable cuts

Given any written finite move pool \(D\), first handle its actual nonzero words through \(B\), with the graph guards if required. For every remaining native word, (1) is sound for every pool move. Fix a counter-rank allowance \(k_0\). Enumerate all subsets of at most \(k_0\) independent pool vectors. If \(V\) is their rational span, put every move in \(D\cap V\) into that transfer. Every move subfamily of rank at most \(k_0\) is contained in one of these enlarged banks, and its permitted native words remain covered. Enlargement strengthens the inequalities at no increase in reading rank. This costs at most \((1+|D|)^{k_0}\) transfers per auxiliary-window choice, including failed banks. It acquires every cut obtainable this way without specifying which native directions should share a transfer.

Each bank can use its own actual centered character multiplier and auxiliary modulus. Intersect the final affine HNF sections from **separate** transfers. Every unhandled admissible native word lies in all of them. No product of the counter ranges across banks is charged. Even when their affine subspaces have only codimension one apiece, their intersection can have small rank. Recover all admissible words from that intersection by the coordinate-pivot price above. This price remains conditional on the measured dimension. An affordable bank family is useful for the cut even if its surviving physical paths have negligible native fraction.

## Finite native check

At \((n,p,\omega)=(8,3217,279)\), use certified minimum \(11\). Take \(f_0>0\) and disjoint four-site halves of energies \(5,6\) in either order. The 2,880 physical records have two genuine native minima at this grade. Take the native moves
\[
  g=(1,-1,-2,-1,1,0,0,2),\qquad
  h=(0,0,2,-1,1,2,1,-1).
\]
Their energies are \(12\) and their dot product is \(-4\), so their plane has integral minimum \(12\). The centered raw counter at multiplier \(1\) and modulus \(981\), with all possible wraps, leaves 15 paths of augmented rank nine. The separate strips for \(g,h\) leave nine paths of the same rank. Adding the gains from the entire integral plane leaves eight paths of rank eight. The transfer reads the affine equation
\[
              381-250f_0-161f_1-177f_2-4f_3
                       +164f_4+75f_5-181f_6+56f_7=0 .
\]
This keeps both genuine native words.

Six more counter windows at \((t,A)=(2,953),(3,959),(3,968),(3,993),(9,705),(9,765)\) each give one affine equation using the same two move rows. Only one of the seven windows has an affine rank drop with the raw counter alone. All seven final equations are independent. The intersection is a physical affine line. The replay tries one integer coordinate on this line through the original cap and applies the actual prime equation and the graph constraints. It obtains exactly the two legitimate words. At no stage does the transfer query a named shared residue or allocate the product of the seven modulus sizes.

The replay separately enumerates physical words to verify the certified lower bound and that both reported words exhaust the graph's native part. The moves and the seven counter windows are fixture choices. The proof prices any written family of comparable complexity. It gives no guarantee that an arbitrary dense native input supplies enough independent cuts. [Replay](../code/experiments/whole_anchor_quotient_transfer.py)
