# Exact shortest-vector search with two public first shells

Alexander Kolpakov

Let \(L\) be a written lattice of module rank \(r\) over \(R=\mathbb Z[X]/(X^n+1)\), \(n\ge4\) dyadic, with integral positive squared energy \(q\) and isometric \(X\)-action. Put \(\pi=1-X\). Exact SVP reduces by polynomial-time adaptive queries to bounded search in a **specified nonzero class modulo \(\pi\)** at module rank \(r+1\). On every query to an exact oracle, both the ambient lattice and its homogeneous kernel are ordinarily indecomposable, their entire first shells are supplied, and the kernel minimum exceeds the decision cap. Each first shell is a single orbit of \(2n\) words. The queried center has order two and is fixed modulo its kernel by the marking.

## Descending from an empty layer

Fix an incumbent of integral squared grade \(U\ge1\). For a threshold \(B\), the lattice \(\pi^{(n/2)t}L=(1+i)^tL\), \(i=X^{n/2}\), is empty of nonzero words through \(B\) if \(2^t>B\): multiplication by \(1+i\) doubles squared length. Starting with this empty layer and descending, put \(P=\pi^jL\). Whenever \(\pi P\) is known empty through \(B\), name every nonzero class of \(P/\pi P\simeq\mathbb F_2^r\) by integer normal form. Test each by the construction below. An affirmative reply supplies a word and ends the threshold test. If all answers are negative, \(P\) itself is empty through \(B\) apart from zero. Thus the kernel promise holds *before* each call, including negative calls. Reaching \(j=0\) with no word gives a negative source answer.

Test increasing powers of two through the first affirmative threshold, with the incumbent grade as a ceiling. Bisect the last range to obtain the least affirmative positive grade and a witness. At every threshold \(B<2\mu(L)\) by the previous negative power-of-two threshold or \(\mu(L)\ge1\) initially. This also holds throughout bisection. Hence \(t=1\) suffices on every pass. The cost is \(O(n(2^r-1)\log(2U))\) oracle calls with polynomial bit overhead at fixed rank. Keep the original witness if the known incumbent supplies the upper endpoint. The older last-occupied-layer reduction only required a successful promised branch. [Primitive-coset equivalence](../../PRIMITIVE_COSET.md) · [Valuation cutoff for unrestricted affine calls](SHORTEST_VALUATION_LAYERS.md)

For a bounded-error oracle, amplify answers and union-bound the first error along the correct transcript. Verify affirmative source words. A wrong negative can invalidate a later promise; a known time cap on all calls and the first-error estimate give the bounded-error composition. The every-execution promise holds for an exact oracle.

## Coupling an auxiliary track to the input

On \(P\oplus R\) use the diagonal marking and
\[
 Q(x,y)=4q(x)+y^{\mathsf T}Ay+2\epsilon\langle f(x),y\rangle,\qquad
 A=\Lambda I+(S+S^{\mathsf T})/8,\qquad \Lambda=2B+1 ,
\]
where \(S\) is the signed shift on \(R\). Write \(J,G,d\) for the mark, Gram and ordinary dimension of \(P\). Let \(H\ge1\) bound the squared grades of the pure basis vectors of both \(P\oplus R\) and \(\pi(P\oplus R)\), using \(\pi\) times the given basis for the second lattice. Their grades are independent of the cross term. Put \(h=\lceil\sqrt{H\max_i (G^{-1})_{ii}}\rceil\), \(T=2h+2\), and \(\ell=(1,T,\ldots,T^{d-1})\). Take
\[
 f(x)=\sum_{j=0}^{n-1}\ell(J^{-j}x)X^j .
\]
The wrap \(J^n=-I\) gives \(R\)-linearity. For \(0<q(x)\le H\) all digits have absolute value at most \(h\), so the constant coefficient is nonzero. Choose \(C\ge\max(1,\operatorname{Tr}(fG^{-1}f^{\mathsf T}))\) and a positive dyadic \(\epsilon\) with \(\epsilon^2 C<\min(1/[4(B+1)],1/H)\). All data have polynomial bit length. Clear a common positive denominator of the form and scale the thresholds and advertised grades by the same integer if an integral input is required.

Since \(A\succeq(\Lambda-1/4) I\succeq I\), completing the square gives \(Q(x,y)\ge(4-\epsilon^2 C)q(x)\) and positive definiteness. Every nonzero \(x\in\pi P\) costs \(q(x)\ge B+1\). Every nonzero \(x\in P\) costs \(q(x)\ge (B+1)/2\), because \((1+i)x\in\pi P\). Therefore a nonzero source component in the kernel costs strictly more than \(2\Lambda\), and one in the ambient lattice costs strictly more than \(\Lambda\).

The ambient first shell is exactly \((0,\pm X^j)\) at grade \(\Lambda\). A coefficient grade of at least two on the auxiliary track costs at least \(2(\Lambda-1/4)>\Lambda\). In \(\pi R\) the coefficient sum is even. Its grade-two words are signed pairs. The least \(A\)-energy among them is \(2\Lambda-1/4\), attained exactly on the signed shifts of \(1-X\): at \(n\ge4\) each adjacent pair appears on precisely one signed cycle edge. All remaining nonzero coefficient grades are at least four and cost at least \(4(\Lambda-1/4)>2\Lambda\).

Query the class \((\delta,0)+\pi(P\oplus R)\) through \(4B\). A source witness gives the lift \((x,0)\). Every returned word has \(x\in\delta+\pi P\); if \(q(x)\ge B+1\), the square-completion bound forces \(Q(x,y)>4B\). This gives both decision equivalence and witness recovery.

## Ordinary indecomposability

In each lattice the first shell spans the full auxiliary real space and is connected by nonzero pairings up to sign. Consecutive ambient axes have pairings of absolute value \(1/8\). Consecutive shifts of \(1-X\) have a pairing of leading magnitude \(\Lambda\), with error at most \(1/2\). In any orthogonal direct sum decomposition a shortest vector belongs to one summand. Consequently the whole auxiliary space belongs to the real span of one summand. If the complementary summand were nonzero, projecting a suitable given pure basis vector to it would give a nonzero integral word \((x,y)\) of cost at most \(H\). Orthogonality gives \(y=-\epsilon A^{-1}f(x)\); square completion gives \(q(x)\le H\), so \(\|y\|<1\). Integrality forces \(y=0\), and the radix test gives \(x=0\). This contradiction applies to each lattice separately.

The existence of the public first shells therefore imposes no further condition on the starting source of this adaptive reduction. A solver for these promised affine queries in the target time would yield an unrestricted solver. Exact minuscule cross terms, a known gap and a connected first shell have all been accounted for. Computing an affordable member of the specified class remains unresolved.

## A thin true ratio on every positive query

Fix rational \(0<\delta\le1\), put \(M=\lceil1/\delta\rceil\), and keep the integral source grades. Start at \(B=1\). After an empty threshold \(b\), take \(B=\min\{U,\max(b+1,\lfloor(1+\delta)b\rfloor)\}\). After the first verified affirmative, bisect against the last empty threshold (initially zero). If \(U\) is reached, the given incumbent supplies an affirmative witness. At the first affirmative threshold \(B\le(1+\delta)\mu(L)\) and \(B<2\mu(L)\). Indeed the preceding \(b<\mu(L)\) satisfies \(b+1\le\mu(L)\) by integrality and \((1+\delta)b<2\mu(L)\). The initial threshold also satisfies both bounds. Bisection preserves them. Thus every threshold still starts with the empty layer \(\pi^{n/2}L\).

Use the preceding coupled construction with squared source metric \(Mq\) and cutoff \(MB\) at each named class. Its public kernel minimum is \(\kappa=4MB+7/4\), strictly above the query cap \(4MB\). On a positive class let \(\nu=\min_{x\in\delta_a+\pi P}q(x)\), so \(\mu(L)\le\nu\le B\). The *true* affine minimum is \(4M\nu\). Indeed \((x,0)\) attains it at any source minimizer. If \(q(x)\ge\nu+1\), square completion gives \(Q(x,y)\ge(4-\epsilon^2 C)M(\nu+1)>4M\nu\), using \(\epsilon^2 C<1/[4(MB+1)]\). At \(q(x)=\nu\) one has \(2\epsilon\|f(x)\|<1\). For integral \(y\ne0\), \(y^{\mathsf T}Ay\ge\|y\|^2\ge\|y\|\) strictly dominates the possible negative cross term. Consequently each positive query satisfies
\[
 1<\frac{\kappa}{4M\nu}
   =\frac B\nu+\frac7{16M\nu}
   \le 1+\delta+\frac{7\delta}{16}\le(1+\delta)^2 .
\]
Clearing denominators preserves this ratio, both public shells and the strict cutoff.

Clock the search oracle and verify each proposed word by membership and source grade. An empty class may have any ratio and can never yield an accepted witness. On the error-free transcript, every occupied class tested is in the displayed window and the search guarantee applies. Standard amplification and a union bound on the first missed positive give bounded error. An oracle specification requiring the thin ratio on negative queries as well would need a separate construction. Off-promise decision bits lack the witness verification used here.

There are \(O(\delta^{-1}\log(2U))\) threshold tests, since above \(2/\delta\) each uncapped increase has factor at least \(1+\delta/2\). Including bisection, all layers and classes cost \(O(n(2^r-1)\delta^{-1}\log(2U))\) search calls before amplification. Each construction, verification and oracle input has polynomial bit cost in the written source, \(\log(2U)\) and the encoding of \(\delta\). The mesh pays numerical \(1/\delta\). The separate thin-ratio construction attains exponentially smaller windows by changing the degree and the public-shell guarantees. [Fixed-ratio ramified search](EXACT_THIN_GAP_RAMIFIED_SEARCH.md)
