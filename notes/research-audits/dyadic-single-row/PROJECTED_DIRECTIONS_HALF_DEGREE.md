# Acquiring projected directions in the half-degree search

Alexander Kolpakov

Let \(P\) have marked rank \(u\) over a dyadic field of degree \(n\) and positive rational invariant squared length \(q\). Over the index-two subfield \(E\), of degree \(m=n/2\), split its space as \(W\perp V\) with each arm of \(E\)-rank \(u\). Set \(T=\operatorname{proj}_W P\) and let \(B>0\) be the parent squared cap. Every word through \(B\) has an arm of grade at most \(B/2\). Try both arms. All shortest-vector calls below are homogeneous and over \(E\), including calls used to reject choices. [Half-degree recursion and separated-class listing](HALF_DEGREE_HOMOGENEOUS_RECURSION.md)

## Acquiring a subspace

Choose an integer \(k\ge0\) and a finite-index \(O_E\)-submodule \(M\subseteq T\). For an \(E\)-subspace \(S\subset W\), write \(p_S\) for orthogonal projection onto \(W\ominus S\). Seek an \(S\) of \(E\)-dimension at most \(k\) with \(\mu(p_SM)\ge B\). The minimum of the zero lattice is \(+\infty\).

Start at \(S=0\). Search \(p_S M\) strictly below the threshold. If empty, return \(S\). Otherwise adjoin the \(E\)-line of the returned vector. If this raises the dimension above \(k\), the test fails for this \(M\). Common denominators convert strict tests to closed caps. At most \(k+1\) searches suffice.

Every successful \(S_*\) contains the space at every iteration. Indeed, suppose \(S\subseteq S_*\) and the search returned \(y=p_Sv\), \(v\in M\). Then \(p_{S_*}y=p_{S_*}v\) and this vector has grade at most \(q(y)<B\). It must vanish. Thus \(Ey\subseteq S_*\). This proves both the failure certificate and uniqueness of the smallest successful space.

Once \(S\) passes, list every representative \(z\) through \(B/2\) in each class of \(p_ST/p_SM\) by the prime subdivision and root tags of the half-degree recursion. For each such \(z\), solve in the original metric on
\[
                     P\cap\big((S+Ez)\oplus V\big).
\]
The trial \(z=p_Sw_W\) retains the full parent word \(w\) when its selected arm is affordable. The components along \(S\) and \(V\) are still optimized together with their original integrality constraints. The child rank is at most \(u+k+1\), with a saving of one if \(z=0\).

There is also a test without a finite quotient. Use \(M=T\) and adjoin vectors of grade **at most** \(B/2\) until \(\mu(p_ST)>B/2\). All affordable projections on this arm now lie in \(S\), and only \(P\cap(S\oplus V)\) is needed. A simultaneous test covers equality. Suppose the greedy spaces \(S_W,S_V\) give residual minima at least \(B/2\) on both projected lattices. Put \(R_U=U\ominus S_U\). Search the three sections of \(P\) in
\[
             S_W\oplus V,\qquad W\oplus S_V,\qquad R_W\oplus R_V .
\]
A word through \(B\) with both residual components nonzero spends exactly \(B/2\) on each. Its components in both discarded spaces vanish. These sections are all proper when each \(S_U\) is proper and at least one is nonzero. Their respective codimensions over \(E\) are \(u-\dim_E S_W\), \(u-\dim_E S_V\) and \(\dim_E S_W+\dim_E S_V\).

The third section can carry every minimum. In \(\mathbb Z[i]^2\) take \(P=(4+i)\mathbb Z[i]\oplus(1+i)\mathbb Z[i]\) with \(q(x,y)=|x|^2+4|y|^2\), and split into real and imaginary parts. At \(B=8\) both projected lattices are \(\mathbb Z^2\) with diagonal grades \(1,4\). On both arms the greedy test at threshold four discards exactly the first coordinate. A word from the first ideal alone costs at least \(17\). A pure real or pure imaginary element of the second ideal costs at least \(16\). Consequently the first two sections are empty through eight, while the third contains exactly \((0,\pm1\pm i)\).

## Finding the least sufficient quotient index

Fix \(k\) and an index budget \(H\). One can decide whether some \(S_*\) of dimension at most \(k\) admits \(N\subseteq p_{S_*}T\) of index at most \(H\) with \(\mu(N)\ge B\). Its full inverse image \(M\subseteq T\) has the same index. The greedy procedure on \(M\) returns \(S\subseteq S_*\), and \([p_ST:p_SM]\le[T:M]\le H\). Conversely every successful test produces an admissible pair. Enumerating all submodules of \(T\) of index at most \(H\) therefore acquires both the space and a quotient.

For a finite quotient, the product of its composition factors' prime ideals, with multiplicity, has norm equal to its additive order. Enumerate all integral ideals of norm \(N\le H\). At an odd rational prime \(p\) of residue degree \(f\), there are \(m/f\le p^f\) primes above \(p\), since \(p^f=1\bmod 2m\). A norm contribution \(p^{ft}\) permits at most \((p^f)^t\) multisets of primes. The dyadic prime is unique. Hence there are at most \(N\) ideals of each norm \(N\). Sieve through \(H\) and factor the cyclotomic polynomial at the resulting numerical primes in \(\operatorname{poly}(m,H)\) bit operations, for example by deterministic Berlekamp factorization with a scan through \(\mathbb F_p\).

For each ideal fix an order on its prime factors with multiplicity. Starting at \(T\), take successive hyperplane kernels on \(L/\mathfrak p L\) at the next prime. By local freeness this space has dimension \(u\) over the residue field of size \(q_{\mathfrak p}\). There are at most \(q_{\mathfrak p}^u\) choices. Primary decomposition gives a composition series of every desired quotient in the chosen prime order. Thus at most \(O(1+\log N)N^u\) nodes are explored per ideal. Maintain HNF relative to \(T\), so no inclusion basis has entries larger than the index.

Including failed candidates, this costs \((k+1)(H+2)^{u+2}\operatorname{poly}(nu,1+\log H)\) lower-degree calls and polynomial arithmetic per trial, plus the initial sieve. After a success only \(H\) separated classes per arm need be tried. Increasing the budget finds the least sufficient index if desired.

The heights within a greedy run can be bounded uniformly in the number of additions. Lift each new projected vector \(y\) to \(v\in M\), then subtract a nearest-plane combination of the power-basis rotations of the earlier lifts. These earlier blocks span exactly \(S\). Orthogonalizing against the preceding blocks first projects each rotation onto a rotation of its original short projection. Further orthogonalization within the block can only shorten it. Thus every Gram–Schmidt vector has squared length at most \(B\). The adjusted lift satisfies \(q(v)\le B(1+\dim_{\mathbb R}S/4)\). Recompute projectors from these representatives in the original lattice. Their capped energy, rational Gram and inclusion basis give polynomial bit height in the current input.

For fixed \(k\), let \(u_j,H_j\) bound the ranks and trial budgets at depth \(j\) of **all** computations, including the searches used to reject submodules. Using the single-arm construction on both arms gives \(u_j\le r+(k+1)j\), where \(r\) is the initial rank. When the searches succeed throughout this policy the time is bounded by
\[
 n^{O_{r,k}(\log n)}\operatorname{poly}(\beta)\,
             2^{O(\sum_j (u_j+2)\log(2+H_j))}.
\]
This uses the height and terminal ordinary SVP estimates in the half-degree recursion. If neither a chosen test nor another priced cut succeeds, one can restrict scalars on the full parent, sending one child of rank \(2u\) to the next degree. With at most \(l\) such steps on a path, its terminal rank is at most \(2^l(r+(k+1)\log_2 n)\). Use the actual \(u_j\) in the trial cost and charge \(2^{O(\mathrm{terminal\ rank})}\) for ordinary SVP. Occasional large quotients can thus be bypassed within the target if the weighted sum and terminal rank both stay \(O_r(\log^2 n)\). The three-section variant also requires its actual ranks in this ledger.

## A dyadic graph where the index is large

Take \(Q=n^2\), \(c=n-1\), and the graph \(P=\{(x,e): e=cx\bmod Q\}\) on two tracks with ordinary coefficient energy, for dyadic \(n\ge4\). Its minimum is \(B=1+c^2\). Each site contains the primitive planar vector \((1,c)\), and the determinant with any independent graph vector is a nonzero multiple of \(Q\). Such a vector has squared length at least \(Q^2/B>B\). The full first shell is obtained by planar reduction.

Take the two written tracks as the half-field cut. Each marginal \(T\) is \(\mathbb Z^n\). For every proper rational \(E\)-space \(S\) in one track, \(t=\dim_{\mathbb R}(W\ominus S)\ge n/2\). The projected lattice has covolume \(1/\operatorname{covol}(\mathbb Z^n\cap S)\le1\). Every separated \(N\subseteq p_ST\) thus has
\[
       [p_ST:N]\ \ge\ (B/\gamma_t)^{t/2}\ \ge\ (c_0 n)^{n/4}
\]
for an absolute \(c_0>0\) and sufficiently large \(n\), by the Hermite bound \(\gamma_t\le t\). This also holds at \(B-1\) with an adjusted constant. In addition, \(t\) independent projected axes give at least \((c_1\sqrt n)^t\) distinct projected vectors through \(B/2\). Take integer coefficients of absolute value at most \(\lfloor\sqrt{B/(2t)}\rfloor\) and use orthogonal contraction.

If two independent \(E\)-directions remain, take two \(E\)-independent projected axes \(a,b\). The vectors \(b+va\) for \(v\in O_E\) of coefficient norm at most \(n/3\) lie in the arm cap for large \(n\) and determine distinct field lines. Before projection, multiplication of a native unit axis by \(v\) is isometric on the coefficient space of \(E\). A coefficient box already gives \(n^{\Omega(n)}\) such lines. This count concerns a particular cut of an easily solved graph. At present the cost of head-on selection on an arbitrary graph still depends on finding minimum-bearing directions when both the separated quotient and the projected search are large.

## How much dimension can a small separated quotient remove?

Consider a canonical selfdual module \(P\) of ordinary dimension \(D\) with squared minimum \(\mu\ge0.999D/(2\pi e)\), at \(B=\mu-1\). Such dyadic inputs are supplied by the canonical class estimate. Restricting scalars preserves these hypotheses. For any rational residual space \(U\) of ordinary dimension \(d\le D/2\), put \(L=\operatorname{proj}_U P\). Its dual is \(P^\#\cap U\), with minimum at least \(\mu\). If a full submodule \(L'\subseteq L\) has \(\mu(L')\ge B\), Hermite's inequality applied to both lattices gives
\[
           H=[L:L']=\operatorname{covol}(L')\operatorname{covol}(L^\#)
                 \ge\left(\frac{\sqrt{B\mu}}{\gamma_d}\right)^d .
\]
For growing \(d\), the sphere-packing bound \(\gamma_d\le(1.75+o(1))d/(2\pi e)\) yields \(H\ge(0.55D/d)^d\) for sufficiently large \(D,d\). Thus \(H\le \exp(C\log^2 D)\) forces \(d=O_C(\log D)\). Indeed \(0.55D/d\ge1.1\) first gives \(d=O_C(\log^2 D)\); substituting this back gives \(\log(0.55D/d)=\Omega(\log D)\). Bounded \(d\) already satisfies the conclusion. [Canonical minimum and packing estimates](SUBMODULAR_CORRECTIONS_AT_THE_FIRST_MINIMUM.md)

For a nonzero recovered quotient point the child keeps one \(E\)-line in \(U\), so its dimension is \(D-d+m\). Even treating the cut, discarded directions, and coarse lattice as freely chosen, a quasipolynomial-size separated quotient can therefore remove only \(O_C(\log D)\) dimensions in this step. Since \(m\mid d\), when \(m\) exceeds that bound it forces \(d=0\). This applies while the actual input is the original selfdual lattice, including steps of pure restriction of scalars. A proper section can have a different dual minimum. The inequality neither bounds an implicit joint choice of a minimum-bearing direction nor requires a different algorithm to enumerate a separated quotient.
