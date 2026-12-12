# Selecting the binary frame with a bounded integral operator

Consider a hidden graph \(L\subset A\subset R^2\), where \(R=\mathbb Z[X]/(X^n+1)\), \(n\) is dyadic, and \(A\) is the binary graph of distance eight. The extra graph modulo \(p=3\) or \(11\) has a unit slope \(f\) and Hamming distance \(d_p\). Write \(m=2p\), let \(q=q_0/m\) be the physical squared length, and let \(G,J\) be the integral Gram and scalar action. One suitably bounded linear operator selects at most two candidates for \(pA\). A Frobenius-semilinear operator selects at most \(p^j+1\), and every graph has an integral example of constant energy for \(j=4\). Acquiring a qualifying operator from an arbitrary written Gram remains open. [Graph construction](INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md) · [Frame recovery from a word](ODD_GRAPH_WEAK_WORD.md)

## From an operator to a projective line

For an integral matrix \(C\) in the supplied lattice basis, define

\[
 E(C)=\frac{1}{2n}\operatorname{Tr}_{\mathbb Q}(C^\dagger C),
 \qquad C^\dagger=G^{-1}C^tG .
\]

Suppose \(CJ=J^bC\) with \(b=1\) or \(b=p^j\), and \(C\ne0\). First divide out the largest ordinary power of \(p\) common to all its entries. The resulting matrix still preserves \(L\) and satisfies the same equation. All energy bounds below apply to this primitive matrix.

**Preservation criterion.** If \(4p^2 E(C)<d_p\), the reduction of \(C\) on \(L/pL\) preserves \(W_*=pA/pL\). To see this, take the two native numerator axes \(v_1=(m,0)\), \(v_2=(0,m)\). Scalar rotations are isometries and \(b\) is odd, so the images of each axis orbit have constant energy. Computing the trace in the orthogonal coefficient basis gives

\[
 q(Cv_1)+q(Cv_2)=4p E(C).
\]

At least one image costs at most \(2p E(C)<d_p/(2p)\), so its odd residue vanishes and it lies in \(pA=L\cap pR^2\). Crucially **either** axis generates all of \(W_*\) over \(R/pR\). Via division by \(p\) the latter identifies with \(A/L\simeq R/pR\) through the odd syndrome \((x,y)\mapsto y-fx\). The two axis classes are \(-2f\) and \(2\), both units. Semilinearity preserves the span, proving the assertion even if the cheaper image is zero.

Write \(R/pR=k\times k\) with \(k=\mathbb F_{p^{n/2}}\). The two components of \(L/pL\) are \(k^2\), paired perfectly with each other by the marked Hermitian form. The components of \(W_*\) are a line and its annihilator. Both choices of \(b\) used here fix the two factors separately, so it suffices to inspect any component on which the primitive operator is nonzero.

* **Linear operators.** Given any integral \(R\)-linear \(T\), form \(C=2T-\operatorname{tr}_K(T)I\) before removing the common \(p\)-power; here \(K=\mathbb Q(X)\) and the trace is on its two-dimensional representation. The trace lies in \(R\) because \(T\) preserves the full integral module. Skip \(C=0\). After primitive division the trace still vanishes. In odd characteristic a nonzero trace-free two-by-two matrix cannot be scalar. Its invariant lines are its at most two eigenspaces of dimension one, computed over \(k\). Under the criterion, they include the true line.
* **Frobenius-semilinear operators.** Given any nonzero integral \(T\) with \(TJ=J^{p^j}T\), take \(C=T\) and perform primitive division. Its active component acts as \(z\mapsto M z^{(s)}\), where \(s=p^j\) and the power is componentwise. For \(M=\left(\begin{smallmatrix}a&b'\\c&d\end{smallmatrix}\right)\), the line \((1,t)\) is invariant precisely when

\[
 c+d t^s-a t-b't^{s+1}=0 .
\]

The point at infinity is invariant precisely when \(b'=0\). For \(s>1\) the four monomials are distinct, so a nonzero \(M\) defines a nonzero homogeneous equation of degree \(s+1\) on the projective line. There are at most \(\min(|k|+1,s+1)\) candidates, including the kernel when \(M\) is singular. When infinity is a root, the affine degree falls to at most \(s\). Recover all affine roots by polynomial factorization over the explicitly constructed finite field, in expected \(\operatorname{poly}(p^j,n,\log p)\) bit time. This procedure also works at small degrees when Frobenius acts trivially: if every line survives, the full field has bounded size for fixed \(j\).

For each listed line, compute the opposite annihilator and the integral preimage by HNF. Apply the verified norm-two frame procedure in the metric divided by \(p\). A full frame supplies enough independent short dual vectors to enumerate the complete original shortest shell. This verification also works on any successful extraneous trial. On a portfolio containing a qualifying operator, retries until a verified frame give zero-error expected time \((p^j+1)n^{O(\log n)}\operatorname{poly}(\beta)\) per fixed-size portfolio at the two fixed primes, with polynomial overhead in \(p^j\) for field computations. The algorithm can try a candidate without knowing the distance. The bound proves when the native line will occur. [Root and final ball computations](ODD_GRAPH_WEAK_WORD.md)

**It suffices to supply the projective direction.** Suppose a nonzero rational operator \(T\) spans the same \(K\)-line as a qualifying integral operator. The written representative may have arbitrarily large energy or denominators. At each prime \(P\mid p\), express its two-by-two matrix in a local integral basis of \(L_P\). Divide by \(p^e\), where \(e\) is the least valuation of its nonzero entries, and reduce at \(P\). Here \(p\) is a uniformizer and the field automorphism fixes \(P\). Multiplying the written matrix by any \(a\in K^\times\) changes this nonzero reduction only by a residue-field scalar, since the least valuation changes by \(v_P(a)\). Process **both** primes. At least one matches the nonzero component obtained by ordinary primitive division of the qualifying integral operator. The two menus together have at most four linear candidates or \(2(p^j+1)\) Frobenius candidates. No short generator of the operator line has to be found. In the linear case a rational affine change \(T\mapsto aT+cI\) has the same effect after trace removal.

A local basis can be chosen from ordinary basis columns by computing the two-dimensional residue space and lifting two independent images. Nakayama's lemma gives a local basis, and these lifts are also a rational \(K\)-basis. Computing the images of the two basis vectors supplies the local matrices even for semilinear \(T\). Valuations and residue reductions use ordinary field arithmetic of polynomial bit cost for explicitly written entries. The hypothesis requires a suitable projective direction, and guessing arbitrary elements of the computable intertwiner space need not find one.

## Operators that actually exist

Let \(\sigma_b(X)=X^b\), an isometry of the native coefficient cube. For \(j=1\), the map \(m\sigma_p\) on both tracks sends \(L\) into \(mR^2\subset L\), with \(E=m^2\) before primitive division. Thus an unstructured search for **any** sufficiently short Frobenius operator has a constant upper bound on its optimum.

For the standard binary slope with an optional monomial rotation, the same argument reaches the benchmark's strengthened bound \(d_p>4p^4\). Write the binary slope as \(X^k a_0(X^{n/16})\). Take \(j=4\) and \(b=p^4\). Both primes have \(b\equiv1\bmod16\). In characteristic two, \(X^{n/16}\) has order sixteen, hence \(\sigma_b\) fixes the base seed. Put \(u=k(b-1)/2\). The coefficient isometry

\[
 D(x,y)=\bigl(X^u\sigma_b(x),\ X^{-u}\sigma_b(y)\bigr)
\]

preserves \(A\): the difference of the output and input monomial exponents corrects the binary rotation by \(-2u=k(1-b)\). It also commutes with \(S(x,y)=(-\bar y,\bar x)\). Consequently \(T=pD\) sends \(L\) into \(pA\subset L\), with \(E(T)=p^2\) before primitive division. Using \(j=8\) gives the same construction (and fixes the degree-16 seed already in characteristic zero); the projective upper bound becomes \(p^8+1\). The sharper \(j=4\) bounds are 82 or 14,642 lines, independent of \(n\).

The native \(T\) even preserves the desired line without the distance hypothesis. If it is primitive, \(T(L)\subset pA\) and \(T(pA)\subset pL\), so every active component has rank one with its image equal to its kernel, the unique invariant projective line. If \(T\) is divisible in the input coordinates, dividing by \(p\) gives the integral isometry \(D\); the determinant prevents another division. This observation concerns the specified native operator. A different operator on a low-distance input can miss the native line, so its returned frame must still be verified.

All candidate spaces are computable from the input before knowing the slope. Integer linear algebra finds the entire lattice \(TJ=J^bT\), which has rank four over \(R\). With the native quaternion marking, one may impose \(TS=ST\); rationally this leaves a four-dimensional space over the real field \(K^+\), of ordinary dimension \(2n\). The existence claim for this smaller lattice uses the displayed marking. If a recovered conjugate marking is \(J^tS\), a further scalar factor \(X^c\) on \(D\) compensates it by taking \(2c=t(1-b)\bmod 2n\). The unrestricted intertwiner lattice requires only \(G,J\). Its Gram for \(E\), the \(K\)-trace, a finite-field basis in each primary component, and reductions of candidate operators are polynomial-bit calculations. A supplied matrix, or a column found by a specified search in this lattice, can therefore be tested end to end. The constant bound on its minimum gives no uniform quasipolynomial bound for finding such a matrix. Earlier work singles out the exact pure right-order minimizer; the present criterion allows a range of energies and arbitrary Frobenius-semilinear matrices. [Right-order minimum and rare semilinear isometries](research-audits/sparse-prime-charts/GLOBAL_NORM_SIX_FRAME_AUDIT.md) · [Earlier pure-order recovery tests](research-audits/cm-packet-audit/PURE_LINE_REFLECTION.md)

The finite replay exhausts all 6,560 nonzero two-by-two matrices over \(\mathbb F_9\). The fixed-line histogram at Frobenius exponent three, in order from zero to four lines, is \((2160,2000,2160,0,240)\). On the rotated degree-16 graphs at \(p=3,11\), the native operators \(pD\) have energies 9 and 121. In both cases their nonzero reductions have image equal to kernel and give exactly \(pA/pL\). A linear trial removes an added large scalar and two powers of \(p\) before recovering the same preimage. A nonrational scalar with valuations \((-2,1)\) also gives the same two projective reductions after local normalization in bases recovered from ordinary columns. These are supplied-operator checks. The two odd distances are nine and six. [Reproducible finite-field and graph checks](../code/experiments/odd_graph_intertwiner_lines.gp)

## What prime-to-\(p\) lattice operations preserve

At the unique place of \(K^+\) over \(p\), the left quaternion order generated by \(J,S\) is a full two-by-two matrix order. Identify \(L_p\) with its regular left module by a local generator. The right \(\mathrm{SL}_2(O_{K^+,p})\) action preserves the determinant metric and commutes with the entire left action. Modulo \(p\) it acts as the standard right \(\mathrm{SL}_2(k)\) on each of the two multiplicity planes. [Integral local matrix model](INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md#matching-both-markings-at-all-places)

Start with \(L\) and any auxiliary lattices equal to \(L\) at \(p\), including arbitrary prime-to-\(p\) neighbors. Sums, intersections, metric duals, and images or preimages under matrices of **left** quaternion multipliers all commute with that local right group. Localization of the integral lattice operations gives the corresponding local operations. By induction every individual output lattice is locally stable under right \(\mathrm{SL}_2\). If an output between \(pL\) and \(L\) is scalar-stable, it cannot have a line in either prime component, since \(\mathrm{SL}_2(k)\) acts transitively on projective lines. No such output equals \(pA\), even if a global calculation chooses the left scalar in each step. The observation applies also to duals for left-twisted pairings, since the right group preserves them.

A nonzero Frobenius map similarly cannot come from a construction commuting with this local group when the residue automorphism is nontrivial. An equivariant matrix would obey \(Mg^{(s)}=gM\) for every \(g\in\mathrm{SL}_2(k)\). The two elementary unipotents over \(\mathbb F_p\) force \(M\) to be scalar; a unipotent with entry outside the fixed field forces this scalar to be zero. This restriction concerns the specified local operations. A global short-element search in the computed intertwiner lattice can break the local symmetry.
