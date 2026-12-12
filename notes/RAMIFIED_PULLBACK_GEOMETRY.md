# Algebra and cost of the ramified pullback menu

This note fixes what the acquisition experiment guarantees before measuring coverage. It does not assert that the menu contains a global minimum. The frozen protocol and measurements are recorded in [RAMIFIED_PULLBACK_ACQUISITION.md](RAMIFIED_PULLBACK_ACQUISITION.md).

Let the input be an integral positive Gram matrix \(G\) on \(L=\mathbb Z^D\) and an integral isometry \(J\) with \(J^n=-I\), where \(n\) is dyadic and \(D=rn\). Put \(P=I-J\). For a dyadic divisor \(m\mid n\), let \(E=\mathbb Q(J^{n/m})\); the experiment uses \(m=4\). No coefficient basis or principal generator is supplied.

For every \(0\le j<n\), form the fixed column Hermite basis \(H_j\) of \(P^jL\). Apply frozen exact Gram-LLL to \(H_j^TGH_j\), obtaining \(U_j\in\mathrm{GL}_D(\mathbb Z)\). For every column \(b\) of \(H_jU_j\), retain both \(Eb\) and \(E(P^{-j}b)\). Intersect each distinct rational space with the original \(L\), solve its SVP in the original restricted metric, and compare original energies. There are at most \(2nD\) menu entries before deduplication.

## Why the inverse images are valid

The matrix \(V_j=P^{-j}H_j\) is integral and unimodular: \(H_j\mathbb Z^D=P^j\mathbb Z^D\), so each is an integer basis of the same full lattice. The pulled-back columns form the basis \(V_jU_j\) of \(L\). They are LLL columns for the changed metric \((P^j)^TGP^j\), starting from \(V_j\), scored afterward in the original metric.

The old physical vectors \(b\) lie in \(P^jL\), which can exclude every global minimum already at \(j=1\). Pulled-back vectors have no such mandatory exclusion. This removes that particular failure mechanism; it does not ensure LLL chooses a useful direction in a changed metric.

Saturation is essential. The child is \(L\cap Eb\), not just the integer span of the displayed column and its scalar translates. Every parent vector in the rational space is admitted.

## Cost includes unsuccessful children

For fixed \(m\), the entire uncapped menu search has deterministic polynomial bit cost. More generally it costs \(2^{O(m^2)}\operatorname{poly}(D,\beta)\), where \(\beta\) is the written input length. This bounds construction and optimization of the menu, not coverage.

Indeed \(\det P=2^r\) and \([L:P^jL]=2^{rj}\). Hermite entries over the tested range have \(O(rn)\) bits. Powers, inverses, exact LLL, rational kernels, and saturation have polynomial bit cost. A nonzero \(E\)-line has rational dimension exactly \(m\).

After exact LLL on a child, its squared Gram-Schmidt lengths satisfy \(d_i\ge d_{i-1}/2\). The first basis vector gives the upper bound \(d_0\). Reverse enumeration through that bound uses coordinate intervals of size at most \(2\sqrt{d_0/d_i}+1\le 2^{O(m)}\), hence at most \(2^{O(m^2)}\) nodes, with polynomial-bit rational inequalities. This returns the exact child minimum and ties. The best across all children is the minimum on their union. Experimental node/time caps are operational limits; exhausted cases are reported rather than treated as negative mathematical certificates.

If a global minimum belongs to one child, it is minimal in that child's original restricted metric. No first-shell assumption is made about a projection or averaged metric. The retrospective controls include parents whose minimizing projected components first occur at grades two and four. Success there is a finite observation, not a projected-grade bound for arbitrary inputs.

## The one-period cutoff is a budget

The physical lattices satisfy \(P^nL=2L\), so \(H_{j+n}=2H_j\). Scale invariance of the frozen LLL convention gives \(U_{j+n}=U_j\). This makes the old physical-line menu periodic.

The pulled-back lines need not be periodic. The integer matrix \(C=P^n/2\) is unimodular and represents a cyclotomic unit. Direct substitution gives

\[
       P^{-(j+n)}H_{j+n}U_{j+n}
          = C^{-1}P^{-j}H_jU_j.
\]

Further periods apply powers of a generally nonisometric unit. Testing \(0\le j<n\) does not exhaust that orbit. Enlarging the range after observing failures would define a new retrospective rule requiring another independent test.

The open target remains a uniform minimum-containing guarantee for a bounded-cost input-generated menu. This construction supplies a precisely charged candidate, not that guarantee.
