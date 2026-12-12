# Certifying overlap by equal-parent collisions

At a balanced cut let \(P_L,P_R\) be the two physical child proposals, with any history multiplicities already summed. For a physical word \(f\), let \(\mathcal A_f\) be its legal monotone allocations \(f=u+v\), with the actual two child caps, at most one shared nonzero coordinate and any written joint graph constraints. The same construction works with a sign change on the right. The balanced random-side readout uses \(\alpha_f=\sum_{\mathcal A_f}\min(P_L(u),P_R(v))\). [Joint-weight marginals](OVERFLOW_PHYSICAL_POLYNOMIAL_SOURCE.md#a-common-fit-gives-two-compatible-marginal-priors)

## A lower bound from three and four copies

Write \(a=P_L(u)\), \(b=P_R(v)\). If both are marginals of a paid joint proposal \(P(u,v)\), write \(x=P(u,v)\). Otherwise set \(x=0\). More generally any priced \(0\le x\le\min(a,b)\) works. Define

\[
       L_f=\sum_{\mathcal A_f}ab,\qquad
       H_f=\sum_{\mathcal A_f}ab(a+b-x).
\]

For each allocation we have \(ab=\sqrt{\min(a,b)}\sqrt{ab\max(a,b)}\) and \(\max(a,b)\le a+b-x\). Cauchy–Schwarz therefore gives \(\alpha_f H_f\ge L_f^2\). For any genuine population \(G\) with positive denominator,

\[
                      \max_{f\in G}\alpha_f
                    \ \ge\ \frac{\sum_{f\in G} L_f^2}{\sum_{f\in G} H_f}.
\]

This avoids a separate maximum-atom bound on either marginal. If the two laws are uniform on supports of the same size, \(x=0\) loses a factor two within each fixed parent's legal allocations. For a child built by projecting a joint unit-weight Schur fit of mass \(U\), one also has \(\alpha_f\ge|\mathcal A_f|/U\) on every covered genuine parent. The moment certificate can be stronger than that direct bound.

A three-copy contraction prices the denominator terms \(a^2b\) and \(ab^2\). For \(a^2b\), require the two exposed left physical digits to agree at every coordinate. Require the exposed left and right to form a legal allocation. To price \(abx\), the last copy supplies the joint edge and is pinned to both exposed child digits. A four-copy contraction prices the numerator. Form two independently drawn ordered allocations and require their assembled physical digits \(u_i+v_i\) to agree at every site. Each allocation has the true physical grade, its two cap checks and the shared-site counter. Relative to a written graph these synchronized copies incur at most a constant power of its state, arc and chart budgets. Polynomial weights in additive readings, including the fixed Schur residual squares, are transferred by finitely many marked or mixed moments per copy. This supplies costs without listing the output words or the prime labels.

For an input test use a positive small-prime mask \(K\) of the actual native condition. It satisfies \(0\le K-\mathbf 1_G\le\varepsilon\). At a named raw carry, average the divisibility indicators of the raw mismatch over written distinct small primes. When the written native condition admits several carry values, sum these averages over them. The true zero carry is unique. The per-term counter is still just one modulus. The error is at most the number of candidate carries times the maximum number of bank primes that divide a nonzero attainable mismatch, divided by the bank size. A product bound on the smallest bank primes certifies this number. A written small number of repeated independent masks reduces the error further at the charged joint residue-counter cost.

Put \(N_0=\sum_f L_f^2\), \(N_K=\sum_f K(f)L_f^2\), and \(D_K=\sum_f K(f)H_f\). The following is a sound lower bound on the overlap of one genuine parent:

\[
                         \frac{(N_K-\varepsilon N_0)_+}{D_K}
                         \qquad (D_K>0).
\]

The bound follows from \(N_K-\varepsilon N_0\le\sum_G L_f^2\) and \(D_K\ge\sum_G H_f\). Every term including \(N_0\) is input-priceable under the same copy budget. This measures uncertainty against the mass of the same-parent collision instead of the full Cartesian population.

## The same collision can directly prepare a physical word

When prefix restriction is available in the synchronized graph, the numerator transfer provides a simpler readout. Sample the assembled \(f\) from masses \(K(f)L_f^2\). Fixing any next physical digit of \(f\) is one local restriction on the exposed sum in both copies. Its conditional mass is the same weighted contraction with that prefix. Sequential conditional rotation therefore normalizes at the collision stage before measuring the word, even when the collision would be very rare under ordinary independent sampling. The trial's native success probability is at least

\[
                           (1-\varepsilon N_0/N_K)_+
                           \qquad(N_K>0).
\]

Original membership and energy verify the result. With \(K=1\), success is \(\sum_{f\in G}L_f^2/N_0\). That ratio is the *native purity of the equal-parent collision*. The small modular counters add no prime equality register. If only global moments are available, the previous overlap certificate still feeds the random-side readout.

The accepted distribution can be unequal across native words. For uniform preparation one may compute \(L_f\) on a fixed physical word by the two-copy contraction, then attenuate verified amplitudes to any certified lower bound on the individual native mass. For example, with marginal masses before dividing by \(U\), joint unit weight on every genuine allocation implies \(L_f\ge|\mathcal A_f|\). A known lower bound \(m_0\) on the split count lets one clip each raw native weight to \(m_0^2\). Physical prefixes are sampled directly, with no need to erase allocation histories.

## When physical balance itself preserves purity

Take two whole-digit allocations of the same word \(f\) at exact grade \(B\). Here the two pieces at every coordinate are \(f_i\) and zero in either order. Cross the left child \(u\) of one allocation with the right child \(v'\) of the other. If the crossed pair passes the same cap \(\lceil B/2\rceil\) and exact parent grade \(B\), then \(u+v'=f\). Indeed both original child grades belong to \(\{\lfloor B/2\rfloor,\lceil B/2\rceil\}\). An overlapping whole digit increases the crossed grade by at least two from a baseline at least \(B-1\), which is impossible. With disjoint supports the left support of \(u\) is contained in that of the other left child, and exact grade forces equality. Thus the legal crossings of the two matching components of the child laws give no wrong parent, even if the compatible event itself is exponentially rare.

Allow one shared coordinate in each original allocation and suppose \(|f_i|\le H\). There are at most two special sites. Off these sites the new output \(g=u+v'\) has digits \(0,f_i,2f_i\), with at most one doubled nonzero digit under the shared-site gate. If \(q(g)=q(f)\), the erased nonspecial square mass is at most \(3H^2+2\cdot 3H^2\) by energy conservation. A doubled digit contributes at most \(H^2\) to \(q(g-f)\) and the two special sites add at most \(2H^2\). Thus \(q(g-f)\le12H^2\). When \(f\) is native and \(\mu>12H^2\), the only native such crossing is \(f\). If \(H\) is small, the correction options are a bounded sparse support search after the crossed word is read. These claims concern the common components for one parent. Unrelated components of the two proposals can still dilute their mass in the measured balanced contraction.

A symmetric chart also limits what redundant coordinates alone can buy in a regression. If the allocations of every fixed \(f\) are counted with their swap partners and the discrepancy depends only on \(f\), then \(\mathbb E[u\mid f]=\mathbb E[v\mid f]=f/2\). Conditional Jensen shows a fit linear in the two physical arrays, with any written discrepancy powers, has no lower loss than the corresponding fit using \(f\) alone after averaging. Allocation multiplicity reweights the latter fit. Nonlinear marks or an asymmetric conditional chart can supply further information.

## Native finite replays

At the actual first rounded overflow, the replay fits one residual per chart using every legal balanced allocation, projects that fitted weight to the two physical children, and measures the overlap and collision certificates. The last-column purity lower bound is measured from the input alone. Native words and exact purities are checked afterwards by a separate two-half audit.

| Fixture | Fit degree | Legal allocation scans | Best direct \(m_f/U\) on the audited shell | 128-prime overlap lower bound | True unmasked collision purity | Certified masked success | True masked success |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(n=8,p=337,B=6\) | 2 | 3,528 | .059802 | .058324 | .841154 | .981461 | .998027 |
| \(n=16,p=641,B=4\) | 1 | 4,012 | .007993 | .012294 | .302057 | .949227 | .981518 |

The direct best value in the table uses the independently audited shell. The finite script sums explicit attained grade records and charges those scans. It verifies the quantities that the synchronized transfer would price and gives no wall-clock or full circuit comparison. No bound currently forces small measured impurity or useful overlap at an arbitrary native overflow. [Exact replay](../code/experiments/balanced_overlap_moments.py)

See also [random-side tower tensors](RANDOM_SIDE_TOWER_TENSORS.md).
