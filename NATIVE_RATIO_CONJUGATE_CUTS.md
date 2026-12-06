# Cut a coarse dyadic ratio family with the original split prime

Let \(n=2m\ge8\) be dyadic, \(R=\mathbb Z[\zeta_{2n}]\), and \(P=(p,\zeta_{2n}-\omega)\) an odd native split prime. On \(K=\mathbb Q(\zeta_{2n})\), write \(\sigma(\zeta)=\zeta^5\) and \(\tau=\sigma^b\) with \(\tau(\zeta)=\zeta^{-3}\). For an original word through squared coefficient cap \(B\), use the ratio
\[
h=\frac{a}{b_f},\qquad a=f^2,\quad b_f=\sigma(f)\tau(f).
\]
This note supplies a way to exclude an entire congruence family of ratios. It also gives a lower bound on the exact rank of the conjugates of every genuine ratio at the native hard-prime scale.

## The original prime forces conjugate rank

Choose the orbit of split places over the Gaussian prime below \(P\). Write its indices as \(j\bmod m\), with the place \(j\) defined by \(\zeta\mapsto\omega^{5^j}\). Set \(d_j=v_{P_j}(f)\). Then
\[
                    w_j=v_{P_j}(h)=2d_j-d_{j+1}-d_{j+b}.
\]
The total mass of the valuations over all split places is at most \(\lfloor(m\log B)/\log p\rfloor\), because \(p^{\sum d_j}\) divides the nonzero integer field norm and \(|N(f)|\le B^m\). If this bound is less than \(m\), the nonzero valuation array on the orbit of \(P\) cannot be constant. The only kernel of \(2-Z-Z^b\) on the cyclic arrays is the constants, since a root of unity \(\xi\) with \(2=\xi+\xi^b\) must be 1. Thus \(w\) is nonzero with sum zero and has a negative minimum \(w_*\).

Scale \(h\) by \(p^{-w_*}\) at these places and reduce modulo \(p\). Its nonzero residues occur exactly at the positions of minimum \(w_j\). If there are \(s\) such positions, the circulant matrix of the conjugates has rank at least \(m/s\) modulo \(p\). Every coordinate is covered by some row and any row basis must cover all coordinates, using at most \(s\) per row. The matrix before reduction is the matrix of the \(m\) embeddings of the conjugates in a p-adic completion of the Gaussian base. Reduction cannot increase its rank. Consequently
\[
            \dim_{\mathbb Q(i)}\operatorname{span}\{\sigma^i(h):0\le i<m\}
               \ \ge\ m/s.
\]
Here \(s\le 2\sum_j d_j\), since a negative position needs a positive valuation in one of its two denominator terms. In particular the exact rank grows at least as \(m/O(\log B)\) in the hard input interval.

There is a sharper one-valuation case. If the only positive valuation of \(f\) over \(p\) is \(d_0=1\), the reduced row is supported at \(-1,-b\). The difference of those indices has 2-order one, because \(b\equiv3\bmod4\). A binomial with those two exponents has at most two zero evaluations on the \(m\)-th roots of unity in \(\mathbb F_p\). The circulant rank, and hence the exact Gaussian conjugate rank, is at least \(m-2\). This is an obstruction to acquiring a small exact conjugate space, even on inputs with just one native valuation.

## Excluding a broad measured congruence family

Suppose a written chart enforces a linear congruence
\[
          \sum_{i\in I} c_i \sigma^i(h)=0\bmod 2^A R_2
\]
with \(r=|I|\) nonzero Gaussian integer coefficients \(c_i\). A dyadic congruence module can certify this en bloc by checking its generators and any affine offset. One can try all bounded-size supports and small coefficient rows, or solve for short rows in the corresponding ordinary congruence lattice. These tests require no enumeration of the ratios in the chart.

Clear denominators using \(D=\prod_{i\in I}\sigma^i(b_f)\). On a written valuation panel over \(p\), let \(L_j\) be the minimum of the valuations of the separate terms of
\[
          W=\sum_{i\in I} c_i \sigma^i(a)\!\!\prod_{u\in I\setminus\{i\}}\sigma^u(b_f).
\]
These are explicit from the panel and the coefficients. Set \(M=\sum_j L_j\) over the \(n\) original split places. If the minimum is attained by exactly one term at some place, \(W\ne0\). The term domination is exact in the corresponding discrete valuation field.

On the other hand \(W\) is divisible by \(2^A\) and by the original p-part of norm \(p^M\). At each complex embedding, its absolute value is bounded by \((\sum_{i\in I}|c_i|)\prod_{i\in I}\max(|\sigma^i(a)|,|\sigma^i(b_f)|)\). Each maximum has geometric mean at most \(2B\), by the coefficient Parseval identity, Cauchy–Schwarz and arithmetic mean. Therefore
\[
                         2^A p^{M/n}>(\textstyle\sum_i |c_i|)(2B)^r
\]
forces \(W=0\). Together with a unique minimum term this eliminates the entire chart on that panel. One can use any rational upper bound on the sum of absolute coefficient values to test the threshold by integer arithmetic.

For an input panel with a small minimum-pole support, finding contradictions of this kind is simple. A family of shifts with disjoint translates of that support guarantees a unique minimum for any p-unit coefficient row on those shifts. Greedy selection gives at least \(m/s^2\) shifts by marking possible differences between support indices. The panel list has quasipolynomial size at the hard scale because its total mass is \(O(\log B)\). Charts with different valid support or coefficient rows may be tested separately. There is no implication that an arbitrary inexpensive chart already supplies such a congruence.

## Exact replay

Run the following with python-flint.

    python3 experiments/native_ratio_conjugate_cuts.py

At \(n=16,p=65537,\omega=2\), ordinary LLL gives cap five, and the independent original half-ball audit verifies the minimum. The norm bound forces the single valuation panel \(d_0=1\) with all other valuations zero. For the genuine word \(2-\zeta\) a lift of \(\omega\) to \(p^2\) verifies that the scaled ratio has support \(\{5,7\}\) on the positive orbit, and its reduction has rank six, attaining the lower bound.

The replay tests the complete ratio chart \((1-\sigma)(1+\sigma^4)h=0\bmod 2^{16}\), with no supplied candidate ratio in the exclusion rule. The four translates of its minimum-pole support are disjoint. Thus there is a unique least-valuation term at every place on the positive orbit. The strict archimedean threshold is \(2^{16}>4\cdot10^4\). This excludes all native words in that chart through the cap. The chart itself is nonempty and even admits the ratio \(1+2^{14}\zeta\) at its written precision, realized by an explicit local unit. That residue has relative norm one, no nontrivial fixed shift, and no torsion coincidence. The chart is a constructed control. A uniform input mechanism supplying such congruences is open.
