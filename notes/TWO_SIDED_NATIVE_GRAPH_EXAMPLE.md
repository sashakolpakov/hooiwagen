# Two nonprincipal families beyond both determinant-ratio trace tests

Let \(R_0=\mathbb Z[\xi]\), \(\xi=\zeta_{64}\), with the ordinary coefficient metric. For each row of the table take \(P=(p,\xi-r)\). Its squared determinant scale is \(D=p^{1/16}\). Both examples have primal squared minimum four and dual squared minimum one. Their normalized minima are \(4/D\) and \(D\), both greater than \(1.7342\). Small dense metric perturbations preserve both exclusions. At the smaller prime, two such perturbations have disjoint shortest shells. [Standard-library replay](../code/experiments/two_sided_native_graph.py) · [Direct and dual trace conditions](DUAL_ORBIT_TRACE_SVP.md)

| \(p\) | \(r\) | \(D\) | Canonical primal shortest vectors | Least dual squared length outside \(\mathbb Z^{32}\) |
| ---: | ---: | ---: | ---: | ---: |
| 25153 | 11292 | 1.8838089761… | 64 | 976716143/632673409 |
| 7489 | 14 | 1.7464312320… | 128 | 89942890/56085121 |

## Shell and ideal-class certificates

Trial division verifies the two primes, and in both cases \(r^{32}=-1\bmod p\). The 64 evaluations of signed monomials form \(H=\langle r\rangle\), so no word of squared length one or two is native. A three-term signed zero sum would give \(a,1+a\in H\) by dividing through by one summand. Both 64-element subgroup tests give \(H\cap(1+H)=\varnothing\). For squared length four it suffices to examine four distinct signed sites, since a single coefficient of absolute value two fails the check. Direct enumeration gives the table. The dual is \(\mathbb Z^{32}+\mathbb Z(1,r,\ldots,r^{31})/p\). Center the 32 numerators in each nonzero coset, identifying labels differing by multiplication by \(H\). Exhausting the resulting 393 and 117 orbits gives the last column, attained by labels 33 and 27 respectively. The entire dual first shell consists of the 64 signed coordinate units. [General three-term test](SINGLE_CHECK_TERNARY_SHELL.md)

Let \(Q=(193,\xi-94)\), of exact order 17. The earlier certificate verifies principality of \(Q^{17}\) and nonprincipality of \(Q/\bar Q\), using its coefficient minimum and the signatures of real units. For \(p=25153\), the word \(f=1+X-X^4-X^{29}\) vanishes at the indicated roots modulo \(193,p\), and has absolute field norm \(155344928=2^5\cdot193\cdot25153\). Thus \((f)=(1-\xi)^5 QP\). For \(p=7489\) take \(u=1+X^3+X^4+X^9-X^{19}\), of absolute norm \(1445377=193\cdot7489\), with \(u(14)=0\bmod7489\) and \(u(104)=0\bmod193\). Here \(104=94^{13}\bmod193\), so \(Q'=(193,\xi-104)\) is a Galois conjugate of \(Q\) and \((u)=Q'P\). These principal ideal factorizations follow from the displayed evaluations, the norms, and total ramification at two. The replay checks both integer norms by exact dyadic norm recursion. Both new primes therefore have ideal class of order 17. [Degree-32 class certificate](manuscript/src/dyadic-decoding/degree32.tex) · [Arithmetic replay for the 193 place](../code/experiments/self_dual_negacyclic.py)

## Growing degrees and switching the winning orbit

For any dyadic \(n=32e\), extend \(I=PR\) to \(R=\mathbb Z[\zeta_{2n}]\) with \(\xi=\zeta_{2n}^e\). The power basis gives an orthogonal sum of \(e\) copies of the coefficient ideal, also on the dual. Its index is \(p^e\), and the scale remains \(D\). The norm of \(I^j\) to the base is \(P^{ej}\), so principality would force \(17\mid ej\); the extension still has class of exact order 17. Every canonical primal word through four is supported on one base block, and the next possible squared length is at least five. On the dual, every canonical minimizer is a signed coordinate unit and the second squared length is larger than \(1.54\) in both families.

For any rational invariant metric \(H\) with \((1-\delta)I\preceq H\preceq(1+\delta)I\), the canonical dual covectors acquire metric \(H^{-1}\). The new squared determinant scale lies in \([(1-\delta)D,(1+\delta)D]\). Consequently both normalized minima are at least
\[
       \frac{1-\delta}{1+\delta}\min(D,4/D).
\]
This exceeds \(1.846\) for \(p=25153,\delta=0.01\) and \(1.742\) for \(p=7489,\delta=0.001\). Each actual first shell is contained in its canonical first shell by the strict gaps above. Rational scaling permits integral Grams while preserving both ratios.

For a dense metric, set \(Jx=\zeta_{2n}x\) and \(b_j=-1\) if the odd part of \(j\) is \(1\bmod4\), otherwise \(b_j=1\). Put
\[
 H_\pm=I\ \pm\ \frac1{Kn}\sum_{j=1}^{n/2-1} b_j(J^j+J^{-j}),
\]
with \(K=100\) for the first prime and \(K=1000\) for the second. Every allowable lag occurs and the operator perturbation is smaller than \(1/K\). On a word supported on one base block only lags divisible by \(e\) contribute, and \(b_{ej}=b_j\). Hence all required correction numerators are exactly the degree-32 ones. At \(p=25153\) there is one orbit, that of \(f\), with numerator \(-4\); the \(H_+\) minimum is \(4-4/(100n)\), with \(2n\) minimizers.

At \(p=7489\) the two canonical orbits have representatives and correction numerators
\[
  1+\xi-\xi^{17}+\xi^{21}:\ -2,\qquad
  1-\xi-\xi^7-\xi^{24}:\ 0 .
\]
Thus \(H_+\) selects exactly the first orbit, with squared minimum \(4-2/(1000n)\), and \(H_-\) selects exactly the second, with squared minimum four. Each has \(2n\) shortest vectors and the sets are disjoint. The exact base counts in the replay are 64 per numerator. On both duals the entire unit orbit remains tied at squared length \(\operatorname{Tr}(H_\pm^{-1})/n\). The comparison is with the two determinant-ratio trace tests. When the exact model or coefficient chart is supplied, model recognition or direct coefficient enumeration can also solve these families.
