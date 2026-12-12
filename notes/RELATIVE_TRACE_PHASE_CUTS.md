# A native index after matching relative trace coordinates

Two integral relations between the quarter-field coordinates can retain the original prime check with both remaining coordinates unknown. At degree 64 these relations find every shortest word on one input where both conductor halves of every minimum are nonmonomials. At degree eight they also find a shortest word for which both remaining Gaussian coordinates are nonmonomials.

## Two independent phases

Let \(n=4d\), \(Y=X^2\), \(Z=X^4\), \(F=\mathbb Q(Y)\), and \(E=\mathbb Q(Z)\). Write a physical word as
\[
 f=a+Xb,\qquad a=a_0+Ya_1,\quad b=b_0+Yb_1,\qquad a_i,b_i\in O_E .
\]
The normalized relative traces of \(a\) and \(Y^{-1}a\) are \(a_0,a_1\), and likewise for \(b\). The physical squared length is the sum of the four coefficient energies. For the given split prime \(p\) and root \(\omega\) of order \(2n\), put \(\eta=\omega^4\). Try the \((2d)^2\) choices of signed monomials \(u,v\in\langle Z\rangle\) and impose
\[
                     a_0=u b_0,\qquad a_1=v b_1.
\]
The two equalities reduce the original module to two free coordinates over \(O_E\). The original prime then imposes
\[
  (u(\eta)+\omega)b_0(\eta)
    +\omega^2(v(\eta)+\omega)b_1(\eta)=0\pmod p .
\]
Both coefficients are nonzero for every trial, since \(-\omega\notin\langle\eta\rangle\). Evaluation of an arbitrary integer constant in either free coordinate is surjective onto \(\mathbb F_p\). The new kernel has exact index \(p\) before any lattice line is selected. Its physical metric is \(2(q(b_0)+q(b_1))\). Its squared normalized determinant, meaning covolume to the power \(2/(2d)\), is \(2p^{1/d}\). This is a conditional descent. One of the tried phase pairs must fit a global minimum to give it via minimization on these kernels.

The factor two in an unnormalized relative trace gives no independent native dyadic check. For any integral linear map \(\Phi\) on the original two arms, including simultaneous trace forms with denominators cleared, the index-\(p\) native lattice \(M\) contains \(pO_F^2\). Hence its image contains \(p\Phi(O_F^2)\). The attained image modulo every power of two agrees with that of the full domain. In particular the unnormalized traces of \(b,Y^{-1}b\) give precisely \((2b_0,2b_1)\). Here the extra information comes from the searched physical phase equalities.

## Pricing all charts

More generally put \(Z=X^b\) and \(d=n/b\). Partition the \(b\) residue classes of exponents modulo \(b\) into \(t\) nonempty groups. For a coordinate in group \(G\), write its lower-field word as \(u_i z_G\), with unknown \(z_G\in O_E\). Normalize one phase in each group to one. A fixed partition has \((2d)^{b-t}\) choices to try. If the partition is also unknown, at most \(t^b\) assignments cover them all. Chart formation and evaluation use polynomially many bit operations per attempt. Its exact objective and original row are
\[
 \sum_G |G|\,q(z_G),\qquad
 \sum_G C_G z_G(\eta)=0,\qquad
 C_G=\sum_{i\in G}\omega^i u_i(\eta)\pmod p,\quad\eta=\omega^b .
\]
When at least one \(C_G\ne0\), the kernel has index \(p\) and squared normalized determinant
\[
           p^{2/(dt)}\left(\prod_G |G|\right)^{1/t}.
\]
If every group is a singleton or a pair, every coefficient is nonzero. For a pair the two terms belong to distinct cosets of \(\langle\eta\rangle\), which contains \(-1\). Larger groups admit a direct coefficient test. If all coefficients vanish, a monomial on a smallest group attains the minimum of that entire chart. Vanishing coefficients on a proper subset of the groups leave the index equal to the prime.

A finite price at any height follows from Hermite normal form on the actual congruence and exact Gram–Schmidt enumeration in its weighted metric. For a size-reduced LLL basis \(w_i\) with parameter \(3/4\), let \(R=\|w_1\|\), or the smaller input search radius when testing a cap. Write \(l_i=\|w_i^*\|\) for its Gram–Schmidt lengths. Fixing the later integer coordinates leaves an interval of length at most \(2R/l_i\) for the next coordinate. Thus the number of nodes is bounded by
\[
 (1+dt)\prod_{i=1}^{dt}\big(1+\lfloor 2R/l_i\rfloor\big).
\]
The bound is computable from the input, including the floor by integer arithmetic on squared ratios. It applies without support, unit or height assumptions on the free coordinates. An implementation may spend a fixed node budget per chart and skip charts whose displayed bound exceeds it. A single preserving chart within budget suffices for recovery; proving the minimum over the whole menu by this method requires pricing every unexcluded chart.

With nearest-integer size reduction, LLL gives \(l_i^2\ge2^{1-i}l_1^2\). The same enumeration therefore always costs \(2^{O((dt)^2)}\operatorname{poly}(S)\) bit operations per chart for written input size \(S\). Intermediate integers have polynomial bit length by rational Gram–Schmidt and the integer minor bounds. Thus a polylogarithmic residual dimension and a quasipolynomial number of charts suffice; for larger dimension the input-specific product can be smaller. These statements allow arbitrary dense remaining coefficients. They do not bound the number of candidate phases for arbitrary large partitions, or establish that a preserving chart exists.

## Two replays

At \(n=64,p=120193,\omega=83888\), test cap four. Nonzero \(b_0,b_1\) must each be monomials under the new metric. On either axis the nonzero coordinate would vanish at \(\eta\); its squared length is at least \(p^{2/d}>2\) by the absolute norm and arithmetic–geometric mean. Normalize \(b_1=1\) by a common rotation. Each of 1,024 charts now specifies the evaluation of \(b_0\), tested by one lookup among 32 signed monomials. Four words result. One is
\[
                 X^3+X^{29}+X^{56}+X^{58},
\]
from \(u=Z^7,v=Z^{14},b_0=Z^7\). The common-phase restriction \(u=v\) misses. Restoring the 32 common rotations yields exactly the 128 global minima, as checked against an independent enumeration of the original shell. Each minimum has one nonzero coefficient in each quarter lane. Both original halves have even coefficient sum and lie in the proper ideal \((1-Y)\) of \(O_F\). Every integral \(F\)-linear form with coefficients in \(O_F\) on those two halves lies in that ideal, so it cannot be a signed monomial.

At \(n=8,p=9521,\omega=6709\), the input cap is the minimum energy 14 among the exact Gram LLL rows with parameter \(0.75\) on the systematic native basis. The remaining coordinates are Gaussian integers. Try all 16 phase pairs. The squared-cost-seven Gaussian disk has 21 elements; 336 lookups give 24 matched pairs including zero and before the sum-of-costs check. Eight distinct words survive, all of energy 14. One has
\[
   f=(-2,-2,-1,1,1,1,1,-1),\quad (u,v)=(1,-1),\quad
   (b_0,b_1)=(-2+i,1-i).
\]
All original coefficients are nonzero, both halves have energy seven, and the two free coordinates have energies five and two. Again a common phase gives no hit. An independent enumeration using 1,065 words per four-dimensional physical half finds 16 global minima. The chart search ties its LLL incumbent. Both inputs were selected in exploratory split-prime scans. Neither search takes a minimizing word, its phase exponents or its coordinate supports as input. [Exact selector and independent shell audits](../code/experiments/native_relative_trace_phases.py)
