# A weighted cut on a dense dyadic minimum shell

In every dyadic degree \(m\ge4\), two explicit embedding weights separate a named center on the first-shell sphere after all distinct-phase divisions fail. The translated unweighted anchor test passes this center for every mixture of the same anchors. The affine coset has \(2^{m-1}\) minima. The unscaled cut deletes one integral center, and a polynomial-height scaling deletes a whole cube of ambient integer points. The affine congruence already rejects these points. On the sign cube that satisfies every individual coordinate congruence, the cut deletes exactly one wrong sign assignment at both scales. This example concerns the dyadic ideal defined below. Acquiring a useful cut for an arbitrary original odd-prime ideal remains open. [Translated phase search](PROJECTIVE_CM_PHASE_CUTS.md) · [Exact replay](../code/experiments/weighted_dyadic_phase_cut.py)

## Input and exact first shell

Write \(F=\mathbb Q(\zeta_{2m})\), \(O=\mathbb Z[\zeta_{2m}]\), \(E=F^+\), \(\zeta=\zeta_{2m}\), and \(\pi=1-\zeta\). Let \(q\) be squared coefficient norm, equal to the mean of \(|\sigma b|^2\) over the \(m\) embeddings. Use an integer \(L\ge1\) and any written signs \(s_i\). Set \(x_i=L s_i\), \(I=2L\pi O\), and take the affine coset \(x+2L+I\) with cap \(e=q(x)=mL^2\). Reduction modulo \(\pi\) is the sum of the integral coefficients modulo two. Thus every coordinate of \(b\) has the form \(x_i+2L d_i\), and the coset requires \(\sum_i d_i\) odd. Each coordinate costs at least \(L^2\). The affordable \(b\) are exactly the sign vectors with magnitudes \(L\) obtained from \(x\) by an odd number of flips. This proves both the minimum and its multiplicity before the phase search.

## Two circles of input anchors

Let \(U=(3+2\sqrt2)^k\), using \(\sqrt2=\zeta^{m/4}+\zeta^{-m/4}\). Take the first \(k\ge1\) with \(C=(U^2+U^{-2})/2>m^3\). The two real conjugates of \(U\) are reciprocal and occur equally often, so \(C=q(U)=q(U^{-1})\) is an integer. The sequence \(C_k\) starts with \(1,17\) and obeys \(C_{k+2}=34C_{k+1}-C_k\). Hence \(k=O(\log m)\) and \(C\le34m^3\). Take all \(4m\) distinct anchors

\[
                 c=x+2L\zeta^j U^\epsilon,\qquad
                 0\le j<2m,\quad \epsilon\in\{-1,1\}.
\]

Each \(\zeta^j U^\epsilon\) is a unit and reduces to one modulo \(\pi\). Every anchor is in the named coset. Its distance \(2L\sqrt C\) from \(x\) exceeds \(2\sqrt e\), so no anchor is affordable. Each of the two circles is defined over \(E\) by \((c-x)\overline{(c-x)}=(2L U^\epsilon)^2\). Any affine \(E\)-line meets each circle in at most two points, since restriction along a nonzero direction gives a quadratic with nonzero leading term. Every line therefore has at most four anchors.

Use the unmatched-ideal budget \(W=1\). As \(I=\bar I\), covered nonzero differences \(b-c\) have phase \(h=(b-c)/\overline{(b-c)}\) with unit ideal. All conjugates of this algebraic unit have modulus one, so it is a root of unity. Trying the \(2m\) powers of \(\zeta\) covers this whole menu. For any such phase,

\[
          (b-x)-h\overline{(b-x)}
              =2L U^\epsilon(\zeta^j-h\zeta^{-j}).
\]

The left side has norm at most \(4\sqrt e\). If \(h\ne\zeta^{2j}\), every conjugate of the root difference on the right has modulus at least \(2\sin(\pi/(2m))\ge 2/m\). The right side then has norm at least \(4L\sqrt C/m>4\sqrt e\). Consequently every covering phase equals \((b-x)/\overline{(b-x)}\), using \(b\ne x\). This proves that every distinct-phase division fails, including divisions using anchors on different circles. One can exhaust \(O(m^4)\) anchor and phase pairs with polynomial-bit field arithmetic. The preceding norm inequality certifies their collective failure directly.

## One common quadratic cap

For the layer \(\epsilon\) use \(w_\epsilon=U^{-2\epsilon}\). Its geometric mean is one. Write \(q_w(v)=m^{-1}\sum_\sigma(\sigma w)|\sigma v|^2\). The norm threshold for both layers is

\[
                     d=(NI)^{2/m}=4L^2\,2^{2/m}.
\]

Whenever \(q_{w_\epsilon}(b-c)\le d\), arithmetic–geometric mean gives \(|N(b-c)|\le NI\). For a nonzero difference in \(I\), equality holds, so the phase menu covers it. For a surviving \(b\), all covered anchors are on one affine \(E\)-line through \(b\). At least \(4m-4\) anchors are uncovered. This gives the lower bound in the following comparison. Summing over \(j\) cancels the root terms, and averaging the two weights gives exactly \(C\).

\[
 (1-1/m)d
 \ \le\ \frac1{4m}\sum_c q_{w_\epsilon}(b-c)
 \ =\ 4L^2+Cq(b-x)
 \ \le\ 4L^2+2C(e-\langle x,b\rangle).
\]

The last step spends the common cap \(q(b)\le e\) once. Set \(\Delta=2^{2/m}(1-1/m)-1\). This yields the physical halfspace

\[
                  \sum_i s_i b_i \ \le\ mL-\frac{2L}{C}\Delta.
\]

In particular \(x\) violates it. In contrast, at \(x\) every unweighted squared-distance bound equals \(4L^2 C>d\), so each unweighted anchor contributes a vacuous constraint there. The same holds for all scalar mixtures of unweighted constraints. The weights, anchors, and center are known before any divisions or comparisons with an actual minimum.

## What the cut removes

For \(m\ge4\), \(\log4>34/25\) and \(2^{2/m}\ge1+\log(4)/m\) give \(\Delta>1/(50m)\). The logarithm bound follows, for instance, from the first two positive terms in the series for \(2\operatorname{atanh}(1/3)=\log2\). Also \(0<\Delta<1\). At \(L=1\) the deficit is strictly between zero and one. Integrality yields \(\sum_i s_i b_i\le m-1\). Cauchy–Schwarz on the original ball shows its sole removed integer point is \(x\). In fact the known parity of sign flips rejects \(x\) directly.

At \(L=50m^2C\) the deficit exceeds \(2m\). The cut then removes every

\[
                   b_i=(L-\delta_i)s_i,\qquad \delta_i\in\{0,1\}.
\]

All \(2^m\) of these are integral and affordable. Every noncentral point in this cube is excluded by an individual coordinate congruence modulo \(2L\). After enforcing those individual congruences, the first change of any sign costs \(2L\) in the linear objective, whereas \(2L\Delta/C<2L\). The only removed sign vector is therefore \(x\). This distinction matters for using the cut repeatedly on a search that already enforces the coordinate congruences.

In fact a single valid linear halfspace cannot remove two wrong sign corners after the coordinate congruences have been imposed. Any two distinct wrong corners differ on an even number of sites, at least two. Exchange their entries on one differing site. Both resulting corners have the correct flip parity and are true minima, and their midpoint equals the midpoint of the two wrong corners. A halfspace containing both true minima cannot strictly exclude both wrong corners. Describing the parity set on this cube by globally valid halfspaces therefore needs at least \(2^{m-1}\) such cuts, even if the cuts are chosen adaptively. This bound concerns the linear-cut representation. The original parity congruence is available directly.

The replay uses only integer arithmetic, including the powered comparisons for \(2^{2/m}\). It constructs the two scales in degrees \(4,8,16,64,128\). In degrees four and eight it also exhausts the unscaled sign shell, every root phase at every anchor, and all anchor lines. The larger degrees use the proved shell and line counts.
