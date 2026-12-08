# Learning quadratic lower bounds on overlapping pairs

Alexander Kolpakov

Scale the physical rational Gram to an integral \(Q>0\). An actual incumbent of energy \(B\) gives coordinate bounds \(R_i=\lfloor\sqrt{B(Q^{-1})_{ii}}\rfloor\). Drop zero-width axes. A full marked-input chart with polynomial numerical widths can be acquired; alternative integral charts use their measured widths. [Coordinate preparation](JOINT_COORDINATE_GRAPH_CUT.md)

For \(k\ge0\), search every nonzero word of support size at most \(k\) in this box. Let \(c\) be the better of its best attainable value and \(B\), retaining the word. This costs \((1+2D\max R_i)^{O(k+1)}\) operations. If at most \(k\) axes remain this already gives the optimum. Otherwise the following test tries to certify the rest of the box.

## The convex search

Use a bank of singleton and pair windows, for instance all pairs. Let \(E_T\) extract window \(T\). Seek symmetric matrices \(Y_T\succeq0\) with \(\sum_T E_T^\mathsf{T}Y_TE_T\preceq Q\). For each exact support \(J\subseteq T\) assign a lower bound \(l_T(J)\). Fix \(l_T(\varnothing)=0\), and impose
\[
 0\le l_T(J)\le z^\mathsf{T}Y_Tz\qquad
 (\operatorname{supp}z=J,\ |z_i|\le R_i).
\]
There are polynomially many such linear inequalities in the prepared chart. On every pair impose \(l(11)\le l(10)+l(01)\). The true local minima satisfy this since one of \((1,\pm1)\) costs at most \(Y_{11}+Y_{22}\), and the singleton minima are its diagonal entries. For each \(S\) with \(|S|\ge k+1\), require
\[
               F(S)=\sum_T l_T(S\cap T)\ge c-\tfrac12 .               \tag{1}
\]
For a feasible solution, the physical integer energy of any such word is at least \(c\). Together with the original attaining word this certifies exact shortest-vector search.

To separate (1), pin every possible \(k+1\)-site subset in turn and minimize \(F\) over supersets. Each binary pair table is a constant plus unaries and a nonnegative multiple of the absolute difference. A minimum cut solves each minimization and returns an actual violating support if any exists. This charges all failed seeds. The tables and the shared quadratic budget are acquired from the physical Gram in the same feasibility problem.

## Bit cost and acceptance

If a budget achieves the stronger threshold \(c\) for all omitted supports, the following search finds a checked solution at the stated half-grade threshold. This avoids deciding exact SDP feasibility on a thin face. Let \(M>0\) be the number of windows. Choose a rational \(0<s\le\min(1,\lambda_{\min}(Q))\) of polynomial bit length using the determinant and trace. Put \(e=s/(4M)\). The choice \(Y_T=eI,\ l_T(J)=e/4\) for nonempty \(J\) is strictly feasible for every local and shared constraint. Pair submodularity has slack \(e/4\). Mix it with weight \(1/[8(c+1)]\) into the stronger certificate. Support scores stay above \(c-1/8\); all other constraints gain slack of known polynomial logarithmic reciprocal.

Perturbing every free entry by at most \(\delta\) changes each window spectrum by at most \(2\delta\), the shared matrix by at most \(2M\delta\) in operator norm, each local inequality by at most \((1+4\max R_i^2)\delta\), and each support score by at most \(M\delta\). These give an explicit inscribed-radius lower bound at the half-grade threshold. Bound all entries by \(10(1+\operatorname{tr}Q)\), since the shared budget bounds the positive matrices and unit labels bound every table entry. Rational PSD tests provide separating cuts using a negative rational direction from symmetric elimination. The remaining local tests and min-cut separation are rational. Bounded-precision ellipsoid feasibility therefore finds a rational point passing all tests or establishes that a ball of the specified radius does not fit. Only a checked point certifies the answer. On the prepared chart and for \(k=O(\log D)\) the whole search costs \(2^{O(\log^2D)}\operatorname{poly}(\beta)\), including all rejected trials. [Ellipsoid method with separation and an inner radius](https://www.cs.princeton.edu/courses/archive/fall07/cos521/handouts/ellipsoid-goemans.pdf)

## A strict gain over diagonal budgets

For dyadic \(n\ge64\) take the signed shift \(J\), \(\Delta=2I-J-J^{-1}\), \(h=I+J^4+J^{12}+J^{28}\) and \(Q=n\Delta+6I+h^\mathsf{T}h\). Each axis costs \(c=2n+10\). Allocate \(n(x_i-\sigma x_j)^2+3(x_i^2+x_j^2)\) to each signed cycle edge. These sum to \(n\Delta+6I\preceq Q\). Their exact local support floors sum to \(n|\partial S|+6|S|\). Every proper support of size at least two has floor at least \(2n+12\); full support has \(6n\). Thus the search with \(k=1\) certifies the value, and these strict bounds show that the signed axes alone win. The widths on the native chart are polynomial since \(Q\succeq6I\).

Even a diagonal PSD budget chosen specifically for an adjacent interior pair cannot certify it. Place a real vector with entries \((1/2,1,1,1/2)\) across these sites, zero elsewhere. Its difference energy is one, its squared norm \(5/2\), and the four shifts used by \(h\) are disjoint. Its cost is \(n+25\). Any diagonal lower form dominated by \(Q\) assigns the two middle sites total weight at most this cost, below \(c-1/2\). The six lag differences of \(h\) are \(4,8,12,16,24,28\), all distinct and less than \(n/2\). The native absolute off-diagonal row sum is \(2n+12>2n+10\), so direct signed diagonal dominance of the actual Gram does not apply.

## Full-support limitation in every integral chart

Let \(\mu,\mu^\#\) be the physical primal and dual squared minima. Allow windows of size at most \(h\), adaptively chosen with arbitrary overlaps. Even exact local minima over the physically projected real ellipsoid through \(B\) satisfy the following bound at full support.

On a window of size \(a\) put \(K=(Q^{-1})_{TT}\), \(H=K^{-1}\), \(\tau_T=\operatorname{tr}(Y_TK)\). The budget gives \(\sum\tau_T\le D\). Embed coordinates by \(z\mapsto H^{1/2}z\). The lattice \(2H^{1/2}\mathbb Z^a\) has dual minimum length at least \(\sqrt{\mu^\#}/2\) by extending the corresponding integer covector by zero to the source. Give its all-odd coset Gaussian weights \(\exp(-\pi z^\mathsf{T}Hz/s^2)\) with \(s^2=16a/\mu^\#\). Dual packing in annuli of width \(\sqrt{\mu^\#}/2\) bounds the nonzero dual theta tail by
\[
 \varepsilon\le\sum_{j\ge1}(2j+3)^a e^{-4\pi a j^2}<0.001 .
\]
Poisson summation bounds the ratio of any two translated masses at width \(s\) by \(C=(1+\varepsilon)/(1-\varepsilon)<2\). Completing the square bounds every physical unit-direction moment generating function by \(C\exp(s^2t^2/(4\pi))\). Integrating the resulting two-sided tail gives
\[
 \mathbb E[zz^\mathsf{T}]\preceq(2C/\pi)s^2 K,\qquad
 \mathbb E[z^\mathsf{T}Hz]\le(2C/\pi)s^2a.
\]
If \(B\mu^\#\ge(64C/\pi)h^2\), at least half the mass lies in the projected Schur ellipsoid \(z^\mathsf{T}Hz\le B\) by Markov. This implies all coordinate cutoffs. The conditional expectation of the nonnegative local cost is at most \((64C/\pi)a\tau_T/\mu^\#\). Thus its clipped exact full-support floor satisfies the same bound. Summing gives a full-support score at most \((64C/\pi)hD/\mu^\#\), independently of the window count.

Canonical integral unary selfdual inputs with \(\mu=\mu^\#\ge\alpha D\) therefore defeat this support certificate at the true minimum for \(h=o(D)\), even after rebasing. The all-odd local witnesses may disagree on overlaps. Optimizing a common integral lift of all readings requires a separate analysis. [Canonical examples](../../IDEAL_CLASS_MINIMUM.md) · [Related Gaussian trace bound](AFFINE_GUARD_FLOORS.md) · [Block floors and actual signal counts](NEARBY_BLOCK_FLOORS_AND_CUT_SIGNALS.md)
