# Exact endpoint prices for a scalar one-delay graph

Alexander Kolpakov

Let \(Q\ge2\) be dyadic, \(n\ge2\) dyadic, and \(H=h_0+h_1X\) in \((\mathbb Z/Q)[X]/(X^n+1)\). Write \([z]_Q\) for a centered representative. For raw states \(s,v\in\mathbb Z/Q\), set \(x_0=[s]_Q,\ x_l=[v]_Q\) and define the block price
\[
 K_l(s,v)=\min_{x_1,\dots,x_{l-1}\bmod Q}
  \sum_{i=1}^l\big([x_i]_Q^2+[h_0 x_i+h_1x_{i-1}]_Q^2\big).
\]
The initial state is uncharged. A simultaneous rational approximation to the two taps prices a named block at a binary cutoff without enumerating the midpoint residues. On a full signed cycle the remaining multiplicity is one explicit integer gcd. At some true minima an exact separated representation of the **entire** block function still needs exponentially many terms in the modulus's bit length. [One-delay reduction](ONE_DELAY_DYADIC_FIRST_MINIMUM.md) · [Integrated local trajectory solver](SINGLE_DELAY_INTEGRATED_TRAJECTORIES.md)

## A block with a prescribed integer residual

Choose \((d,A,B)\in\mathbb Z^3\) with \(d>0\) odd, \(\gcd(d,A,B)=1\), and \((A,B)=d(h_0,h_1)\bmod Q\). A shortest odd-denominator triple in ordinary coefficient norm is computable by one three-dimensional affine CVP, using \(d=1\bmod2\). Its odd common content, if present in a supplied triple, can be removed since it is invertible modulo \(Q\). For an integral graph lift define the **integer residuals**
\[
 j_i=(dy_i-Ax_i-Bx_{i-1})/Q .
\]
With a fixed residual sequence the division by \(d\) gives an original graph word precisely when \(A x_i+B x_{i-1}=-Qj_i\bmod d\).

Write \(d=d_f d_b\), where \(d_b=\gcd(d,A^h)\), \(h=\lceil\log_2(2d)\rceil\). Compute the power modulo \(d\). The factors are coprime, \(A\) is a unit modulo \(d_f\) and \(B\) is a unit modulo \(d_b\). For fixed integer endpoints propagate the recurrence forward modulo \(d_f\), backward modulo \(d_b\), and check the opposite endpoints. The two residues determine each interior \(x_i\bmod d\) by CRT. The remaining lifts at the interior sites vary independently by multiples of \(d\).

For that affine product lattice minimize
\[
 d^2\sum_{i=1}^l x_i^2+\sum_{i=1}^l(Ax_i+Bx_{i-1}+Qj_i)^2. \tag{1}
\]
Divide the resulting cost by \(d^2\). In lift coordinates \(x_i=r_i+d u_i\) the quadratic part has eigenvalues proportional to \(d^2+A^2+B^2+2AB\cos(k\pi/l)\), \(1\le k<l\). The condition number is \(O(l^2)\), uniformly in all written coefficients. For example the denominator is at least \((d^2+A^2+B^2)(1-\cos(\pi/l))\). Compute the unconstrained real center by rational elimination. Rounding it gives an incumbent with excess above the real minimum at most \((l-1)\lambda_{\max}/4\). Every closest lift therefore lies within \(O(l^{3/2})\) integer spacings of that center in each coordinate. A nearest-neighbor dynamic program over these short intervals prices the whole prescribed-residual block in \(\operatorname{poly}(l,\beta)\) bit time, where \(\beta\) includes the binary endpoints and residuals. When \(l=1\), inspect the given endpoints directly. Retain tied predecessors if individual affine minimizers are wanted. [Earlier per-coset cycle methods](../../HOMOGENEOUS_INTEGER_CYCLE.md) · [Ordinary integer windings and a tighter proximity bound](WINDING_FIBERS_OF_A_SCALAR_DELAY.md)

For an uncharged initial state and cutoff \(C\), only integers \(j_1\) in the interval with center \(-Bx_0/Q\) and half-width \(\sqrt{(d^2+A^2)C}/Q\) can occur. In particular if \((d^2+A^2+B^2)C<Q^2\), there are at most two choices, and all other residuals are zero. This gives the exact raw block price whenever it is at most \(C\), and otherwise certifies that it exceeds \(C\). The affine engine is allowed to return uncentered interior lifts. Centering a returned path can only lower its physical cost, and the residual search includes a centered realization of every potentially optimal raw path. Therefore the minimum over the tested branches is exact at the cutoff. A fixed residual alone prices its integral lifts.

## Full cycle and sparse residuals

Use the signed predecessor \(x_{-1}=-x_{n-1}\). At grade \(C\) the entire residual sequence obeys
\[
 \sum_i j_i^2\le k_C=\left\lfloor[d^2+(|A|+|B|)^2]C/Q^2\right\rfloor .
\]
This follows by the Euclidean operator norm of the row \((d,-A-BX)\). Since \(\sum|j_i|\le\sum j_i^2\), at most \((2n+1)^{k_C}\) signed-unit sequences, allowing padding, cover every residual. For a fixed sequence the endpoint-free propagation has either no solution or exactly
\[
                     D=\gcd(d,A^n+B^n)
\]
residue trajectories. Indeed the forward recurrence closes by a scalar equation with coefficient \(1+(-B/A)^n\bmod d_f\); use the reverse recurrence on \(d_b\). The products of the corresponding kernel sizes give \(D\). Compute the powers modulo their factors, solve the scalar congruences, and charge all \(D\) choices, including branches rejected by their price. The signed-cycle spectrum uses \(\cos((2j+1)\pi/n)\), giving the same polynomial lift-window bound. Try each possible initial lift in its short interval to close the seam.

For the homogeneous residual and zero residues, the least nonzero physical grade is \(d^2+A^2+B^2\). In that branch \(x=du,\ y=(A+BX)u\). Expanding the energy gives \([d^2+(|A|-|B|)^2]q_0(u)+|AB|q_0((1\pm X)u)\). For nonzero \(u\), the two lower bounds are one and two; the latter follows from even coefficient sum modulo two and invertibility of \(1\pm X\) over the native field. A signed axis attains both. All other consistent branches already exclude the zero physical word. Also retain the public graph axis of grade \(Q^2\).

The exact full first minimum \(\mu\) and one attaining word consequently cost
\[
       D(2n+1)^{O(1+k_\mu)}\operatorname{poly}(n,\beta).
\]
Start at grade one, double up to \(Q^2\), and stop at the first successful cutoff. Its residual budget is at most \(2k_\mu+1\), and all smaller tests are charged. Two supplied nonproportional odd-denominator triples give a second valid bound with \(D\) removed and the two residual budgets added. After both residuals are specified, eliminating \(y\) gives a nonzero real binomial times \(x\) over \(\mathbb Q[X]/(X^n+1)\), so at most one actual word survives. Solve it by rational linear algebra and test membership and the original cost. The one-triple algorithm can use any measured pair \((k_\mu,D)\); short coefficient length alone need not optimize \(D\). These bounds give quasipolynomial running time, for example, at \(k_\mu=O(\log n)\), \(\log D=O(\log^2 n)\). The recovered odd cyclic numerator in the one-delay compiler can itself give a large \(D\). [Earlier general rational carry images](RATIONAL_GRAPH_CARRY_ELLIPSOIDS.md) · [Binomial supports and differences](SPARSE_ROTATED_QUOTIENT_TAPES.md)

## A large separated rank at the true cutoff

Let \(p=1\bmod 2n\) be prime, choose even \(t>8p^2\) reducing to a primitive \(2n\)-th root modulo \(p\), and set \(H=(t-X)/p\bmod Q\), \(L=t^2+p^2+1\), \(Q>2L\) dyadic. Write \(C=\mu\) for the true graph minimum. The explicit word \((p,t-X)\) gives \(C\le L\). Through this cap the equation \(py=(t-X)x\) holds integrally by the coefficientwise Cauchy bound. Its input ideal is \(pP^{-1}\) where \(P=(p,X-t)\) has norm \(p\). Every nonzero input therefore has \(|N(x)|\ge p^{n-1}\) and \(q_0(x)\ge p^{2-2/n}\). The minimum singular value of \(t-X\) gives
\[
             C\ge [1+(t-1)^2/p^2]p^{2-2/n} .
\]
[Unary compiler and signed coordinates](UNARY_DEGREE_ONE_DYADIC_GRAPH.md)

Fix \(1\le l<n\). If a named endpoint pair has \(v\ne t^{-l}s\bmod p\) in its centered integer representatives, some edge of every realization has nonzero integer residual \(py_i-tx_i+x_{i-1}\in Q\mathbb Z\). Cauchy–Schwarz on that edge gives \(K_l(s,v)\ge Q^2/L-[s]_Q^2\). To produce many matched pairs, form the \(p\) label trajectories on \(l+1\) consecutive coordinates, with residues \(z,t^{-1}z,\ldots,t^{-l}z\bmod p\). Bin each coordinate in intervals of width \(\lfloor P_0\rfloor\), where \(P_0=p^{1-1/n}/(4\sqrt l)\). Subtract one trajectory in the densest box from all trajectories there. For \(P_0\ge2\), this gives at least
\[
       N_l\ \ge\ p^{1-(l+1)/n}/(C_0\sqrt l)^{l+1}
\]
trajectories of absolute coefficient sizes at most \(P_0\), with pairwise distinct first residues and pairwise distinct last residues. Use these small integers for the entire arc and set \(y_i=(t x_i-x_{i-1})/p\). Its cost is at most \(l[1+(t+1)^2/p^2]P_0^2<C\). Every off-matching pair has cost above \(C\), because \(Q>2L\) and the initials have square at most \(C\).

Thus any exact representation \(K_l(s,v)=\min_{1\le k\le h}(U_k(s)+V_k(v))\) needs \(h\ge N_l\), even on the untruncated block function. If one term attained two matched entries, the sum of its two off-matching entries would equal the sum of those matched entries, contradicting the strict cost gap. Taking \(Q/L\) arbitrarily large increases this gap. This bound prices the number of additive separated terms. The matching relation itself has a short modular formula.

There is also a control confined to states of an actual shortest word. Its input label is nonzero modulo \(p\): the least possible nonzero input in \(pR\) on the exact line is the axis grade \(L\), by the same binomial energy expansion, whereas a nonzero label attains a smaller grade for sufficiently large \(p\) at this fixed \(n\). Indeed Minkowski on \(pP^{-1}\) gives a nonzero input of squared norm \(O(n)p^{2-2/n}\), and the upper multiplier \(1+(t+1)^2/p^2\) makes the resulting cost strictly below \(L\) once \(p^{2/n}\) exceeds a sufficiently large multiple of \(n\). The signed rotations of a winner then give \(2n\) distinct actual scalar states. On this common state set, the unique minimum in each row of \(K_l\) is at its shift by \(l\). The matching is a nonidentity permutation. No common order on rows and columns can make this submatrix Monge, since row minima in a Monge matrix are nondecreasing. Neither the separated-rank argument nor the common-order argument excludes arithmetic evaluation of named entries or an optimizer that uses the special objective without constructing the full transfer.
