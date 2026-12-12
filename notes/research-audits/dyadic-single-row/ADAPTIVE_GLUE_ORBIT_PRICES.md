# Matching the two projected residue distributions

Alexander Kolpakov

An orthogonal half-field cut admits an exact matching algorithm that generates its residue tests from the physical arm minimizers. At each stage it either returns a certified source minimum or finds an additional test in deterministic polynomial work after solving the finite-test LP by physical arm pricing. This holds for a finite glue group of arbitrary binary exponent. The number of tests eventually required and the dimensions of the priced arm problems determine the total cost.

## The matching problem

Write \(E=\mathbb Q(\eta)\), \(m=[E:\mathbb Q]\), \(\eta^m=-1\), and \(O=\mathbb Z[\eta]\) for the dyadic lower field. Fix a rational orthogonal \(E\)-stable splitting of the parent span. On the two sides take \(T_i\) to be the projection of the parent lattice and \(S_i\) the intersection with the respective summand. The projections and pure lattices are commensurable on each arm. Integer normal forms on bases of actual parent pairs identify the two finite quotients \(T_i/S_i\) with the same \(O\)-module \(C\). Write the resulting maps as \(\phi_i\), so a pair belongs to the parent precisely when its two labels agree. The procedure prices any construction of the cut separately. It uses the Euclidean metric and the isometric marking of the homogeneous problem. [Half-field cuts](HALF_DEGREE_HOMOGENEOUS_RECURSION.md)

Price the two pure minima first. For a mixed candidate let
\[
 a_i(c)=\min\{q_i(z):z\in T_i,\ z\ne0,\ \phi_i(z)=c\}.
\]
In particular \(a_i(0)=\mu(S_i)\) for every nonempty positive-rank arm. A zero-rank summand leaves only the other pure search. Rotation by \(\eta\) preserves each cost. The mixed minimum is \(\min_c(a_1(c)+a_2(c))\). If \(C\) is trivial, this expression uses only the two pure-lattice minima.

There is a physical simplification before solving any matching LP. For \(m\ge2\) let \(i=\eta^{m/2}\). A label \(c\) annihilated by \(1-i\) cannot strictly improve the best pure minimum. Indeed \((1-i)u\) and \((1-i)v\) are pure on their respective arms for a mixed pair \((u,v)\) of label \(c\). Their squared energies are \(2q_1(u)\) and \(2q_2(v)\), one of which is at most the energy of the pair. If \((1-i)C=0\), two lower-field pure searches already return a parent minimum. Normal forms test this on the given group and mark. For \(2C=0\), a surviving label of a strictly improving pair must have full cyclic period \(m\). Every shorter period divides \(m/2\), making that label fixed by \(i\).

The same subgroup has an exact characterization for scalar shortcuts with a uniform spectral bound. Suppose \(c\ne0\) and take a finite convex combination of nonzero \(z\in O\) with \(zc=0\). If the weighted mean of \(|\sigma z|^2\) is at most 2 at every embedding \(\sigma\), averaging over embeddings gives mean coefficient energy at most 2. A coefficient-energy-one word is a root of unity and cannot annihilate \(c\). Consequently every positive-weight word has coefficient energy exactly 2, so is a rotated binomial \(1\pm\eta^j\), \(0<j<m\), up to sign. Its dyadic valuation is \(2^{v_2(j)}\le m/2\) and it has no odd prime factor. Indeed \(1\) minus a primitive root in the smaller dyadic cyclotomic field generates its ramified prime, and the extension to \(E\) has ramification degree \(2^{v_2(j)}\). Hence \(1-i\), of valuation \(m/2\), is divisible by this binomial. Conversely \(1-i\) alone has constant squared magnitude 2 at all embeddings. This characterizes a uniform scalar certificate on a label. The actual two physical Grams can provide more information.

For \(p\) integer-valued rotation-invariant tests \(H_j\), minimize the sum of the two mean arm costs over two probability measures on \(C\) whose expectations of all \(H_j\) agree. Every physical mixed pair gives a feasible choice. Thus the LP is a lower bound on the mixed minimum. Its dual maximizes \(d_1+d_2\) under the inequalities
\[
 d_i\le a_i(c)+(-1)^{i-1}\sum_j\lambda_j H_j(c)\quad(c\in C).
\]
One rational dual query asks for the cheapest physically nonzero word in each of two separately priced arms. Retain a minimizing word with each returned inequality. For every class the physical price \(a_i(c)\) has a uniform bit bound without listing classes. Reduce a lift using a fundamental parallelepiped of \(S_i\) and use a nonzero basis vector for its zero class. The written Gram supplies the common rational energy mesh. The feature bounds below and minors in dimension \(p+2\) bound the bit lengths of rational LP certificates. Exact rational separation and optimization with returned original inequalities give optimal primal and dual solutions in polynomially many pricing calls, including sparse primal weights on actual columns. A basic primal solution needs at most \(p+2\) columns in total. Reprice a named label if a representative is needed. [Dadush, Végh and Zambelli, exact oracle LP](https://epubs.siam.org/doi/abs/10.1137/1.9781611977073.106)

Average each sparse measure over its \(2m\) rotations and merge equal labels. **One common label suffices.** Every positive-mass column is tight for the same optimal dual by complementary slackness. Rotations preserve its test values, arm cost and tightness. At any common label the aligned witnesses therefore have joint energy \(d_1+d_2\), exactly the mixed minimum. Hashing the rotated supports performs this test. A certified physical incumbent also suffices whenever the lower bound, rounded up on the original energy mesh, rules out improvement, with the pure cases accounted for. At every remaining stage the two supports are disjoint. Their signed difference then has \(\|\delta\|_1=2\) and \(\|\delta\|_2\ge 2/\sqrt{s}\) on \(s\) occupied labels. This bound is independent of the denominators of the LP weights.

## Acquiring the next test

Let \(M\ge2\) be the exponent of \(C\) and \(g_M(t)=\operatorname{dist}(t,M\mathbb Z)^2\). For an additive homomorphism \(\chi:C\to\mathbb Z/M\) and an integer shift \(a\bmod M\), use
\[
 H_{\chi,a}(c)=\sum_{j=0}^{2m-1} g_M(\chi(\eta^j c)+a).
\]
The values lie between zero and \(2mM^2/4\). The signed difference \(\delta\) of the two averaged measures is rational, with total mass zero and support of size \(s\le 2m(p+2)\). If it is nonzero, uniform \(\chi\) has a nonzero Fourier sum for \(\delta\) with probability at least \(1/s\). Indeed the mean squared sum over the dual is \(\|\delta\|_2^2\), whereas every squared sum is at most \(\|\delta\|_1^2\le s\|\delta\|_2^2\). Smith coordinates sample this dual exactly. A nonzero Fourier sum implies a nonzero signed histogram of \(\chi(c)\). Test the histogram by rational addition and sorting, so the expected number of trials is at most \(s\).

For a nonzero histogram of total mass zero, some translate of \(g_M\) detects it. The cyclic second difference of \(g_M\) is 2 except for a subtraction of \(2M\) at the antipode for even \(M\). For odd \(M\) there are subtractions of \(M\) at the two adjacent antipodes. The latter convolution could vanish at every shift only if consecutive histogram entries were negatives of one another around an odd cycle. The former would force every entry to be zero. Find a detecting shift without scanning \(M\). Split the integer interval \([0,M-1]\) at the changes of centered representative for the occupied residues. On each piece the translated weighted sum is affine since its quadratic coefficient is the total histogram mass. Test endpoints, including neighbors of the breaks and both ends of the interval. There are \(O(s)\) such shifts. Rotation invariance of \(\delta\) multiplies the detected difference by \(2m\) when passing to \(H_{\chi,a}\).

There is a deterministic exact choice of \(\chi\) for every \(M\). Write \(C=\bigoplus_i\mathbb Z/d_i\), \(d_i\mid M\), and \(\chi(c)=\sum_i x_i(M/d_i)c_i\bmod M\). Use the conditional mean of the squared Euclidean norm of the histogram. For two occupied labels \(u,v\), their contribution is \(\delta(u)\delta(v)\) times their collision probability. Fix earlier Smith digits, restrict the current digit to an integer interval \(I\), and leave later digits unrestricted. If \(b_j=(M/d_j)(u_j-v_j)\), \(P\) is the prefix contribution, and \(g=\gcd(M,b_j:j\text{ later})\), the later sum is uniform in \(g\mathbb Z/M\). The collision probability is
\[
 \frac{g}{M|I|}\#\{x\in I:b_{\rm current}x\equiv-P\bmod g\}.
\]
An extended gcd and an interval count evaluate it exactly. The initial potential is positive by the Fourier argument. Bisect the interval and retain the half with larger conditional mean, weighting each half by its length in the parent average. Repeating over the Smith digits obtains a nonzero histogram in \(O(s^2\sum_i\lceil\log_2 d_i\rceil)\) pair evaluations with polynomial bit lengths. The endpoint test then produces a violated inequality using only integer arithmetic.

The normalized test also admits a discrepancy bound independent of \(M\). With normalized discrete Fourier coefficients, the absolute first coefficient of \(g_M/M^2\) is \(1/(2M^2\sin^2(\pi/M))\) for even \(M\), multiplied by \(\cos(\pi/M)\) for odd \(M\). The second differences above give this coefficient and the lower bound \(1/(4\pi^2)\) for every \(M\ge2\). Parseval and the pointwise upper bound imply
\[
 \Pr_\chi\{|\widehat\delta(\chi)|\ge \|\delta\|_2/\sqrt2\}\ge 1/(2s).
\]
For such a character the maximum over shifts of the absolute normalized histogram score is at least \(\|\delta\|_2/(4\sqrt2\pi^2)\) by its first Fourier coefficient. The exact maximum occurs among the endpoints already tested. Dividing the orbit test by \(2mM^2\) gives the same discrepancy bound. One can use the smaller threshold \(\|\delta\|_2/100\), testing by squaring, to obtain a strong separator in an expected \(2s\) trials. The bit-exact deterministic histogram procedure guarantees a violation without this threshold.

To obtain the strong discrepancy deterministically, use the conditional second moment of \(\widehat\delta(\chi)\) directly. A support pair contributes zero unless its remaining unrestricted Smith digits agree. Its fixed prefix supplies a unit phase, and an interval \(l\le x<l+L\) contributes the mean of \(e^{2\pi i b x/M}\) there. For \(b=0\bmod M\) the mean is 1. Otherwise it is a geometric sum with denominator \(L(1-e^{2\pi i b/M})\). Reduce exponents modulo \(M\) first. The nonzero factor in the denominator has absolute value at least \(4/M\). Certified sine and cosine approximations to \(O(\log M+\log(sD))\) bits, with a sufficiently large absolute constant, give the real part of each normalized pair contribution to absolute error \(1/(16sD)\), where \(D=1+\sum_i\lceil\log_2 d_i\rceil\). Rational Taylor bounds on a bounded argument with a polynomial-bit approximation to \(\pi\) suffice. Since \(\|\delta\|_1^2\le s\|\delta\|_2^2\), choosing the bigger approximate child mean loses at most \(\|\delta\|_2^2/(8D)\) relative to its parent. Parseval gives initial value \(\|\delta\|_2^2\). Thus the final Fourier magnitude exceeds \(\|\delta\|_2/\sqrt2\). The shift and its violation are verified with exact rational arithmetic. Every unresolved LP stage supplies a normalized discrepancy of at least \(1/(2\sqrt2\pi^2\sqrt{s})\).

The returned test is independent of all previous tests and the constant function on the actual residue orbits. The current measures have equal expectations for all the previous ones. Thus the process terminates after at most \(\#(C/\langle\eta\rangle)-1\) successful additions. Objective values can repeat along the way. At \(M=2\) ordinary binary Walsh tests give a deterministic sparse-mixture separator as well. [Independent character audit](GLUE_CHARACTER_LP_AUDIT.md)

## Paying signed prices in the physical metric

Promote an ordinary character to an \(O\)-linear reading
\[
 D_\chi(c)=\sum_{j=0}^{m-1}\chi(\eta^{-j}c)\,\eta^j\bmod MO.
\]
The signed wrap at \(m\) gives \(D_\chi(\eta c)=\eta D_\chi(c)\). Put \({\bf1}=\sum_{j<m}\eta^j\). For a positive weight, two slack coordinates over \(O\), with residues \(D_\chi(\phi_i z)\pm a{\bf1}\bmod MO\), price the entire \(2m\)-term feature by their minimum squared coefficient norms. Every congruence shares the same physical \(z\). The shift changes the affine target and the homogeneous direction remains marked.

The negative sign in a dual price admits a positive quadratic implementation. For \(g=g_M\) and any real \(t\), direct reduction to a centered half-period gives
\[
 g(t)+g(t+M/2)=M^2/8+\tfrac12g(2t+M/2).
\]
For \(k\ge1\), successive substitutions yield
\[
 \begin{split}
 P_k(t)&=g(t+M/2)+\sum_{j=1}^{k-1}2^{-j}g(2^jt)
                  -\tfrac{M^2}{4}(1-2^{-k}),\\
 P_k(t)+g(t)&=2^{-k}g(2^k t+M/2).
 \end{split}
\]
Thus \(P_k\) overestimates \(-g\) by at most \(2^{-k}M^2/4\). If \(M=2^e\) and \(t\) is integral, the remainder at \(k=e\) is the constant \(2^{-e}M^2/4\); subtracting it makes the implementation exact on every tie. In the displayed \(P_e\) this replaces the constant by \(-M^2/4\). For general \(M\), take \(k\) so that
\[
 (2m)\sum_{\text{negative prices}}|\lambda_j|\,2^{-k}M^2/4 < \gamma,
\]
where every difference of original priced scores is on the computed mesh \(\gamma\mathbb Z\). Include the Gram and all rational prices in the common denominator. The physical coordinates here are homogeneous. On an affine generalization one must include target denominators as well. The resulting positive quadratic price plus its known constant majorizes the true price uniformly by less than one grade. Every minimizer gives a true minimizer and exact repricing supplies its value. The repriced output suffices for dual separation when other true ties are lost. Half-integral shifts for odd \(M\) are rational affine targets. The bit lengths of \(2^j\) in the slack congruences are \(O(k)\).

For \(p_+\) positive and \(p_-\) negative prices on an arm of \(E\)-rank \(u\), the positive affine CVP uses at most \(u+2p_++2kp_-\) field coordinates. Omit zero prices. Keep the requirement \(z\ne0\) on the physical part. For instance take integral \(E\)-coordinate readings spanning the dual of the physical arm over \(E\), clearing their denominators on \(T_i\). A written nonzero physical word gives an energy cutoff for any needed minimizer by adding twice the sum of the absolute feature bounds and a grade of slack to its unpriced energy. Inverse Gram estimates bound the coefficient norm of each reading on that ball. If a reading \(w\ne0\), then

At dyadic moduli, prescribing only the residual low bits allows exact intermediate choices between slack coordinates and enumeration. The tradeoff can be computed from the joint image by normal forms. [Mixed precision and the one-lane limitation](MIXED_PRECISION_GLUE_PRICES.md)
\[
 v_{1-\eta}(w)\le \log_2|N_E(w)|\le (m/2)\log_2 q_0(w)
\]
by AM–GM in the coefficient normalization. In at least one coordinate the first nonzero digit has \(w\equiv(1-\eta)^j\bmod(1-\eta)^{j+1}\). Trying all resulting coordinates and \(j\)'s costs polynomially many exact affine pullbacks in the written input and price sizes. Test feasibility by normal forms, solve CVP only on nonempty pullbacks, and reprice every returned physical word. This gives the exact arm query in \(2^{O(m(u+2p_++2kp_-))}\operatorname{poly}(\text{written bits})\) using a generic Euclidean backup. Another option enumerates the attained values of the joint map \((D_{\chi_j})_j\) by Smith arithmetic and prices their affine fibers in the original arm rank. This charges the actual image size. [Projection guards](JOINT_PROJECTED_SUBSPACE_AVOIDANCE.md) · [Micciancio and Voulgaris](https://epubs.siam.org/doi/10.1137/100811970)

## A marked example with exponentially many classes

Take \(T_1=T_2=O^2\) with coefficient energies, \(C=(O/5O)^2\), and impose \(v=\kappa u\bmod5\) with \(\kappa(u_1,u_2)=(3\eta u_2,2u_1)\). Since \(\kappa^2=\eta I\bmod5\), the isometric mark \(J(u,v)=(v,\eta u)\) acts on the parent with \(J^2=\eta I\). This is a native rank-two example. Identify both labels in the \(u\)-chart. At a nonzero label the exact arm costs are \(\sum g_5(c_j)\) and \(\sum g_5(2c_j)\), summing over both tracks and all coefficient sites. A signed shift of a coefficient leaves its zero-shift price invariant. Each pure minimum is 25. The independent nonzero arm minima sum to 2.

Use the two characters reading the constant coefficient of each respective track, at shift zero. Half the sum of their orbit tests is \(\sum g_5(c_j)\). Give each test dual weight \(-1/2\) on arm 1. Its priced minimum is zero, and the second priced minimum is 5 since \(g_5(t)+g_5(2t)=5\,1_{t\ne0\bmod5}\). A representative at zero label has physical cost at least 25 on each arm. The feasible pair \(u=(1,0), v=(0,2)\) attains 5. These two prices therefore close the physical gap even though \(|C|=5^{2m}\). The certificate uses the displayed input coordinates. Arbitrary choices of separating tests need not reach it in two rounds.

## What the Hadamard sign pattern tests

A finite cost example separates the per-round discrepancy from a bound on the number of rounds. Let \(C=(\mathbb F_2^m)^2\), where the root acts on each track by cyclic shift, and let \(f(x,y)=(-1)^{x\cdot y}\). This is the sign pattern of the Sylvester Hadamard matrix. At nonzero labels set arm 1's cost to 1 on \(f=+1\) and 2 on \(f=-1\), reversing the costs for arm 2. Set both zero-label costs to 4. The best joint cost is 3. The LP costs 2 whenever the convex hulls of the feature vectors of the two cheap sets intersect. Otherwise strict affine separation produces a real function \(P\) with sign \(f\) at every nonzero label. For \(M=2\) an orbit test is a constant plus a sum of at most \(m\) Walsh characters, counting the two equal sign halves once. Therefore \(p\) arbitrary adaptive tests give a separator with at most \(k=1+mp\) Fourier terms.

Write \(V=|C|=2^{2m}\), using normalized counting measure for function norms. Summing over \(y\) gives \(|\widehat f|=V^{-1/2}\) at every frequency. Since \(\|P\|_\infty\le\sqrt{k}\|P\|_2\), strict separation would imply
\[
 \left(\frac1{\sqrt k}-\frac{2\sqrt{k}}{V}\right)\|P\|_2
 \ \le\ \mathbb E(fP)\ \le\ \sqrt{k/V}\,\|P\|_2 .
\]
The first bound uses \(\|P\|_1\ge\|P\|_2/\sqrt k\) and permits a wrong sign at zero. Thus \(k\ge V/(\sqrt V+2)\). A finite-cost matching procedure can receive a large explicit discrepancy at each unresolved step and still require exponentially many orbit tests in this family to lift its lower bound above 2.

The original Euclidean metric imposes a constraint on that transfer. The cheap \(f=-1\) set contains \((e_1,e_1)+\{(x,0):x_1=0\}\). The sum of two distinct labels there has cost 2 on that arm. If they had squared-norm-one representatives \(u,v\), both \(u+v\) and \(u-v\) would represent their common nonzero sum label in exponent two, giving \(\|u\pm v\|^2\ge2\). This forces \(\langle u,v\rangle=0\). The \(2^{m-1}\) cheap labels would need that many orthogonal physical directions. A fixed-rank degree-\(m\) arm has only \(O_r(m)\) such directions. The example identifies a physical constraint that a bound on the number of refinements could exploit.

The algorithm charges every separation, signed physical query and unsuccessful refinement. It can run beside the ordinary single-exponential exact parent solver. Its unconditional termination bound still counts orbits, and the augmented affine ranks can grow with the active prices and binary precision. A uniform bound on the total physical pricing work, or a different way to compute the matched minimum, remains necessary for the original \(2^{O_r(\log^2 n)}\operatorname{poly}(\beta)\) target.

Finite arithmetic checks used exact rationals for 10,902 doubling and truncation cases over moduli 2 through 24, including nonintegral arguments, and 906 conditional collision counts compared against direct enumeration in five Smith groups. An independent enumeration at \(m=2\) checked the mark relation and the grade formula on all 625 labels of the modulus-five example. These checks exercise the identities and small control. The iteration and rank bounds use the arguments above.
