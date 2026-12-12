# A succinct syndrome curve can hide even one signed unit word

For a curve of consecutive Fourier readings, linear and quadratic dependence on the base-field coordinates of a single unknown parameter give different complexities. The distinction occurs at squared norm one. Every parameter in the construction has consistent native readings.

Let \(N\ge4\) be dyadic, \(f=N/2\), and realize \(E=\mathbb F_{3^f}\) as a residue field of \(R_N=\mathbb Z[X]/(X^N+1)\). In characteristic three the two factors \(X^{N/2}\pm X^{N/4}-1\) multiply to \(X^N+1\). They are irreducible because every root has order \(2N\) and \(3\) has order \(N/2\) modulo \(2N\). Fix the image \(\omega\) of \(X\) for the plus sign.

Consider the written function
\[
 C(A)=c+\sum_{i<f}b_i A^{3^i}
           +\sum_{i,j<f}d_{ij} A^{3^i+3^j}, \qquad A\in E.
\]
Decide whether \(C(A),C(A)^3\) can be the readings of a signed unit word at \(\omega,\omega^3\) for some parameter. Equivalently \(C(A)\in\langle\omega\rangle\). This problem is deterministically NP-complete. With all \(d_{ij}=0\), it is decidable in deterministic polynomial time by trying the \(2N\) targets and solving an affine \(\mathbb F_3\)-linear system for each.

## Encoding quadratic equations

Use a Boolean circuit with AND and NOT gates. Over \(\mathbb F_3\) impose \(u^2=u\) for each input, \(z=xy\) for AND, \(z=1-x\) for NOT and \(z=1\) for the output. These \(h\) equations \(Q_i=0\) of degree at most two have a common solution precisely when the circuit is satisfiable. Choose a power of two \(f\) large enough for all variables, \(h\le f/2\) and \(3^{f/2}>2N+2\), with \(N=2f\). This costs linear field degree up to constants and rounding.

Use the required \(\mathbb F_3\) coordinates of \(A\) as the variables. Each coordinate has a trace-dual expression \(\operatorname{Tr}(\lambda A)=\sum_{i<f}\lambda^{3^i}A^{3^i}\), computed by linear algebra using nondegeneracy of the trace pairing. In \(E_0=\mathbb F_{3^{f/2}}\) choose independent \(b'_1,\ldots,b'_h\) over \(\mathbb F_3\). Find a basis of \(E_0\) as the kernel of \(x\mapsto x^{3^{f/2}}-x\). Set \(F(A)=\sum_i b'_i Q_i(A)\). Thus \(F(A)\) lies in \(E_0\) and vanishes exactly when the coordinates satisfy the circuit.

View \(E\) as a plane over \(E_0\). Choose a line \(\beta E_0\) containing none of the nonzero elements \(v-1\) for \(v=0\) or \(v\in\langle\omega\rangle\). At most \(2N\) lines are forbidden. Choose \(\eta\notin E_0\) by linear algebra and try \(2N+1\) distinct lines \((1+t\eta)E_0\) using an \(E_0\) basis to generate distinct \(t\). Test membership by subfield arithmetic. Then \(C(A)=1+\beta F(A)\) always avoids zero and belongs to the root group precisely when it equals one. Expanding the trace formulas produces the advertised Frobenius-quadratic expression with polynomially many coefficients and bits. The parameter supplies a polynomial-length NP certificate.

For every \(A\), lift \(C(A)\) to an integer polynomial in the power basis of \(E\). Its second reading is \(C(A)^3\). Thus even the nonsatisfying parameters genuinely occur as the two readings of some native word. On a satisfiable input the fixed word 1 answers the decision. The parameter ranges over the extension field, and its physical cost is uncharged. The resulting image is generally nonadditive. An unrestricted dyadic module input supplies linear membership and a positive metric. This reduction does not encode the curve as such an input. It shows why a complexity bound that uses only the circuit size of an arbitrary candidate curve would already cover an NP-complete search. [Explicit-degree curve algorithm](POLYNOMIAL_SYNDROME_CURVE.md)

The explicit-degree curve algorithm also allows a parameter in the extension field, using modular powering with \(A^{3^f}-A\) in the root-extraction step. The dense degree of a Frobenius-quadratic polynomial can be exponential in \(f\). Sparse-univariate root hardness and coordinate packing have precedents. The specialization here is to actual paired dyadic readings and the fixed unit-word cost. [Milovanov, §3](https://www.lirmm.fr/~ashen/racaf/2019-milovanov-ipl.pdf)

The \(R_N\)-span of these readings always contains the readings of 1. In fact \(C(0)\ne0\), so its span in the first residue field is all of \(E\) and its two-reading span is the whole Frobenius graph. More generally the additive span over \(\mathbb F_3\) of a base-field quadratic map's image is found by evaluation at \(0,e_i,-e_i,e_i+e_j\). The two signs separate the linear and diagonal coefficients, and subtraction supplies the mixed coefficients. Taking the span loses the requirement that a value occur at one parameter.

## Charging the word and taking the first nonzero value

There is also a deterministic NP-hard decision with an actual Euclidean minimum and **one homogeneous quadratic congruence** at the fixed prime over three. Write \(u=X^{N/4}+X^{3N/4}\), \(S=\mathbb Z[u]\), \(\gamma=1+u\) and \(P=\gamma R_N\). Then \(u^2=-2,\ \gamma\bar\gamma=3\). With \(f=N/2\), \(X^f-uX^{f/2}-1=0\), whence \(R_N=\bigoplus_{j<f}X^j S\) by degree and monic reduction. Thus \(S/(\gamma)=\mathbb F_3\), and these coordinates modulo \(\gamma\) identify \(R_N/P\) with an \(f\)-dimensional space over \(\mathbb F_3\).

Use one base coordinate \(t\) and one \(x_i\) per Boolean wire. Impose \(x_i(x_i-t)=0\) for every wire, \(zt-xy=0\) for AND, \(t(z+x-t)=0\) for NOT, and \(t(z-t)=0\) for the output. Modulo \(\gamma\) these equations are over \(\mathbb F_3\): \(t=0\) forces all wires to vanish, and for \(t\ne0\) the ratios are Boolean and satisfy the circuit. Force unused coordinates to zero in pairs by \(v^2+w^2=0\), since \(-1\) is nonsquare in \(\mathbb F_3\), and use \(v^2=0\) for a last unpaired coordinate. For an unpadded system with \(m\) coordinates and \(h\) equations choose dyadic \(f\) such that \(h+\lceil(f-m)/2\rceil\le f\) and \(m\le f\).

For \(x\in R_N\), pack the \(h'\le f\) equations on its \(S\)-coordinates as \(F(x)=\sum_{j<h'}X^j Q_j(x)\). This is a single \(S\)-quadratic map to \(R_N\). Its polynomial-bit implementation uses the displayed basis. It can also be written using Galois conjugates: for \(p(Y)=Y^f-uY^{f/2}-1\), one has \(1/p'(X)=X(1-X^f)/f\). The relative trace-dual basis therefore lies in \(f^{-1}R_N\). Multiplying the quadratic expression by \(f^2\) clears its denominators without changing divisibility by \(P\).

On an unsatisfiable input every \(x\notin P\) has \(F(x)\notin P\). Since \(F(\gamma^v x)=\gamma^{2v}F(x)\), the solution set \(F(x)\in P^{2k}\) is then exactly \(P^k\), with squared minimum \(3^k\). On a satisfiable input a literal vector of zeros and ones in the first \(f\) power-basis sites, with \(t=1\), satisfies \(F(x)=0\) integrally and has squared cost at most \(f\). Take \(3^k>f\). Both outcomes have a nonzero minimum. A union over the \(N\) rotations, using sign symmetry, preserves it and makes the feasible set rotation-invariant at the price of a disjunction of congruences.

The preimage need not be additive. For a binary satisfying word, adding the separately feasible word \(\gamma^k X^i\) at a Boolean wire produces a term \((2x_i-1)\gamma^k\) in that wire equation, nonzero modulo \(\gamma^{2k}\). A separate construction has actual free modules on every promised instance and identifies precisely what changes when membership replaces the marked Gram as input. [Membership and marked Gram access](../dyadic-single-row/MEMBERSHIP_VERSUS_MARKED_GRAM.md)
