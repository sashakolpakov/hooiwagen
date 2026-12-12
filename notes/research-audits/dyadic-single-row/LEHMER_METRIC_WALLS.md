# Five changes of shortest orbit on the Lehmer ideal path

Alexander Kolpakov

At the middle crossing of this degree-64 metric path, every product of rational binomial quotients preserves an invariant that distinguishes the two shortest orbits. Allowing eight numerator sites and one binomial denominator reaches the entering orbit. The same move class reaches all five successive orbits. On other free unary inputs every entering word can require nearly linear support in its first move. [General obstruction](DENSE_FIRST_WALL_FRACTIONS.md)

## The complete path

Put \(R=\mathbb Z[z]\), \(z^{64}=-1\), and let \(q_0\) be coefficient energy. Use the Lehmer specialization
\[
 f=z^{10}+z^9-z^7-z^6-z^5-z^4-z^3+z+1,\qquad q_1(x)=q_0(127x/f).
\]
The endpoint minimum orbits are the signed rotations of 1 and of \(f\), respectively. Indeed \(127/f\in R\), \(N(f)=127^2<2^{64/4}\), and the denominator bound makes every nonintegral word of \(f^{-1}R\) have coefficient energy greater than one. Use \(q_0+s q_1\) for \(0\le s<\infty\), with the endpoint at infinity interpreted as \(q_1\). [Lehmer specialization](FIXED_BEZOUT_ORBIT.md) · [Denominator bound](../../SHARP_DENOMINATOR_ENERGY_GAP.md)

| Parameter \(s\) | Departing grades \((q_0,q_1)\) | Entering grades \((q_0,q_1)\) | Signed words at the wall |
|---:|---:|---:|---:|
| \(1/1294715\) | (1, 1523529) | (2, 228814) | 256 |
| \(1/92991\) | (2, 228814) | (3, 135823) | 256 |
| \(1/43718\) | (3, 135823) | (5, 48387) | 256 |
| \(1/16129\) | (5, 48387) | (6, 32258) | 256 |
| \(3/16129\) | (6, 32258) | (9, 16129) | 256 |

At each parameter the verifier clears denominators, checks the reduction matrix is unimodular, checks a rational triangular decomposition against the integral Gram, and enumerates the closed ball up to the claimed minimum. For conditional center \(c=h/d\), positive LDL pivot \(p\), and remaining budget \(b\), the integer interval is given exactly by \(|dk+h|\le\lfloor\sqrt{bd^2/p}\rfloor\). Each displayed profile contributes 128 signed words. Each nonzero word has 128 distinct signed rotations, so these are the entire two orbits. Between two walls an affine comparison that holds at both ends holds throughout. An extra tie in the interior would tie at both ends, where only the common orbit occurs. Comparison with the two known endpoint shells completes the path. The five exact searches visited 2,524,321 recursive nodes in total. [Exact PARI/GP verifier](../../../code/research-audits/dyadic-single-row/check_lehmer_walls.gp)

## The change of prime ideal

Above 127 each prime has residue degree two in degree 64. The ideal \((f)\) is one such prime by its norm. Every primitive two-term integer polynomial \(a+bz^k\), \(0<k<64\), is a unit at every prime above 127. A zero in its residue field would force \(z^k\) to lie in \(\mathbb F_{127}^\times\), whose order has greatest common divisor two with 128. Rational content adds the same valuation at every prime. Any chain of binomial quotients therefore preserves all pairwise differences of these valuations, regardless of the energies of intermediate words.

At \(s=1/43718\) representatives for the departing and entering winners are
\[
 v=-z^{51}(1+z^6+z^{12}),\qquad w=-z^{63}-z^{62}-z^{61}+z^{56}-z^4.
\]
The verifier checks that \(127\nmid N(v)\), \(w/f=z^{56}(z^2-z+1)\), and \(v_{127}(N(w))=2\). Exactly one prime valuation changes from zero to one. The quotient
\[
 w/v=-z^{-51}\,w(1-z^6)/(1-z^{18})
\]
has eight numerator sites after reduction. At the other crossings the same bound suffices. From grade one to two the numerator alone suffices. From two to three the departing word is binomial. From five to six the factors \(f\) cancel and \((z^2-z+1)(z+1)=z^3+1\), since a grade-six representative divided by \(f\) is \(z^{54}(z-1)\). From grade six to nine only the inverse binomial and a rotation are needed. For every dyadic extension of degree \(n\ge64\), use the same \(f\) in the embedded degree-64 subfield. The two Grams split into orthogonal relative power-basis blocks. Every shortest word occupies a single block, and all crossing times persist. This family has degree-64 ancestry.

## Finding a covered strict change from the written segment

Start at a supplied rational point of the current open chamber, or its known left boundary. Suppose a supplied word \(v\) is shortest on the current open chamber and at least one winner on the next open chamber is a numerator on at most \(k\) sites divided by a binomial, times \(v\). The following algorithm finds the crossing and a winner immediately to its right without a supplied quotient or wall parameter. It concerns a change after which \(v\) loses strictly. [Classical fixed-reference search](CLASSICAL_BINOMIAL_PIVOT.md)

At a probe, call the fixed-reference search on the actual metric and compare the returned word with \(v\). A half-cost return certifies a genuine strict improvement, even when the word lies outside the requested family. Before the crossing no improvement is possible. After the crossing the covered right-hand winner strictly beats \(v\), and continues to do so through the rest of the segment by linearity. Either allowed output now gives a strict improvement. These facts justify bisection under the coverage hypothesis.

For bit bounds parameterize the original segment by \(t=s/(1+s)\), clear endpoint denominators, and let \(C\ge2\) bound both maximum absolute row sums. Every segment eigenvalue is at least \(C^{1-D}\) in ordinary dimension \(D\), by the integral endpoint determinants and concavity of the least eigenvalue. If \(B\) bounds both endpoint energies of \(v\), any word beating \(v\) somewhere on the segment has squared coordinate norm at most \(BC^{D-1}\). Its two endpoint grades are integers between zero and \(BC^D\). All intersections of such energy lines with distinct slopes in \(t\) therefore have reduced denominator at most \(2BC^D\). This bound also includes \(v\) itself. Polynomially many bisections isolate the exact rational crossing and a point strictly on its right before any distinct intersection. For this final probe also take \(|t-t_*|<C^{-D}/16\). The Gram changes in operator norm by at most one eighth of the local least eigenvalue. Every nonzero word then costs at least \(7/8\) of the wall minimum, and \(v\) costs at most \(9/8\) of it. A half-cost return is impossible. The exact restricted search reaches a true right-hand winner by coverage. Each such change costs \(n^{O(k)}2^{O(k^2)}\operatorname{poly}(\beta)\) at fixed ring rank, with \(\beta\) including the written reference and current parameter. The degree-64 replay certifies the coverage for this specific path. It does not measure the running time of a full sparse-pivot implementation. A separate method uses signed rows of the supplied Gram to find a first change. [Signed-row wall algorithm](PRICED_FIRST_SHELL_WALL.md)
