# Degree-four verification of hidden-slope membership

For four hidden binary assignments and three public shifts, exact membership recovers the predicted **entire first shell** and all assignment bits. This finite calculation tests the final scale and the membership test at each valuation used in the representation theorem. [Primary theorem](../MEMBERSHIP_VERSUS_MARKED_GRAM.md)

Take \(R=\mathbb Z[X]/(X^4+1)\), \(\gamma=1+X+X^3\), \(P=\gamma R\), and \(f=2\). Then \(\gamma\bar\gamma=3\), \(M=\lceil2\sqrt{f+1}\rceil=4\), and \(k=7\) is the least integer with \(3^k>64M^2\). The public ambient index is \(4^4\,3^{14}=1{,}224{,}440{,}064\). For a mask \(a=a_0+a_1X\) and shift \(t\), the physical lattice consists of pairs \((x,Mz)\) satisfying \(x-(a-t)z\in P^k\).

| Hidden coefficients \((a_0,a_1)\) | Minimum at \(t=0\) | At \(t=1\) | At \(t=X\) |
|---|---:|---:|---:|
| \((0,0)\) | 16 | 17 | 17 |
| \((0,1)\) | 17 | 18 | 16 |
| \((1,0)\) | 17 | 16 | 18 |
| \((1,1)\) | 18 | 17 | 17 |

The closed ball through squared energy 18 in the original eight integer coordinates has 469,457 points. The second track lies in \(4R\) for 2,001 points. Both procedures reject each remaining second-track slice independently of its first coordinate. For all 2,001 remaining points per mask and shift, the program compares two exact membership decisions. Each of the twelve nonzero accepted sets equals the eight signed rotations of \((a-t,4)\). Thus the ball contains the complete first shell in each case. The three minima recover \((a_0,a_1)\) by the two differences in the theorem.

The reference decision uses the literal slope and tests whether multiplication of \(x-(a-t)z\) by \(\bar\gamma^7\) gives coefficients divisible by \(3^7\). The other procedure receives only an equality predicate for the hidden digits. It strips common \(\gamma\) factors by individual exact divisions and computes the proposed digits in \(\mathbb F_9=\mathbb F_3[\omega]/(\omega^2+\omega-1)\), where \(\omega\) is the residue of \(X\). It verifies the proposed witness and checks the full congruence by repeated division. Keeping the hidden slope in the independent reference makes it possible to detect erroneous acceptances and rejections. [Implementation](../../../../code/research-audits/dyadic-single-row/membership-gram-replay/check.py)

The separate valuation test uses \(z=\gamma^v(1+X)\) for every \(0\le v\le7\), as well as \(z=0\). It exercises successful reconstruction, a different binary witness, a nonbinary field residue, insufficient valuation of \(x\), and the constant branch. For \(0\le v\le5\) the program adds \(\gamma^6\) to an accepted first coordinate. The recovered binary candidate is still correct but the last digit of the congruence fails. At \(v=6\) only one digit remains after division, so an independent higher-digit error with the same recovered candidate is impossible. At \(v=7\), membership depends only on whether \(x\in P^7\). All 444 probe answers matched the reference and stayed invariant after shifting both physical tracks by elements of the public period \(4\cdot3^7 R\). [Deterministic transcript](../../../../code/research-audits/dyadic-single-row/membership-gram-replay/check.out)

Run from this directory with standard Python.

~~~sh
python3 -B check.py > /tmp/membership-gram-replay.out
diff -u check.out /tmp/membership-gram-replay.out
~~~

The verification took 0.51 seconds on the recorded run. Its scope is the finite arithmetic, word recovery and value identities. It uses an equality predicate on four possible masks and does not implement witness isolation, a quantum search, or marked-Gram filtration.
