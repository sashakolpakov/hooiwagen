# Transporting the physical parity between two temperatures

Take dyadic \(n\ge2\) and a power of two \(s\ge\max(256,64(n+1))\). Use the free parameters \((x,y)\) over \(R=\mathbb Z[X]/(X^n+1)\) and the physical matrix
\[
 M=\begin{pmatrix}s&s+3\\s&3-s\end{pmatrix}.
\]
The determinant is \(-2s^2\); the odd pivot in column two gives the scalar graph \(H=(3-s)/(s+3)\bmod Q\), \(Q=2s^2\), by index. Its row is one modulo \(2R\), and the physical first-lane coefficient sum has parity \(y(1)\bmod2\). The squared norm is
\[
 E=2s^2r+18\|y\|^2+12s\langle x,y\rangle,\qquad
 r=\|x\|^2+\|y\|^2,\qquad E\ge (2s^2-6s)r .
\]
Let \(A\) be the \(2n\) words \((\pm X^j,0)\), and \(B\) the \(2n\) words \((0,\pm X^j)\). They have energies \(a=2s^2\) and \(a+18\), respectively, and opposite physical bits.

Use weights \(2^{-\beta E}\) on nonzero words at any inverse temperature \(\beta\ge1/s\). Put \(a_-=2s^2-6s\). The number of free words at grade \(r\ge1\) is at most \((4n)^r\). The coefficient \(\ell_1\) norm is at most \(r\) and has the same parity, so pad an ordered signed-unit expansion with canceling pairs to length \(r\). The sum recovers the word. The total weight outside \(A\cup B\), divided by that of even a single word of \(B\), is consequently at most
\[
 \frac{(4n)^2\,2^{-(2a_--a-18)/s}}{1-4n\,2^{-a_-/s}}<2^{-s}=:\eta.
\]
Here \((2a_--a-18)/s\ge2s-13\) and the denominator exceeds \(1/2\). Conditional on \(A\cup B\), the odd probability is \(1/(1+2^{18\beta})\). The true odd probability exceeds \(0.48-\eta\) at \(\beta_0=1/s\) and is less than \(2^{-18}+\eta\) at \(\beta=1\).

### Single-lane updates

Start at the exact intermediate law at \(\beta_0\). A step chooses one of the entire free lanes and resamples it conditional on the other, at any inverse temperature \(\beta\ge\beta_0\), with zero excluded. Choices may depend on the history. From a root in \(B\) the step cannot directly reach \(A\), since it fixes one lane. The probability of leaving \(B\) is at most \(\eta\): the conditional denominator includes the current root and all possible exits have \(r\ge2\). After \(T\) steps the odd probability is at least \(0.48-(T+1)\eta\), by following paths starting in \(B\). Obtaining additive \(0.1\) accuracy at the cold endpoint requires \(\Omega(2^s)\) such steps.

For a coherent update let \(P\) project onto the span of normalized square-root Gibbs states on fibers fixing one lane. Let \(\Pi_B\) project onto the basis words in \(B\). Then \(\|(1-\Pi_B)P\Pi_B\|\le\sqrt\eta\). When fixing the first lane, only \(x=0\) meets \(B\), and its normalized state has squared weight outside \(B\) at most \(\eta\). When fixing the second lane, each fiber meeting \(B\) contains one such root, no member of \(A\), and has the same bound on its remaining weight. The fibers are orthogonal.

For \(V=2P-I\), the off-diagonal blocks give \(\|[\Pi_B,V]\|\le2\sqrt\eta\). Each such gate thus changes the probability of \(B\) by at most \(2\sqrt\eta\), also when controlled on a separate workspace. Other gates that preserve \(\Pi_B\), including word-diagonal phases, leave its probability unchanged. Starting from the square-root intermediate law, a circuit of this form needs \(\Omega(2^{s/2})\) controlled reflections even to reproduce the cold parity to additive \(0.1\). This bounds unconditioned output statistics; any postselection requires its own success accounting.

### A priced joint move

Pair a word with its lane exchange \((y,x)\) and resample in the pair with cold weights. On \(A\cup B\) this gives odd probability \(1/(1+2^{18})\) in a single update. For the bit experiment it suffices to test the two root types and sample odds \(1:2^{18}\) there. Arbitrary handling of the remaining inputs costs at most \(2\eta\) in total additive error by the bounds on the two exceptional masses. The test and swap on root inputs take polynomial bit work. The matrix for this family is recoverable from \(Q\) and the fixed constant three.

Choosing \(s=2^{n+10}\) leaves polynomial written input size. The slow transport result concerns continuation from the specified intermediate law in the indicated temperature range. The explicit joint move succeeds on the same input. A method for finding comparably effective moves for the unknown short words on arbitrary graphs remains open. [Unrestricted parity reduction](GLOBAL_THETA_PARITY_BIT.md) · [Existing annealing schedule](../../NAMED_FIBER_ANNEALING.md)
