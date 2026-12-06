# Learning a physical pivot preparation from its output energy

At a tested energy \(B\) pin a trial digit \(a\). Prepare the other digits \(y\) on their actual shell \(B-a^2\). Center the omitted digit determined by the original prime equation, giving \(d(y)\). Omit an all-zero tail in the nonzero search. On a sampled word one can test \(d(y)=a\) before knowing whether \(B\) is the minimum. Trying all bounded energies and pivot values includes a shortest word. [Physical encoding and prefix Grams](PIVOT_LEVERAGE_STATE.md)

## Training on named physical completions

Let \(\phi(y)\) be a column of input features with affordable prefix Grams. Remove their null space, put \(G=\sum_y\phi(y)\phi(y)^*\), \(v_y=G^{-1/2}\phi(y)\), and \(s=\operatorname{rank}G>0\). Then \(\sum_y v_yv_y^*=I_s\). Prefix sums prepare the leverage distribution \(\ell_y/s\), where \(\ell_y=\|v_y\|^2\). For each sampled \(y\) record the physical completion's actual cost. A randomized child routine may instead report a verified cost or \(+\infty\) on a miss. For each specified threshold \(b\) form

\[
 X_b=\mathbf1[\mathrm{cost}\le b]\,s\,v_yv_y^*/\ell_y,\qquad
 A_b=\sum_y\Pr[\mathrm{cost}\le b\mid y]\,v_yv_y^* .
\]

Then \(\mathbb E X_b=A_b,\ 0\preceq X_b\preceq sI,\ \mathbb E X_b^2=sA_b\). For \(L\) thresholds, \(N\) independent trials, and \(u=\log(2sL/\delta)\), matrix Bernstein and a union bound give, simultaneously with probability at least \(1-\delta\),

\[
 \|\overline X_b-A_b\|\le\sqrt{2s\|A_b\|u/N}+2su/(3N).
\]

Indeed the centered summand has norm at most \(s\) and variance matrix \(sA_b-A_b^2\). Exact-shell indicators work in the same way. [Tropp, *User-friendly tail bounds for sums of random matrices*](https://doi.org/10.1007/s10208-011-9099-z)

The best success probability of any normalized amplitude in the input span is \(\lambda_b=\|A_b\|\). An empirical top eigenvector gives physical success at least \(\lambda_b-2\|\overline X_b-A_b\|\), up to numerical and synthesis error. Thus \(O(su/(\eta^2\rho))\) named completions suffice to attain \((1-\eta)\lambda_b\) simultaneously wherever \(\lambda_b\ge\rho>0\). The prefix Grams prepare the selected amplitude's magnitude. One may validate the resulting state on an independent batch. For a randomized child routine the guarantee concerns its implemented outcome law, including misses. Exact nonzero rational Grams admit polynomial-bit whitening at specified precision on their support via determinant bounds.

Zero observed hits also give a confidence cut on the whole span. The leverage law hits with probability \(\operatorname{tr}(A_b)/s\ge\lambda_b/s\). After \(N\) independent misses, \(s\log(1/\delta)/N\) is a one-sided confidence upper bound on \(\lambda_b\) for a specified event. Include thresholds chosen post hoc in the simultaneous error budget.

## Using the physical mark inside an implicit kernel

Let \(0\preceq L\preceq I\) now be an operator on the trial words, with known \(D\ge\operatorname{tr}L>0\). Examples are a range projector and the inclusion-probability operator for a fixed-size determinant sample. The latter has trace equal to the sample size even when its kernel has large rank. Assume the marked prefix cycles used below have priced transfers. [Implicit kernel polynomials](PIVOT_LEVERAGE_STATE.md)

Use a diagonal soft mark \(S\) equal to one on a pivot hit and between zero and \(\epsilon<1\) otherwise. For additive defect \(z\) take \(S(z)=|m^{-1}\sum_i \exp(2\pi i g_i z/p)|^2\) with independent uniform \(g_i\). At zero it is one. At every nonzero defect the character has zero mean. Hoeffding on real and imaginary parts and a union over \(p-1\) nonzero defects give the stated simultaneous bound with failure probability at most \(\delta\) for \(m\ge(4/\epsilon)\log(4p/\delta)\).

Set \(A=L^{1/2}SL^{1/2}\). Prepare the normalized diagonal weights of the positive operator

\[
 R_k=L(SL)^k=L^{1/2}A^kL^{1/2},\qquad k\ge1 .
\]

A prefix mass \(\operatorname{tr}(\Pi_{\rm prefix}R_k)\) uses a closed cycle of \(k+1\) kernels and \(k\) marked vertices. Each Fourier term of a mark factors over the physical digits of that vertex. If \(L\) is a degree-\(t\) polynomial in an input kernel with zero constant term, expand in cycles of length at most \(t(k+1)\). Pay for up to \(t^{k+1}m^{2k}\) selections and the longest cycle transfer. For the hidden-sign kernel in the linked construction this is quasipolynomial at polynomial numerical caps and polynomial-bit inputs when \(t,k,\log m\) and the other transfer parameters obey its polylogarithmic bounds.

Write \(b_j=\operatorname{tr} A^j,\ Z_k=\operatorname{tr}R_k\). When \(Z_k>0\) the soft success of the prepared state is exactly \(\gamma_k=b_{k+1}/Z_k\). Its physical success is at least \(\max(0,(\gamma_k-\epsilon)/(1-\epsilon))\). For \(\lambda=\|A\|>0\), \(Z_k\le b_k,\ b_1\le D\), and Cauchy–Schwarz makes the successive moment ratios nondecreasing. Hence

\[
 \gamma_k\ge b_{k+1}/b_k\ge(b_{k+1}/b_1)^{1/k}
                  \ge \lambda(\lambda/D)^{1/k}.
\]

The same input readout gives \(\lambda\le(D\gamma_k^k)^{1/(k+1)}\). If \(L\succeq cP\) for a subspace projector \(P\), and some unit vector in that subspace succeeds with probability \(\rho\), then \(\lambda\ge c\rho\). This follows from \(S^{1/2}LS^{1/2}\succeq c S^{1/2}PS^{1/2}\) and equality of the nonzero spectra of \(XX^*\) and \(X^*X\). Taking \(k\ge\max(1,\log(D/(c\rho)))\) gives \(\gamma_k\ge c\rho/\exp(1)\). This controls the output mass without selecting an unknown eigenvector or assuming a gap between successful eigenvectors.

For a preassigned threshold \(\lambda\ge\lambda_0>0\), \(Z_k\ge b_{k+1}\ge\lambda_0^{k+1}\), since \(A\preceq L\). One can skip trials whose certified normalizers fall below this threshold. Approximate prefix masses to absolute error \(O(\lambda_0^{k+1}\epsilon_{\rm out}^2/(d_{\max}V))\), where \(V\) counts the digit-tree prefixes and \(d_{\max}\) bounds their branching. Weighting the child-distribution error by its prefix probability and summing gives total variation \(O(\epsilon_{\rm out}^2)\), hence trace error \(O(\epsilon_{\rm out})\) for the nonnegative-amplitude state. Charge \(\log V\), arithmetic guard bits for the signed cycle sums, and the probability of a failed sketch. Mapping a prepared tail to its uniquely native completion clears the pivot tag when it was fixed for this trial.

The unresolved worst-case step is to force an affordable input kernel with sufficient physical success on a minimum shell, or to obtain a different preparation on inputs where this family fails.

An exact arithmetic check uses \(n=4,p=17,\omega=2,B=5,a=2\). The six tails of squared energy one have features \((1,y_1)\). Take their range projector \(P\) and the soft mark from the sixteen nonzero frequencies. The mark equals one at a prescribed-pivot hit and \(1/256\) elsewhere. For \(L=P\) the measured prescribed-pivot probabilities at powers \(k=0,1,2\) are \(1/3,57/86,9747/14621\), approaching the best value \(2/3\) in this span. For the nonprojector \(L=P/2+I/4\) they are \(7/30,4184/4911,2500840/2910999\). Direct rational matrix traces give the soft-to-physical conversion exactly in both cases. This uses the small prime for arithmetic validation. The cost at a large prime depends on the stated marked-cycle transfers.
