# A native initial state from the leverage scores of a punctured shell

Fix the last coefficient as a pivot. Prepare the other coefficients with weights obtained from ordinary energy tables, then compute the pivot from the **original prime congruence**. Every output is a nonzero native word. A single normalization competes, within a factor equal to the feature rank, with the best squared linear filter in the supplied feature space, even if the choice of that filter depends on a minimum.

## The physical output

Let \(\omega\) have order \(2n\) modulo an odd prime \(p\), with \(n\) dyadic. Take a positive input energy cap \(B_0<p^2/4\) known to contain a minimum, for example the energy of an input-derived native incumbent in this range. At trial energy \(1\le b\le B_0\) use the implicit domain
\[
  X_b=\{(y,c)\in\mathbb Z^{n-1}\times\mathbb Z:
                   \|y\|^2+c^2=b,\ y\ne 0\}.
\]
The trial digit \(c\) supplies the ordinary shell budget. The actual output is
\[
  F(y)=\big(y,d(y)\big),\qquad
  d(y)=\operatorname{center}_p\left(-\omega^{1-n}
                           \sum_{i=0}^{n-2}\omega^i y_i\right).
\]
The map from \(y\) to \(F(y)\) is injective. At \(b=\mu\), every shortest word is the physical image of its own trial tuple. Its pivot is centered by the cap. A nonzero native word supported on one physical coordinate has energy at least \(p^2\), so removing \(y=0\) preserves all minima here, including those contained in a single tower child. A larger cap needs a separate accounting of uncentered pivot lifts and one-coordinate words.

## Exact normalization and comparison with every filter

Supply a vector of rational features \(\phi(x)\) on \(X_b\). For each prefix \(I\) of the physical \(y\) digits compute
\[
           G_b(I)=\sum_{\substack{(y,c)\in X_b\\y\in I}}
                                      \phi(y,c)\phi(y,c)^{\mathsf T}.
\]
The sum includes both possible trial pivots when applicable. Write \(G_b\) for the whole-domain matrix. Use rational elimination on this matrix to retain independent feature columns, giving a positive definite \(G_b\) of order \(s_b\) and preserving the space of trial functions. Skip a zero-rank trial. Including the constant feature ensures positive rank on every nonempty domain.

The statistical leverage score of a trial tuple is \(\ell_b(x)=\phi(x)^{\mathsf T}G_b^{-1}\phi(x)\). Its prefix weights and exact total are
\[
          W_b(I)=\operatorname{tr}(G_b^{-1}G_b(I)),\qquad
          W_b(\mathrm{all})=s_b .
\]
These rational weights are nonnegative and additive. Prepare the next digit with squared amplitudes equal to child weights divided by the parent weight. Zero-weight branches receive zero amplitude. Appending \(d(y)\) gives the ideal pure state
\[
             \sum_y\sqrt{\frac{\sum_{c:(y,c)\in X_b}\ell_b(y,c)}{s_b}}\,
                                      |F(y)\rangle .
\]
No trial pivot or feature tag remains entangled with the result.

For any \(H\succeq0\) with \(\operatorname{tr}(G_bH)=1\), the trial weights \(\phi(x)^{\mathsf T}H\phi(x)\) sum to one. Since \(G_b^{1/2}HG_b^{1/2}\) is positive semidefinite of trace one, \(H\preceq G_b^{-1}\). Thus the leverage state gives every physical event at least \(1/s_b\) times its probability under **every** such design. This compares with every normalized squared linear filter and every sum of their squares, irrespective of coefficient height. The inequality holds before summing over trial pivots.

## An exact feature family and its cost

Let \(A(x)\) be a fixed block of \(w\le n\) successive physical digits. Use the signed convention at the boundary. Include written rational tables \(t(A(x))\). For any supplied \(g\in\mathbb F_p^*\), set
\[
 h_{gi}=\operatorname{center}_p(g\omega^i),\quad
 V_g(x)=\sum_i h_{gi}x_i,\quad
 R_{g,b}(z)=\prod_{j=-\lfloor b/2\rfloor}^{\lfloor b/2\rfloor}(z-pj).
\]
Since \(\sum_i |x_i|\le b\), a native trial has \(V_g(x)=pj\) in this product. Add columns \(t(A(x))V_g(x)^uR_{g,b}(V_g(x))\), \(u\ge0\). These columns vanish on every native trial. The complete feature vector therefore has a known value \(v_{A(x)}\) on a native word. Keep the same columns of that vector when restricting to independent features. [Joint carry moments](JOINT_CARRY_SELECTION.md)

To compute a Gram entry, pin the local pattern, impose the specified \(y\) prefix and keep the ordinary remaining energy with the mixed moments of at most two linear forms \(V_g,V_{g'}\). Adding a digit translates each form by a known integer, so binomial expansion computes the next table. Include the trial pivot in the energy recurrence and explicitly subtract \(y=0\) when the prefix allows it. With \(D=2\lfloor\sqrt{B_0}\rfloor+1\), \(m\) written features and maximum degree \(d\le B_0+1+\max u\), the cost per prefix is \(D^w m^2\operatorname{poly}(n,B_0,D,d)\) arithmetic operations. Powers through \(2d\) suffice in each register. Different pattern windows can use the union of their positions in each Gram entry at its charged size.

Clear the rational table denominators by a common scalar of polynomial bit length. Each factor of \(R_{g,b}(V_g)\) has absolute value at most \(pB_0\) on a trial. The integer Gram entries then have bit length \(L=O(n\log(D+1)+(d+1)\log(2+pB_0)+S_{\rm tab})\), where \(S_{\rm tab}\) includes the cleared table heights. The translated moments and the binomial coefficients also have polynomial bit length. Hadamard's bound prices the inverse entries at \(O(s_b(L+\log(s_b+1)))\) bits. Using binary splits for each digit takes \(O(n\log(D+1))\) levels. An absolute operator error \(O(\epsilon/(n\log(D+1)))\) per controlled rotation gives trace error \(O(\epsilon)\). All prefix sums used to synthesize these rotations are rational.

Several Fourier frequencies can also be included. Round each desired modulus-one local digit factor to a Gaussian rational of per-entry error \(\tau\), with common denominator of \(O(1+\log(1/\tau))\) bits. For each pair of product features, multiply its two local factors, conjugating the second, in the ordinary energy transfer. The product denominator needs \(O(n(1+\log(1/\tau)))\) bits. Real and imaginary parts give an exact rational dictionary for the leverage theorem. The error of a rounded product from its ideal character is at most \((1+\tau)^n-1\). In particular a sum-one filter of coefficient one-norm \(H_0\) built from prime characters has amplitude at least \(1-H_0((1+\tau)^n-1)\) on compatible trials. Taking \(\tau\le1/(8n\max(1,H_0))\) gives constant witness weight. Mixing a polynomial column and a Fourier product in a Gram entry amounts to keeping the polynomial moments in the multiplicatively weighted digit transfer. Exact local values in the orbit certificate below apply directly to the rational carry family. For rounded character features that certificate needs the corresponding error bound. [Fourier shell transfers](FOURIER_SHELL_SELECTION.md)

## An orbit certificate computable before finding a minimum

For an ordinary word \(f\) of energy \(b\) on at least two nonzero sites, set
\[
             V(f)=\sum_{j=0}^{2n-1}
               v_{A(J^jf)}v_{A(J^jf)}^{\mathsf T},
                 \qquad Jf=X f\bmod(X^n+1).
\]
For a native \(f\) the \(2n\) rotations are distinct by the order of \(X\) in the dyadic field. They stay in \(X_b\) and are their own physical outputs. Their trial weight under \(H\) is \(\operatorname{tr}(HV(f))\).

For any supplied rational \(H\succeq0\) with \(\operatorname{tr}(G_bH)=1\), compute
\[
       \eta(H)=\min_{\substack{\|f\|^2=b\\ |\operatorname{supp}f|\ge2}}
                                  \operatorname{tr}(H V(f)).
\]
The minimum ranges over ordinary words without a prime test. At an occupied first shell \(\eta(H)\) lower-bounds the physical ground probability of that design. No comparator word, or a certified \(\eta(H)>1\), certifies an empty native shell.

The local cost for a pattern \(a\) is \(v_a^{\mathsf T}Hv_a\). Scan a length-\(n\) word and append its first \(w-1\) digits with reversed signs. Charge each of the \(n\) windows and its sign reversal. These are exactly the \(2n\) signed rotation windows, up to their order. Condition on the first \(w-1\) digits and keep the last \(w-1\), the energy and the nonzero count capped at two in a minimum-cost dynamic program. The appended digits close the windows without using energy. The cost is \(D^{2w+O(1)}\operatorname{poly}(n,B_0,s_b)\). Further necessary checks can restrict the comparators at their finite-state price.

The best such certificate solves the semidefinite program
\[
   \max_{H\succeq0,\ \operatorname{tr}(G_bH)=1}\eta,\qquad
               \operatorname{tr}(H V(f))\ge\eta
                   \quad\text{for every comparator } f.
\]
The scan supplies a separating word for the orbit inequalities. Exact rational arithmetic tests a proposed positive semidefinite matrix and its achieved margin. For additive optimization the trace equation gives \(\|H\|\le1/\lambda_{\min}(G_b)\). Its logarithm is polynomial in the Gram bit length, since the positive integer determinant is at least one. In the trace affine hull \(I/\operatorname{tr}G_b\) has positive definite slack \(1/\operatorname{tr}G_b\). Giving \(\eta\) a negative initial value supplies strict slack for the orbit inequalities. The \(V(f)\) have explicit polynomial-bit entry bounds from the tables and orbit size. These give inner and outer radii with polynomial logarithms for weak optimization in the trace affine hull, restricting \(\eta\) to a polynomial-bit box containing the optimum. Any rounded output used as a certificate can be checked by the rational tests.

The fixed prescription \(H=G_b^{-1}/s_b\) avoids the optimization and its precision costs. Its orbit guarantee obeys
\[
               \eta(G_b^{-1}/s_b)\ge \frac{\max_H\eta(H)}{s_b}.
\]
This follows from \(H\preceq G_b^{-1}\) and \(V(f)\succeq0\), taking the minimum over the same word set. Thus a quasipolynomial rank and an affordable orbit scan suffice whenever *some* design in the span has an inverse-quasipolynomial certified margin. Pointwise comparison also covers a filter that works on actual native words for reasons the ordinary comparator scan does not detect.

## One preparation before the energy is known

Take the direct sum over all trial energies \(1\le b\le B_0\) with total rank \(S=\sum_b s_b>0\). At every physical prefix add \(W_b(I)\) over the energies before preparing the next bit. The squared amplitude of \(F(y)\) is exactly
\[
         \frac{1}{S}\sum_{b=1}^{B_0}
                      \sum_{c:(y,c)\in X_b}\ell_b(y,c).
\]
This one state competes on every physical event, within factor \(S\), with any normalized filter at any one trial energy. At an unknown first shell \(\mu\), a certificate is \(s_\mu\eta(G_\mu^{-1}/s_\mu)/S\). A single bound valid without knowing \(\mu\) is the minimum of these values over all trial energies still eligible for the first shell. One may also take a direct sum of written feature menus, accounting for every rank in \(S\).

A rank-two arithmetic check uses \(n=4,p=17,\omega=2\), an input energy cap five, and a trial pivot \(+2\) at coordinate zero. The other three digits have energy one. The two features are 1 and the first nonpivot digit. Their Gram matrix is \(\operatorname{diag}(6,2)\), and the total leverage is two. Exact prefix rotations followed by the native pivot readout give physical energy five with probability \(2/3\), including probability \(1/3\) at the prescribed signed pivot. [Rational check in the pivot replay](../code/experiments/pivot_overlap_training.py)

### Allowing interference between competing trial pivots

To cover coherent combinations of pivot guesses and trial energies, one can form a single Gram matrix on the *physical* \(y\) labels. Use columns
\[
 \widetilde\phi_{b,c,j}(y)=1[\|y\|^2=b-c^2]\,\phi_{b,j}(y,c)
 \qquad (1\le b\le B_0,\ c^2\le b,\ y\ne0).
\]
A cross Gram entry is zero unless \(b-c^2=b'-{c'}^2\). In the other case both trial pivots are fixed and the same energy transfer prices the two columns on the common punctured shell. The prefix version also restricts \(y\) as before. Applying the leverage construction to this matrix competes with every normalized squared *amplitude sum* from the enlarged dictionary, including cancellations between two different pivot guesses at the same physical word. The rank is at most \((2\lfloor\sqrt{B_0}\rfloor+1)S\) since restricting a feature family of rank \(s_b\) to one pivot cannot increase its rank. The additional cost is the number of written cross Grams and their bit lengths.

For a character column with frequency \(g\), its ideal value on a genuine native word of energy \(t\) and actual pivot \(d\) is explicitly
\[
        1[t-d^2=b-c^2]\,\exp(2\pi i\,g\omega^{n-1}(c-d)/p).
\]
Thus the native response of *every competing pivot* is known from \(t,d\) without knowing the other digits. For rounded character products use the product error above. If a rational approximation \(v\) to the true response vector has certified Euclidean error \(\delta\), the physical weight under any rational \(H\succeq0\) is at least
\[
       \left(\max\{0,\sqrt{v^{\mathsf T}Hv}-
                                \delta\sqrt{\|H\|}\}\right)^2
\]
in real coordinates. One may replace \(\|H\|\) by its maximum absolute row sum, and round the result down to apply the orbit scan at each trial \(t\). Local native values for arbitrary competing carry columns would need an additional bound on their responses at the other pivot guesses. The leverage comparison itself holds for every priced column.

Measure native words and retain the least verified energy. At a ground probability lower bound \(h>0\), \(O(h^{-1}\log(1/\delta))\) independent preparations give a minimum with failure probability at most \(\delta\), budgeting synthesis errors over the trials. Alternatively mark \(q(F(y))\le t\). Whenever \(t\ge\mu\) its probability is at least \(h\), and for \(t<\mu\) it is zero. With a promised or certified \(h\), amplitude amplification with unknown success fraction, binary search and witness verification cost \(O(h^{-1/2}\operatorname{poly}(\log(B_0+1),\log(1/\delta)))\) calls to the source, its inverse and the energy check. No winning energy or word enters preparation. A uniform conclusion for dense native inputs still needs a lower bound on the best physical ground probability in an input-acquired feature space, or a sufficient orbit certificate. [Full-tree discrepancy state](ROTATION_DISCREPANCY_STATE.md)

## Implicit dictionaries accessible by cyclic transfers

Let \(K\) be a rational positive semidefinite kernel matrix on the trial tuples \(X_b\), for example the Gram matrix of their rows in a dictionary with exponentially many columns. Write \(\Pi_I\) for the diagonal indicator that the actual nonpivot digits have prefix \(I\). Assume exact access at charged cost to
\[
                       M_j(I)=\operatorname{tr}(\Pi_I K^j).
\]
These assumptions concern prefix traces. A pointwise procedure for \(K(x,x')\) does not by itself give their price.

One concrete kernel is
\[
 K(x,x')=h(A(x))^{\mathsf T}h(A(x'))
                       +\mathbb E_\sigma\,\psi_\sigma(x)\psi_\sigma(x'),
\quad
 \psi_\sigma(x)=\prod_{|j|\le2b}
       \left(\sum_i(h_{gi}+p\sigma_i)x_i-pj\right)
\]
for independent uniform signs \(\sigma_i\). Here \(h(A)\) is a written rational local vector. Every \(\psi_\sigma\) vanishes on native trials by the same carry bound with the perturbed coefficients. A term of \(M_j(I)\) uses a cycle of \(j\) ordinary trial tuples, with an independent sign layer on every edge using the expectation. Pin the nonpivot prefix only on the first tuple. At each site enumerate the \(j\) digits and the signs required at that site. Retain energy and a nonzero-nonpivot flag per tuple, and the two endpoint linear-form moments for each hidden-sign edge. Pin or tabulate the local patterns on the participating tuples. This computes the cycle sum exactly including the repeated word of a self-loop at \(j=1\). The direct cost is \((D^{O(w+1)}\operatorname{poly}(n,B_0,m))^{O(j)}\operatorname{poly}(\log p,S_{\rm tab})\), with the actual integer arithmetic lengths charged. The expectation contributes a denominator dividing \(2^{nj}\). This is the closed cycle corresponding to the published open path transfer. [Hidden-sign kernel powers](JOINT_CARRY_SELECTION.md)

### The exact range projector

Try monic rational polynomials \(T\) of increasing degree \(d\le k\), minimizing \(\operatorname{tr}(K T(K)^2)\) by rational least squares from the whole-domain traces through \(2d+1\). This objective is \(\sum_i\lambda_i T(\lambda_i)^2\) over the eigenvalues of \(K\). At the first zero optimum its roots are exactly the distinct positive eigenvalues, so \(T(0)\ne0\). The case \(K=0\) is detected by zero trace. Otherwise
\[
                            P=I-T(K)/T(0)
\]
is the range projector of \(K\). The constant coefficient cancels. Thus \(\operatorname{tr}(\Pi_I P)\) is accessible through order \(d\), and \(\operatorname{tr}P\) supplies the exact rank and normalization. Diagonal weights of \(P\) give the earlier leverage state for the entire implicit dictionary. No named filter, guessed eigenvalues, or lower bound on the smallest positive eigenvalue is needed. Count the rank factor and the cost of moments through the successful order.

### Partial leverage from a fixed-size determinantal process

There is also a state at every attempted order \(t\) with \(e_t(K)>0\), where \(e_t\) is the \(t\)-th elementary symmetric polynomial in the eigenvalues. Compute \(e_0=1,e_1,\ldots,e_t\) from the whole-domain traces by Newton's identities. Use
\[
       P_t=\frac{1}{e_t(K)}
                \sum_{j=1}^t(-1)^{j-1}e_{t-j}(K)K^j .
\]
On eigenvector \(i\) this has eigenvalue \(\alpha_i=\lambda_i e_{t-1}(\lambda_{-i})/e_t(\lambda)\). It lies in \([0,1]\), and summing over \(i\) gives \(t\). These are the inclusion probabilities for the eigenvector selection of a size-\(t\) determinantal point process. Exact prefix weights \(\operatorname{tr}(\Pi_I P_t)\) and total \(t\) prepare the physical state by the same prefix circuit and native pivot readout. If \(e_t=0\), use the largest smaller positive order available, handling rank zero separately. At \(t=\operatorname{rank}K>0\) this already gives the full range projector. [Kulesza and Taskar, fixed-size determinantal point processes](https://www.alexkulesza.com/pubs/kdpps_icml11.pdf)

Order the positive eigenvalues decreasingly and choose any \(r\le t\). For \(i\le r\), every \(t\)-subset that omits \(i\) contains at least \(t-r+1\) indices beyond \(r\). Summing their product weights gives
\[
  (t-r+1)e_t(\lambda_{-i})
                 \le \left(\sum_{j>r}\lambda_j\right)e_{t-1}(\lambda_{-i}).
\]
Consequently \(P_t\) on the leading \(r\)-space dominates the identity there multiplied by \(\gamma=(1+\sum_{j>r}\lambda_j/((t-r+1)\lambda_r))^{-1}\). The prepared state therefore gives every physical event at least \(\gamma/t\) times its probability under *any* normalized amplitude vector in that space, after summing trial pivots. This is a conditional comparison with a whole spectral subspace, allowing arbitrary ratios between its eigenvalues. Preparation uses only the moments through \(t\).

For the concrete kernel above, even the native diagonal weights needed for an input orbit certificate are accessible. At a true native trial of pattern \(a\), the whole kernel row equals \(k_a(x')=h(a)^{\mathsf T}h(A(x'))\). Its diagonal is \(\|h(a)\|^2\), and the higher power diagonals are \(k_a^{\mathsf T}K^{j-2}k_a\) for \(j\ge2\). These are open path transfers with known endpoint functions. Substituting the resulting exact local diagonal of \(P_t/t\) (or \(P/\operatorname{tr}P\)) into the signed window scan gives a ground-probability certificate without spectral estimates or supplied native words.

For bit costs let \(N=|X_b|\), suppose \(|K_{xy}|\le2^\kappa\), and let a common denominator \(D_0\) have at most \(\kappa+1\) bits. The exhibited kernel has such bounds from the integer polynomial degrees, the written local tables and its \(2^n\) sign denominator. Each prefix trace through order \(j\) has denominator dividing \(D_0^j\) and absolute value at most \(N^j2^{j\kappa}\). The quantity \(D_0^t e_t(K)\) is an integer since it is a sum of principal minors of \(D_0 K\). Hadamard's bound gives \(O(t(\log(N+1)+\kappa+\log(t+1)))\) bits for its numerator and denominator. In particular a positive \(e_t\) is at least \(D_0^{-t}\). The least-squares matrices for the exact projector also have polynomial bit lengths in these parameters and the attempted order. These rational bounds cover cancellation in the prefix formulas and the comparison with zero.
