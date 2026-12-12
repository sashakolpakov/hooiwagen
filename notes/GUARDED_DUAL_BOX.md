# A larger native Fourier window certified by one rotation count

For the native input \(n=8,p=3217,\omega=279\), an input-selected box gives at least **0.01610955 unconditional probability** to the minimum orbit. The same uniform preparation on the largest box where every offset decodes gives at least 0.00163941. Both bounds use the same input row and its energy cap 12. The wider box has an explicit failure branch that emits a known native word. [Exact replay](../code/experiments/guarded_dual_box.py)

## Decoder and physical state

Let \(P=\{f\in\mathbb Z^n:h^Tf=0\pmod p\}\), where \(h=(1,\omega,\ldots,\omega^{n-1})\), \(n\) is dyadic and \(\omega\) has order \(2n\) modulo the odd prime \(p\). Let \(a\ne0\) be an input word in \(P\). Form the matrix \(A\) with rows \(a,Ja,\ldots,J^{n-1}a\) under signed rotation. It has \(Ah=0\pmod p\) and is invertible over the rationals because multiplication by a nonzero element of \(\mathbb Q[X]/(X^n+1)\) is invertible.

Choose \(0\le L\le(p-1)/2\), let \(b=2L+1\), and take uniform independent \(d\in[-L,L]^n\cap\mathbb Z^n\) and \(t\in\mathbb F_p\). The accepted offsets form
\[
 D=\{d:\|Ad\|_\infty\le (p-1)/2\}.
\]
Compute this flag coherently. On acceptance form \(v=d+th\pmod p\). Recover \(d=A^{-1}\operatorname{center}_p(Av)\) and \(t=v_0-d_0\pmod p\) to erase the two input registers. Then Fourier transform \(v\) over \(\mathbb F_p^n\). On failure retain a separate flag and put the input native incumbent in the physical register. The complete state has native support. Conditional on acceptance the physical register is pure. The unconditional successful-branch probability at a compatible \(f\) equals
\[
  \frac{p}{p^n b^n}
    \left|\sum_{d\in D}\exp(-2\pi i\langle d,f\rangle/p)\right|^2 .
\]
Character orthogonality supplies the factor \(p\). This expression includes the probability of the acceptance flag. Uniform intervals, rational decoding and the finite Fourier transform require only polynomial bit cost at specified gate accuracy. The probability bounds below use the ideal circuit. [Conditional Fourier preparation](CONDITIONAL_FOURIER_PILOT.md)

## Counting the guard

Every row has the same tail probability by signed rotation. Write \(s_1,\ldots,s_k\) for the absolute nonzero coefficients of \(a\), and \(h_1=\sum_i s_i\). By symmetry, the probability \(u\) that this row falls outside the centered residue interval equals twice its lower-tail probability. Put \(T=Lh_1-(p-1)/2-1\). For negative \(T\) the tail is zero. Otherwise
\[
 u=\frac{2}{b^k}[z^T]\,
 \frac{N(z^b)}{(1-z) N(z)},\qquad
 N(z)=\prod_i(1-z^{s_i}).
\]
Indeed the shifted independent digits take values in \(\{0,\ldots,2L\}\), and the factor \(1/(1-z)\) counts every sum up to \(T\). Thus \(\beta=\min(1,nu)\) bounds the failed fraction of the box.

The numerator contributes at most \(h_1+1\) terms. For each one, the denominator coefficient at index \(T-bj\) is obtained by binary powering for an integer recurrence of order \(h_1+1\). Its bit cost is polynomial in \(n,h_1,\log p\). For example, the reciprocal denominator counts nonnegative tuples and its coefficients through index \(m\) are at most \((m+1)^{k+1}\). Shifting the initial data in the companion recurrence multiplies this series by a polynomial whose coefficients have \(O(k)\) bits. This also bounds the bit length of the reduced powers used by the algorithm. No table indexed by \(p\) is required.

## Selecting the width

For an original physical cap \(B\), let
\[
 w_j=\left|\frac{\sin(\pi bj/p)}{b\sin(\pi j/p)}\right|,\qquad w_0=1 .
\]
At other multiples of \(p\) take the limiting magnitude one. On the full box the magnitude of its normalized characteristic at \(f\) equals \(\prod_i w_{|f_i|}\). Subtracting the contribution of excluded offsets reduces this magnitude by at most \(\beta\). The following recurrence supplies one lower bound valid throughout the physical ball. Initialize \(C_0(s)=1\) for \(0\le s\le B\) and set
\[
 C_i(s)=\min_{0\le j^2\le s}w_j C_{i-1}(s-j^2).
\]
Here \(j\) ranges over nonnegative integers. The per-word probability on the successful branch is at least
\[
   p(b/p)^n \max(0,C_n(B)-\beta)^2 .
\]
The replay rounds each \(w_j\) downward on a 96-bit dyadic mesh using 160-bit interval arithmetic. It then compares rational scores at 65 input-chosen widths from \(L_0=\lfloor (p-1)/(2h_1)\rfloor\) through \(\max(L_0,\lfloor p/4\rfloor)\). Pricing each width uses \(O(nB\sqrt B)\) small-budget transitions in addition to the recurrence. This dependence on numerical \(h_1,B\) matters for large written coefficients. If \(p>2\sqrt B\), each affordable word has its own centered label. Each nonzero shortest word has \(2n\) distinct signed rotations by irreducibility. Multiplying the per-word floor by \(2n\) consequently gives an unconditional lower bound for one shortest orbit.

| Native input \((n,p,\omega)\) | Input cap | Strict and selected half-widths | Selected per-word floor | Strict orbit floor | Selected orbit floor |
|---|---:|---:|---:|---:|---:|
| \((8,3217,279)\) | 12 | 201, 323 | 0.0010068474 | 0.0016394108 | 0.0161095590 |
| \((16,65537,2)\) | 5 | 10,922, 11,348 | 0.0002237272 | 0.0056951019 | 0.0071592708 |

The degree-eight row was \((-1,-2,-1,1,0,0,2,-1)\) from the existing native basis routine. Twenty of the 65 scores were positive. The scalar count used 164 distinct denominator coefficients and 2,592 recurrence products across all trials. At the chosen width the exact row tail was \(609524121509716/73354318058640529\). The union bound was below 0.066475, and the full-box characteristic floor exceeded 0.408409. After selection a separate traversal of 148,785 physical prefix nodes verified 16 minima of energy 11 and 16 words of energy 12. [Input anchor](../code/experiments/native_full_lane_join.py)

The degree-sixteen row had nonzero entries 1 and 2 at indices 0 and 15. Seventeen width scores were positive, using 64 distinct denominator coefficients and 1,389 recurrence products. A separate traversal of 522,801 physical nodes found 32 minima of energy five. The supplied incumbent itself attains five here. The orbit bound counts only the successful branch.

A direct degree-two control retained 17 of 49 offsets and checked the decode on every one of their 289 distinct translates. The literal finite Fourier transform verified native support, amplitudes and total probability with the native fallback. The two larger cases use integer counts and the product formula to certify the state. They give no all-input lower bound on the selected floor.

## Polynomial-bit calculation with factored Fourier weights

The same scalar count computes a complex weighted row sum. For a common side \(b\), shift and reflect each nonzero coordinate so its row contribution is \(s_i z_i-Ls_i\) with \(s_i>0\) and \(0\le z_i<b\). Suppose the local weight in these coordinates is a written sum
\[
 w_i(z)=\sum_{j=1}^{r_i} c_{ij} u_{ij}^{z},\qquad
 u_{ij}=\exp(2\pi i k_{ij}/p).
\]
Shifting the original digit contributes a known phase to \(c_{ij}\), and reflection changes the frequency sign. For zero row coefficients, sum the local weights independently and multiply by those scalars. Finite geometric sums for these factors can be evaluated by doubling with no division by \(1-u_{ij}\).

Put \(h=\sum_i s_i\), \(H=\sum_i r_i s_i\) and define
\[
 D_i(X)=\prod_j(1-u_{ij}X^{s_i}),\qquad
 P_i(X,Y)=\sum_j c_{ij}(1-u_{ij}^{b}Y^{s_i})
         \prod_{j'\ne j}(1-u_{ij'}X^{s_i}).
\]
Then the weighted cumulative sum through \(T\) is
\[
 \sum_{\sum_i s_i z_i\le T}\prod_i w_i(z_i)
 =[X^T]\,\frac{P(X,X^b)}{D(X)},\qquad
 P=\prod_i P_i,\quad D=(1-X)\prod_i D_i.
\]
Indeed each truncated geometric series contributes its corresponding term of \(P_i(X,X^b)/D_i(X)\). Compute \(P\) in two variables before substituting \(Y=X^b\). Its bidegree is at most \((H-h,h)\). Each coefficient \(P_{\alpha,\nu}\) requires a reciprocal-denominator coefficient at \(T-\alpha-b\nu\), with value zero for negative indices. There are at most \((1+H-h)(1+h)\) requests of order \(H+1\). An upper-tail sum is a total minus a CDF, or a lower-tail sum after another reflection. Complex weights require both tails to be counted. For two tensor templates, the local outer-product weight \(w_i\overline{w_i'}\) uses at most \(r_i r_i'\) terms at site \(i\). This accounts for the price of each Gram entry without enumerating complete tuples of modulation choices.

Here is the precision bound when the register side or prime is large. Let \(s=H+1\) and \(Q(x)=x^s D(1/x)\). Over the complex numbers \(D(X)=\prod_{\ell=1}^s(1-\alpha_\ell X)\) with all \(|\alpha_\ell|=1\). Thus \(\sum_j|D_j|\le2^s\), and \(|[X^t]D^{-1}|\le \binom{t+s-1}{s-1}\). For \(0\le i<s\) the sequence \([x^i](x^t\bmod Q)\) obeys the recurrence of \(D\) starting with the single unit initial coefficient at \(t=i\). Its generating function is
\[
 X^i\,\frac{\sum_{j<s-i}D_j X^j}{D(X)} .
\]
Consequently every exact coefficient in the binary powering to index \(T\) has magnitude at most \(R=2^s(2|T|+2s+2)^s\). The argument permits repeated poles and arbitrarily close frequencies.

For clarity, one may use dyadic fixed-point complex arithmetic with absolute rounding error \(2^{-W}\) at each operation. A polynomial multiplication followed by reduction of a degree-\((2s-2)\) polynomial uses fewer than \(2s\) reduction stages. At each stage the coefficient one-norm can grow by at most \(1+\sum|D_j|\le1+2^s\). The same telescoping bound on the difference of two executions, allowing perturbed \(D_j\), bounds the error of a modular product by
\[
 2^{O(s^2)}(R+1)\,e+
 2^{O(s^2)}(R+1)^2\bigl(e_D+2^{-W}\bigr).
\]
Here \(e\le1\) bounds the input remainder errors and \(e_D\le1\) bounds the one-norm error in \(D\). Each of the \(O(\log(2+|T|))\) sequential products can therefore lose at most \(O(s^2+s\log(2+|T|+s))\) bits beyond the denominator/input precision. The initial reciprocal coefficients through index \(s-1\) are obtained by the ordinary \(s\)-term recurrence with \(O(s^2)\) extra guard bits.

The numerator coefficient one-norm is at most \(2^{O(\sum_i r_i)}\prod_i(1+\sum_j|c_{ij}|)\). Forming \(D_i,P_i,P\) by successive products and sums costs polynomially many operations on polynomially many slots. Telescoping the coefficient errors through these products adds a polynomial number of guard bits in the written dimensions and the log of the displayed one-norm bound, including the independent zero-coordinate factors of magnitude at most \(b\sum_j|c_{ij}|\). The root phases \(u_{ij}^{b}\) use the reduced frequency \(bk_{ij}\bmod p\). All phases can be enclosed to \(W\) bits using time polynomial in \(W,\log p\). The resulting additive-error \(2^{-P_0}\) algorithm has bit complexity polynomial in \(P_0,n,H,\sum_i r_i,\log p\) and the size of the supplied coefficients, with a coefficient oracle at the working precision if needed. A relative test for a tiny or vanishing sum requires its own margin.

For a finite list of product templates, the Gram matrix on the union of failed rows is positive semidefinite and bounded above in semidefinite order by the sum of these one-row failure Gram matrices. This gives a simultaneous bound on the lost squared mass for any linear combination selected after the matrices have been computed. The exact complex one-row sums alone do not give the exact mass on the union.


If the local coefficients carry formal type-count variables, retain those variables in \(P\) as well. Each site can tag its left and right outer-product terms with distinct nonnegative exponent vectors. Truncating the exponents at the respective maximum type of interest preserves every requested prefix of the coefficient table. The reciprocal \(D^{-1}\) is independent of the tags, so all type-pair Gram entries reuse exactly the same scalar recurrence queries. The additional work and memory must account for the product of the retained type ranges. For one count through \(k\) on each side this adds \((k+1)^2\) coefficient slots per bivariate slot, and elementary convolution or faster polynomial multiplication is charged on these arrays. Summing absolute coefficients over all tags gives the same one-norm estimate used for precision.
