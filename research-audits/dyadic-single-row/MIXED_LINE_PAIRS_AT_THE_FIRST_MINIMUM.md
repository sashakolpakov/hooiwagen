# Additive decompositions of a shortest word across different field lines

Alexander Kolpakov

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(E=\mathbb Q(\zeta_{2n}^2)\), \(i=\zeta_{2n}^{n/2}\) and \(Jw=\zeta_{2n}w\). Let \(L\) be a marked lattice of any positive module rank, with \(J\)-invariant squared Euclidean norm \(q\), and put \(\mu=\min_{0\ne w\in L}q(w)\). A mixed decomposition \(w=x+y\) has three distinct \(E\)-lines \(Ew,Ex,Ey\).

## Sharp universal caps and a supplied affine section

Every shortest \(w\) has a mixed decomposition with \(q(x)=\mu,\ q(y)\le2\mu\). Choose \(x=\pm Jw\) with \(\langle w,x\rangle\ge0\). The two vectors \(w,Jw\) are independent over \(E\). If both summands must be nonminimizers, one can achieve \(q(x)=2\mu,\ 2\mu\le q(y)\le3\mu\). Indeed \(a=\langle w,Jw\rangle\) and \(b=\langle w,iJw\rangle\) both have absolute value at most \(\mu/2\), by testing each sum and difference with \(w\). Choose \(\epsilon=\pm1\) so \(|a+\epsilon b|=\big||a|-|b|\big|\), and take \(x=\pm(1+\epsilon i)Jw\) with nonnegative pairing. The skew isometry \(i\) gives \(q(x)=2\mu\). Both bounds on the maximum summand cost are sharp on the ordinary coefficient cube. Strictly below \(2\mu\) the only nonzero words are signed axes. Two axes cannot add to an axis. Strictly below \(3\mu\) all nonminimum nonzero words have two unit entries and even coordinate sum.

Every shortest \(w\) also has two distinct anchors \(a_1=w\pm Jw,\ a_2=w\pm iJw\) through \(2\mu\), by choosing both signs to decrease the cross term. They belong to \((1-\zeta_{2n})L\), and \(w\) lies on the affine **Gaussian** line \(a_1+\mathbb Q(i)(a_2-a_1)\). More generally, given any finite list of \(N\) physical lattice words and a named subfield \(F\subseteq E\) of degree \(f\), test every distinct pair \(a,b\). HNF gives \(T=L\cap F(b-a)\) from the \(f\) field multiples of \(b-a\). Minimize the physical norm on \(a+T\) by exact CVP, using nonzero SVP on \(T\) if this coset contains zero. The cheapest result is globally shortest whenever a winning word belongs to one tried affine line. The cost is \(N^2 2^{O(f)}\operatorname{poly}(\beta)\), where \(\beta\) includes the lists, field actions and rational Gram. In particular the two-anchor guarantee uses \(f=2\). For the specific displayed anchors one can also try the four known binomial divisions on a single named anchor and check membership directly. The stated cost charges the given list; building a small covering list remains a separate requirement. [Micciancio–Voulgaris, exact CVP and SVP](https://epubs.siam.org/doi/10.1137/100811970)

## Many mixed representations of each actual minimum

Fix \(0<\eta<1/2\) and \(s=\lfloor n^{\eta/2}/\log n\rfloor\). Use the polynomial-bit unary ideals \(L=I_j\subset I_0\) with the canonical coefficient norm from the near-first panel construction. With probability \(1-O(1/\log n)\), its \(2^s\) selected words \(x_S\) occupy distinct \(E\)-lines, \(q(x_S)\le(1+n^{-1+\eta})\mu\), \(c n\le\mu\le(2/(\pi e)+o(1))n\), and \(\det L=\exp(O(n/\log n))\). A named panel subset costs one rank-two homogeneous SVP query over \(E\). Two additional simultaneous properties of the starting ideal hold with exponentially small exceptional probability. Every nonzero \(u\in I_0\) through \(n\) has \(|N_K u|^{2/n}\ge c_0 n\), since the norm of the denominator of \(u\bar u/\tau(u\bar u)\) downstairs is at most \(N_{K^+}(u\bar u)=|N_Ku|\). Every \(E\)-line containing such a word has at most \(\exp(O(\log^2 n))\) words through \(n\). [Panel and line-count estimates](AFFORDABLE_FIELD_LINES_AT_THE_FIRST_GRADE.md) · [Full denominator bound](AFFORDABLE_PROFILE_DENOMINATOR_AT_FULL_SCALE.md) · [Starting ideal sampler](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md)

Fix any shortest \(w\). The \(n\) correlations \(\langle w,J^j x_S\rangle\) are the coefficients of \(x_S\bar w\) up to signs and order. Parseval and arithmetic–geometric mean give
\[
 \max_{j<n}|\langle w,J^j x_S\rangle|
 \ge \|x_S\bar w\|_2/\sqrt n
 \ge |N_K(x_S\bar w)|^{1/n}/\sqrt n \ge c_0\sqrt n .
\]
Choose the sign and rotation giving this positive correlation. For \(x=\pm J^jx_S,\ y=w-x\) one gets \(q(x)\le(1+n^{-1+\eta})\mu\) and \(q(y)\le2\mu-c_0\sqrt n\) for all sufficiently large \(n\). Discard the at most two initial lines \(Ew,J(Ew)\). Rotating changes an \(E\)-line to one of two choices, so at least \((2^s-2)/2\) distinct first-arm lines survive. Fix one pair per surviving line. Its \(y\) determines \(x\), and \(q(y)<n\). The occupancy bound for \(Ey\) leaves at least \(2^{s-O(\log^2 n)}\) pairs with different first-arm lines and different second-arm lines. Each pair is mixed. This holds simultaneously for every true winner. The maximizing correlation uses \(w\) in the proof.

## Independent centered Gaussian pairs

On the same good family a polynomial-bit unary metric can preserve this coverage while giving the **entire** winning shell exponentially small probability under independent addition. The profile \(u\bar u\) of an original word through \(n\) has at most \(2n\,2^{O(n/\log n)}\) realizations in \(I_0\), simultaneously outside exponentially few starting classes. Isolate one winning profile with
\[
 q'(u)=q(u)+\delta\sum_{j=1}^{n-1}h^{-j}\langle u,J^ju\rangle,
 \qquad h=16n+2,\quad \delta=(100n^3)^{-1}.
\]
Since \(I_0\bar I_0=O_K\), the correlations and original grade are integral. Through \(q\le 2n\) the signed correlation digits have absolute value at most \(2n\). The first differing digit dominates the tail, and the original grade accounts for the zeroth digit. Hence the perturbation preserves grade order on this range and distinguishes distinct profiles at a fixed grade. The bound \((1-\delta)q\le q'\le(1+\delta)q\) excludes every larger word from the first shell. The form is rational and \(J\)-invariant. Every new minimum is an original winner. Its mixed pairs above retain the relative first-arm bound up to \(1+O(\delta)\) and the second-arm saving up to \(O(n\delta)\). [Number of realizations of a supplied profile](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#decision-and-reconstruction-at-a-supplied-profile)

Use the \(q'\)-metric and \(\rho_s(A)=\sum_{x\in A}\exp(-\pi\|x\|^2/s^2)\). For independent centered \(X,Y\) of scalar Gaussian widths \(s_1,s_2>0\), let \(s=\max(s_1,s_2)\), \(t^{-2}=s_1^{-2}+s_2^{-2}\), and \(\theta=s_1^2/(s_1^2+s_2^2)\). Completing the square and applying Poisson summation gives, for each shortest \(w\),
\[
 \Pr[X+Y=w]=
 \frac{e^{-\pi q'(w)/(s_1^2+s_2^2)}\rho_t(L-\theta w)}
      {\rho_{s_1}(L)\rho_{s_2}(L)}
 \le\frac{e^{-\pi q'(w)/(2s^2)}}{\max(1,s^n/\det_{q'}L)} .
\]
Here \(\rho_t(L-\theta w)\le\rho_t(L)\le\rho_{\min(s_1,s_2)}(L)\). The perturbed determinant is \(\exp(o(n))\) and \(q'(w)\ge c'n\). When \(s^2\le2\) the numerator is at most \(e^{-\pi c'n/4}\); when \(s^2\ge2\) the reciprocal denominator is at most \(2^{-n/2}e^{o(n)}\). Summing over the subexponential winning shell proves \(\Pr[X+Y\in\operatorname{Min}_{q'} L]\le e^{-\Omega(n)}\), for every pair of widths chosen before the independent draws. A union bound charges every tested pair across two independent lists. Conditional or correlated pair selection needs its own analysis. [Earlier syndrome-bucket pair search](../../BIRTHDAY_SYNDROME_SEARCH.md) · [Mixed Poisson statistics](RECIPROCAL_CELL_SELECTION.md) · [Aggarwal–Dadush–Regev–Stephens-Davidowitz, discrete Gaussian SVP](https://arxiv.org/abs/1412.7994)

The same probability bound holds when both samplers use an arbitrary **common** unary \(J\)-invariant positive form, with independently chosen scalar widths. Normalize its determinant in the native coefficient chart to one by rescaling the widths. Its Fourier weights \(c_\sigma>0\) have product one. For every \(q'\)-winner, the old cap and norm bound give
\[
  n^{-1}\sum_\sigma c_\sigma|\sigma(w)|^2
       \ \ge\ |N_K w|^{2/n}\ \ge\ c_0 n .
\]
The determinant in that normalized metric is still \(\exp(o(n))\). Both parts of the Gaussian estimate therefore apply uniformly, even if the common form was computed from the entire input.
