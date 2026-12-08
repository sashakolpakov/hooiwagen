# Centered Gaussian contraction by ramified division

For the marked even unimodular benchmarks, a centered Gaussian on the input lattice at squared width \(O(\log D)\) suffices to recover its bounded shells in polynomial time. Here \(D\) is the ordinary dimension. The available marked sampling theorem guarantees squared width \(\Omega(D)\) when the minimum is fixed. Can one reduce the width by combining independent samples and dividing at the unique dyadic prime? Two elementary bounds quantify the cost of this construction. The first allows approximation and arbitrary rejection. The second characterizes exact Gaussian outputs from homogeneous linear congruences. [Bounded-shell readout and sampling hypotheses](CENTERED_DUAL_SHELL_RECOVERY.md)

## How often can a combination land in the target ball?

Write \(q(x)=\|x\|^2\), \(\rho_s(L)=\sum_{x\in L}\exp(-\pi q(x)/s^2)\), and \(D_{L,s}\) for the resulting probability distribution. Suppose a fixed map \(\Phi\) of several independent variables is injective in one variable \(X\sim D_{L,s}\) when the other variables are fixed. Its codomain may contain points outside \(L\). For every \(R\) and \(S=L\cap\{q\le R^2\}\),
\[
                 \Pr[\Phi\in S]\le D_{L,s}(S).                    \tag{1}
\]
Indeed, for each setting of the other variables the preimage has at most \(|S|\) elements. Among all subsets of \(L\) of this size, \(S\) has the greatest Gaussian mass since the density decreases with \(q\). Equation (1) also bounds the probability of *both* acceptance and output in \(S\), under an arbitrary randomized acceptance rule. Any nonzero fixed linear combination over a field or quaternion division algebra has an injective input after merging repeated variables with the same label.

Here is a dimension-dependent bound at the actual widths of interest. Assume \(L=L^\#\) is integral and put \(s'=\rho s<s\). Choose \(v>1\) with \(u=v\rho^2<1\) and set \(R^2=vD(s')^2/(2\pi)\). Define \(\epsilon=\rho_{1/s'}(L^\#)-1\). Then
\[
\begin{aligned}
 D_{L,s'}(q>R^2)&\le \exp[-D(v-1-\log v)/2],\\
 D_{L,s}(q\le R^2)&\le (1+\epsilon)\exp[-D(u-1-\log u)/2].
\end{aligned}                                                       \tag{2}
\]
For the upper tail, exponential tilting from \(s'\) to \(s'\sqrt v\) contributes the ratio \(\rho_{s'\sqrt v}(L)/\rho_{s'}(L)\le v^{D/2}\) by centered Poisson summation. For the lower tail tilt from \(s\) to \(s\sqrt u=s'\sqrt v\). Its ratio is at most \(u^{D/2}(1+\epsilon)\), again by Poisson. The exponential factors from the respective thresholds are \(e^{-D(v-1)/2}\) and \(e^{D(1-u)/2}\). For an integral unimodular lattice the number at grade \(k\ge1\) is at most \((D+1)^{2k}\), by the degree-\(2k\) cardinal interpolation polynomial for each point of the shell. Thus \(\epsilon=o(1)\) already when \(\pi(s')^2\ge 3\log(D+1)\). [Proof of the shell bound](CENTERED_DUAL_SHELL_RECOVERY.md#integer-probes-from-the-same-sampler)

Suppose the output law given acceptance is within total variation \(\delta\) of \(D_{L,s'}\). Equations (1) and (2) give, whenever the denominator is positive,
\[
 \Pr[\mathrm{accept}]
 \le
 \frac{(1+\epsilon)\exp[-D(u-1-\log u)/2]}
      {1-\delta-\exp[-D(v-1-\log v)/2]}.                         \tag{3}
\]
For example, at squared-width ratio \(1/2\), take \(v=3/2\). The numerator exponent is \(-D(\log(4/3)-1/4)/2\). Any fixed \(\delta<1\) gives exponentially small acceptance as \(D\) grows. For \(s^2\ge cD\) and \((s')^2=\Theta(\log D)\) with the stated smoothing constant, take \(v=2\). The upper bound is \(\exp[-(D/2)\log(D/\log D)+O(D)]\).

The same argument covers selection among \(M\) prescribed expressions on one shared pool of independent samples. Condition on any independent coins specifying the menu, and take a union bound on the event that even one expression lands in \(S\). The numerator of (3) grows by at most \(M\). The selection rule may inspect the whole pool. In particular, a quasipolynomial menu still misses the target's typical ball with high probability across the full width gap. An algorithm that implicitly ranges over exponentially many expressions, generates dependent inputs by specialized conditioning, or uses interference outside this sampling model needs its own analysis. A known random center in a narrower *affine* Gaussian is another case, since its typical ball changes with the transcript. [Coherent all-outcome contraction with a recorded center](ALL_OUTCOME_GAUSSIAN_CONTRACTION.md)

## Exact outputs force an isometric splitting of the conditioned lattice

Let \(C(x_1,\ldots,x_m)=\sum_i C_ix_i\) be rational relative to \(L\), and let \(H\subseteq L^m\) be a full-rank sublattice with \(C(H)=L\). Assume the conditional law of \(C(X)\) given \(X\in H\), for \(m\) independent \(D_{L,s}\) variables, is exactly \(D_{L,\rho s}\). Write \(\dagger\) for Euclidean adjoint and \(K=H\cap\ker C\). Then
\[
 CC^\dagger=\rho^2 I,\qquad
 \rho^{-2}C^\dagger L\subseteq H.                              \tag{4}
\]
To prove this, put \(R=C^\dagger(CC^\dagger)^{-1}\). For \(z\in L\) its fiber in \(H\) is \(Rz+t_z+K\), with \(t_z\in\ker C\). The two summands lie in perpendicular spaces, so its mass is
\[
 \exp[-\pi\langle (CC^\dagger)^{-1}z,z\rangle/s^2]\,
 \rho_s(K+t_z).
\]
The second factor is positive and continuous on the compact torus \(\ker C/K\). Along the integer multiples of each \(z\), comparison of the quadratic exponents with the claimed Gaussian gives the first identity in (4), by polarization. The remaining factor must now equal its value \(\rho_s(K)\) at zero. By Poisson summation, every dual Fourier coefficient is strictly positive, so equality holds precisely when \(t_z\in K\). Hence \(Rz\in H\), giving the second identity. Conversely, (4) suffices under \(C(H)=L\), by the same fiber formula.

Suppose the \(h\) nonzero coefficients \(C_i\) are nonsingular. Put \(a=\rho^{-2}\). On a unimodular lattice (4) makes \(B_i=a C_i^\dagger\) and \(B_i^\dagger\) integral endomorphisms of \(L\), with \(\sum_i B_i^\dagger B_i=aI\). Hence \(a\) is a positive integer, and
\[
       a\ge h,\qquad [M:L]\ge(ha)^{D/2},\quad M=\sum_i C_iL.   \tag{5}
\]
Indeed, each nonzero \(B_i\) has nonzero integral determinant. By arithmetic and geometric means on its squared singular values, \(\operatorname{tr}(B_i^\dagger B_i)/D\ge|\det B_i|^{2/D}\ge1\). For the index bound, \(C(H)=L\) ensures \(M\supseteq L\), and the integer \([M:C_iL]=[M:L]|\det C_i|\) is at least one for each nonzero coefficient. Applying the same trace inequality to \(\sum_i C_iC_i^\dagger=\rho^2 I\) proves (5). The event \(C(X)\in L\) has index exactly \([M:L]\) in \(L^m\); \(H\) can impose additional conditions. If \(a=h\), equality in every trace inequality for the \(B_i\) makes them isometries of \(L\).

For a rank-\(r\) module over \(\mathbb Z[\zeta_{2n}]\), write \(D=rn\) and \(\pi=1-\zeta_{2n}\). If every \(C_i L\subseteq\pi^{-k}L\), then \([M:L]\le 2^{rk}\). Thus
\[
                         k\ge (n/2)\log_2(ha).                    \tag{6}
\]
Two nonsingular inputs require \(k\ge n\). At the least possible shrinkage \(a=h=2\), the output map is the half-sum of two lattice isometries. Equality in (6) is attained by the usual average, conditioned on agreement modulo \(2L\), since \((2)=(\pi)^n\). A single exact centered Gaussian output already has this obstruction, even with unrestricted rational quaternionic coefficients and additional linear conditions. Earlier integral mixing bounds concern two independent outputs of a conformal scalar block. [Integral mixing calculation](INTEGRAL_MIXING.md) · [Aggarwal, Dadush, Regev and Stephens-Davidowitz, discrete Gaussian sampling](https://arxiv.org/abs/1412.7994)

## Allowing every dyadic divisor after the sample is known

There is a stronger conclusion for multiplicative reduction of one sample. Let \(F=K^+\) have degree \(d\) and dyadic prime \((\lambda)\) of norm two. Let the ambient algebra be \(K\) or a totally definite quaternion algebra over \(F\), with ordinary dimension \(D=2d\) or \(4d\). Denote its field norm to \(F\) or its reduced norm by \(N_*\). Assume the ideal lattice has integral value
\[
 b(z)=\alpha N_*(z)\in O_F,\qquad q(z)=d^{-1}\operatorname{Tr}_F b(z),
\]
where \(\alpha\) is totally positive. These hypotheses hold in the marked quaternion graph examples: the two complex coordinates give the quaternion norm, and the integral pairings with all scalar rotations give the integer coefficients of \(b(z)\). The argument in this section uses a right \(O_F\)-order \(\mathcal O\), whose elements have integral reduced norm. [Quaternion model and its dyadic order](DYADIC_BRANDT_PATHS.md)

After seeing the sample allow an arbitrary \(\gamma\) with
\[
 \gamma,\gamma^{-1}\in\mathcal O[1/2],\qquad
 \lambda^k\gamma,\ \lambda^k\gamma^{-1}\in\mathcal O.           \tag{7}
\]
This includes every unit of the order, with no bound on its archimedean height. Products of steps of depths \(k_i\) in the fixed order satisfy (7) with \(k=\sum_i k_i\). In a computation with varying orders it suffices to check (7) on the final multiplier.

Fix nonzero \(z\in L\) with \(q(z)\le B\). How many \(x=z\gamma\in L\) with \(q(x)\le T\) can (7) produce? For \(B+T\ge1\) an upper bound is
\[
 U=(4k+1)
 \left(1+\frac{2\log(B+T)+2k\log(2)/d}{\log\varphi}\right)^d
 \left(1+2\,2^{2k/d}\right)^D,
 \qquad \varphi=(1+\sqrt5)/2.                                    \tag{8}
\]
To prove this, write \(t=N_*(\gamma)\). The ideal \((t)\) is \((\lambda)^j\) for some \(|j|\le 2k\), by the two integrality conditions in (7). Put \(b=b(z)\). Both \(b\) and \(bt=b(x)\) are totally positive. Since \(N_{F/\mathbb Q}b\ge1\), applying arithmetic and geometric means to \(b(1+t)\) gives
\[
 \sum_\sigma\log^+(\sigma t)\le d\log(B+T),\qquad
 \sum_\sigma|\log(\sigma t)|\le 2d\log(B+T)+2k\log 2.
\]
For fixed \(j\), ratios of distinct \(t\)'s are nontrivial totally positive units. Every such unit \(w\) satisfies
\[
                       \sum_\sigma|\log(\sigma w)|\ge2d\log\varphi .
\]
Indeed \(|N(w-1)|\ge1\) and \(\sum_\sigma\log(\sigma w)=0\). The mean of \(\log(2\sinh(|\log(\sigma w)|/2))\) is consequently nonnegative. The function \(v\mapsto\log(2\sinh(v/2))\) is increasing and concave on \(v>0\); it vanishes at \(2\log\varphi\). This proves the separation. Packing disjoint balls of half that separation in the real logarithm coordinates with the \(\ell^1\) norm gives the middle factor in (8).

For each fixed \(t\), map \(\gamma\) to the vector whose real block at \(\sigma\) is \(\gamma_\sigma/\sqrt{\sigma t}\). All images have squared Euclidean norm one in the block-average normalization. For distinct \(\gamma,\gamma'\), the nonzero \(\lambda^k(\gamma-\gamma')\) has nonzero integral norm to \(\mathbb Q\). Thus \(N_{F/\mathbb Q}N_*(\gamma-\gamma')\ge2^{-2k}\) and \(N_{F/\mathbb Q}t\le2^{2k}\). Arithmetic and geometric means give squared distance at least \(2^{-4k/d}\) between their images. Packing in a Euclidean ball proves the last factor in (8). The number of choices for \(j\) gives the first. This proof includes the full unit stabilizer without computing it.

Return to an integral unimodular \(L\), let \(s^2=\Theta(D)\), and take \((s')^2=\Theta(\log D)\) with the smoothing constant above. Put \(B=2D(s')^2/(2\pi)\) and \(T=3D s^2\log D/(2\pi)\). The chance that \(X\sim D_{L,s}\) has \(q(X)>T\) is at most \(\exp[-(3/2+o(1))D\log D]\) by the upper-tail bound. Among the remaining samples, the event that *some* \(\gamma\) permitted in (7) sends \(X\) to \(L\cap\{q\le B\}\) has probability at most \(U D_{L,s}(q\le B)\): the union has at most \(U\) preimages per output (one for \(z=0\)), and groups of at most \(|L\cap\{q\le B\}|\) points each have Gaussian mass at most the centered ball. Inversion preserves (7). When \(k=o(D\log D)\), equation (8) gives \(\log U=O(D\log\log D+k)=o(D\log D)\). Equation (2) therefore bounds the total probability by
\[
                         \exp[-(1/2+o(1))D\log D].                \tag{9}
\]
In particular arbitrarily many competing directions at total ramified depth \(O(n)\), and even unbounded optimal unit corrections, are already included in (9). For a prescribed separately injective combination of several wide samples the same proof bounds accepted outputs whose *pre-correction* energy is at most \(T\); a tail bound on that combination supplies the remaining probability.

**Varying the finite primes and the intermediate orders.** The divisor can use any finite primes chosen after seeing the sample. Suppose there are integral central ideals \(J_+,J_-\) of absolute norm at most \(M\) with \(J_+\gamma,J_-\gamma^{-1}\subseteq\mathcal O\). An upper bound for the number of preimages per nonzero \(z\) in the two balls is
\[
 \zeta(2)^{2d}M^8
 \left(1+\frac{2\log(B+T)+2\log(M)/d}{\log\varphi}\right)^d
 (1+2M^{2/d})^D.                                                   \tag{10}
\]
Indeed there are at most \(\zeta_F(2)M^2\le\zeta(2)^d M^2\) choices for each denominator ideal, by the Euler product. For fixed \(J_\pm\), the integral ideal \((t)J_+^2\) divides \((J_+J_-)^2\), giving at most \(M^4\) possible ideals \((t)\) since an integral ideal has at most its norm many divisors. Also \(|\log N(t)|\le2\log M\). For two maps of the same reduced norm, \(J_+^2N_*(\gamma-\gamma')\) is integral, as one sees locally by choosing a generator of \(J_+\). The same packing now gives separation \(M^{-2/d}\). These observations give (10) even when the denominators are nonprincipal. Equation (9) continues to hold for \(\log M=o(D\log D)\).

The threshold can be read directly on the lattices. For a left ideal \(I\) with right order \(\mathcal O\), take \(J_+=\{a\in O_F:aI\gamma\subseteq I\}\). This is the annihilator of \((I+I\gamma)/I\), so its norm is at most \([I\gamma:I\cap I\gamma]\): over each discrete valuation ring the largest invariant-factor exponent is at most their sum. Applying the same argument to \(\gamma^{-1}\) gives \(N J_-\le[I:I\cap I\gamma]\). Each of these two directional indices is submultiplicative along any chain of commensurable lattices, by passing to the triple intersection at each step. Thus (10) applies to a path through changing orders whenever it sends the input sample by a final quaternion multiplier and both products of directional indices are at most \(M\). The need to control the reciprocal index is concrete. In the known chart \(I=\mathcal O\), one can send every nonzero \(x\) to \(1\) by division by \(x\) itself, with \(x\) integral and no bound on the denominator of \(x^{-1}\).

## Reading a weak word at the desired width

Even if the desired sampler were supplied, the quaternion graphs admit a stronger test of the direct word-selection proposal. Their ambient dimension is \(D=4d\). They contain an orthogonal dual frame \(\sqrt m\,e_1,\ldots,\sqrt m\,e_D\) with \(m=6\) or \(22\), whether or not the rest of the first shell is known. For every fixed \(C>0\),
\[
       |L\cap\{q\le CD\}|\le e^{mCD}
          \left(\sum_{a\in\mathbb Z} e^{-a^2}\right)^D.
\]
Indeed the integral readings \(u_i=\sqrt m\langle x,e_i\rangle\) determine \(x\), with \(\sum_i u_i^2=mq(x)\). This counting argument uses the existence of the frame; the coordinates can be hidden.

Take \(X\sim D_{L,s}\) at \(s^2=\Theta(\log D)\). Each point has probability at most \(s^{-D}\) by centered Poisson summation and unimodularity. Set \(B=CD\), \(T=3Ds^2\log\log D/(2\pi)\) in (8). The Gaussian upper-tail estimate makes \(q(X)>T\) an event of probability \(\exp[-(3/2+o(1))D\log\log D]\). At any \(k=O(D)\), equation (8) gives \(\log U\le d\log\log D+O(D)\). The union of all preimages therefore has probability
\[
  \Pr\big[\exists\gamma\text{ satisfying (7)}:
                     X\gamma\in L,\ q(X\gamma)\le CD\big]
      \le \exp[-(D/4)\log\log D+O(D)].                            \tag{11}
\]
The constants may depend on \(C,m\) and the constants in the width and depth. Equation (10) gives exactly the same bound for arbitrary primes at \(\log M=O(D)\). Thus even the linear-energy guarantee for recovering the binary frame by a single weak word is unlikely to arise by such divisions from a quasipolynomial pool of perfect samples at the target width. Collective Gaussian moments do recover the shell at this width under the sampling hypothesis. The estimate concerns direct inspection of individual samples and their associates. A sampler that acquires a rare conditional law directly, or learns another global structure, still needs a separate analysis. The general quasipolynomial acquisition problem remains open. [Weak-word recovery and its linear threshold](ODD_GRAPH_WEAK_WORD.md#the-linear-energy-bound) · [Collective Gaussian frame readout](research-audits/cm-packet-audit/CENTERED_GAUSSIAN_FRAME.md)
