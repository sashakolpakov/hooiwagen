# An unbounded number of necessary packets on a solved unary family

The [weighted lower-ball search](THREE_NECESSARY_PACKETS_IN_A_HIDDEN_WEIGHTED_HIGH_MINIMUM_IDEAL.md) also solves unary inputs on which each original first has more than \(k=\Omega(\log\log n/\log\log\log n)\) occupied packets in a recovered relative field chart. The normalized squared minimum exceeds \(\sqrt n\) for all sufficiently large dyadic degrees \(n\). No winning support, polynomial, source word or convex hull is given to the optimizer. The upper and lower field chart and budget are exactly those of the preceding theorem: \(K_0\) has degree \(m\), \(E\) has degree \(2m\), \(K\) has degree \(n=2mh\), \(h\asymp\log n\) is dyadic, and \(M_0\) is the [wide-window ideal](AFFINE_BALLS_IN_WIDE_SPLIT_PRIME_WINDOWS_AND_EXACT_NEIGHBOR_SEARCH.md) in \(K_0\) of coefficient minimum \(\mu_0=\Theta(m^{1/2+\delta})\) for fixed \(\delta>0\). The packet count below is over \(E\); computation of the whole cap uses the more detailed packets over \(K_0\).

## A small integral polynomial on a long arc

Take \(k\ge2\), \(a=\pi/(8k)\), \(\rho=\cos^2(a/2)\), and
\[
   d=2048 k^2\lceil\log_2(2k)\rceil,\qquad
   H=2^{4d/k},\qquad s=8H,\qquad t=2/s.
\]
On the unit circle let \(\mathcal A=\{e^{i\theta}: a\le |\theta|\le\pi\}\), using \(-\pi\le\theta\le\pi\). There is a nonzero reciprocal Laurent polynomial \(f(Z)\in\mathbb Z[Z,Z^{-1}]\) supported on \([-d,d]\), with
\[
     \sup_{\mathcal A}|f|\le1/4,\qquad \sup_{|Z|=1}|f|^2\le H.              \tag{1}
\]
For the proof put \(w=Z+Z^{-1}\), so \(w\in[-2,2\cos a]\) on \(\mathcal A\). This interval has midpoint \(w_0=\cos a-1\) and length \(4\rho\). Take \(Q_0=1\) and \(Q_j(w)=2\rho^j T_j((w-w_0)/(2\rho))\) for \(j\ge1\), using \(T_j(\cos\theta)=\cos(j\theta)\). They are monic and have interval sup at most \(2\rho^j\). In the monomial coefficient space of degree at most \(d\), consider \(F=\sum_{j=0}^d c_j Q_j\) for \(|c_j|\le[8(d+1)\rho^j]^{-1}\). The coordinate change is triangular with determinant one. Its symmetric box has volume
\[
             2^{d+1}\left[\rho^{-d/2}/(8(d+1))\right]^{d+1}>2^{d+1}.
\]
Indeed \(-\log\rho\ge a^2/4>1/(32 k^2)\), by integrating \(\tan v\ge v\), and the stated \(d\) suffices. Minkowski's convex body theorem gives a nonzero integral \(F\). Summing the interval bounds yields sup at most \(1/4\). On the full real interval \([-2,2]\), the transformed argument has magnitude at most \(1+2\tan^2(a/2)\), whose inverse hyperbolic cosine is \(2\operatorname{arsinh}(\tan(a/2))\le2a\). Thus \(|T_j|\le e^{2aj}\) on that full interval, by its elementary hyperbolic cosine formula. It follows that \(|F|^2\le e^{4ad}\le H\). Substituting for \(w\) proves (1). The signed coefficients of \(f\) all have absolute value at most \(\sqrt H\) by Fourier inversion.

Choose \(k\) as the largest integer with \(s\le\lfloor\log_2 m\rfloor\), for large \(n\). The reference design consequently meets its own allowed logarithmic cap. Since \(\log s=\Theta(k\log(2k))\), this gives \(k=\Theta(\log\log n/\log\log\log n)\), and \(2d<h\) eventually. A polynomial from (1) can if desired be constructed in strict quasipolynomial time: enumerate the reciprocal integer coefficient arrays bounded by \(\sqrt H\), express each as \(F(Z+Z^{-1})\) by the monic recurrence for \(Z^j+Z^{-j}\), and test both interval bounds by univariate real root isolation. The algebraic endpoint \(2\cos a\) has degree \(O(k)\) with an explicit cyclotomic description. The number of trials is \(\exp[O(d\log(2H))]\). None of these trials is needed for the search on a supplied physical input.

## Acquiring and solving the original instance

In each real \(E\)-fiber use the \(h\) equally spaced lifts \(e^{i\theta}\) of a chosen complex lift, with the conjugate assignments at its conjugate. The fraction of forbidden angles \(|\theta|<a\) is at most \(\eta_h=1/(8k)+2/h\). Uniform measure on the allowed sites has every nonconstant discrete Fourier coefficient, \(1\le j<h\), of magnitude at most \(\eta_h/(1-\eta_h)\): the sum over the full grid is zero. Choose a multiset of \(p=\lceil Ck^2\log(2h)\rceil\) allowed sites on each fiber whose \(h\) empirical coefficients all approximate that law to within \(1/(8k)\). Independent draws with replacement achieve error at most \(1/(16k)\) with probability at least \(3/4\) by coordinatewise Hoeffding and a union bound, for an absolute sufficiently large \(C\). Consequently enumerating ordered multisets until rational interval comparisons certify the weaker tolerance costs at most \(h^p=\exp[O(k^2\log^2(2h))]\) trials per fiber. Comparison precision \(O(\log(2k)+\log(2h))\) bits beyond that needed for the root representation suffices for these averages. This makes the construction deterministic within strict quasipolynomial time, including all fibers.

Give each lift provisional weight \(t+(1-t)hN_v/p\) where \(N_v\) is its multiplicity. Perform the same rational inverse Fourier approximation and relative-mean correction as in the cited three-packet construction, obtaining a totally positive \(\gamma\in K^+\) with normalized trace to \(E\) equal to one and all site errors at most \(2n^{-2}\). In particular \(\min_v v\gamma\ge1/s\). With \(g=\operatorname{GM}(\gamma)\), the estimate
\[
            (g/(t+2n^{-2}))\le(1+O(h/t))^{p/h}=1+o(1)
\]
holds as \((p/h)\log(1+O(h/t))=o(1)\), \(h\asymp\log n\) and \(s\le\log_2 m\); the lower bound \(g\ge t-2n^{-2}\) then gives \(g/t\to1\). All nonconstant relative coefficients \(\operatorname{Tr}_{K/E}(\gamma\zeta^j)/h\) have house less than \(1/(2k)\) eventually by the preceding estimates and the uniform rounding error. Denote their maximum house by \(\kappa\).

Take \(I_{\rm ref}=M_0O_K\). For \(y=\sum_{i\in S}\zeta^i z_i\) in this model chart with \(0\ne z_i\in M_0 O_E,\ 0\le i<h\) and \(v=|S|\), bound each off-diagonal pairing by \(\kappa\sqrt{q_0(z_i)q_0(z_j)}\) in absolute value. Since twice a pair of lengths multiplied is at most their squared sum,
\[
 q_\gamma(y)\ \ge\big(1-(v-1)\kappa\big)\sum_{i\in S}q_0(z_i).
\]
A pure word costs at least \(\mu_0\); every word with \(2\le v\le k\) costs strictly more than \(\mu_0\). In contrast choose a base first \(x_0\in M_0\) and use \(y=f(\zeta)x_0\). The Laurent polynomial defines a nonzero element because the cyclotomic degree \(n\) exceeds \(2d\). Over every fiber the provisional weighted mean of \(|f|^2\) is at most \(tH+(1-t)/16\): (1) applies pointwise wherever the spike measure is supported. Rounding adds at most \(2n^{-2}H\). This gives \(q_\gamma(y)<\mu_0/3\) for large \(n\). Therefore every actual first uses more than \(k\) relative \(E\)-packets. Also its original squared grade is at least \((t-2n^{-2})(k+1)\mu_0\), since \(q_0\) adds over all those packets. Its normalized squared minimum is consequently at least \((1-o(1))(k+1)\mu_0>\sqrt n\) eventually. The lower and upper bounds here allow different orders of growth.

Finally the dual list from the preceding theorem always contains the true inverse product multiplier: \(I_{\rm ref}\,\sigma I_{\rm ref}=O_K\), \(q_*(1)\le(t-2n^{-2})^{-2}\), and \(g^2q_*(1)\le1+o(1)\). After transport to arbitrary scalar coordinates the multiplier acquires the correct phase chart as in that theorem. Its exact lower model matches and all its numerical window guards pass on the stated sufficiently large instances. The measured floor suffices for the complete search with budget \(s\le\log_2 m\). This algorithm enumerates the priced lower packets and returns all original shortest words, without enumerating the full Fourier polynomial family or any hidden spike list. Counting the occupied \(E\)-packets on the entire returned first shell can select a chart certifying the growing support count. Repricing uses the original exact positive rational Gram throughout.
