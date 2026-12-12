# Limits of periodic polynomial guards on native half-ball pairs

Fix an odd split prime \(p\), a primitive root \(\omega\) of order \(2n\), and the centered integer evaluation row \(A(x)=\sum_i h_i x_i\), with \(h_i=\operatorname{center}_p(t\omega^i)\) and \(t\ne0\). Let \(B=\mu\) be the actual nonzero native squared minimum. At a fixed raw carry \(j\) use \(\Delta=A(x)-A(y)-jp\). The test on distinct pairs uses the signed guard

\[
   g(x,y)=B+1-q(x-y)-B(\Delta/L)^2.
\]

A bank feature is a polynomial of degree at most \(D\) in the physical or affine integer readings, times a function of the endpoint labels modulo an individual integer \(m\le M\). It can include a fixed shared coarse key, an arbitrary signed Walsh row on that alphabet, or any table on the two residues. Require \(|\Delta|\ge L\) at every nonzero mismatch where a bank feature is nonzero, with \(1\le L\le M\). The usual bank of raw comparison constraints has this property by construction. Each feature can have a different modulus. The linear combination coefficients and the whole bank may depend arbitrarily on the actual prime. On a good pair \(q(x-y)=B\) and \(\Delta=0\), so \(g=1\). Everywhere else on the support the guard is nonpositive. We give two conditions under which its signed Gram is negative semidefinite despite actual good pairs. [The signed half-ball variance test](HALF_BALL_VARIANCE_GUARD.md)

## A sampled polynomial phase estimate

Suppose \(F(r)=\sum_{\theta\in I} P_\theta(r/T)e^{2\pi i\theta r}\), where the frequencies modulo one have denominators at most \(M\), the \(P_\theta\) have degree at most \(D\), and \(r\) is integer. Write \(S=\sum_\theta\|P_\theta\|_{L^2[0,1]}^2\). There are at most \(M^2\) different frequencies, with distinct circular separations at least \(M^{-2}\). For an absolute \(C\), if \(T\ge C M^4(D+1)^4\), then

\[
 \sum_{2M\le r\le T}|F(r)|^2
       \ \ge\ \frac{T}{4M^2(D+1)^2}|F(0)|^2.                 \tag{1}
\]

To see this, the orthonormal shifted Legendre basis and \(|P_j(x)|\le1\) for the ordinary Legendre polynomial on \([-1,1]\) give \(\|P\|_\infty\le(D+1)\|P\|_2\). Markov's polynomial inequality gives \(\|P'\|_\infty\le2D^2\|P\|_\infty\) on \([0,1]\), also for complex polynomials by projecting to the real direction of the derivative at the chosen point. A product \(P\overline Q\) then has supremum plus variation at most \(O((D+1)^4)\|P\|_2\|Q\|_2\). At equal frequencies Riemann summation estimates the integral to this error divided by \(T\). At distinct frequencies the finite geometric sums have absolute value \(O(M^2)\). Discrete summation by parts therefore bounds each normalized cross term by \(O(M^2(D+1)^4/T)\|P\|_2\|Q\|_2\). Sum those errors by Cauchy–Schwarz across the at most \(M^2\) frequencies. The average over \(1\le r\le T\) is at least \(S/2\) for suitable \(C\). The excluded initial terms cost at most \(2M\cdot M^2(D+1)^2S\), and the same supremum bound gives \(|F(0)|^2\le M^2(D+1)^2 S\). Increasing the absolute \(C\) proves (1).

## Full half-ball caps at large input height

Use the full individual caps \(q(x),q(y)\le\lceil B/2\rceil\) with unit pair weights. For every good pair choose a side and a coordinate whose absolute value is at least \(\sqrt B/(2\sqrt n)\). Such a coordinate exists from \(q(x-y)=B\). Decrease its absolute value by \(r\) for every \(1\le r\le T=\lfloor\sqrt B/(2\sqrt n)\rfloor\), holding every other digit fixed. All these pairs are in the original half-ball caps. None is identical, since changing a single digit by at most \(T<\sqrt B\) cannot erase a difference of length \(\sqrt B\). The raw mismatch is \(\pm r h_i\), and the original prime equation fails at every \(r>0\) since \(h_i\not\equiv0\pmod p\) and \(T<p\). The latter bound follows for example from \(B\le p^2\).

The amplitude of any bank direction along this ray is a sum of polynomial phases as in (1). Each residue predicate on a changed endpoint has integral period dividing its auxiliary modulus, while every polynomial reading along the changed coordinate has the same degree bound. For \(r\ge2M\) its guard is at most \(-3B\), since \(|\Delta|\ge2L\). Any attained false pair can appear on at most \(2n\) of these rays when counted with their ray parameters. For a chosen side and coordinate, the raw equality \(A(x)-A(y)=jp\) fixes the original value of that coordinate uniquely. Counting the negative contribution of all rays and using (1), the total signed quadratic form is at most

\[
 \left(1-\frac{3BT}{8nM^2(D+1)^2}\right)
              \sum_{\text{good pairs}} |F(x,y)|^2.             \tag{2}
\]

All other missed records contribute nonpositively too. Thus the moment fit is negative semidefinite when the displayed factor is nonpositive and the sampling bound holds. It is irrelevant how the features were chosen or how big the fitting coefficients are. The result applies to any source retaining one such ray at each good pair, with uniformly comparable pair weights along it at the corresponding quantitative loss.

The ray need not use the entire cap. Suppose each arm is restricted to an individual energy interval of width at least \(W\) inside its half-ball. At the selected large coordinate, at least one direction in energy has headroom \(W/2\). Move the coordinate toward zero or away from zero accordingly. Any integer movement of length at most

\[
 T_W=\left\lfloor\min\left(\frac{\sqrt B}{2\sqrt n},\frac{W}{8\sqrt B}\right)\right\rfloor
\]

fits that headroom. The change is bounded by \(2\sqrt B T_W+T_W^2<W/2\), and an inward move cannot cross zero. The preimage argument is unchanged. Replace \(T\) in (2) by \(T_W\). At fixed degree with quasipolynomial period and degree budgets, this forces a very fine relative grade precision on at least one arm of any successful interval chart. Intervals wider than \(O(\sqrt B\,M^4(D+1)^4)\) on both arms still fail at sufficiently large height.

For every fixed dyadic \(n\ge2\) there are arbitrarily large split primes. Given a finite collection of odd primes, take an even multiple \(a\) of them and any divisor prime of \(a^n+1\). It is new and has a root of order \(2n\). At each split prime, every nonzero native word \(f\) has \(p\mid N(f)\ne0\) and \(|N(f)|\le q(f)^{n/2}\). Hence \(B\ge p^{2/n}\) and \(T\) is exponential in \(\log p\) at fixed \(n\). Both bounds in (2) apply even if the largest degree and numerical auxiliary period are quasipolynomial in that height. There is nevertheless at least one true carry with a good pair, by the balanced integer split of any minimum into two words through \(\lceil B/2\rceil\). This result concerns the particular guard and its full-cap source. The original fixed-dimensional lattice problem admits different algorithms. [Balanced split](BALANCED_SPLIT_SHELL_COUNT.md)

For the translated output \(x-y-c\), the same proof works with \(T=\lfloor(\sqrt B-\|c\|)/(2\sqrt n)\rfloor\) whenever the chart admits that ray length. A translation shorter than the minimum by any fixed factor still leaves an exponentially long ray at fixed dimension in this family.

## Exact child grades on dense native inputs

Here each arm can be pinned to an exact grade \(e_x,e_y\le\lceil B/2\rceil<B\). Suppose every genuine shortest difference has support at least \(\gamma n\) for some fixed \(\gamma>0\). This holds simultaneously at all primitive roots on all but an exponentially small fraction of the split primes in \([2^{n/4},2^{n/4+1})\). For instance one may use \(\gamma=1/100\). Through the cap \(n/4+1\), words with support at most \(n/100\) number at most

\[
 \sum_{k\le n/100}\binom nk 2^k\binom{\lfloor n/4+1\rfloor}{k}
       \le 2^{(.16+o(1))n}.
\]

The binomial coefficients count supports, signs, and positive magnitudes with sum at most the energy cap. Norm charging and the split-prime count exclude only an exponentially small fraction. [Native split-prime count and linear cap](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

Choose for each good pair an arm with at least \(s\ge\gamma n/2\) occupied coordinates, and vary all its signs. This keeps both exact grades. The original prime labels of that entire sign cube are distinct. A collision between two distinct sign assignments would give a nonzero native half-difference on this arm, of cost at most its grade below \(B\). Thus all variants except the original one are distinct foreign records. Each false variant has at most two possible true parents, one for each choice of the changed arm. The unchanged arm and the magnitudes of the changed arm fix at most one truly matching sign assignment.

On this cube the fitted amplitude is of the form

\[
 F(u)=\sum_{\theta\in I}P_\theta(u)\prod_{i=1}^s\alpha_{\theta,i}^{u_i},
               \qquad u\in\{0,1\}^s,
\]

where \(u=0\) represents the original pair. Each \(P_\theta\) has degree at most \(D\), and each \(\alpha_{\theta,i}\) is a root of unity with denominator at most \(M\), obtained by substituting the sign changes in one Fourier mode of a residue table. For tables on the common scalar row, \(|I|=K\le M^2\). More generally the proof uses the **actual** number \(K\) of phase vectors written or induced in a larger feature model.

Put \(V_D=\sum_{a=0}^{\min(D,n)}\binom na\) and take \(J=\lceil2D+M^4\log(4KV_D)\rceil\). If two distinct remaining phase vectors differ on fewer than \(J\) free coordinates, freeze their differing signs at their original values and merge the now identical vectors. At most \(K-1\) such operations occur, each freezing fewer than \(J\) sites. This keeps at least \(s-KJ\) free signs. All distinct phase vectors left differ on at least \(J\) free coordinates. This is an analysis restriction on the actual false records. It need not be computed from the unknown true pair by the algorithm.

Use normalized \(L^2\) on the remaining Boolean cube. A polynomial of degree at most \(D\) has a Walsh expansion on at most \(V_D\) subsets. For two different phase vectors, each differing coordinate contributes a factor of modulus at most \(\exp(-2/M^4)\) in their inner product. Indeed a nontrivial phase difference has circular distance at least \(M^{-2}\), and \(|(1+e^{2\pi iz})/2|\le\exp(-2\|z\|^2)\). Multiplying by two Walsh characters can change at most \(2D\) of those factors. Cauchy–Schwarz on the Walsh coefficients gives the cross bound

\[
 V_D\exp(-2(J-2D)/M^4)\|P_\theta\|_2\|P_\eta\|_2 .
\]

It follows that \(\mathbb E|F|^2\ge(3/4)\sum_\theta\|P_\theta\|_2^2\). Pointwise the square is at most \(KV_D\sum_\theta\|P_\theta\|_2^2\), also at the original word. The distinctness of the raw labels permits at most \(4M\) sampled variants at \(|\Delta|<2L\). If \(2^{s-KJ}\ge16MKV_D\), removing those leaves total squared false amplitude at least

\[
                    \frac{2^{s-KJ}}{2KV_D}|F(0)|^2 .
\]

Each of the retained misses has guard at most \(-3B\). Over all good pairs, divide by the at most two true parents of a false pair. This proves negative semidefiniteness whenever the displayed ratio times \(3B/2\) is at least one. In particular all such banks fail on the actual exact child grades when \(D=\operatorname{polylog}(n)\) and \(M^6(D+1)\log(n+2)=o(n)\). For small auxiliary periods the result needs no assumption on the distribution of the input row values modulo those periods. Sign-independent physical weights preserve the argument if all the sign variants retain the same weight. Previously pinned signs and genuinely different thin physical sources are outside the proof unless they leave the required free sign count. These statements do not exclude raw period banks of larger numerical modulus.

The translated version retains this obstruction whenever the shift \(c\) has support at most \(\gamma n/2\). The unshifted difference of the two light words is then \(f+c\) for the genuine minimum \(f\), and one arm still has linearly many occupied sites. A shift that changes many actual support positions or a separate restriction that removes most sign variants can avoid the conclusion.

## Exact finite Gram check

At \(n=4\), take \(a=1048600\), \(p=a^4+1=1209036503879041600000001\) and \(\omega=a\). The principal ideal \((a-X)\) is the native ideal by its index. The triangle inequality gives \(\|(a-X)u\|\ge(a-1)\|u\|\), and \(2(a-1)^2>a^2+1\). Thus \(f=a-X\) has the exact minimum \(B=1099561960001\). Consider \(x_j=a/2+j\), \(y_k=a/2-f+k\) for \(0\le j,k<a/16\), taking integer floor for the upper count. Both endpoints fit the half-ball cap. Their raw scores are \(a/2+j\) and \(a/2+k\), so the 65,537 native pairs are exactly the diagonal of the 4,295,098,369-pair chart.

The replay prices all 81 directions consisting of all shared key indicators for every individual modulus 2 through 7, multiplied by degrees zero through two in the raw difference. For a pair of features the two indices range over the same arithmetic progression from their two small congruences. Summing powers of \(j-k\) by integer power sums avoids enumerating the chart. Fraction-free symmetric elimination verifies that the entire signed Gram is negative semidefinite, not just the diagonal entries or a selected fit. This explicit chart is easy by a direct line calculation. [Finite check](../code/experiments/half_ball_periodic_bank_limits.py)
