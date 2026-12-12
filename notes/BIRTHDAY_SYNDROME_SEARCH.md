# Consecutive-pair search in syndrome buckets

This classical search extracts a new short difference from independent uniform samples of a finite set.

Let \(\mathcal D\) be a finite set in an additive group, let \(\Phi\) be a homomorphism to a group of order \(p\), and put \(L=\ker\Phi\). A symmetric relation on distinct elements of \(\mathcal D\) specifies the *close* pairs. Assume that every subset containing no close pair has size at most a known \(A\ge1\). Let \(\mathcal F\) be a supplied set of \(F\) forbidden **signed difference words**. Zero is excluded separately. Both signs must be counted if both are forbidden.

Suppose
\[
                    |\mathcal D|\ge4pA(F+1).
 \tag{1}
\]
There is a bounded-sample randomized algorithm returning a close pair \(x,y\) such that
\[
             0\ne x-y\in L,\qquad x-y\notin\mathcal F
\]
with constant probability, using
\[
                         O\bigl(\sqrt{pA}+A\bigr)
 \tag{2}
\]
independent samples. It uses only consecutive, disjoint pairs within each bucket. When \(A\le p\), the bound is \(O(\sqrt{pA})\). The additional \(A\) term is necessary for this pairing rule in general. With one bucket and a close graph consisting of \(A\) equal cliques, each independent pair succeeds with probability of order \(1/A\).

## Pair probability and a finite failure bound

In a bucket of size \(m\), Turán's bound gives at least \(m^2/A-m\) ordered close pairs. At most \(mF\) of these have a forbidden signed difference, because \(x-y\) determines \(y\) once \(x\) and that difference are fixed. An ordered independent pair therefore succeeds with probability at least
\[
                   \frac1A-\frac{F+1}{m}.
\]
Call a bucket good when \(m\ge2A(F+1)\). Its pair probability is at least \(q_0=1/(2A)\). By (1), good buckets contain at least half of \(\mathcal D\).

Temporarily take a Poisson number of samples of mean \(r>0\). Bucket counts are independent, with means \(\lambda_b=r|\mathcal D_b|/|\mathcal D|\). Conditional on these counts, arrivals in each bucket are independent uniform words from that bucket. Set \(t=1-q_0\). The failure probability in a good bucket is at most
\[
 F_t(\lambda)
 =\mathbb E\,t^{\lfloor K/2\rfloor}
 =e^{-\lambda}\left(
       \cosh(\lambda\sqrt t)+
       \frac{\sinh(\lambda\sqrt t)}{\sqrt t}\right),
 \qquad K\sim\operatorname{Pois}(\lambda).
 \tag{3}
\]
Write \(f_t=-\log F_t\), using natural logarithms. For \(b=\sqrt t\),
\[
 f_t'(\lambda)
 =\frac{q_0}{1+b\coth(b\lambda)}
 \ge\frac{q_0\lambda}{1+2\lambda},
 \qquad
 f_t(\lambda)\ge
       \frac{q_0\lambda^2}{2(1+2\lambda)}.
 \tag{4}
\]
Here \(\coth z\le1+1/z\). The derivative is nondecreasing, so \(f_t\) is convex, and it is also nonnegative and nondecreasing. Pad the good-bucket list with zero means to length \(p\). Jensen's inequality, together with their total mean at least \(r/2\), gives
\[
 \Pr[\text{no allowed close pair}]
 \le\exp\!\left[-p f_t\!\left(\frac r{2p}\right)\right]
 \le
 \exp\!\left[-\frac{r^2}{16A(p+r)}\right].
 \tag{5}
\]
This holds for arbitrary bucket sizes.

There is no need to sample a Poisson variable in the algorithm. Take exactly \(N=\lceil2r\rceil\) words and pair the first and second arrivals in each bucket, then its third and fourth, and so on. Appending samples preserves every previously formed pair. Coupling to an independent Poisson prefix therefore bounds the failure of this fixed-size algorithm by
\[
 \exp\!\left[-\frac{r^2}{16A(p+r)}\right]
       +(e/4)^r.
 \tag{6}
\]
For example \(r=\lceil64(\sqrt{pA}+A)\rceil\) gives constant success. Independent repetitions give error at most \(\delta\) with an \(O(\log(1/\delta))\) factor. Within-bucket order must be arrival order, or an independent random shuffle.

## Charged implementation and exclusions

Generate the words, compute their full syndromes, and sort by the pair (syndrome, arrival index), or maintain equivalent arrival queues. Test at most \(N/2\) disjoint pairs. If sampling, syndrome computation, and a pair test have cost \(C_{\mathrm{sample}},C_{\mathrm{syn}},C_{\mathrm{pair}}\), and exact forbidden-membership queries have cost \(C_{\mathcal F}\), total work is
\[
 O\!\left(N(C_{\mathrm{sample}}+C_{\mathrm{syn}}
                  +C_{\mathrm{pair}}+C_{\mathcal F})\right)
       +\operatorname{Sort}(N)
 \tag{7}
\]
per trial, with word and key bit lengths charged. An explicit forbidden list can instead be sorted and merged with the candidate differences, paying for reading and sorting that list. A supplied membership oracle is useful only at its stated cost. The method makes no QRAM assumption and does not hide a scan over all \(p\) syndromes or over \(\mathcal D\).

The forbidden set may come from earlier trials. Conditional on the past, the proof applies to a fresh independent batch whenever (1) remains true.

## Native signed-slice parameters

Let \(n\) be a power of two, let
\[
 2^{n/4}\le p<2^{n/4+1},\qquad
 \operatorname{ord}_p(\omega)=2n,\qquad
 \Phi(x)=\sum_{j<n}x_j\omega^j\bmod p .
\]
Use signed weight-\(k\) coefficient words,
\[
 \mathcal D=\{x\in\{0,\pm1\}^n:\|x\|^2=k\},
 \quad k=\lceil.03604n\rceil,\quad
 |\mathcal D|=2^k\binom nk ,
\]
and declare a pair close when \(\langle x,y\rangle/k>s=.06618\). Its difference has integer energy at most
\[
 U_n=\lceil2k(1-s)\rceil-1.
 \tag{8}
\]
Uniform sampling uses a uniform \(k\)-subset and independent fair signs. Combinatorial unranking and modular evaluation have polynomial bit cost. Bounded rejection for the random integer used in unranking can make its total error arbitrarily small within the confidence budget.

A signed-Johnson linear-programming certificate gives an independence bound
\[
                  A_n\le2^{(.009844+o(1))n},
 \qquad
 n^{-1}\log_2|\mathcal D|>.259871+o(1).
 \tag{9}
\]
Use the box and rational spectral checks of the [signed Johnson bound](SIGNED_JOHNSON_JOIN.md#certificate-and-paid-witness-recovery). With its multiplicities and verified eigenvalue margin, take the integer bound
\[
       A_n=\left\lceil\frac{1-s}{\epsilon}\sum_{\mathrm{box}}m_{ij}\right\rceil .
       \tag{10}
\]

The limiting Rayleigh bound exceeds .066205, and the box multiplicity entropy is below .009844. The signed-slice rate exceeds .259871. For an actual invocation, check (10), the exact inequality
\[
                     |\mathcal D|\ge4pA_n(F+1),
\]
and \(U_n\le\lfloor.067310n\rfloor\) before using these parameters. Each finite certificate applies to its tested dimension. The strict limiting inequalities show that they hold eventually, allowing \(F+1\le2^{(.000027-o(1))n}\). In particular, for one output the birthday selector uses
\[
              2^{(.129922+o(1))n}\operatorname{poly}(S)
\]
samples, classical work and storage. A finite replay samples five new differences, excluding both signs of every preceding output. [Consecutive-pair replay](../code/experiments/birthday_syndrome_search.py)

## Relevance and the remaining minimum gap

Let \(\mu=\min_{0\ne z\in L}q(z)\). Every nonzero word with \(q(z)<2\mu\) is Voronoi relevant. Indeed for \(w\in z+2L\), \(w\ne\pm z\), the nonzero vectors \((z+w)/2,(z-w)/2\) imply \(q(z)+q(w)\ge4\mu>2q(z)\). Thus \(\pm z\) are the unique shortest representatives of their parity class.

On native inputs satisfying \(\mu>.034n\), the finite cap above is strictly below \(2\mu\). Hence the selector returns a new, exact Voronoi-relevant vector outside the supplied signed forbidden set. This density promise holds for almost all native primes by the [native norm-counting bound](RELEVANT_AGREEMENT_CLOSURE.md#exponentially-many-relevant-vectors-below-twice-the-native-minimum). On other inputs the finite certificate still guarantees a nonzero ideal word through \(U_n\), but it does not establish relevance.

The probability of finding an exact minimum remains unknown, and the parity restriction can exclude a minimum completely. Equal signed weights give
\[
             q(x-y)=2k-2\langle x,y\rangle\in2\mathbb Z .
\]
Their coefficient sums have equal parity, so \(x-y\in(1-\zeta)R_n\). Since \(p\) is odd, \(L\cap(1-\zeta)R_n=(1-\zeta)L\). This selector therefore does not produce the odd primitive class and cannot find an odd-energy minimum. The unrestricted exact-SVP objective remains open.
