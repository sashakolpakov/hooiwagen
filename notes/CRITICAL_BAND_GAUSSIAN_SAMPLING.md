# Gaussian sampling on the critical width-one band

Let \(n\ge8\) be a power of two, \(B=2^n\), and let \(A\) be the smallest odd integer at least \(2B\cos(\pi/n)+1\). Write \(J\) for the signed cyclic shift, \(G=AI-B(J+J^{\mathsf T})\), and \(q(x)=x^{\mathsf T}Gx\). Use the determinant-one lattice \(\Lambda=(\mathbb Z^n,G/g)\), where \(g=(\det G)^{1/n}\) scales squared lengths. Put \(H=A/g\), \(R=2B/g\), \(S=\{x:q(x)\le 2B\}\), and \(t=10(\log_2 n+2)\). Then
\[
 H<R\le 32/3,\qquad |S|\le (3/2)e^{\pi R t^2}.
\]
Indeed the determinant bound is \(g\ge 3B/16\). The irreducible isometry \(J\) makes the normalized lattice stable, since it preserves the unique first canonical filtration subspace. The reverse Minkowski theorem gives \(\sum_{x\in\Lambda}\exp(-\pi t^2\|x\|^2)\le3/2\), yielding the count. The unit coefficient vector has energy \(A<2B\), so \(S\) contains the whole first shell. [Determinant bound and stability proof](CRITICAL_BAND_BLOCK_PRICE.md) · [Regev–Stephens-Davidowitz, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## Width and the probability of returning any short vector

For a center \(u\in\Lambda\otimes\mathbb R\), sample \(x\in\Lambda\) with probability \(\exp(-\pi\|x-u\|^2/s^2)/\rho_s(\Lambda-u)\), where the denominator sums these weights. For every center and every \(s>0\),
\[
 \Pr[x\in S]\le \min\!\left(1,\frac{(3/2)e^{\pi R t^2}}{(1+2e^{-\pi H/s^2})^{n/2}}\right).                                  \tag{1}
\]
The vectors \(v_j=e_{2j}\) (zero-based coordinates, \(0\le j<n/2\)) are mutually orthogonal in \(G/g\) and have squared length \(H\). For each fixed \(x\), compare its weight with the **sum** of the weights of \(x+\sum_j\epsilon_jv_j\) for \(\epsilon_j\in\{-1,0,1\}\). These are distinct lattice points. The ratio factors as
\[
 \prod_j\left(1+2e^{-\pi H/s^2}\cosh(2\pi\langle x-u,v_j\rangle/s^2)\right)
 \ \ge\ (1+2e^{-\pi H/s^2})^{n/2}.
\]
The sum is at most the full normalizer, so this bounds the probability of each individual atom. Summing over \(S\) proves (1). Isometric presentations have the same bound, including presentations in which the coefficient axes have not been recovered.

For every constant \(c>0\), widths \(s\ge c\) give success probability \(e^{-\Omega_c(n)}\). More generally, for each fixed \(0<\epsilon<1\), widths satisfying \(\pi H/s^2\le(1-\epsilon)\ln n\) give probability \(e^{-\Omega(n^\epsilon)}\) for sufficiently large \(n\). Both follow by comparing \(n\log(1+2e^{-\pi H/s^2})/2\) against \(O(\log^2 n)\). The bound holds conditionally after any history used to choose the next center and width. Thus \(T\) draws have probability at most \(T\) times the one-draw bound whenever every selected width obeys the same condition. A conditional total variation error of at most \(\delta\) per draw adds at most \(T\delta\).

In particular, the exponential bound applies at every smoothing width for fixed \(0<\epsilon_0<1\). In this normalization the condition is \(\rho_{1/s}(\Lambda^*)\le1+\epsilon_0\). Poisson summation gives \(1\le\rho_s(\Lambda)=s^n\rho_{1/s}(\Lambda^*)\le s^n(1+\epsilon_0)\), hence \(s\ge(1+\epsilon_0)^{-1/n}\). The estimate (1) already accounts for off-lattice centers.

A coherently prepared state with the specified measurement distribution has the same single-measurement probability. Repeated ordinary amplitude amplification of a state whose weight on \(S\) is \(p_S\) uses order \(p_S^{-1/2}\) state preparations for constant success, so this particular use of coherence retains the superquasipolynomial cost in the displayed regimes. This argument concerns reading or amplifying a short output directly. Quantum use of the state or its preparation circuit for other observables, classical combinations of long sampled vectors, and anisotropic distributions are outside its scope.

## A sufficient narrow sampler

At center zero and width \(s=1/t\), each individual \(w\in S\) has probability at least \(p_*=(2/3)e^{-\pi R t^2}\), again by reverse Minkowski. Thus \(\lceil p_*^{-1}\log(1/\delta)\rceil\) independent draws contain a fixed shortest vector with probability at least \(1-\delta\). Evaluating \(q\) exactly on each output and retaining the shortest nonzero one gives bounded-error exact SVP. To list the whole ball with the same confidence, use \(\lceil p_*^{-1}\log(1/(p_*\delta))\rceil\) draws, since \(|S|\le p_*^{-1}\). One can replace \(R\) by \(32/3\) in the sample budget. If an approximate sampler is used, conditional error \(\le p_*/2\) suffices upon doubling this budget.

This is a quasipolynomial **sample** bound. A quasipolynomial-time implementation at the stated narrow width would give the corresponding running-time theorem. A rational squared width in the unnormalized metric also suffices: take \(\lfloor g\rfloor/t^2\), computable by an integer root of \(\det G\). Since \(g\ge3B/16>2\), the corresponding normalized squared width lies between \(1/(2t^2)\) and \(1/t^2\). The same proof replaces \(R\) by \(2R\) in \(p_*\). The confidence bound applies to the true numerical minimum even when several orbits tie, and does not provide a deterministic stopping certificate.

## Exact determinant-ratio check

The ordinary Gram replay enumerates each complete first shell at \(n=8,16,32\). It computes \(\lfloor 10^6\mu/g\rfloor\) by integer powering and an integer root, and obtains \(|N_K(x)|\) for every minimizer from its resultant with \(X^n+1\).

| \(n\) | \(\mu\) | First shell size | \(\lfloor 10^6\mu/g\rfloor\) | \(\lvert N_K(x)\rvert\) |
| ---: | ---: | ---: | ---: | ---: |
| 8 | 167 | 16 | 1220662 | 1 |
| 16 | 56502 | 32 | 2058708 | 4 |
| 32 | 3493181114 | 64 | 2270883 | 2 |

The last two exact ratios exceed the sufficient determinant-ratio threshold \(1.73345844\ldots\) for the existing Hermitian trace decoder. The small algebraic norms are observations on these three finite shells. [Exact GP replay](../code/experiments/acoustic_first_shell.gp) · [Trace decoder and its hypotheses](TRACE_BOUND_EXACT_SVP.md)
