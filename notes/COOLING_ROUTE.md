Sequential energy filters do not by themselves implement the missing
metric-dependent sample source. Their normalization can be calculated
exactly, even if every individual filtering stage has constant success
probability. This concerns filters without intervening redistribution of
energy; it is not a lower bound for quantum annealing or exact SVP.

Let \(\Omega\) be a finite set of nonzero lattice points, let \(E(x)\)
be their integral energies, and let \(m=\min_{x\in\Omega}E(x)\).
Give the filter the favorable extra information \(m\). For any initial
probability distribution \(p_0\), a cooling step of parameter
\(0<t\le1\) has successful Kraus operator
\[
F_t|x\rangle=t^{(E(x)-m)/2}|x\rangle.
\tag{1}
\]
This is a contraction. For arbitrary parameters \(t_1,\ldots,t_N\),
\[
F_{t_N}\cdots F_{t_1}=F_T,\qquad T=\prod_i t_i.
\tag{2}
\]
The same identity holds for the accepted point probabilities without a
coherent initial state. Set
\[
Z(T)=\sum_xp_0(x)T^{E(x)-m},\qquad
p_*=\sum_{E(x)=m}p_0(x).
\]
The total acceptance probability and conditional shortest probability are
\[
p_{\rm acc}=Z(T),\qquad
\Pr[E=m\mid\mathrm{accept}]=p_*/Z(T),\qquad
\boxed{\Pr[\mathrm{accept}\ \&\ E=m]=p_*.}
\tag{3}
\]
For a certified lower bound \(a<m\) instead, the final joint shortest
probability is \(p_*T^{m-a}\le p_*\). Thus even the optimal energy
shift does not increase the successful shortest weight before
amplification. The conditional distribution can nevertheless approach
the shortest shell arbitrarily closely.

Writing \(Z_i\) for successive unnormalized masses, the conditional
stage probabilities telescope:
\[
\prod_{i=0}^{N-1}\frac{Z_{i+1}}{Z_i}=\frac{Z_N}{Z_0}.
\tag{4}
\]
Replacing every stage by an idealized amplitude-amplification call with
normalization cost \(1/\sqrt{Z_{i+1}/Z_i}\) leaves the product
normalization factor \(\sqrt{Z_0/Z_N}\). This is accounting for that
recursive implementation, not a general lower bound on algorithms using
reflections, measurements, or other mixing operations. A procedure that
uses additional reflections to reuse intermediate states needs its own
construction and cost proof.

**An exact family within the target class.** Take ring rank one,
\(L=\mathbb Z[\zeta_{2n}]\) with its standard coefficient metric,
\(n\ge2\) a power of two, and
\(\Omega=\{-1,0,1\}^n\setminus\{0\}\). Its true lattice minimum is
one, and \(\lambda_1((1-J)L)^2=2\). Use the initial probability
proportional to \(2^{-E(x)}\), so
\[
Z_0=2^n-1,\qquad p_*=\frac{n}{2^n-1}.
\tag{5}
\]
Let \(r=1-1/(2n)\) and successively filter by
\(r^{E(x)-1}\). Each point has \(1\le E(x)\le n\), hence each
conditional filtering probability satisfies
\[
p_i\ge r^{n-1}\ge1-\frac{n-1}{2n}>\frac12.
\tag{6}
\]
After \(N=O(n\log(n+1))\) stages, the effective Gaussian parameter
\(t_N=\tfrac12r^N\) first falls below \(1/(16n)\). At that point
the conditional shortest probability exceeds \(9/10\), while the
joint accepted shortest probability is still exactly (5), exponentially
small in the degree. Constant stage probabilities have not established
a quasipolynomial end-to-end sampler.

The stage count has the explicit upper bound
\(N\le2n\lceil\log_2(8n)\rceil\): Bernoulli's inequality applied to
\((1-r)/r\) gives \(r^{2n}<1/2\).

This same lattice has an efficient fresh low-temperature sampler:
prepare independent ternary coordinates with weights
\(1,t_N,t_N\). The shortest probability is
\[
\frac{2nt_N}{(1+2t_N)^n}>\frac1{16}.
\tag{7}
\]
For completeness, minimality of \(N\) gives
\(3/(64n)<t_N\le1/(16n)\). With \(u=2t_N\), the elementary bound
\((1+u)^n\le1/(1-nu)\le8/7\) gives a lower bound
\((3/32)(7/8)=21/256>1/16\) in (7). For conditional accuracy,
expansion and \(\binom nk\le n^k/k!\) show that
\(((1+2t_N)^n-1)/(2nt_N)\) is at most
\(\sum_{k\ge1}(1/8)^{k-1}/k!\le1+1/14<10/9\).
The bound \(1+1/14\) follows from \(k!\ge2\) for \(k\ge2\).
Thus the exponential loss in (5) belongs to the specified cooling
implementation, rather than to this lattice or to low-temperature
sampling in general. The fresh sampler uses the visible product
structure. Producing a suitable replacement for arbitrary invariant
integral metrics and nonfree modules remains the research problem.

The algebraic normalization identities are checked in
[GibbsCooling.lean](../formalization/GibbsCooling.lean), with the seven named lemmas
recorded in the [axiom audit](../formalization/cooling_audit.json).
Replay with `python3 lean/audit.py`. The finite experiment
[gibbs_cooling.py](../code/experiments/gibbs_cooling.py) uses exact rational
arithmetic and records the stage probabilities, final conditional
accuracy, unchanged joint shortest mass, and the fresh-sampler mass.
Neither check supplies the full metric-dependent factory in
[SMALL_MODULUS_RECOVERY.md](SMALL_MODULUS_RECOVERY.md).
