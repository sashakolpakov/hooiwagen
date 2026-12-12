# A logarithmic price for complete modular orbits

Alexander Kolpakov

Let \(m\) be odd, \(n\ge2\) dyadic and \(\xi^n=-1\bmod m\). Write \([z]_m\) for the centered integer representative. The unary cyclic numerator has nonzero-label objective
\[
   T(t)=\sum_{j=0}^{n-1}[\xi^j t]_m^2,\qquad 0\ne t\bmod m.
\]
For homogeneous SVP also compare the zero-label axis grade \(m^2\). The [same-rank reduction](SAME_RANK_CYCLIC_CUBE.md) places a minimum below the axes. We derive a polynomial-bit lower bound, test attainment with word recovery, and count the candidates left by its threshold version. Composite moduli and nonunit labels are included.

## The orbit inequality

Choose \(S=|[\xi^e]_m|\ge2\), so \(S\le(m-1)/2\). At positive centered magnitude \(v\), put \(x=Sv,\ y=|[Sv]_m|\). Since \(S\) is a unit, \(1\le y\le x\). Call \(x>y\) a wrap. Then \(x+y\ge m\). Define
\[
 R=\min_{\text{wraps}}\frac{x^2-y^2}{\log(x/y)},\qquad
 F(v)=\frac{R\log v-v^2}{S^2-1},\qquad
 \eta=\frac{R\log S}{S^2-1}.
\]
Every orbit has a wrap since iteration permutes its magnitudes and unwrapped magnitudes grow by \(S\). Every step satisfies \(v^2+F(y)-F(v)\ge\eta\). Multiplying its slack by \(S^2-1\) gives \(x^2-y^2-R\log(x/y)\), including zero on an unwrapped step. Increasing \(R\) violates the inequality at an attaining wrap. Summing over all \(n\) phases gives \(T(t)\ge n\eta\), since multiplication by \(S=\pm\xi^e\bmod m\) permutes their multiset of magnitudes. Even strides and each unit-scaled track have the same bound.

For \(s=x/y>1\) the two inequalities \(y\ge1,\ x+y\ge m\) give
\[
 \frac{x^2-y^2}{\log s}\ge
 \max\left\{\frac{s^2-1}{\log s},\frac{m^2(s-1)}{(s+1)\log s}\right\}
 \ge\frac{(m-1)^2-1}{\log(m-1)} .
\]
The first function increases and the second decreases. The latter assertion follows by differentiating \(\tanh(z/2)/z\) at \(z=\log s>0\). The functions meet at \(s=m-1\). For \(m=S^n+1,\ \xi=S\), the orbit of 1 has \(n-1\) unwrapped steps and one wrap from \(v=S^{n-1}\) to magnitude 1. Thus \(\min T=\sum_{j=0}^{n-1}S^{2j}\). Every winning orbit must contain this unique positive wrap and hence is the signed orbit of 1. This supplies a short certificate even for \(S=2^n\), where modular interval tests with affine prices on their joint addresses require \(\Omega(\sqrt n)\) tests. Earlier binomial ideal methods also recover this word. [Interval-test bound](MONIC_MODULAR_INTERVAL_POTENTIAL_GAP.md) · [Binomial ideal algorithm](ACQUIRING_SPLIT_BINOMIAL_RECIPROCAL_IDEALS.md)

The price extends to every retained edge of the unary guarded monic compiler when its predecessor is \(u\equiv\pm Sv\bmod m\). The guard forces the local equations and \(q(u,v)=(\alpha-K)v^2+Ku^2\) even at uncentered heights. Set \(p(v)=\alpha F(|[v]_m|)-Kv^2\), taking \(F(0)=0\) for the zero residue. Then \(q+p(u)-p(v)\ge\alpha\eta\) by \(v^2\ge[v]_m^2\). When the residue is zero the graph excludes height zero, and both endpoints are multiples of \(m\), so the corrected price is at least \(\alpha m^2\). Indeed \(\eta\le(m-1)^2/4\) by summation on any centered orbit. Other strides give a bound on full orbit energy. [Local guard and energy identity](MONIC_BOUNDARY_POTENTIALS.md#an-optimal-potential-evaluated-on-one-named-height)

## Computing the sharp price and checking attainment

Group wrapped values by the nearest integer \(k\ge1\) to \(x/m\). In the lower half of each bucket \(x+y=km\). The ratio is \((km)^2(s-1)/((s+1)\log s)\) and increases with \(y\). In its upper half \(x-y=km\), and
\[
     (x^2-y^2)/\log(x/y)=2\int_0^1 x^{2z}y^{2(1-z)}\,dz
\]
increases with \(y\) there too. Thus only the integer inputs nearest to \(km/S\) from each side are needed. Clip these to \(1\le v\le(m-1)/2\), check the bucket and wrap conditions, and remove duplicates. Strict monotonicity retains every minimizer.

In bucket \(k=1\) an admissible candidate lies within distance \(S/2\) of \(m\) in the \(x\)-coordinate. For \(S=2\) take \(v=(m-1)/2\), and for \(S\ge3\) round \(m/S\). It has \(3m/4\le x\le5m/4,\ 1\le y\le m/4\), and ratio at most \(2x^2<4m^2\). For \(k\ge2\) the ratio is at least \(k(k-1)m^2/(2\log m)\) by \(x\ge(k-1/2)m,\ y\le m/2,\ x/y<m^2\). Checking \(1\le k\le4+4\lceil\sqrt{\lceil\log_2 m\rceil}\rceil\) finds \(R\) and all its minimizing heights. Comparing two candidate ratios takes the sign of \(N_1\log(x_2/y_2)-N_2\log(x_1/y_1)\), where \(N_i=x_i^2-y_i^2\). Comparing the implied bound to an integer grade uses the base \(S\) as well. All exponents have polynomial bit length. Product-of-powers comparison with a fixed number of bases, including equality, takes deterministic polynomial bit time. [Etessami, Stewart and Yannakakis](https://arxiv.org/abs/1304.5429)

At equality all slacks vanish. Since every orbit has a wrap, some phase has magnitude on the computed list. Evaluate \(T\) at every listed magnitude and compare it to \(n\eta\). This returns an actual shortest word or certifies that the bound is strict. For several tracks attainment of the sum of their bounds forces equality on each track. A first-track magnitude gives a label by inverting the unit track multiplier. Trying all \(1\le e<n\) costs polynomially many bit operations.

## Selection using a cap

The exact sums on an orbit are
\[
   \sum_j(x_j^2-y_j^2)=(S^2-1)T(t),\qquad
   \sum_j\log(x_j/y_j)=n\log S.
\]
Their quotient is a weighted average of wrap ratios, with weights \(\log(x_j/y_j)>0\). Thus every orbit through grade \(B\) has a wrapped magnitude satisfying
\[
       (n\log S)(x^2-y^2)\le (S^2-1)B\log(x/y).                 \tag{1}
\]
Repricing whole orbits at all qualifying heights gives a complete search. Within a named bucket and side the qualifying heights form an interval extending from the nearest admissible input to \(km/S\). Binary search finds the other endpoint by exact log comparisons. A safe bucket limit is the lesser of \(\lceil S/2\rceil\) and \(2+\lceil\sqrt{4 S^2 B\lceil\log_2 m\rceil/n}\,/m\rceil\), by the large-bucket bound and \(\log S\ge\log 2\). Charge every bucket and repriced height. One may double caps up to an incumbent and stop at the first successful cap, retaining the cheapest verified word in that pass.

There is also a positive selection rule independent of the log threshold. Choose \(G=\max_{0\le j<n}|[\xi^j]_m|\). For every winning orbit its least magnitude \(y\) satisfies \(y^2\le \min T/n\le T(1)/n<G^2\), since label 1 has magnitude 1 at the first phase and \(G>1\). Its \(G\)-predecessor \(v\) in that orbit obeys \(Gv=km\pm y\). Necessarily \(k\ge1\), and \(y<G\) puts \(v\) at one of the two integers nearest to \(km/G\) from either side. Thus **one acquired stride and at most two candidates per bucket cover every shortest orbit**, even when the sharp bound is strict. Testing all \(k\le\lceil G/2\rceil\) costs \(O(G)\) complete word evaluations. The \(O(\sqrt{\log m})\) buckets sufficient for the price can miss every shortest word.

For the latter issue take \(A\ge4\) with \(A=1\bmod3\), \(B'=A+3,\ m=A^2+(B')^2,\ n=2,\ S=(m-2A-3)/3\). The relations

The degree-eight example excludes **every** price of the shape \(\kappa\log v+\theta v^2\) for every stride, with both real coefficients freely chosen. A price attaining \(3977/8\) must have equality at every step on the winning heights. For an odd stride these heights are a single cycle. With \(\kappa\ne0\), all successive logarithms \(\log(y/v)\) belong to the rational span of \(1/\kappa\) and \(\theta/\kappa\), by the edge equalities and the rational grade. Telescoping shows the same for all log ratios of winning heights to 10. But \(17/10,23/10,39/10\) are multiplicatively independent, by the valuations at 17, 23 and 13. With \(\kappa=0,\theta\ne0\), equality would make \(y^2\) a fixed real affine function of \(v^2\), which has no periodic orbit of eight distinct real values. The case \(\kappa=\theta=0\) would force all heights to have equal square. For an even stride each constituent orbit has length dividing four. Its sum of integer squares cannot equal its length times \(3977/8\). Thus changing the rational representative or choosing both coefficients after seeing the winner does not give a tight scalar logarithmic certificate here. [Polynomial-bit pricing for a supplied rational representation](RATIONAL_LOGARITHMIC_CYCLE_PRICES.md)
\[
    SA=\tfrac{A-1}{3}m+B',\qquad SB'=\tfrac{A+2}{3}m-A
\]
give \(S^2=-1\bmod m\), since \(\gcd(A,m)=1\). The index-\(m\) lattice \(v_2=Sv_1\bmod m\) has orthogonal basis \((A,B'),(-B',A)\) of common squared length \(m\). The only winning magnitudes are \(A,B'\), with \(k=(A-1)/3,(A+2)/3\). At \(A=100\), the modulus is 20609, \(S=6802\), and indices 33 and 34 exceed the small-bucket cutoff 20. Planar Gauss reduction solves the example in polynomial bit time. At \(n=8,\ m=97,\ S=8\), even the full nearest-integer menu for this particular stride consists of \(12,13,24,25,36,37,48\) and misses the unique winning signed orbit with magnitudes \(10,17,39,21,26,14,15,23\), of grade 3977. The largest-stride rule allows a different stride.

## Surviving orbits at the true grade

There are polynomial-bit unary inputs where (1) admits superquasipolynomially many distinct full orbits at the true first grade, allowing any choice of stride. Let \(P=2^{n^2}\), choose \(p\in[P,2P]\) prime with \(p=1\bmod 2n\), and take \(\xi\) of order \(2n\). Except for \(O(nP^{1/4})\) primes in the band, no integer \(2\le a\le(2P)^{1/4}\) has \(a^{2n}=1\bmod p\). Each \(a^{2n}-1\) has \(O(n)\) possible prime factors in the band. Siegel–Walfisz gives \(\gg P/(n\log P)\) split primes for these moduli. Thus one may require every \(S=|[\xi^e]_p|,\ 1\le e<n\), to exceed \(p^{1/4}\). [Split-prime estimate used in this setting](GAUSSIAN_TWO_RATIO_SELECTOR.md)

The true unary grade \(B_*=\min_{t\ne0}T(t)\) obeys \(B_*\ge p^{2-2/n}\). The polynomial with coefficients \([\xi^j t]_p\) vanishes at all but one of the split roots of \(X^n+1\bmod p\), and is nonzero in the cyclotomic field. Its norm is a nonzero multiple of \(p^{n-1}\). Apply AM–GM to its squared conjugate magnitudes and Parseval in the power basis. We also have \(B_*<p^2\) for large \(n\), since Minkowski's theorem on a cube in the index-\(p^{n-1}\) numerator lattice gives a nonzero vector of squared norm at most \(n p^{2-2/n}\). [Norm and lattice details](GAUSSIAN_PROBES_ON_DENSE_TRAJECTORIES.md)

Take every integer in
\[
                 p^{3/4}<v\le\frac{p^{1-1/n}}{\sqrt{4n\log p}}.
\]
It is a positive centered magnitude for large \(n\), and wraps for every listed \(S\). The integral formula gives \((x^2-y^2)/\log(x/y)\le2S^2v^2\). Its scaled value \(n\log S/(S^2-1)\) times this bound is strictly less than \(B_*\), since \(2S^2/(S^2-1)\le8/3<4\). All these \(v\) pass (1) at the true cap simultaneously for every stride. Each signed orbit accounts for at most \(2n\) of them. Thus there are \(\Omega(p^{1-1/n}/(n\sqrt{n\log p}))\) distinct surviving orbits. This count concerns explicit completion of the threshold candidates. A computation that uses their other phase values before listing them could have a different cost.

A stronger joint check enforces nearest-index membership on every phase and every stride, together with (1) on any prescribed \(b\le(1-\delta)n\) phases for a fixed \(\delta>0\). In the prime selection above exclude all \(2\le a\le2P/n^6\). This removes \(O(P/n^5)\) primes, compared with \(\gg P/n^3\) available, and ensures \(S>p/n^6\) for every stride. Put \(h=p^{1-1/n}/\sqrt{4n\log p}\). Use a box of side length \(h\) on each selected phase and \(p/(2n^6)\) on each other phase. For large \(n\), \(h<p/(2n^6)\). Averaging the number of numerator lattice points over translates of this box and subtracting one point from every point in an attaining translate gives at least
\[
       \frac{p^{1-b/n}}{(4n\log p)^{b/2}(2n^6)^{n-b}}
\]
distinct centered words with absolute coordinates bounded by the stated side lengths. The determinant is \(p^{n-1}\); the labels are distinct because all differences from the common anchor are centered. Removing words with any magnitude at most \(n^6\) discards at most \(n(2n^6+1)\) labels, since a coordinate determines the label.

Every remaining word wraps everywhere for every stride: \(Sv>p\). At each wrap \(y\le p/(2n^6)<S/2\), so \(v\) is even the *unique nearest integer* to \(kp/S\). At each of the \(b\) chosen phases every stride also passes the strict true-cap inequality (1) by \(v\le h\). These are tests on one common physical word. Even after dividing by \(2n\) for rotations, the survivor count is \(p^{\delta}\exp[-O(n\log n)]\) or larger, hence superquasipolynomial in \(n\) with polynomial written input size. The test on a prescribed subset of phases does not constrain the sum of squares of the other phases. The lower bound does not apply to an adaptive optimizer that uses that sum directly.

Dividing candidates by their ordinary coefficient gcd also leaves many directions. The box words have norm at most \(p/(2n^{11/2})\). Each real line meets the numerator lattice in a one-dimensional lattice of spacing at least \(p^{1-1/n}\), by the same norm bound and the zero-label axis bound. At most \(1+p^{1/n}/n^{11/2}\) box words lie on any such line. Dividing therefore still leaves \(p^{\delta-1/n}\exp[-O(n\log n)]\) distinct lines. The gcd is prime to \(p\), so the divided word belongs to the numerator. For comparison there are at most \(3^n-1\) shortest words, by injection of the first shell and zero into the quotient by three times the lattice. On a line containing a shortest word all centered words have norm at most \(p\sqrt n/2\), so there are at most \(1+\sqrt n\,p^{1/n}\) such words on it. Hence even sampling uniformly from passing labels and then dividing by the gcd has success probability at most \(p^{-\delta+o(1)}\). This estimate is for the stated uniform law.

The sharp-price computation was also checked by direct enumeration for all 357 legal triples with odd \(5\le m\le513,\ 2\le S\le(m-1)/2,\ n\in\{2,4,\ldots,256\}\) and \(S^n=-1\bmod m\). The sharp bound attained the true grade in 14 cases and was strict in 343. In all cases the small bucket list contained every minimizing wrap ratio. The finite check supports the acquisition calculation; the polynomial bit and survivor bounds above are proved independently.
