# Choosing forecasts for split prime evaluations

Alexander Kolpakov

Take the coefficient lattice \(L\subset R^r\), \(R=\mathbb Z[\zeta_{2n}]\), and a specified squared coefficient cap \(B\ge1\). The split-site decoder recovers each word with sufficient weighted agreement and then checks its membership and energy. The choice of the tables can depend on the whole written lattice. Here we quantify what information such a choice uses in two particular models. [Local peak decoder and its strict threshold (1)](JOINT_LOCAL_CAYLEY_PEAK_RECOVERY.md)

## Independent uniform forecasts

For each selected split prime \(p\le P\) and each of its \(n\) embeddings, forecast at most \(l\) independent-of-the-word, uniformly located nonzero orbits of \(\mu_{2n}\) in \(\mathbb F_p^\times\). Draw the table independently across sites. Uniform random subsets of the orbits within a site also work. For a fixed bounded word, let \(S\) be the sum of \((\log p)/n\) over its matching sites. The probability of a hit on a nonzero reading is at most \(2nl/(p-1)\); a zero cannot match. Summing over \(p=1+2nj\) gives
\[
 \mathbb E S\ \le\ 2nl\sum_p\frac{\log p}{p-1}
 \ \le\ l\log P\,(1+\log P).
\]
Each independent summand is bounded by \(a=(\log P)/n\). The exponential moment bound for bounded Bernoulli sums gives \(\Pr[S\ge T]\le(e\mathbb E S/T)^{T/a}\) for \(T>\mathbb E S\). In the sufficient LLL test of degree \(k\ge l\), the threshold is at least \((n(k+1)-1)\log 2/4+(k/2)\log A\), where the stated archimedean bound has \(A\ge B^n\). For \(P\le n^C\), fixed \(C\), and sufficiently large \(n\), these estimates give
\[
 \Pr[\text{the word passes the sufficient test}]
 \ \le\ \exp[-\Omega_C(kn^2(1+\log B))].
\]
Indeed \(T/\mathbb E S\gg_C n(1+\log B)/(\log n)^2\), and \(T/a\gg_C kn^2(1+\log B)/\log n\). At fixed rank, summing over all \((1+2\sqrt B)^{rn}\) possible coefficient words still leaves an exponentially small probability. The conclusion includes quasipolynomially many fresh independent trials. It concerns the sufficient agreement test; other extraction rules or site distributions selected using the source have different hypotheses.

## Correlated forecasts and an input-only comparison

Set \(r=2,\ m=2n,\ T_0=10n\). For each \(h\in R\) with coefficients zero or one, form
\[
  L_h=R(h,m)+R(T_0,0)\ \subset R^2.
\]
Keep the ordinary coefficient metric, index \(d=(m T_0)^n\), and cap \(B=m^2+n\) fixed across the family. For an input word \((hz+T_0v,mz)\), any \(z\) with squared coefficient length at least two gives cost at least \(2m^2>B\). If \(z=0\), a nonzero word costs at least \(T_0^2>B\). For a signed root \(z\), the unique closest lift of \(hz\) modulo \(T_0R\) is \(hz\), by coefficient centering. Every other lift has a coefficient of absolute value at least \(T_0-1\), so also exceeds the cap. Thus the capped nonzero words are exactly the signed rotations of \((h,m)\). In particular the \(2^n\) winning \(K\)-lines are all different.

Hold the balanced radix \(H\), prime sets and local tables fixed as \(h\) varies. For each table bank run the degree \(k\) LLL decoder through factorization before checking source membership. These steps depend only on the data held fixed and produce at most \(k\) powered values. Every shortest rotation for \(h\) has powered reading \(z_h=(h+Hm)^{2n}\). If \(z_h=z_{h'}\), the packed readings differ by a signed rotation. Balanced unpacking commutes with such rotations on the capped words. The common second coordinate \(m\) then forces the rotation to be the identity, and \(h=h'\). Hence any \(N_0\) such banks can achieve their sufficient agreement guarantee for at most \(kN_0\) values of \(h\). The forecasts may have arbitrary correlations among primes and embeddings within these banks. For randomized banks independent of \(h\), the corresponding average success probability on uniform \(h\) is at most \(kN_0/2^n\). This bounds complete prespecified menus. A Gram-dependent choice of a new table after inspecting an unsuccessful candidate can depend on \(h\).

The words can in fact be acquired on this family from an arbitrary ordinary basis written in the ambient coefficient chart. Solve the integral equation fixing the second coordinate to \(m\) by Hermite or Smith form. Center the first coordinate of any solution coefficientwise modulo \(T_0\); this recovers \(h\). The tests above certify all resulting physical minima. The native basis of generators used to define \(L_h\) need not be supplied. The projected generator, scalar kernel and coset distance can also be checked from that ambient basis. This is a polynomial-bit calculation even when the given lattice basis is scrambled.

At any split site one can now forecast the orbit of the actual packed value of \((h,m)\). For its nonzero packed value \(a_h\), primes dividing \(N(a_h)\) can be skipped to ensure full nonzero agreement. Their number is at most \(\log_2|N(a_h)|\), of polynomial bit cost here. Alternatively the total normalized agreement weight lost at zero sites is at most \(\log|N(a_h)|/n\). Independent pencils implement precisely these forecasts as physical quotient peaks, including at rank two. The agreement on this family is acquired from the input in polynomial time. [Programming arbitrary nonzero forecasts at fixed rank](CAYLEY_PEAK_AGREEMENT_DEGREE.md#independent-forecasts-can-be-implemented-by-actual-pencils)

The family separates the two access conditions at the same dimension, index and cap. A projected lift and a scalar kernel give a direct source-dependent rule here. Exact completion in an arbitrary projected ideal with its inherited metric remains a separate cost. [Correlated Schur fibers](../../SCHUR_FIBER_RADIUS.md)
