# Three-read modular slope menus saturate on dense sign cubes

The local binomial interpolation reads \((f(\alpha),f(\alpha^5),f(\alpha^{-3}))\) at an auxiliary split prime and uses the attainable slopes \([f(\alpha)^2:f(\alpha^5)f(\alpha^{-3})]\). It can intersect those menus across separately priced raw congruences. This note gives an input-testable saturation rule. On almost all hard native primes it applies to every covered first-shell chart in the parameter range below. It allows the input to choose its raw row, shift, residue, auxiliary prime and coordinate pins adaptively. [Local interpolation backend](LOCAL_BINOMIAL_RATIO_LISTS.md)

## A raw bin cannot be arbitrarily rare in a small raw group

Let \(G\) be a finite abelian group of size \(g\) and exponent \(e\). Consider \(s\) independently signed unit digits on any written set of unpinned coefficient positions. All other physical digits stay fixed. On this cube an arbitrary additive raw reading has the form \(r_0+\sum_i b_i\varepsilon_i\) in \(G\). Every attained raw value under uniform signs has probability at least \(2^{-(g-1)}\).

To prove this, switch to Boolean coefficients, absorbing the constant and doubling the increments. Start from the subset-sum support \(\{0\}\). Keep a column if adjoining its translated support strictly increases the current support, and skip it otherwise. There are at most \(g-1\) kept columns. Every skipped increment stabilizes the support at the time it was skipped and stabilizes all later supports. The final support is exactly the set of subset sums of the kept columns. For every assignment outside them and any attainable target, the displaced target still belongs to that support. At least one assignment to the kept columns hits it. This also gives the sharper bound \(2^{-k}\) when only \(k\) columns are needed. The argument handles composite groups, shifted raw targets and any dependence of the raw rows on the native input.

## Every reachable raw bin contains all auxiliary triples

Let \(\ell\) be odd and split, \(\alpha\in\mathbb F_\ell\) of order \(2n\), and assume \(\gcd(e,\ell)=1\). Put \(V(f)=(f(\alpha),f(\alpha^5),f(\alpha^{-3}))\). For \((A,B,C)\ne(0,0,0)\) the auxiliary part of a joint frequency at coefficient site \(j\) is

\[
                    c_j=A\alpha^j+B\alpha^{5j}+C\alpha^{-3j}.
\]

For any fixed residue \(u\), at most eight sites have \(c_j=u\), since each gives a distinct nonzero root of \(B Z^8+A Z^4-u Z^3+C\). After multiplication by nonzero \(2e\), the same statement holds. Of the \(s\ge32\) free sites, at most \(8(2s/64+1)\le s/2\) have centered residue of magnitude less than \(s/64\).

Write \(\|t\|_{\mathbb R/\mathbb Z}\) for distance to an integer. The Fourier coefficient of the joint raw and auxiliary distribution is a unit phase times a product of \(\cos(2\pi(\theta_j+c_j/\ell))\), where \(e\theta_j\) is integral. For each factor,

\[
 \|2(\theta_j+c_j/\ell)\|_{\mathbb R/\mathbb Z}
   \ \ge\ e^{-1}\|2e c_j/\ell\|_{\mathbb R/\mathbb Z},
 \qquad
 |\cos(2\pi t)|\le \exp\!\bigl(-2\|2t\|_{\mathbb R/\mathbb Z}^2\bigr).
\]

The first inequality multiplies the distance by the group exponent, and the second follows from the concavity lower bound for sine on \([0,\pi/2]\). Thus every joint Fourier coefficient with a nonzero auxiliary frequency has absolute value at most \(\exp(-\Gamma)\), where

\[
                      \Gamma=\frac{s^3}{4096e^2\ell^2} .
\]

Fourier inversion bounds the pointwise discrepancy between \(\Pr(\mathrm{raw}=r,V=v)\) and \(\Pr(\mathrm{raw}=r)/\ell^3\) by \(\exp(-\Gamma)\). The terms with zero auxiliary frequency give the latter exactly, and the other coefficients are averaged with total absolute weight at most one. Therefore

\[
             \Gamma>(g-1)\log 2+3\log\ell                                \tag{1}
\]

forces **every auxiliary triple in every reachable raw bin**. In particular the corresponding projective menu is full. This remains valid when the raw condition accepts any set including an attained bin. No assumption on how the raw rows, residue, pins, or group were selected enters the proof.

There is a wider auxiliary range when \(s\ge\gamma n\) for fixed \(\gamma>0\). Let \(H=\langle\alpha\rangle\) of size \(2n\). Write its indicator on \(\mathbb F_\ell^\times\) as the average of the multiplicative characters trivial on \(H\). For any nonzero additive frequency, the complete sums of that character applied to \(B Z^5+A Z+C Z^{-3}\), twisted by any of those multiplicative characters, are \(O(\sqrt\ell)\) with an absolute constant. The rational additive phase is nonconstant and has a pole of order at most five prime to \(\ell\), so it meets the mixed Weil hypotheses, including the principal multiplicative twist. Omitting \(Z=0\) costs at most one term when the phase has no pole there. Fourier inversion on a centered residue interval of radius \(\delta\ell\) now bounds its number of hits on \(H\) by

\[
                  2n(2\delta+1/\ell)+O(\sqrt\ell\log\ell).
\]

Here the normalized Fourier coefficients of the interval have \(\ell^1\) norm \(O(\log\ell)\), by the geometric sum bound. Choose \(\delta=\gamma/32\). For \(\ell\le n^{2-\eta}\) with fixed \(\eta>0\) and sufficiently large \(n\), the right side is less than \(s/2\). This also holds after multiplying the phase by \(2e\) since that is nonzero modulo \(\ell\). At least half the actual free positions then have centered fractional phase at least \(\delta\). Use \(\Gamma=\gamma\delta^2 n/e^2\) in (1) instead. In particular saturation holds for every such split auxiliary prime and every coprime raw group of size at most \(n^{1/3-\eta}\). The statement ranges over the split primes in the bound and makes no assumption on where the first auxiliary split prime occurs. [Cochrane and Pinner, mixed and pure additive bounds, Theorem 1.1](https://www.math.ksu.edu/~cochrane/research/stepmix.pdf)

## A safe skip before the three auxiliary registers

For a specified physical grade, literal pins and small raw group, propagate the maximum number of unpinned unit digits at each (grade, raw value) vertex of the ordinary physical tape. On choosing a digit, add one if it is an unpinned unit. For every reachable final raw value with maximum \(s\) satisfying (1), any witness to the maximum has the entire sign cube within the original grade and literal pins before applying the raw guard. At the covered raw bin every auxiliary triple is already attained by that cube. This certifies a full menu without extracting the maximizing word or running a three-auxiliary-register transfer. The extra scalar per input-reachable vertex has size \(O(\log n)\). A sufficient elementary version of (1) compares \(\Gamma\) to \(g+3\lceil\log_2\ell\rceil\) using integers.

This is also a failure certificate for the low-degree local interpolation. If all selected menus are full and \(d<\ell\) at all of them, then every coefficient of a homogeneous interpolant at a selected place \(Q\) lies in \(Q\). For the multiplicity-\(m_Q\) variant, even its order-zero equations at \(d+1\) distinct finite slopes have a unit Vandermonde determinant and force every coefficient into \(Q^{m_Q}\). If \(D=\prod_Q(NQ)^{m_Q}\), every nonzero coefficient then has normalized norm at least \(D^{1/n}\), so the Euclidean coefficient row is at least this long by Parseval and AM–GM. The measured interpolation gap is impossible. Arbitrarily many independent full menus do not change this conclusion. It concerns independently priced local probes or jointly accumulated raw groups satisfying the size hypothesis. A large raw group, a common characteristic, or a sign-sensitive guard that cuts the cube can escape.

## Dense original native inputs

For the hard range \(2^{n/4}\le p<2^{1+n/4}\), \(p\equiv1\pmod{2n}\), the coefficient minimum is through \(B=.067310n\) for all sufficiently large dyadic \(n\). Almost every such prime has more than \(n/128\) unit sites on **every nonzero native word** through this cap, for every admissible root. To see this, use the weighted coefficient generating function at \(z=2/5\). The nonunit contribution is at most

\[
        T=1+\frac{2 z^4}{1-z^5}=\frac{3253}{3093},\qquad \log_2T<.073.
\]

The bound uses gaps at least five between successive squares from \(2^2\), and the logarithm inequality follows by taking the thousandth power. With at most \(n/128\) unit sites, the number of physical words through the cap is at most

\[
 z^{-B}T^n \sum_{j\le n/128}\binom nj
          \ <\ (n+1)2^{(.234)n}.
\]

This uses \(2z<1\), \(\log_2(5/2)<4/3\), and \(\binom nj\le (\mathrm e n/j)^j\le2^{9n/128}\) in the given range. A nonzero word has norm at most \(B^{n/2}\), so accounts for at most \(O(\log n)\) hard primes. The hard interval contains \(\gg 2^{n/4}/n^2\) split primes by Siegel–Walfisz. The exceptional fraction is exponentially small. [Unconditional native cap](SIGNED_JOHNSON_JOIN.md) · [Prime counting in the native interval](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

For each other input and every minimum, a chart with \(o(n)\) pinned digits leaves \(s\ge n/256\) unit positions for that word. The raw bin of the word is reachable on its sign cube. Thus, for fixed \(\eta>0\), every covered local menu at split \(\ell\le n^{2-\eta}\) and every coprime raw group of size up to \(n^{1/3-\eta}\) is full for sufficiently large \(n\). The choices of p-dependent centered rows, raw moduli, carries and orientation can differ across probes. This rules out a large small-register range for the local-list scheme on actual first shells. Whether a larger affordable raw group or a different joint guard yields a useful menu remains open.

## Exact minimum-shell replay

At \(n=16,p=1339595329,\omega=883076943\), a native word has energy 15 and fifteen unit coefficients. Exact sphere search in the original input basis excludes all smaller energies in 77 visited nodes. The input was found by scanning split prime divisors of norms of random ternary words, then verifying the native minimum. After pinning digit zero to \(+1\), its sign cube has 14 free signs and 16,384 exact-grade physical words. Audit five input-centered raw rows from multipliers \(1,2,3,5,7\), using each row's actual raw carry on the certified word. At all 16 places above 97, every menu is the full 98 slopes for each of raw primes \(2,3,5,7,11,13,17,19\). Above 193 the same holds for raw primes \(2,3,5,7\), and above 257 for \(2,3,5\). These are 1,200 exact full menus. The finite audit supplies the minimum to define its sign cube and tests the obstruction inside that cube. It uses no asymptotic approximation. [Exact replay](../code/experiments/saturated_binomial_slope_menus.py)
