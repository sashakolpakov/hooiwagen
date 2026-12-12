# Named midpoint fibers from a parity pattern

Let \(P\subset\mathbb Z^n\) be the kernel of odd-prime evaluation \(\sigma\), and let \(\mu\) be its least positive squared length. The parity pattern of a target controls how small an ordinary integral anchor fiber can be. A sparse-parity target permits an input-generated list of queries at about one quarter of its squared length. On almost every prime in the hard band, parity support is instead linear on the first shell. [Complete fibers and anchor transport](ORBIT_HULL_ANCHOR_TRANSPORT.md)

## Integer midpoint cost

For any integer word \(f\), let \(o(f)\) count its odd coordinates. An integral anchor \(u\) and its partner \(u-f\) satisfy
\[
   \max(q(u),q(u-f))
      ={q(f)\over4}+q(u-f/2)+|\langle f,u-f/2\rangle|
      \ \ge\ {q(f)+o(f)\over4}.
\]
Round each even coordinate of \(f/2\) exactly. On the odd coordinates the rounding errors are independently \(\pm1/2\). Choose signs greedily against the current scalar product. The final scalar product has magnitude at most \(\max_i |f_i|/2\), so this gives an integral anchor with common cap at most
\[
                     {q(f)+o(f)\over4}+\frac{\max_i|f_i|}{2}.
\]
All these anchors and partners lie in one native fiber when \(f\in P\). The rounding argument describes the best scale once a target is known. The following construction eliminates the need for its unknown signs under a parity sparsity promise.

## Input-generated small-cap queries

If a desired nonzero native word \(f\) through squared energy \(B\) has at most \(s\) odd coordinates, enumerate \(v\in\{0,1\}^n\) of weight at most \(s\). For the true \(v=f\bmod2\),
\[
     x=(f-v)/2\in\mathbb Z^n,\qquad
     \sigma(x)=-\sigma(v)/2,\qquad
     q(x)\le(\sqrt B+\sqrt s)^2/4 .
\]
Thus each guessed parity pattern supplies a named original residue before finding any word. Read its complete coefficient fiber through the displayed cap and test each \(2x+v\) for nonzero original membership and energy. These are \(n^{O(s+1)}\) queries. The residue can be written as an integer multiple of the constant coefficient when an anchor address is required. The existing signed-mask version tries both signs on each odd site, which reduces the quotient cap to \((B-o(f))/4\) on the correct signs. [Signed parity search](SIGNED_JOHNSON_JOIN.md#sparse-parity-at-modulus-two)

At a linear first shell \(B=\mu\) with \(s=\operatorname{polylog}n\), the unsigned query cap is \(\mu/4+o(\mu)\). If \(M\) points in one such fiber have squared norm at most \(E<\mu/2\), the centroid identity gives
\[
          \mu M(M-1)/2
                    \le \sum_{i<j}q(x_i-x_j) \le M^2E .
\]
Hence \(M\le \mu/(\mu-2E)\), which is bounded in this regime. The latency of obtaining a complete named fiber remains an independent cost.

## A linear parity support bound on hard primes

Put \(\beta=.067310\). Among all coefficient words through squared energy \(\beta n\), let \(A_n\) count those with at most \(n/60\) odd coordinates. For \(z=7/24\) and \(w=1/34\) the generating-function estimate gives
\[
 A_n \le \left[z^{-\beta}w^{-1/60}
            \left(1+{2z^4\over1-z^{12}}+w{2z\over1-z^8}\right)\right]^n
       < 2^{.2495n}.
\]
Indeed the even and odd square series are bounded by the two geometric tails displayed here. Multiplying each term by \(z^{q(f)}w^{o(f)}\) proves the cap inequality since \(z,w<1\). The accompanying replay certifies the numerical exponent with ball arithmetic.

Every nonzero word counted above has a nonzero cyclotomic norm and contributes \(O(\log n)\) prime divisors in \([2^{n/4},2^{n/4+1})\). A union bound removes at most \(2^{.2495n+o(n)}\) primes, simultaneously over all primitive roots at each prime. There are \(2^{n/4-o(n)}\) split primes in the interval. The signed Johnson bound supplies \(\mu\le\beta n\) asymptotically for these inputs. Consequently on almost every such prime every shortest word has more than \(n/60\) odd coordinates. Its ordinary integer midpoint anchors need cap at least \((\mu+n/60)/4\), and the sparse parity promise fails on this family. [First-shell cap](SIGNED_JOHNSON_JOIN.md) · [Hard-prime count and norm incidence](DILUTE_ONE_SIDED_NATIVE.md)

## Small support of an integer anchor is also insufficient on hard primes

Suppose an anchor \(u\), with arbitrary coefficients and arbitrary dependence on the input, is to expose \(f\) as \(u-y\) with \(q(y)\le .033655n+o(n)\). If \(u\) is supported on at most \(k=\lfloor n/8192\rfloor\) coordinates, extend that support to a size-\(k\) set \(S\). Then \(f_{\bar S}=-y_{\bar S}\) has squared length at most the same cap. On \(S\), the cap \(q(f)\le\beta n\) gives \(\|f_S\|_1\le\sqrt{k\beta n}\), so there are at most \(2^k\binom{k+\lfloor\sqrt{k\beta n}\rfloor}{k}\) choices for \(f_S\) by signed compositions. Multiplying by \(\binom nk\) and the half-ball bound, the log number of candidate \(f\)'s divided by \(n\) is at most
\[
 .2460593+H_2(\delta)+\delta+
       (\delta+\sqrt{\delta\beta})\,
           H_2\!\left({\delta\over\delta+\sqrt{\delta\beta}}\right)+o(1)
                < .2487+o(1),\qquad \delta=1/8192 .
\]
The same norm count excludes these candidate words on almost every split prime in the band. Thus this near-half-cap readout requires linear anchor support on the generic hard family, even when the coefficients and support are selected using the full prime. It is compatible with axis anchors on the concentrated finite examples.

The replay checks the integer midpoint construction on 2,400 small nonzero words and certifies the parity, half-ball and sparse-anchor exponents. [Replay](../code/experiments/anchor_entropy_bounds.py)

Shared rounding thresholds extend named targets to higher and nonscalar moduli when an affordable guide image supplies the residue patterns. [Modular guide images](CONGRUENCE_DITHER_ANCHORS.md)

Near-short midpoint guides distinguish independent and correlated rounding, and a joint paired transfer can read signed rounding counts before naming an anchor. [Rounding concentration and signed readout](MIDPOINT_ROUNDING_CONCENTRATION.md)
