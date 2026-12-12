# Distinct half-field lines arbitrarily close to the first grade

Alexander Kolpakov

Fix \(0<\eta<1\). At every sufficiently large dyadic degree \(n\), there are polynomial-bit unary ideals of \(K=\mathbb Q(\zeta_{2n})\) having at least
\[
                2^{\Omega(n^{\eta/2}/\log n)}
\]
distinct lines over \(E=\mathbb Q(\zeta_{2n}^{\,2})\) through squared cost \((1+n^{-1+\eta})\mu\), where \(\mu\) is the ideal's own first squared minimum. A public panel indexes the lines by all subsets of its sites. Using subsets from a public error-correcting code instead raises the count to \(2^{\Omega(n^\eta/\log^2 n)}\) lines with polynomial-size primes. The representative of each message is an exact shortest word of its specified subideal. Starting with a supplied good unitary ideal, the randomized panel construction takes polynomial bit time and succeeds with probability \(1-O(1/\log n)\). The independent split-prime unitary-class sampler supplies such a starting ideal with probability \(1-e^{-\Omega(n)}\) in expected polynomial bit time. Combining the two gives the same success bound without advice. [Unitary-class sampler](SPLIT_PRIME_UNITARY_CLASS_SAMPLER.md) · [Canonical class and bit-size bounds](../../IDEAL_CLASS_MINIMUM.md) · [Earlier near-first panel](NEAR_FIRST_NORM_DIVISIBILITY.md)

## How many affordable words can share a line?

Use the canonical squared coefficient norm \(q\). Choose a unitary ideal \(I_0\bar I_0=O_K\) from the simultaneous class bounds \(\mu(I_0)\ge c n\) and \(N_{K^+}\operatorname{den}(w\bar w/\tau(w\bar w))\ge n^{n/2}e^{-O(n)}\) for every nonzero \(w\in I_0\) with \(q(w)\le n\). Here \(\tau(\zeta_{2n})=-\zeta_{2n}\). Both estimates hold outside a class fraction \(e^{-\Omega(n)}\). [Canonical minimum](../../IDEAL_CLASS_MINIMUM.md) · [Full-scale denominator theorem](AFFORDABLE_PROFILE_DENOMINATOR_AT_FULL_SCALE.md)

For any such \(w\), write \(U=wE\), \(J=w^{-1}I_0\cap E\), \(D=(w)JO_K I_0^{-1}\) and \(h=w\bar w\). The ideal \(D\) is integral. Since \(\tau\) fixes \(E\),
\[
               (h/\tau h)O_K=D\bar D/\tau(D\bar D).
\]
The denominator upstairs has norm at most \((N_KD)^2\), and extension from \(K^+\) squares its norm. Thus \(N_K D\ge n^{n/2}e^{-O(n)}\). The line covolume inequality gives \(\operatorname{covol}(I_0\cap U)\ge\sqrt{N_KD}\), since \(\operatorname{covol}(I_0)=1\) and the normalized coefficient covolume of \(O_E\) is one. In ordinary dimension \(m=n/2\), the length scale \(d_U=\operatorname{covol}(I_0\cap U)^{1/m}\) is at least \(c'\sqrt n\). [Line covolume inequality](ORTHOGONAL_LINE_LABEL_RANK.md#from-a-field-line-to-an-integral-ideal)

The determinant-one lattice \((I_0\cap U)/d_U\) is stable. Its first canonical-filtration subspace is preserved by the isometry \(\zeta_{2n}^{\,2}\), which acts irreducibly over \(\mathbb Q\). By reverse Minkowski at \(u_0=10(\log m+2)\), its Gaussian sum with exponent \(-\pi u_0^2\|x\|^2\) is at most \(3/2\). For every fixed \(C>0\) this gives
\[
       \#\{x\in I_0\cap U:q(x)\le Cn\}
       \le (3/2)\exp(\pi u_0^2 Cn/d_U^2)
       \le \exp(O_C(\log^2 n)).                                      \tag{1}
\]
The line must contain some nonzero \(I_0\)-word through \(n\) to invoke the full-scale estimate. Every line used below does. Equation (1) bounds occupancy, without requiring an algorithm to list the points. [Reverse Minkowski theorem](https://annals.math.princeton.edu/2024/199-1/p01) · [Earlier estimate for arbitrary lines](FIELD_LINE_COMPONENTS_OF_SHORT_FREQUENCY_MOVES.md#many-lines-in-an-actual-near-shell)

## The chain and its actual first grade

Set \(s=\lfloor n^{\eta/2}/\log n\rfloor\), \(Y=2^{4s}\), and \(T=\lfloor n/(s^2\log n)\rfloor\). Draw \(T\) independent panels of \(s\) split prime ideals. Draw each rational prime \(p\) uniformly among primes in \([Y,2Y]\) congruent to one modulo \(2n\), then draw a uniform evaluation root of order \(2n\) to specify \(\mathfrak p\) above \(p\). There are \(\gg_\eta Y/(n\log Y)\) such primes by Siegel–Walfisz since \(2n\le(\log Y)^{O_\eta(1)}\). Rejection sampling in the progression, primality testing and random powering with an exact order test have polynomial expected bit cost. A polynomial cutoff makes the aggregate abort probability negligible. The chance of any repeated rational prime among the \(sT\) draws is \(o(1/\log n)\). [Prime sampler and cutoff](NEAR_FIRST_NORM_DIVISIBILITY.md#a-chain-of-scalar-congruences) · [Siegel–Walfisz, Theorem 12.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=129)

Let \(I_j\) be \(I_0\) times the prime ideals in the first \(j\) panels. Its index in \(I_0\) has logarithm \(O(Ts\log Y)=O(n/\log n)\). The Euclidean ball version of Minkowski's first theorem gives
\[
       \mu(I_T)\le 4\operatorname{vol}(B_2^n)^{-2/n}
                           \operatorname{covol}(I_T)^{2/n}
                  \le (2/(\pi e)+o(1))n<n .
\]
The sum of the successive log minimum ratios telescopes to \(\log(\mu(I_T)/\mu(I_0))=O(1)\). Choose \(j\) uniformly from \(0,\ldots,T-1\), independently of the chain. With probability \(1-O(1/\log n)\),
\[
                     \mu(I_{j+1})\le(1+n^{-1+\eta})\mu(I_j),           \tag{2}
\]
since \(T\log(1+n^{-1+\eta})\asymp\log n\). Choosing the stage requires no knowledge of a minimum. The panel and ideal products have polynomial bit length and are constructed by integer normal forms. To write integral input, multiply \(I_0\) and all its subideals by the same positive denominator-clearing integer. This scales all squared grades by the same square and preserves every \(E\)-line.

## One distinct line for each subset

On the panel following \(I_j\), put \(I_{j,S}=I_j\prod_{i\in S}\mathfrak p_i\). Fix a deterministic tie rule using only this subideal, the supplied base and the public parameters. For example take a lexicographically least coefficient vector at the minimum. Let \(x_S\) be the selected word and \(U_S=x_SE\). For every chain and every \(S\), \(q(x_S)\le\mu(I_{j+1})<n\). For a nonzero \(y\in I_0\), the integral cofactor \(\mathfrak a_y=(y)I_0^{-1}\) has norm \(|N_K y|\), since \(N_K I_0=1\). If \(q(y)\le n\), its norm is an integer at most \(n^{n/2}\) by AM–GM. Thus a selected rational prime divides \(N_K\mathfrak a_{x_S}\) at each of its selected sites. This formulation works even at primes dividing the displayed presentation denominator. Equivalently, with \(cI_0\) integral, use \((cy)(cI_0)^{-1}=\mathfrak a_y\).

For \(i\notin S\), condition on \(j\), its preceding panels and the draws in \(S\). The line \(U_S\) is now fixed, while \(p_i\) is fresh. By (1) there are at most \(\exp(O(\log^2n))\) nonzero \(y\in I_0\cap U_S\) through \(n\). Each cofactor norm has \(O(n\log n/\log Y)\) prime divisors in the sampling interval. The probability of \(p_i\) dividing **any** of these norms is therefore at most
\[
                \exp(O(\log^2 n))\, O_\eta(n^2\log n)/Y .
\]
A union bound over \(s2^s\) pairs is \(2^{-\Omega(s)}\). This calculation uses the independent panel draws before conditioning on (2) or distinctness. On the simultaneous good event, if \(S\ne S'\), swap them if needed and take \(i\in S'\setminus S\). The cofactor of \(x_{S'}\) is divisible by \(\mathfrak p_i\); every capped nonzero word on \(U_S\) has cofactor coprime to \(p_i\). Hence \(U_{S'}\ne U_S\). All \(2^s\) words meet (2). Their grades may differ.

There is also an on-demand line selector relative to homogeneous SVP. Interleave the source as two tracks over \(E\). Fix the polynomial-bit \(E\)-linear metric perturbation that orders distinct outer-product coefficient lists after the original grade, using the common base denominator and the bound \(q\le n\). Equal outer products specify the same line. The perturbation preserves original grade order through \(4n\) and keeps all words above \(4n\) more expensive than the winners below \(n\). Use this rule for \(U_S\) in the conditioning argument above. One homogeneous **rank-two** shortest-vector call over \(E\) on the named subideal returns an original shortest word on that line, regardless of how the oracle resolves its remaining ties. Its rotations give a rational basis of the line. This selects a representative for a requested subset. The proof of (2) supplies no label for a global minimum of the parent ideal other than requesting the empty subset, which is itself the full parent SVP call. [Explicit isolation and bit bounds](FIELD_LINE_COMPONENTS_OF_SHORT_FREQUENCY_MOVES.md#isolating-a-winning-line)

## More lines using separated masks and polynomial-size primes

Build a bank of \(n^6\) different split rational primes, all at most \(n^{O(1)}\). The residues \(1+2nk\), \(0\le k<n^6\), are distinct units modulo the power of two \(2n^7\). Linnik's least-prime theorem puts a prime of polynomial size in each progression. Scanning primes congruent to one modulo \(2n\) until the first \(n^6\) have been found therefore takes deterministic polynomial time. For each prime one may even find an order-\(2n\) root by scanning the field. Sample the sites independently and uniformly from this bank with a fixed root per prime. The bank's only price in \(\log[I_0:I_T]\) is \(O(\log n)\) per site. [Linnik's theorem and effective constants](https://doi.org/10.4064/aa150-1-4)

Use \(T=\lfloor n^{1-\eta}\log n\rfloor\) and \(s=\lfloor n^\eta/\log^3n\rfloor\) sites per panel. Then \(\log[I_0:I_T]=O(n/\log n)\), and the terminal bound and (2) hold as before. Alternatively use \(s=\lfloor c_1 n^\eta/\log^2n\rfloor\). For an absolute upper bound \(p\le n^{C_1}\) on the bank and \(c_1>0\) small enough that \(2e^{2C_1c_1}/(\pi e)<1\), Minkowski still gives \(\mu(I_T)<n\). The same telescoping proof applies. In both cases rational prime collisions anywhere in the chain have probability \(O((sT)^2/n^6)=o(1/\log n)\).

There is a deterministic polynomial-time map from \(\Omega(s)\) data bits to subsets with \(|S'\setminus S|\ge s/40\) for every two different messages and all large \(s\). Put \(\ell=\lceil\log_2 s\rceil\), \(v=\lfloor s/(16\ell)\rfloor\) and use a field of size \(2^\ell\). An irreducible defining polynomial can be found by enumeration in polynomial time in \(s\). Encode \(\lfloor v/2\rfloor\) field symbols by evaluating their degree-\(<\lfloor v/2\rfloor\) polynomial at \(v\) distinct field points. Two messages differ at at least \(v/2\) evaluations. Greedily assign to the \(2^\ell\) symbols binary strings of length \(8\ell\) with pairwise distance at least \(\ell\). This succeeds since a binary ball of radius \(\ell-1\) contains at most \(2^{8\ell H_2(1/8)}\) strings and \(1/8+H_2(1/8)<1\). Scanning all \(2^{8\ell}\) strings is polynomial in \(s\). Concatenate the inner strings and replace each bit by \(01\) or \(10\). Pad to \(s\) positions with zeros. The one-sets of two messages now differ in each direction on at least \(v\ell/2\ge s/40\) sites.

For two named messages \(S,S'\), condition only on the preceding panels and the sites of \(S\) at the chosen stage. If \(U_S=U_{S'}\), some *one* capped nonzero \(y\in I_0\cap U_S\) has its cofactor norm divisible by every rational prime sampled on \(S'\setminus S\). Each such norm is at most \(n^{n/2}\), and every bank prime exceeds \(2n\), so fewer than \(n\) members of the bank divide it. Independence at the held-out sites and (1) give
\[
       \Pr(U_S=U_{S'})\le
         \exp(O(\log^2n))\, (n^{-5})^{s/40}.
\]
The union bound over at most \(4^s\) pairs is \(\exp(-\Omega(s\log n))\). Thus every code message selects a different line simultaneously. With the first choice of \(s\) this achieves \(2^{\Omega(n^\eta/\log^3 n)}\) lines at index \(\exp(o(n))\). The second gives \(2^{\Omega(n^\eta/\log^2 n)}\) at index \(\exp(O(c_1 n))\). Both use the same near-first relative cap and success probability as (2). Encoding a message and forming its subideal have polynomial bit cost. Obtaining its word uses the named homogeneous SVP call above.

The same proof allows a relative window tending to one faster than \(1+n^{-1+\eta}\) for any fixed \(\eta>0\). Choose \(s/\log n\to\infty\), \(s=o(n/\log n)\) and \(T=\lfloor c_2 n/(s\log n)\rfloor\), where \(c_2>0\) keeps the terminal Minkowski bound below \(n\). For \(0<\rho\le1\) with \(T\rho\to\infty\), the bad-stage probability is \(O(1/(T\rho))\). The distance estimate still beats the factor \(\exp(O(\log^2 n))4^s\). In particular let
\[
 s=\lfloor(\log n)^2\log\log n\rfloor,\qquad
 \rho=\frac{(\log n)^3(\log\log n)^2}{n}.
\]
With probability \(1-O(1/\log\log n)\) the ball through \((1+\rho)\mu(I_j)\) then meets \(\exp(\Omega((\log n)^2\log\log n))\) different named lines. Their number exceeds every bound \(\exp(C(\log n)^2)\) for fixed \(C\), even in this window.
