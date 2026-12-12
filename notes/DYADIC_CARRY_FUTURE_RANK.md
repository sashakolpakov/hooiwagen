# Future row rank of a native carry sweep

Tracking all live sites is one way to implement a low-bit carry sweep. Another is to remember a basis of the future digit-row evaluations on the sites already decided. That basis is enough when the remaining rank is small. The bound below tests this representation on the native hard-prime family. It permits arbitrary short local recodings of the low readings, input-dependent multipliers, and mixed radix schedules. [Bitwise carry width](DYADIC_CARRY_LIVE_WIDTH.md)

Let \(n\) be dyadic, \(2^{n/4}\le p<2^{n/4+1}\), and \(\omega\) have order \(2n\) modulo \(p\). For a nonzero multiplier \(t\), let \(w_i=\operatorname{center}_p(t\omega^i)\). A low sweep has place weights
\[
    M_0=1,\qquad M_{j+1}=b_jM_j,\qquad 0\le j<J,\qquad M=M_J.
\]
For some fixed polylogarithmic \(L\ge2\), assume \(\max_j\log_2 b_j\le L\) and \(|\log_2(M/p)|\le L\). The radices \(b_j\) are integers at least two. At each site \(i\), assign the two physical choices \(0,1\) local pairs of representatives \(A_i(d),B_i(d)\in[0,M)\). Require only that their changes satisfy
\[
                 (A_i(1)-A_i(0))-(B_i(1)-B_i(0))\equiv w_i\pmod M.
\]
Fixed local offsets and arbitrary redistributions within these two lanes are allowed. The net digit change at place \(j\) is \(\delta_{ji}\in[-2(b_j-1),2(b_j-1)]\), the difference of the two lane changes. Hence for an integer \(\lambda_i\),
\[
                w_i=\sum_{j<J}M_j\delta_{ji}+M\lambda_i,\qquad
                |\lambda_i|\le 2+p/(2M).
\]
The future row rank at a cut just before place \(c\) is the rational rank of \((\delta_{ji})_{j\ge c}\) on the sites whose first nonzero net change precedes \(c\). All such sites have already been introduced in a sweep that reads the two lanes together. Taking the two lanes separately can only raise the rank.

Except for \(2^{.150n+o(n)}\) rational primes in the band, every multiplier, root, radix schedule, and allowed local recoding has some cut with future row rank
\[
                           \Omega\!\left(\frac{n}{L+\log(2n)}\right).
\]
In particular the bound is \(\Omega(n/\log n)\) for binary sweeps with \(J=\log_2 p+O(\log n)\).
In fact the same exceptional set forces exponentially many distinct old-site evaluation vectors at an unpruned cut on every linear exact grade.

## Two disjoint bounded relations

For large \(n\), at most one site has an identically zero net digit column, outside a set of \(2^{o(n)}\) exceptions. Indeed two such sites give \(w_i=M\lambda_i,w_{i'}=M\lambda_{i'}\) with both \(\lambda\)'s nonzero and at most \(2+p/(2M)\) in magnitude. Since all radix factors are less than \(p\), the factor \(M\) is invertible modulo \(p\). Thus \(\lambda_i X^{i'-i}-\lambda_{i'}\) vanishes at \(\omega\) modulo \(p\). The number of candidate nonzero binomials is \(2^{O(L+\log n)}\), and their nonzero integral field norms are at most \(2^{O(n(L+1))}\) in magnitude. Every norm hence excludes only polynomially many primes in the band.

Group the remaining sites by the first nonzero place \(j_i\), in four bands of width \((\log_2 M)/4\) in the variable \(\log_2 M_{j_i}\). Some band has at least \((n-1)/4\) sites. Let \(a=\min j_i\) and \(c=1+\max j_i\) on that band, so
\[
                     \log_2(M_c/M_a)\le (\log_2 M)/4+L .
\]
Put \(h=\lfloor n/1024\rfloor\) and select two disjoint groups of \(h\) sites in the band. In each group map a binary subset to the vector of its summed future row contributions together with the summed quotient row \((\lambda_i)\). If both group maps have collisions, their differences give nonzero vectors \(u^{(s)}\in\{-1,0,1\}^n\) with disjoint supports that annihilate all future rows and the quotient row. Consequently for \(s=1,2\) an integer \(D_s\) satisfies
\[
    \sum_i u^{(s)}_i w_i=M_aD_s,\qquad
    |D_s|\le 2h(M_c/M_a-1)\le 2^{n/16+O(L+\log n)}.
\]
The bound uses \(\sum_{a\le j<c}(b_j-1)M_j=M_c-M_a\). It still holds when \(c=J\) and there are no future rows.

Write \(U_s(X)=\sum_i u^{(s)}_i X^i\). If \(D_s=0\) then \(U_s(\omega)=0\bmod p\). Otherwise \(D_2 U_1-D_1 U_2\) vanishes there. The latter polynomial is nonzero by the disjoint supports. Each candidate polynomial is nonzero in the field \(\mathbb Q[X]/(X^n+1)\), and its norm is at most its coefficient one-norm to the \(n\)-th power. At the displayed bounds the norm has at most \(O(n)\) distinct prime divisors in the band.

There are at most \(2^{n(H_2(1/1024)+1/1024)+O(\log n)}\) possible \(U_s\), by counting signed supports of size at most \(h\). Using the interval for each \(D_s\), the number of candidate norms is at most
\[
    2^{n(1/8+2H_2(1/1024)+2/1024)+O(L+\log n)}
      \ <\ 2^{.150n+o(n)} .
\]
This bound takes no union over the recodings, radices, or multiplier. Divisibility of the same norm handles every split root. There are \(2^{n/4-o(n)}\) split primes in the interval, by the prime number theorem for the small modulus \(2n\). [Hard-prime interval](RAMIFIED_BLOCK_TRANSFER.md)

Outside the exceptional set, the map on at least one of the two groups is injective. If the rank of the future rows restricted to that group is \(r\), select \(r\) actual basis rows and retain the quotient row. These \(r+1\) sums still determine the whole image. Each summed row takes at most \(2^{L+\log_2(8n)+4}\) values, yet there are \(2^h\) images. Hence \(r+1\ge h/(L+\log_2(8n)+4)\), proving the rank claim.

## Consequence for the actual row-pooling state

Consider the low sweep that tests the strict separator orientation only at its final place. Its unpruned prefixes can be restricted to an original exact grade \(e\ge c_0n\) for fixed \(c_0>0\). Use the group whose augmented map is injective. Choose \(k=\min(e,\lfloor h/2\rfloor)\) of its sites for physical digit one, reserve four outside sites for a fixed four-square decomposition of \(e-k\), and set all other digits to zero. The same filler works for every subset. Every group site is introduced at the selected cut. The quotient sum takes at most \(2h\max_i|\lambda_i|+1=2^{O(L+\log n)}\) values. Thus even after dropping it, there remain at least
\[
             \binom hk/(2h\max_i|\lambda_i|+1)=2^{\Omega_{c_0}(n)}
\]
distinct vectors of future contributions from the old sites. This is also a lower bound for the number of retained basis evaluations. Since the rank is positive, the wide cut precedes or is just before the final place, so no orientation test has occurred there. The exponential state bound holds even when the representation keeps only an exact encoding of the entire future evaluation vector.

This consequence concerns a representation retaining those actual future row evaluations. It permits target-dependent pruning, quotienting by equivalences of future choices, and joint moment contractions with no such state. The finite replay computes the rank only, at sparse grade six. It does not estimate the cost of a different exact decoder. [Replay](../code/experiments/dyadic_carry_future_rank.py)
