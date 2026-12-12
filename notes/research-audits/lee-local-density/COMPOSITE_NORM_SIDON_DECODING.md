# Decoding a Sidon floor at a composite norm

Alexander Kolpakov

Let \(R_n=\mathbb Z[X]/(X^n+1)\), where \(n\) is dyadic, and let \(Q\mid n\). Take a set \(S\subset\mathbb Z/Q\) in which every nonzero difference has at most one representation as an ordered difference of two elements. A **floor word** has one coefficient \(+1\) or \(-1\) at a site in each class of \(S\) and zero elsewhere. These are the first-track words at the normalized monomial tag in the two-sided reduction. The graph may prescribe further conditions on the sites or their signs. [Two-sided block floor](TWO_SIDED_BLOCK_FLOOR.md) · [Construction of the Sidon classes](BLOCK_FLOOR_FIRST_MINIMUM.md#encoding-edges-without-interactions-from-the-filler)

**Theorem.** Fix a nonconstant integer polynomial \(f\) with nonzero constant term and no complex root on the unit circle. At any one odd moment \(j\), all floor words with a prescribed reading
\[
                    x(X^j)\bmod fR_n
\]
can be listed deterministically in \(n^{O_f(1)}\operatorname{poly}(s)\) bit operations, where \(s\) is the written input length. The bound holds for every syndrome and includes empty lists. If the supplied reading is only modulo a known ideal \(K\supset fR_n\), multiply the bound by \([K:fR_n]\). For this last statement a lift of the supplied coset and an ordinary basis of \(K\) suffice. Integer linear equations also give these from explicit modular readings.

The change \(X\mapsto X^j\) permutes the coefficient sites with signs and sends \(S\) to \(jS\bmod Q\). Since \(j\) is odd, the transformed classes retain the difference property. We work in this transformed order and undo it on output.

## Bounded carries and a long run of zeros

Write \(f=\sum_{h=0}^b a_h X^h\) with \(a_0a_b\ne0\), and let \(J\) denote the negacyclic shift. There is an effective integer \(K_f\ge1\) with
\[
                        \|f(J)^{-1}\|_{\infty\to\infty}\le K_f
\]
for every \(n\). Indeed each factor \((z-\alpha)^{-1}\) has a Laurent expansion on the unit circle of absolute coefficient sum \(1/\lvert\,|\alpha|-1\,\rvert\), by a geometric series in \(z\) or \(z^{-1}\). Multiplying the expansions with the reciprocal of the leading coefficient bounds the absolute sum for \(1/f\). Substitution of \(J\), whose positive and negative powers are signed permutations, proves the estimate. Root isolation gives a rational upper bound and hence a choice of \(K_f\).

If two signed coefficient words at the same reading have difference \(z=f(J)c\), the carry \(c\) is integral and \(\|c\|_\infty\le2K_f\). Extend \(z\) and \(c\) to all integer indices by \(c_{i+n}=-c_i\) and the same rule for \(z\). When \(z_i=0\), the state \((c_{i-b},\ldots,c_{i-1})\) advances by an invertible rational linear recurrence, since both end coefficients of \(f\) are nonzero. Its eigenvalues are the reciprocals of the roots of \(f\).

Put \(L=(4K_f+1)^b\). On a run of \(L\) zero coefficients, the \(L+1\) states include a repetition. A repeated nonzero state would be fixed by a positive power of the transition matrix. Its spectrum excludes roots of unity, so the repeated state is zero. Invertibility makes every state in that run zero, including both ends.

Consequently the reading is injective on all signed words supported on any *given set of sites* whose cyclic distances exceed \(L\). For a difference of two such words, a gap between occupied sites resets the state to zero. Cut the unwrapped recurrence at zero states on either side of a single occupied coefficient. Extending the intervening carries by zero gives an ordinary finite Laurent polynomial \(c_0\) with \(fc_0=z_iX^i\). A polynomial of positive degree with nonzero constant term cannot divide a nonzero monomial in \(\mathbb Q[X,X^{-1}]\). The same gap in two consecutive periods supplies the cuts when there is only one occupied site per period.

## Listing a prescribed residue

If \(Q\le 2L+2b+2\), then \(|S|\le Q\) is bounded in terms of \(f\). Enumerating all \((2n/Q)^{|S|}\) floor words proves the claim, including the small degrees. Otherwise, for each \(1\le t\le L\) mark the endpoints of the ordered pair of classes differing by \(t\bmod Q\), when such a pair exists. At most \(2L\) classes are marked. For **one candidate word**, guess the signed site in each marked class. This costs at most \((2n/Q)^{2L}\) branches. A difference between candidates with different guesses can occupy two sites per marked class. The algorithm compares candidates only within a branch, where the entire marked part cancels.

Subtract the guessed word from a lift of the syndrome, giving \(v\). All sites belonging to unmarked classes now have pairwise cyclic distances greater than \(L\), including different sites of the same class. The preceding argument gives at most one residual signed word, even before checking its required class occupancies. To find it, compute \(c^*=f(J)^{-1}v\) exactly. If \(x=v-f(J)c\) is an admissible residual, every integer \(c_i\) lies within \(K_f\) of \(c_i^*\). At each site this gives at most \(2K_f+1\) integers. Choose the initial \(b\) carry entries, retain the last \(b\) entries as a state, and traverse the coefficient constraints
\[
             v_i-\sum_{h=0}^b a_h c_{i-h}
             \ \in\
             \begin{cases}\{-1,0,1\},&i\text{ is an unmarked allowed site},\\
                            \{0\},&\text{otherwise}.
             \end{cases}
\]
Require the terminal state to be the negative of the initial state. This dynamic program uses \(O_f(n)\) transitions per branch. Backtracking a passing path recovers the unique residual word. Check exactly one site per unmarked class, restore the guess, undo the moment permutation and test all additional conditions. For a quotient reading, Smith or Hermite form enumerates the \([K:fR_n]\) full residues over the supplied coset with polynomial bit cost per residue.

The range of the carry center does not affect the number of states. Hadamard's bound for the minors of \(f(J)\) bounds the bit lengths of a common denominator and all numerators of \(c^*\) by \(O(n\log(2+\|f\|_1)+\log(2+n)+\log(2+\|v\|_\infty))\). Form the endpoints of each short integer interval by rational division. No loop runs from zero to a coordinate of \(v\) or \(c^*\).

## The binary and quadratic proposals

For \(f=2-X\) the full modulus \(2^n+1\) in fact determines the normalized floor uniquely at **every** odd moment. After the moment permutation, write the difference of two candidates as \(z=(2-J)c\). The inverse \((2^{n-1}+2^{n-2}J+\cdots+J^{n-1})/(2^n+1)\) gives \(\|c\|_\infty<2\). At any forbidden site \(z_i=0\), both \(c_i\) and \(c_{i-1}\) vanish. Thus a nonzero carry can begin only at an adjacent pair of allowed classes. There is at most one such starting class \(A\), provided \(Q\ge4\) as in the construction. At each nonzero carry \(z_i=2c_i\), so both candidate words must occupy that very site of \(A\). There can be at most one such site. But \(z\) has even coefficient sum in every block class, and modulo two and \(X^Q-1\) we have \(z=Xc\). This excludes a singleton carry. A divisor \(u\mid 2^n+1\) therefore leaves at most \((2^n+1)/u\) normalized candidates, even for a graph-chosen syndrome. The earlier radix argument used the first moment and the original site's nonadjacency. [Earlier composite checks](COMPOSITE_LABELS_AND_ROBUST_SIMULATION.md#what-a-fermat-type-modulus-reveals-about-a-fixed-syndrome)

For fixed integral \(t\) with \(|t|\ge3\), take \(f=X^2-tX+1\). Writing \(\lambda+\lambda^{-1}=t\) and \(M=|\lambda^{n/2}+\lambda^{-n/2}|\) gives
\[
             R_n/fR_n \simeq (\mathbb Z/M)[X]/(X^2-tX+1)
\]
because \(X\) is invertible modulo \(f\) and \(X^n+1=X^{n/2}(X^{n/2}+X^{-n/2})\). Thus the theorem prices a full reciprocal quadratic reading, and a reading modulo a divisor \(u\mid M\) in the full quadratic algebra costs at most \((M/u)^2\) times as much. The twisted Fibonacci choice \(f=X^2-X-1\) also satisfies the theorem. Keeping a single split component can discard a large index.

The uniform-syndrome budget fails already at one full reading in the reduction's regime \(d=|S|\), \(d\log n=o(n)\). Its cardinality is \(\lvert\operatorname{Res}(X^n+1,f)\rvert=\mathcal M(f)^n(1+o(1))\), where \(\mathcal M(f)=|a_b|\prod_{\alpha}\max(1,|\alpha|)>1\). This follows by multiplying \(|1+\alpha^n|\) over the roots. If \(\mathcal M(f)=1\), the leading coefficient would have absolute value one and every root modulus would be strictly below one, contradicting \(|a_0|\ge1\). There are at most \((2n)^d=\exp(o(n))\) normalized words before fixing any assignment. The deterministic list bound also prices offsets selected after inspecting the input. A further tag guard or score can test each listed witness directly. No bound here controls coarse quotients of large discarded index or establishes hardness of the unrestricted first minimum.
