# One subideal can supply every spectral approximate frame

Alexander Kolpakov

Let \(n\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathcal O_K\), and \(I\) a fractional ideal. Use the squared norm \(q_\alpha(x)=\operatorname{Tr}(\alpha x\bar x)/n\) for a totally positive \(\alpha\in K^+\), and write \(\mu_\alpha=\min_{x\ne0}q_\alpha(x)\) and \(g_\alpha=(N\alpha)^{1/n}(NI)^{2/n}\). A choice of any nonzero written word as an orbit basis gives this rational chart from the Gram matrix and the mark. For every other positive scalar metric \(\beta\), the same ideal is semistable since its canonical filtration is preserved by the irreducible mark. The published approximate-frame guarantee therefore accepts \(n\) real-linearly independent words of squared cost at most \(\Phi_n^2g_\beta\), where \(\Phi_n=(\sqrt n+7)^2/(2\pi)\). The formal predicate requires length \(n\) and real linear independence. Each vector in the construction below is additionally primitive as an ordinary integer vector. [Theorem B(b) and its predicate](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423) · [Definition of full span](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L75) · [Construction of the chart](TWO_UNIT_ARM_SEARCH.md#obtaining-the-two-elements)

## A deterministic construction for every unary input

Let \(h_n=(2/\pi)\Gamma(2+n/2)^{2/n}\), Blichfeldt's upper bound on the squared Hermite constant. Then \(h_n\sim n/(\pi e)\). Choose a completely split \(p=n^{O(1)}\), a prime \(P\mid p\) and a cap \(B\ge g_\alpha\). Set \(a\) to the least integer with \(p^a>(B/g_\alpha)^{n/2}\), and \(M=P^aI\). If
\[
                      h_n p^{2/n} B/g_\alpha\le\Phi_n^2,                 \tag{1}
\]
then \(M\) has both of the following properties.

* Its original ball through \(B\) consists of zero.
* For **every** positive \(\beta\), a single primitive \(y\in M\) and its \(n-1\) successive rotations form a valid approximate frame for \((I,q_\beta)\).

Indeed \(C_x=(x)I^{-1}\) is integral and arithmetic–geometric mean gives \(q_\alpha(x)\ge g_\alpha(NC_x)^{2/n}\). Membership in \(M\) forces \(P^a\mid C_x\). This proves the first claim, including equality at the physical cap. For each \(\beta\) take \(y\) minimizing \(q_\beta\) on \(M\setminus\{0\}\). Since \([I:M]=p^a\), Blichfeldt gives
\[
 q_\beta(y)\le h_n p^{2a/n}g_\beta
                 \le h_n p^{2/n}(B/g_\alpha)g_\beta\le\Phi_n^2g_\beta .
\]
Every signed rotation has the same length and the first \(n\) iterates are independent. If \(y=\ell z\) for a rational prime \(\ell\ne p\) and \(z\in I\), invertibility of \(\ell\) on \(I/M\) puts \(z\in M\), contradicting minimality. If \(\ell=p\), AM–GM gives \(q_\beta(y)\ge p^2g_\beta>\Phi_n^2g_\beta\) for all sufficiently large \(n\), since \(p\ge2n+1\). [Blichfeldt's bound and proof](../../OCTIC_HERMITIAN_RANK_GATE.md) · [Explicit Hermite bound, Theorem 2.2.6](https://pure.royalholloway.ac.uk/ws/portalfiles/portal/44281767/2021postlethwaiteewphd.pdf#page=46)

In particular (1) permits a cap containing the **entire original ball through \(A\mu_\alpha\)** for every fixed \(1\le A<e^2/4\) and all sufficiently large dyadic \(n\). Indeed \(\mu_\alpha\le h_ng_\alpha\), \(p^{2/n}=1+o(1)\), and \(\Phi_n^2/h_n^2\to e^2/4\). An explicit rational choice for \(B/g_\alpha\) is \(c n\) for any fixed rational \(A/(\pi e)<c<e/(4\pi)\). This avoids numerical comparisons involving \(\Gamma\). The norm comparisons defining \(a\) use integer powers. More generally for a rational physical cap one uses \(p^{2a}\det G>B^n\).

Scan \(p=1\bmod 2n\) deterministically until a prime is found. Linnik bounds the last candidate by \(n^{O(1)}\). Trial division and scanning the field for a root \(\omega\) of \(X^n+1\) are polynomial at this size. Use \(P=(p,\zeta-\omega)\), ideal powers and Hermite normal form. The index in the linear-cap range has \(O(n\log n)\) bits, and all this preprocessing has polynomial bit cost. The proof asserts the existence of the frame for every query. Producing it by exact SVP on \(M\) costs ordinary singly exponential time. The obstruction concerns the output guarantee of B(b), including adaptive metrics or integral combinations of different responses. It imposes no distribution on the outputs of a particular implementation. [Linnik's theorem and effective constants](https://doi.org/10.4064/aa150-1-4)

## A smaller index for every fixed incumbent factor

Fix any \(A\ge1\) and \(B\le A\mu_\alpha\). A volume comparison around original words bounds their count through \(B\) by \((1+2\sqrt A)^n\). Each nonzero word has \(NC_x\le(An)^{n/2}\), so at most \(O_A(n\log n)\) rational primes divide its cofactor. Choose \(X=2^{\lceil c_A n\rceil}\) with \(c_A>\log_2(1+2\sqrt A)\). For large \(n\), the interval \([X,2X]\) contains \(\gg X/(n\log X)\) completely split rational primes. This follows already from Siegel–Walfisz since \(2n=O_A(\log X)\). Uniform sampling among those primes avoids every listed cofactor with probability \(1-\exp(-\Omega_A(n))\). Testing random candidates in the progression for primality and obtaining a primitive \(2n\)-th root by raising uniform nonzero residues to \((p-1)/(2n)\) have expected polynomial bit cost. These steps sample the prime and the subideal. Certifying avoidance from direct enumeration of the original ball would be an additional operation. [Prime counts, sampling, and the earlier Gaussian subideal estimate](RANDOM_MARKED_SUPERIDEAL.md#prime-supply-and-bit-cost)

On this event, \(M=PI\) excludes the entire original ball, has index \(p=\exp(O_A(n))\), and its shortest orbit for every \(\beta\) has squared cost at most \(h_np^{2/n}g_\beta=O_A(n)g_\beta\). The preceding primitivity argument applies. Thus even adaptive access to full primitive independent frames with this stronger squared guarantee can consistently return only words in the one avoiding subideal.

## How to leave the returned span

Integer \(R\)-linear combinations of all these outputs stay in \(M\). Rational integer divisors coprime to \(p\) also preserve membership whenever the quotient is in \(I\). Saturating a full returned span inside \(I\) gives all of \(I\). More constructively, form the \(R\)-span \(N\) of a returned frame by HNF. Smith form gives representatives \(z\) for \(I/N\). Given any specified nonzero class, apply B(c) on \((N,q_\beta)\) with target \(z\), and subtract the returned vector from \(z\). The resulting word \(u\) is outside \(N\), belongs to the desired class, and satisfies
\[
 q_\beta(u)\le(1/4+\Phi_n^2)[I:N]^{2/n}g_\beta .
\]
Use \(N=M\) directly when the avoiding subideal is known. The call is zero-error expected quantum \(n^{O(\log n)}\operatorname{poly}(S)\), including recognized retries and the bit size of the subideal and target. B(c) gives the exact closest point if the chosen coset contains a word of length at most \(0.49[I:N]^{1/n}\sqrt{g_\beta}\). By AM–GM a particular \(x\) can meet this sufficient radius in some scalar metric only if \(NC_x\le0.49^n[I:N]\). A frame's actual span may have larger index than \(M\). Escaping a known span and identifying a coset carrying an original minimum are distinct operations. [Theorem B(c)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L434) · [Earlier rough cyclic quotient and selection problem](ROUGH_PRINCIPAL_QUOTIENT.md)
