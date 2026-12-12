# Limits of repeated comparison windows on native words

These bounds concern two ways to retain a native record during mask acquisition. The first concerns paired endpoint columns and the second concerns additive physical counters. They apply to adaptive choices from a written bank even if the individual signed reports are exact and free.

## Shared-column comparisons at the true cap

Let \(P=\{x\in\mathbb Z[X]/(X^n+1):x(\omega)=0\bmod p\}\) for odd split \(p\), and write \(\mu\) for its squared coefficient minimum. Fix a shortest word \(f\). Choose a coordinate \(i\) with \(f_i\ge\sqrt{\mu/n}\), changing the sign of \(f\) if needed. Let \(c\) round \(f/2\) coordinatewise and set

\[
 L=\min\{\lfloor f_i/2\rfloor,\lfloor \sqrt\mu/16\rfloor\},\qquad
 x_j=c+j e_i,\quad y_j=c-f+j e_i,\qquad 0\le j<L.
\]

At fixed \(n\) and sufficiently large \(\mu\), every endpoint has squared cost less than \(\mu/2\). Its length is at most \(\sqrt\mu/2+\sqrt n/2+L\). The recombined word is \(x_j-y_k=f+(j-k)e_i\), with exact squared cost \(\mu+2f_i(j-k)+(j-k)^2\). The original cap \(\mu\) therefore retains precisely \(j\le k\). None of these words is zero, since \(|j-k|<f_i/2\).

The two endpoint key lists are the same sequence \(r_j=c(\omega)+j\omega^i\bmod p\). All keys are distinct because \(\mu\le p^2\), hence \(L<p\). The native comparison accepts precisely \(j=k\), giving exactly one distinct native word on this slice. The other words all have original energy below \(\mu\).

Consider any series of masks \(h\) on the common key alphabet, each retaining all pairs with \(h(r_j)=h(r_k)\). The masks may be chosen from the data, from exact preceding signed counts, or with full knowledge of this slice. Their cumulative action partitions the \(L\) labels into \(J\) nonempty signature classes. In a class of size \(m\), the cap-retained pairs number exactly \(m(m+1)/2\). Therefore the mass under uniform weighting of pairs is at least

\[
 \frac{L^2}{2J}+\frac L2.
\]

A uniform surviving pair is native with probability at most \(2J/L\). Every distinct physical output has at most \(L\) pair encodings, so even a uniform state on *distinct physical words* succeeds with probability at most \(2J/L\). One additional binary row reduces the sum of squared class sizes by at most a factor of two, since \(u^2+v^2\ge(u+v)^2/2\). With output alphabets \(A_1,\ldots,A_t\), \(J\le\prod_j |A_j|\).

A signed fit on the same mask family has a related obstruction. Let \(K_{jk}\) be its real symmetric kernel on the whole square of endpoint labels, normalized by \(K_{jj}=1\), and let \(r=\operatorname{rank}K\). A linear combination of \(r_0\) separated Walsh comparison monomials has rank at most \(r_0\), even with signed coefficients. Writing \(E=\sum_{j<k}K_{jk}^2\) for squared foreign amplitude through the actual cap, symmetry and trace Cauchy–Schwarz give

\[
 L^2=(\operatorname{tr}K)^2\le r\|K\|_F^2=r(L+2E).
\]

The verifier success of the corresponding raw pair proposal is at most \(2r/(L+r)\). If the squared weight of each physical word is averaged over its presentations, the native weight becomes one and the foreign weight is at least \(E/L\). This gives the same success bound. For an *exact* separated expression the kernel need not be symmetric. Unit diagonal and zero strict upper triangle make every full matrix completion invertible, so its rank must be \(L\), even though the lower triangle is never used.

For an approximate asymmetric kernel, include the opposite orientation \((y_j,x_k)\) as well, using the same kernel on endpoint labels in both orientations. Its cap accepts exactly \(j\ge k\), and its native word is \(-f\). The two slices together charge both strict triangles, and their native diagonal mass is \(2L\). The singular-value trace bound \(|\operatorname{tr}K|\le\sqrt r\|K\|_F\) again gives success at most \(2r/(L+r)\). A kernel computed separately for each orientation does not meet this common-kernel hypothesis.

This is a native family at arbitrary input height. For any fixed power of two \(n\ge2\), there are arbitrarily large split primes. Given a finite set of odd primes choose an even multiple \(a\) of all of them. Any prime divisor of \(a^n+1\) is new and odd, and \(a\) has order \(2n\) modulo it. Also \(p\mid N(f)\ne0\) and \(|N(f)|\le\mu^{n/2}\) by Parseval and AM–GM. Thus \(\log L=\Omega(\log p)\) for fixed \(n\). Keeping the union of all agreeing cells through polylogarithmically many constant- or polynomial-alphabet comparisons in input bit length can leave exponentially small native mass.

The slice uses a recombined *sublevel* and separate child caps. It allows the two endpoint energies to vary. An exact-energy guard at \(\mu\) on this particular slice immediately selects its diagonals. A named common key or a joint line computation also prices it directly. The bound concerns repeated comparison and merged acceptance. It gives no lower bound for those operations or for unrestricted preparation on the ambient lattice.

The same slice also tests rounded native rows with a centered acceptance window. Write one linear row as \(W\bmod M\) and take its window to be \(|\operatorname{center}_M W(x)|\le\tau\). Its slack at the native word is \(R=\tau-|\operatorname{center}_M W(f)|\). If \(R\) is at least one, partition the velocity residues \(jW(e_i)\bmod M\) into ordinary intervals of width at most \(R\). Two residues in the same interval then pass the window on \(f+(j-k)e_i\). Using intervals with \(\lfloor R\rfloor+1\) consecutive residues costs at most \(\lceil M/R\rceil\) classes. For standard centered rounding with \(M=16(\mu+1)\) and \(\tau=\mu/2\), the native word has rounding error at most \(\|f\|_1/2\le\sqrt{n\mu}/2\). Thus \(R\ge\mu/4\) when \(\mu\ge4n\), and each row costs at most 129 classes. This statement applies to every choice of native multiplier. After \(t\) such windows the refinements still leave at least \(L^2/(2\cdot129^t)\) cap-retained pairs irrespective of the adaptive multiplier choices. A sharper band without this slack does not satisfy the argument. [Rounded native shell search](NATIVE_ROUNDED_SHELL_SEARCH.md)

### Finite check

Take \(n=4\), \(a=1048600\), the prime \(p=a^4+1=1209036503879041600000001\), and \(\omega=a\). The principal ideal \((a-X)\) has index \(p\) by its resultant and is contained in \(P\), hence equals \(P\). Signed rotation is an isometry, so \(\|(a-X)g\|\ge(a-1)\|g\|\). Since \(2(a-1)^2>a^2+1\), a minimum is \(f=a-X\) and \(\mu=1099561960001\). The above slice with \(c=a/2\) has \(L=65537\). Both endpoint raw integer keys already agree as sequences before prime reduction. Exact auxiliary modulus comparisons leave the following populations.

| Kept congruences | Pairs through \(\mu\) | Distinct words through \(\mu\) |
|---|---:|---:|
| None | 2,147,581,953 | 65,537 |
| 3 | 715,882,497 | 21,846 |
| 3, 5 | 143,202,715 | 4,370 |
| 3, 5, 7 | 20,485,625 | 625 |
| 3, 5, 7, 11 | 1,892,229 | 57 |

Each row has 65,537 native pairs and one distinct native word. Partitioning the interval \([0,L)\) by residue modulo the displayed product gives the pair counts without enumerating the pairs. The surviving distinct words are \(f-d e_i\) for \(0\le d<L\) divisible by that product. The prime was checked with FLINT.

## Additive counters at exact first-shell energy

Fix any native minimum \(f\) with support size \(s\). Its sign cube at the exact squared energy \(\mu\) is indexed by \(u\in\{0,1\}^s\), where \(u_i=1\) flips the sign of coefficient \(f_i\). It has exactly two native words \(f,-f\). A different native member would give a nonzero native half-difference on a proper subword of \(f\), with smaller squared cost. This uses that the native prime is odd.

Suppose an adaptive same-characteristic transcript retaining \(f\) has examined integer affine counters \(L_j(x)\), reducing each modulo \(\ell^{a_j}\) for one prime \(\ell\). The comparison predicates and choices may depend on the input and on earlier reports. Restrict to the stronger equalities \(L_j(x)=L_j(f)\bmod\ell^{a_j}\) along the transcript retaining \(f\). This subfiber is automatically retained and has at least

\[
 2^{\max(0,s-\sum_j(\ell^{a_j}-1))}
\]

distinct physical words at exact energy \(\mu\). For several Walsh rows comparing the same two affine readings modulo a common \(\ell\), it suffices to enforce their full equality once if the readings agree at \(f\). This charges degree \(\ell-1\) for the whole packet. If one endpoint reading is constant, one can instead fix the other to its value at \(f\). A raw signed integer reading can take a specially selected extreme value, so this argument concerns bounded modular replies.

If all sign-flip increments of one counter are divisible by \(\ell^v\), only precision \((a_j-v)_+\) matters for that counter. In particular every literal integral linear counter is constant modulo two on a fixed-magnitude sign cube, because a sign flip changes the physical coefficient by twice an integer.

To prove the bound, use coefficients in \(\mathbb F_\ell\). On the cube one reading is \(b_0+\sum_i b_i u_i\). Take the coefficients \(b_i\) nonnegative by reduction modulo \(\ell^a\). Its \(h\)-th base-\(\ell\) digit is the coefficient of \(T^{\ell^h}\) in

\[
 (1+T)^{b_0}\prod_i\bigl(1+u_i((1+T)^{b_i}-1)\bigr).
\]

On binary values this identity follows from \((1+T)^{\ell^j}=1+T^{\ell^j}\). The coefficient has degree at most \(\ell^h\) in \(u\). The digit equality indicator has degree at most \((\ell-1)\ell^h\) by Fermat's identity. Multiplying through \(h=a-1\) gives the residue equality indicator of degree at most \(\ell^a-1\). The product over all counters is a polynomial nonzero at \(u=0\), and multilinear reduction does not raise its degree. A nonzero multilinear polynomial on a binary \(s\)-cube of degree at most \(D\) is nonzero on at least \(2^{s-D}\) sites for \(D\le s\). Induct on the number of variables. A variable on which the polynomial does not depend doubles its support. Otherwise the difference of its two restrictions is nonzero of degree at most \(D-1\), and each point in that difference's support gives at least one point of the original support. The product here equals the indicator of the stronger subfiber.

The bound is exponential for typical primes in the dense native interval when the stated degree sum is \(o(n)\). Indeed \(\mu\le n/4+1\) in that interval. The number of candidate words through that cap with at most \(n/100\) nonzero sites is bounded by \(\sum_{k\le n/100}\binom nk 2^k\binom{\lfloor n/4+1\rfloor}k\), since the sum of their absolute coefficients is at most their squared cost. The count is at most \(2^{(.16+o(1))n}\) by the binomial entropy bound. Each nonzero word excludes only \(O(\log n)\) primes through its nonzero norm. The prime count in the split interval then shows that almost every prime in that interval has support greater than \(n/100\) for every minimum at every primitive root. This part of the comparison limit therefore uses the exact energy shell, counts distinct physical words, and permits prime-dependent adaptive rows. Its dependence on one auxiliary characteristic and on the degree budget is essential to the proof. [Native interval and norm-incidence bound](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

## Adaptive order within a fixed physical mask dictionary

The norm count gives another limit for ordinary signed integer masks, even with exact replies. Suppose that every resulting physical branch, before the original prime test, belongs to a single dictionary of \(T_n=2^{o(n)}\) subsets of the coefficient ball of energy \(\lfloor n/4+1\rfloor\). The dictionary is fixed across the split-prime interval, and the algorithm may use the actual prime and any available side information to choose its branch. For any fixed \(\epsilon>0\), the union of all dictionary branches with at most \(2^{(1/4-\epsilon)n}\) nonzero words contains at most \(T_n2^{(1/4-\epsilon)n}\) words. By the norm-divisibility bound each word can be native for only \(O(\log n)\) of the primes in the interval. Dividing by the number of split primes shows that, except on a fraction \(2^{-(\epsilon-o(1))n}\), none of those small branches contains a native word at any primitive root. Exact trial energies may be included among the dictionary choices, so the statement applies at the first occupied grade.

For example, a prime-independent family of quasipolynomially many fixed physical Hadamard rows at polylogarithmic depth fits this condition. A row with \(\pm1\) entries has only \(O(n)\) distinct integer replies in the linear cap, because the coefficient \(\ell_1\) norm is at most its squared energy. Even a prime-aware ordering, with an arbitrary rule for choosing replies, has at most the product of the written row and reply counts over the depth of the transcript. This bounds absolute physical branch size at the end of acquisition. A row family whose actual values or acceptance rules use linear-bit information from the prime can exceed this dictionary bound. [Norm-incidence cost of prime-independent physical proposals](NATIVE_ANCHOR_INFORMATION.md)
