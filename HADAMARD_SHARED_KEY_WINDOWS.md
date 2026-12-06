# Hadamard comparisons at a native tower join

Fix the physical grades of two children. Write \(a(u),b(v)\in\mathbb F_p\) for their keys, with the sign and any specified affine shift included so that the parent accepts exactly when \(a(u)=b(v)\). The physical records include their multiplicities. A prefix of the two records can be pinned. In a Cartesian join all the sums below factor into child sums, including after such pins. For a coupled source the indicated signed sums must be computed by its joint transfer. Every complexity statement charges that transfer, including constraints inherited from earlier nodes.

## Comparing two unknown labels

Let \(h_1,\ldots,h_m\) be signs on the key space. Put \(c_i=h_i(a)h_i(b)\), and let \(d=(m-\sum_i c_i)/2\). Every native record has \(c=(1,\ldots,1)\), independently of its common key. Suppose the mask columns are orthogonal on every attained unequal cross pair. At any prefix \(\pi\), the native completion count is then

\[
 N_\pi=\frac1m\sum_{i=1}^m
 \left(\sum_{u\in L_\pi}h_i(a(u))\right)
 \left(\sum_{v\in R_\pi}h_i(b(v))\right).
\]

Indeed, the normalized inner product of the columns is exactly the indicator of equality. Inserting a physical digit sign on either child gives the corresponding signed native count. Exact child counts give conditional probabilities \(N_{\pi i}/N_\pi\) and hence a uniform state on the accepted records, to the requested rotation precision. A one-to-one physical encoding gives the uniform word state. Other encodings require their multiplicities to be included in the state specification. [Tower state preparation with redundant representations](REDUNDANT_TOWER_STATE.md)

More generally, if every attained foreign distance belongs to \(D\subseteq\{1,\ldots,m\}\), the exact indicator is

\[
                    P(d)=\prod_{j\in D}(1-d/j).
\]

Its multilinear expansion has at most \(\sum_{s=0}^{|D|}\binom ms\) monomials since \(c_i^2=1\). Each is one signed product on each child. In particular, deleting \(\ell<m_0/2\) rows of a real Hadamard table of order \(m_0\) leaves at most \(\ell+1\) foreign distances. A polylogarithmic number of attained distances suffices at polynomial bank size when the mask products have quasipolynomial cost. The annihilator is the few-distance polynomial from spherical coding applied to the two input clouds. [Delsarte, Goethals and Seidel, *Spherical codes and designs*](https://research.tue.nl/en/publications/spherical-codes-and-designs/)

## Choosing one window immediately

Let \(T_\pi\) be the total record count at an occupied prefix and \(S_i=\sum_\pi c_i\) the signed comparison sum. Keeping \(c_i=1\) rejects exactly \((T_\pi-S_i)/2\) records, all of them foreign. Choose the least \(S_i\). If every remaining foreign record disagrees on at least \(\delta m\) rows, averaging over rows proves this choice eliminates at least a \(\delta\) fraction of the remaining foreign population. Exact Hadamard columns give \(\delta=1/2\). The computation uses the total and the signed reports on the current pair family. It needs neither the number of native completions nor a winning address.

After a cut the next reports are conditional. Expanding \(t\) previous equalities naively uses up to \(2^t\) signed terms. The few-distance annihilator above prices equality at the original join in one expansion. The following measured bound gives another way to pay for the conditional reports.

## An input-only almost-Hadamard bank

For the native row, consider every possible carry \(s=jp\), \(|j|\le C\), of the centered integer lift \(s=A(u)-B(v)\). Each genuine pair belongs to exactly one carry. In each branch compare the two *integer* labels \(a=A(u)\), \(b=B(v)+jp\). Let \(H_*\ge2\) bound \(|a-b|\) on every branch. With an integral coefficient-energy cap \(B_0\) on the recombined word one can take \(C=O(B_0+1)\) and \(\log H_*=O(\log p+\log(B_0+2))\). The same bound follows from separate caps whose sum is \(O(B_0+1)\) on integral child digits. Trying all carries charges \(2C+1\) trials. Choosing a carry uniformly before preparation loses at most that factor in success probability relative to the best carry. Testing its integer equality at the end verifies the selected branch.

Take \(L\ge3\lceil\log_2 H_*\rceil\) distinct small primes and a power of two \(Q\) at least their largest value. For each prime \(\ell\) and Walsh index \(z\) of \(\log_2 Q\) bits use

\[
     h_{\ell,z}(a)=(-1)^{z\cdot\operatorname{bits}(a\bmod\ell)} .
\]

The least nonnegative residue is encoded with leading zeros. Walsh orthogonality makes the mean column product over \(z\) exactly \(1[\ell\mid a-b]\). The normalized Gram entry of the whole bank is therefore 1 at equality and is the fraction of chosen primes dividing \(a-b\) elsewhere. A nonzero difference has at most \(\log_2 H_*\) distinct prime divisors, so every false pair has Gram entry at most \(1/3\). Equivalently it disagrees on at least \(1/3\) of all rows. The least signed report chooses an actual window eliminating at least a third of the false records, preserving every correct record on this carry. For a fixed \(\ell\), a small residue table followed by one Walsh transform computes all the child reports at once. The construction and the first comparison on a Cartesian grade cost polynomially many ordinary small-counter transfers. If the price is taken inside an existing coupled source, the cost is that of adjoining the one counter per endpoint to its actual transfer.

This remains a constant-fraction cut with any current nonnegative record weights. It can also charge total foreign mass directly on the named carry by using \(w=1-K\), where \(K\) is this input bank's normalized Gram entry. Then \(2/3\le w\le1\) on every wrong pair. If the attained numbers of divisors take \(k\) different values, the distance polynomial gives an exact tensor price in degree \(k\), even when the current number of false records is exponential. At large prime height the elementary divisor bound permits \(k\) to grow faster than polylogarithmically in the input length.

Keeping the entire equality modulo one chosen \(\ell\) gives a stronger cut at the same counter width. Compute \(T_\ell=\sum_r L_\ell(r)R_\ell(r)\) from its two histograms, or equivalently contract all its Walsh rows. Each correct record contributes one to every \(T_\ell\). Each false record contributes to at most \(\log_2 H_*\) of them. With \(L\ge\lceil\log_2 H_*/\eta\rceil\), the least \(T_\ell\) leaves at most \(\eta\) times the incoming false population and retains all correct records. The common residue modulo the selected prime can stay summed over in the initial state. No prior estimate of the correct population is needed. The same averaging proof works inside any previously retained family when its conditional \(T_\ell\) are available. Successive modular restrictions can have a large product even when each restriction separately is cheap.

On a Cartesian grade the chosen histogram gives the initial state directly. If \(T_\ell=0\), this carry has no accepted pair. Otherwise give residue \(r\) amplitude \(\sqrt{L_\ell(r)R_\ell(r)/T_\ell}\) and reversibly prepare the uniform left and right records at that small residue with their graded prefix tables. Every retained pair has amplitude \(1/\sqrt{T_\ell}\). The label register can be uncomputed from the left word. If the carry has \(M\) genuine pairs, the exact verifier now succeeds with probability \(M/T_\ell\). For different carries with selected primes \(\ell_j\), start them with squared amplitudes proportional to \(T_{\ell_j}\). After exact verification this gives a uniform state over the genuine carry-record pairs, each with its unique carry. Costs include preparation of both conditioned children. More general coupled grades use their actual coupled count oracle instead of this product.

## Learning a filter and charging its total error

Use the same acceptance event for the signs, the foreign weight and the final verification. For the CRT–Walsh bank that event is the literal equality \(s=jp\) on a *particular* carry \(j\). Use the weight \(w_j=1-K_j\) from that branch, increasing \(L\) for tighter accuracy as below. The filter and moment arguments in this section then apply on each branch separately. For uniform preparation over all carries, include \(j\) in the record, give it initial squared amplitude \(U_j/\sum_i U_i\), and verify \(s=jp\). Every genuinely matching pair appears once among the accepted records. Uniformly trying carries instead suffices for finding a word, with the trial factor stated above.

For masks defined on the original prime keys, the event is \(s=0\bmod p\), and the following single global weight works. In the native coefficient model let \(s\) be the original integer lift of the key difference. The digit cap and centered coefficients give a known \(H\) with \(|s|\le H\). Take \(C=\lceil H/p\rceil\). With \(\ell\) a small auxiliary prime, let \(J_\ell=1\) when \(s\bmod\ell\) is one of the classes \(jp\bmod\ell,\ |j|\le C\). Choose \(L>2(2C+1)\log_2(2+H+pC)\) distinct small primes and set

\[
                        w=1-L^{-1}\sum_\ell J_\ell .
\]

It is zero on all native pairs. For a foreign pair, each accepting prime divides the nonzero integer \(\prod_{|j|\le C}(s-jp)\). Its absolute value bounds the product of its distinct prime divisors, so \(1/2\le w\le1\) there. Each term in a sum weighted by \(w\) requires at most one auxiliary residue counter. At a Cartesian join this adds a finite sum of compatible auxiliary classes. The number and sizes of the auxiliary primes are polynomial in \(C+\log(2+H+pC)\). For the standard integral coefficient cap \(B\), the centered lift gives \(C=O(B+1)\). [Divisor agreement filters](DIVISOR_AGREEMENT_SEARCH.md)

Let \(\Phi\) consist of the products of up to \(k\) comparison signs, including 1. Form \(G=\sum w\Phi\Phi^\top\), then minimize \(\lambda=v^\top Gv\) subject to \(v^\top\Phi(\mathbf1)=1\). This is a rational positive semidefinite least-squares problem even when \(G\) is singular. The entries cost products through degree \(2k\). The coefficient vector and optimum can be calculated by rational linear algebra. The bit cost includes the bit sizes of all input totals. Put \(P=v^\top\Phi\). Then

\[
             \lambda\ \le\ \sum_{\rm foreign} P^2\ \le\ 2\lambda .
\]

In particular the fitting step finds a zero-error filter whenever a normalized degree-\(k\) filter exists. No foreign distances or interpolating coefficients need to be supplied.

For initial state preparation there is a less demanding bound. Compute the nonnegative prefix masses \(U_\pi=\sum_\pi P^2\) by the signed transfer and prepare records with probabilities \(P(x)^2/U\), \(U=U_{\rm root}>0\). Write \(M\) for the genuine record count and \(E\) for the squared foreign mass. The success probability of the ordinary native verifier is **exactly** \(M/(M+E)\), since \(P=1\) on all genuine records. Conditional on success their amplitudes are equal and positive when square roots of the probabilities are used. Thus \(E\le KM\) already gives a state preparation with \(O(\sqrt{1+K})\) amplification cost at constant success, even if both \(M\) and \(E\) are exponential. The deterministic price of \(P^2\) uses up to \(2k\) mask factors per term, also on superposed prefixes.

The relative bound can be certified from the input. Enlarge the prime bank by a factor \(O(1/\epsilon)\) to obtain \(1-\epsilon\le w\le1\) on foreign records. Then

\[
   \max(0,U-\lambda/(1-\epsilon))\ \le M\ \le U-\lambda .
\]

If a normalized degree-\(k\) filter has \(E\le KM\), the minimizer has \(\lambda\le KM\) and \(E\le KM/(1-\epsilon)\). For \(K\ge1\) and \(\epsilon\le1/(4K)\), the lower bound for \(M\) is at least \(M-\epsilon KM/(1-\epsilon)\ge 2M/3\). Comparing the displayed lower bound with \(U\) therefore certifies an inverse-\(O(1+K)\) success probability without supplying \(M\). One can double the trial \(K\), refitting at each precision. Even if the fit on foreign pairs has large *absolute* error, this certificate pays the state preparation whenever the stated relative fit exists.

For any prefix let \(D_\pi=\sum_\pi wP^2\). If \(D_\pi<1/4\), round \(\sum_\pi m(x)P^2\) to the nearest integer, where the requested physical mark \(m(x)\) takes values in \(\{-1,0,1\}\) and its signed sum is priceable. The result is the exact marked native count, because its error is at most \(2D_\pi<1/2\). At the other prefixes split on the next digit, and at a singleton test the original prime equation. At any one depth the \(D_\pi\) sum to \(\lambda\), so at most \(4\lambda\) prefixes need splitting. For depth \(l\) and branching at most \(b\), the resulting tree has \(O(1+bl(1+\lambda))\) priced nodes. An unmarked pass can build the tree once, and every additional priceable signed mark uses the same terminal partition. For a new count request at a prefix, one may start the same procedure there, with \(D_\pi\le\lambda\). This gives a reversible bounded-cost count oracle after standard arithmetic uncomputation. An upper bound on aggregate squared leakage pays for every prefix even if many genuine records survive.

There is a direct way to acquire the distance set. Starting with the empty set \(D\), compute \(\sum w\prod_{j\in D}(d-j)^2\). A positive value locates an actual foreign record of previously unseen distance by descending through positive child sums. A new positive distance is appended. A zero total certifies completeness. This uses at most \(k+1\) tests of the root if at most \(k\) positive foreign distances occur and no foreign distance is zero. Prefix descent costs the record depth and branching factor for each discovery.

## A foreign pair can name the next native window

Use the original prime comparison here. Suppose the comparison bank assigns distance zero to a pair whose original syndrome is nonzero. The preceding descent with the global weight, once positive foreign distances have been removed or when it encounters such a pair, gives that concrete nonzero syndrome \(\Delta\). A false pair in a named integer-carry trial can instead have zero original syndrome and satisfy a different carry. For a homogeneous search such a pair can be checked immediately as an original witness, including the nonzero and physical grade tests. To exclude it only from the false carry, one can choose a small prime that does not divide its nonzero integer discrepancy and impose equality at that prime on that carry.

For a witnessed \(\Delta\ne0\) and the homogeneous native row choose

\[
       t=((p-1)/2)\Delta^{-1}\pmod p,\qquad
       R_i=\operatorname{round}\!\left(q\,\operatorname{center}_p(t\omega^i)/p\right),
       \quad q=16(B+1)
\]

for odd \(p\) and integral cap \(B\). Keep the single window \(|\operatorname{center}_q(\sum_i R_i x_i)|\le B/2\) for physical words with \(\|x\|_1\le B\). The row error has absolute value at most \(B/2\). Its ideal unrounded value modulo \(q\) is zero on native words and at circular distance \(q(p-1)/(2p)\ge q/3>B\) from zero on syndrome \(\Delta\). Hence this cut retains every affordable native word and removes *every* affordable word at the witnessed syndrome. For a nonzero affine target, homogenize with a pinned coordinate and charge its absolute digit to the rounding cap. This window is a joint rounded comparison of the two records. Its counter and intersections with earlier windows must be charged. [Rounded native shell search](NATIVE_ROUNDED_SHELL_SEARCH.md)

## Scope at the first unresolved tower join

A real Hadamard frame on the measurement apparatus supplies a comparison kernel when the actual physical endpoint keys use its columns and the signed reports above are affordable. A numerical foreign coherence bound \(\eta\) alone gives squared leakage at most \(\eta^2\) times the foreign record count. The least-squares test measures its actual absolute cost. On a full Cartesian join with \(h\) distinct keys attained on both sides, any exact degree-\(k\) expansion in \(m\) row comparisons has at least \(h\) available monomials. Choose one record on each side for each common key. The exact comparison matrix on them is \(I_h\), while each separated monomial has rank at most one. Implicit contractions of many rows or narrower coupled physical windows can change the price. A quasipolynomial bound for acquiring and contracting a sufficiently accurate bank over all native inputs remains open.
