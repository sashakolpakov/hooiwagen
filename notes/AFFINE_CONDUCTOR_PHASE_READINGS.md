# Conductor lines from scattered readings with an unknown affine calibration

Let \(K=\mathbb Q(X)\) have dyadic degree \(n\ge8\), let \(F=\mathbb Q(X^2)\), let \(\iota X=-X\), and let \(\sigma X=X^5\). The order of \(\sigma\) is \(D=n/2\). Work with the original coefficient energy \(q\) on the prime ideal \(P=(p,X-\omega)\), where \(\omega\) has order \(2n\) modulo \(p\). A nonzero target \(f\in P\) of cost at most \(B\) defines the conductor phase
\[
                         r=f/\iota f,\qquad \iota r=1/r .
\]
A named \(r\) gives the original \(F\)-line by solving \(x=r\iota x\), whose nonzero solutions differ by an \(F\)-scalar. The two possibilities \(r=\pm1\) are the two coordinate axes and can be tested directly.

At each split root \(u\), the input gives a list of at most \(\ell\) field symbols. For an unknown nonzero \(\lambda\) and arbitrary \(b\) in \(\mathbb F_p\), the correct symbol at a regular finite site is
\[
                            h_u=\lambda r(u)+b .
\]
Both calibrations can be different on the two \(\sigma\)-cycles. The following algorithm acquires at most two original conductor lines per correct choice of local entries. It suffices that on one cycle \(s\) sites match and that
\[
     u_1=\frac{s(s-2)}{D-2}\ge2,\qquad
     \frac{u_1(u_1-2)}{D-2}\ge T,\qquad p^T>(2 B^4)^n .
\]
Use the least positive integer \(T\) satisfying the last inequality. A known budget \(B\) and written lists are the only inputs to the search. For \(p\ge2^{n/4}\) and \(B=\operatorname{poly}(n)\), \(T=O(\log(2B))\). Thus \(s\) of order \(D^{3/4}(\log(2B))^{1/4}\) with a sufficiently large constant suffices for large \(D\), regardless of concentration on a subcycle. More generally, \(T\) matching rectangles for any pair of admissible lags across the two cycles suffice. The descendants are priced in their own original metrics. The theorem does not bound the cost of finding lists with this much agreement on an arbitrary input.

## Turning matches into a written field equation

An admissible lag is nonzero and different from \(D/2\). Among ordered pairs of distinct matching sites on one cycle, at most \(s\) have lag \(D/2\). Thus some admissible lag \(j\) has at least \(u_1\) matching starts. Apply the same argument to this start set to choose \(k\). Its pairing at lag \(k\) gives rectangles of four matching labels at cycle indices \(a,a+j,a+k,a+j+k\). Overlaps and repeated middle sites, as when \(j=k\), are allowed. The two legs can be exchanged, so order them with \(v_2(j)\ge v_2(k)\). In the cyclic Galois group this makes \(E_k=K^{\sigma^k}\) a subfield of \(E_j=K^{\sigma^j}\). Both automorphisms have order at least four.

For a target set \(y=r-\sigma^j r\), the trial symbol pair
\[
                 [h_a-h_{a+j}:h_{a+k}-h_{a+j+k}]
\]
is the local reading of \(v=y/\sigma^k y\). Both shifts are within the same cycle. If both differences are zero, use any fixed projective line there. Indeed one can write \(y=C/G\) with
\[
           C=f\,\sigma^j(\iota f)-(\iota f)\,\sigma^j f,\qquad
           G=(\iota f)\,\sigma^j(\iota f).
\]
At a regular finite site these integral coordinates satisfy \(C=yG\) in the valuation ring. Hence \((C\,\sigma^kG,G\,\sigma^kC)\) is zero modulo the prime when both observed differences vanish, also if the integral coordinates have common content. A single vanishing symbol gives the appropriate axis. A nonpure phase has full \(\sigma\)-orbit: any nonidentity subgroup in this cyclic \(2\)-group contains its unique involution \(\iota\). Fixing \(r\) would imply \(r=1/r\). Consequently \(C,G\) are nonzero as field elements on the mixed branch.

Try every admissible pair of lags, every \(T\)-subset of distinct starts and all at most \(\ell^{4T}\) local entries. Impose the selected lines at their split primes in \(O_K^2\), giving a lattice of exact index \(p^T\) by CRT. In the coefficient metric the squared normalized determinant of the scalar rotations of a field pair \((a,b)\) is the geometric mean over embeddings of \(|a|^2+|b|^2\), by Fourier diagonalization. For \((f,\iota f)\) this mean is at most \(2B\). The following sharper joint bound uses the involution and integral content.

At a complex embedding \(\nu\) write \(N_\nu=|f_\nu|^2+|(\iota f)_\nu|^2\). Normalize the two vectors \((a,b)=(f,\iota f)_\nu/\sqrt{N_\nu}\) and \((c,d)=(f,\iota f)_{\nu\sigma^j}/\sqrt{N_{\nu\sigma^j}}\). Set \(u_\nu=|ad-bc|^2\le1\) and \(h_\nu=(|ac|^2+|bd|^2)/2\). Since \(u_\nu\le2(|ad|^2+|bc|^2)=2-4h_\nu\), we have \(h_\nu\le1/2-u_\nu/4\). Under \(\iota\) the two components of each normalized column swap. After dividing out \(N_\nu N_{\nu\sigma^j}N_{\nu\sigma^k} N_{\nu\sigma^{j+k}}\), the arithmetic mean of the squared lengths of \((C\,\sigma^k G,G\,\sigma^k C)\) at \(\nu,\nu\iota\) is
\[
  u_\nu h_{\nu\sigma^k}+h_\nu u_{\nu\sigma^k}
       \le (u_\nu+u_{\nu\sigma^k}-u_\nu u_{\nu\sigma^k})/2\le1/2 .
\]
AM–GM across these embedding pairs bounds the geometric mean of the unnormalized squared lengths by \((2B)^4/2\). Both entries have a common factor two over the integers: writing \(f=a_0+w\), \(\iota f=a_0-w\), one has \(C/2=w\sigma^j a_0-a_0\sigma^j w\in O_K\). Divide the pair by two. Its squared rotation normalized determinant is at most \(2B^4\), and its split local lines are unchanged at the odd prime \(p\).

For a repeated lag \(j=k\), cancel the shared denominator column instead. Put \(b_u=(\iota f)_{\nu\sigma^u}\) for the following embedding calculation. The integral pair is then \((C_{01}b_{2j}, b_0 C_{12})/2\), where \(C_{01}=C_\nu\), \(C_{12}=C_{\nu\sigma^j}\). It is proportional to the two correct differences, including the common-zero case, since the same product of three denominators clears both. The paired normalized squared lengths before division by two now have mean \((u_\nu+u_{\nu\sigma^j})/2\le1\), since the two entries of any normalized column have squared magnitudes summing to one. This gives the bound \(2B^3\) in place of \(2B^4\) on that particular lag.

Compute the canonical lattice filtration of the tested rank-two cyclotomic module. On a correct mixed branch the first term has normalized determinant no greater than that of the nonzero signal rotations. Since the full lattice has covolume \(p^T>(2B^4)^n\), the first term is proper and spans one \(K\)-line by scalar invariance. If independent of the signal, their combined full-rank sublattice would have covolume at most \((2B^4)^n\) by the Gram determinant inequality, a contradiction. This yields \(v\) in \(K\). Discard wrong-rank or zero-entry terms on other branches. In total there are at most \(D^2\binom nT\ell^{4T}\) quantum filtration calls at rank two and at most two original line prices per surviving branch, including the unsuccessful selections. Amplify the filtration algorithm to the required overall error probability. [Canonical filtration algorithm, Corollary 9.9](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

## Recovering the affine controls over arbitrarily large fixed fields

Solve \(y_0=v\sigma^k y_0\) as a rational linear system in \(K\). Discard the branch if its only solution is zero. All nonzero solutions are \(\alpha y_0\) for \(\alpha\in E_k^\times\), by division. Solve the other rational linear system
\[
                        r_0-\sigma^j r_0=y_0 .
\]
On a true branch it is consistent: \(y=\alpha y_0\) with \(\alpha\in E_k\subset E_j\), so \(r/\alpha\) is one such solution. The possible phases are exactly \(r=\alpha r_0+\beta\), with \(\alpha\in E_k^\times,\ \beta\in E_j\), before imposing the conductor identity and subsequent tests. No numerical bound on \(\alpha,\beta,r_0\) is required.

To impose \(r\iota r=1\), form \(A=r_0\iota r_0\), \(H=r_0+\iota r_0\). Both unknown controls are fixed by \(\iota\), which belongs to \(\langle\sigma^j\rangle\). Put \(t=\beta/\alpha\). Then \(A+tH+t^2=1/\alpha^2\) belongs to \(E_j\). Therefore
\[
               t=-\frac{A-\sigma^j A}{H-\sigma^j H}
\]
whenever the denominator is nonzero. A zero denominator with \(A\notin E_j\) excludes the branch. If \(A,H\in E_j\), then \(r_0\) satisfies a quadratic over \(E_j\), so any possible phase has degree at most two over \(E_j\). Every nonpure phase has degree \(\operatorname{ord}(\sigma^j)\ge4\) over this field by its trivial stabilizer. This excludes the entire degenerate case after the two axis checks.

Check \(t\in E_j\) and \(c=A+tH+t^2\in E_j^\times\). Factor \(\alpha^2=1/c\) over \(K\) and retain only roots fixed by \(\sigma^k\). Each gives one phase \(\alpha(r_0+t)\). Verify its conductor identity, recover its line as above, and intersect that line with the original \(P\) by integer normal form. The two signs exchange lines by \(X\). All field coefficients in these computations have polynomial written bit lengths: the local integer systems have polynomial-bit entries, the canonical filtration has its certified size bound, and the remaining rational systems and fixed-degree field polynomials have polynomial size. This gives a quasipolynomial reduction for the stated agreement on quasipolynomial-size lists, even when some \(E_j\) have degree linear in \(n\). The crossing argument and the exact removal of the controls use no native value at a perturbed site.

If a table has an unknown projective calibration \(M\in{\rm PGL}_2(\mathbb F_p)\) on a cycle, one separately known or listed value \(M(\infty)\) suffices on that cycle: try its candidates and apply a projective change sending that value to infinity before the affine procedure. For a mixed native minimum in the coefficient metric, \(f(-\omega)\ne0\). Otherwise \(a(\omega^2)=b(\omega^2)=0\), and either nonzero half of \(f=a+Xb\) would be a shorter native word. Hence \(r(-\omega)=\infty\) and a correct table entry at this specified site supplies exactly that calibration marker. This does not assert that a noisy table contains its correct entry at this site.
## Additional native constraints at a mixed minimum

Let \(u_*=-\omega\), and write \(\gamma\cdot u\) for the action of a Galois automorphism on split-site indices. For a mixed minimum the previous argument gives a genuine pole at \(u_*\). In the quartic pair \( (C\sigma^k G,G\sigma^k C)/2\) the second entry vanishes modulo the split primes at \(u_*,\sigma^{-j}\cdot u_*\). The first entry vanishes at \(\sigma^{-k}\cdot u_*,\sigma^{-j-k}\cdot u_*\). Each pair has distinct indices. At an index common to both pairs impose both coordinate equations, which are independent. None of these indices can start a rectangle with four regular finite readings because one corner would be \(u_*\). The four equations cost no supplied labels and improve the index on a correct branch to \(p^{T+4}\). To charge this gain on every branch, omit these indices from the pool of possible starts before taking the subsets. For the canceled cubic pair at \(j=k\) the two surviving constraints are the vanishing of its second entry at \(u_*\) and its first entry at \(\sigma^{-2j}\cdot u_*\). This gives \(p^{T+2}\). When either adjusted index already beats the determinant threshold, zero supplied rectangles suffice for that lag. These gains use the native pole and apply at a mixed first-shell word.

## Exact finite replay

Take \(n=32,\omega=30,p=30^{32}+1\), which the replay tests for primality, and \(B=901\). The equality \(P=(30-X)R\) follows by index. For any multiplier \(u\) of coefficient energy at least two, \(q((30-X)u)\ge 29^2q(u)>901\), and the signed monomials attain 901. This independently certifies the optimum. The replay generates its noisy local input from this explicit shortest generator. It assigns scales and offsets \((5581,839527)\) and \((9173,6041)\) to the two cycles and withholds the native pole.

At each candidate for one corrupted site, collect all observed rectangles avoiding that site. The exact integer LLL call returns a trial row \((a,b)\). The replay counts a certificate only after checking
\[
 p^{2T'}>H^n\left|N_{K/\mathbb Q}(a\bar a+b\bar b)\right|,
\]
where \(T'\) is the number of tested starts and \(H=2B^3\) for the repeated lag or \(H=2B^4\) for the two distinct lags. The cross determinant of the row and a compatible signal is divisible by the \(T'\) prescribed split primes. If nonzero its norm is at least \(p^{T'}\), whereas squaring Hadamard's inequality across all embeddings gives the smaller displayed upper bound. This exact test provides the finite substitute for the canonical-filtration calculation. The replay does not claim that ordinary LLL always finds such a row. It tests the original determinant thresholds without the additional native constraints.

| Lags \((j,k)\) | Fixed degrees \(([E_j:\mathbb Q],[E_k:\mathbb Q])\) | Required starts | Tested erasures | Certified erasures | Distinct quotients |
|---|---|---:|---:|---:|---:|
| \((1,1)\) | \((2,2)\) | 7 | 30 | 30 | 1 |
| \((4,2)\) | \((8,4)\) | 9 | 6 | 6 | 1 |

The second table keeps only one parity class in each cycle before adding the corrupted entry. After acquisition the replay scales the Hilbert-90 representative and translates the integrated solution by fixed-field elements. The resulting representatives have coefficient bit heights 253 and 328, respectively. Both tests recover the words \(X-30\) and \(30X-X^2\) with the original native membership and energy 901. The constructed table already comes from a known shortest generator. It tests affine recovery and subcycle concentration. The existence of suitable lists for a general input remains open. [Exact finite replay](../code/experiments/affine_conductor_phases.py)
