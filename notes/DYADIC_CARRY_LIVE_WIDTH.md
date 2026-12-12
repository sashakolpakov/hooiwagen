# Width of a bitwise carry transfer on high native levels

A synchronized carry transfer prices all shared prefixes at a dyadic level when few physical digits are live at each bit cut. The following bound applies to that layout on native centered rows. It also applies after the transfer leaves the high quotient as one additive reading and scans only the lower bits needed to reach the separator. [Merged carry transfer](MERGED_DYADIC_SEPARATOR.md)

## A simultaneous bound for locally recoded rows

Let \(n\) be dyadic, \(2^{n/4}\le p<2^{n/4+1}\) be prime, and \(\omega\) have order \(2n\) in \(\mathbb F_p\). Write \(w_i=\operatorname{center}_p(t\omega^i)\) for any nonzero \(t\). Fix a constant \(C>0\), and consider a low-bit sweep of length \(J=n/4+O(C\log n)\). At each site and each of two physical choices \(d=0,1\), supply two local bit strings for the low parts of the readings \(A_i(d),B_i(d)\). The bit strings are representatives in \([0,2^J)\). Their only required relation is
\[
 [(A_i(1)-A_i(0))-(B_i(1)-B_i(0))]\ \equiv\ w_i\pmod {2^J}.
\]
Thus the strings can include arbitrary local common offsets, separately chosen for the two physical choices, and any adjustments by multiples of \(2^J\) outside the low sweep. Constant bits do not need to keep a variable live. A physical site is live across a bit cut if a bit depending on its choice occurs both before and after the cut in the two lanes combined.

Except for at most \(2^{n/4-2\sqrt n}n^{O(C+1)}\) primes in the band, every such sweep has a cut at which \((1/2-o(1))n\) sites are live. The same exceptional set works for every root, every centered multiplier, every permitted \(J\), and every allowed local recoding.

Put \(R=\lfloor 2^{n/8-\sqrt n}\rfloor\), and call the odd part of zero zero. If the odd part of the integer difference of the four low representatives at a site has magnitude at most \(R\), the actual centered coefficient has the form
\[
                    w_i=2^v u+c2^J,\qquad
        |u|\le R,\quad 0\le v\le J+1,\quad |c|\le 2+p/2^{J+1}.
\]
The bound on \(c\) follows from \(|w_i|<p/2\) and the magnitude of the difference of the low representatives being less than \(2^{J+1}\). All these coefficients, across all primes, roots, multipliers and choices of \(J\), belong to a list of size \(R\,n^{O(C+1)}\) because \(p/2^J\) is at most polynomial. Their absolute values are bounded by \(2^{O(n)}\).

If two different sites \(i<j\) have such coefficients, the nonzero binomial \(w_i X^{j-i}-w_j\) vanishes at \(\omega\) modulo \(p\). It is nonzero in \(\mathbb Q[X]/(X^n+1)\) by irreducibility and \(1\le j-i<n\). Its integral field norm has magnitude at most \((|w_i|+|w_j|)^n=2^{O(n^2)}\). Each such norm has \(O(n)\) prime divisors in the band. Counting the possible pairs and exponents gives the stated exceptional set without taking a union over \(t\) or the recodings. Among the split primes \(p\equiv1\pmod{2n}\) in this band the exceptional fraction tends to zero, by the prime number theorem in progressions with modulus polylogarithmic in the endpoints. [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)

For all other primes, at least \(n-1\) of the differences of low representatives have odd part of magnitude greater than \(R\). If a site's changing bits lie between bits \(\ell\) and \(h\) inclusive, the difference is divisible by \(2^\ell\) and its absolute value is less than \(2^{h+2}\). Its odd part is therefore less than \(2^{h-\ell+2}\). The site is live at \(h-\ell>\log_2 R-2\) bit cuts. Summing these live lengths and averaging over the \(J-1\) cuts gives the claimed width. The estimate also holds for choices \(d=0,-1\), with \(-w_i\) on the right of the congruence.

For a particular input one can compute an unavoidable common interval for each site. If \(z=\operatorname{center}_{2^J}(w_i)\ne0\), every congruent difference has the valuation \(v_2(z)\) and absolute value at least \(|z|\). Its first changing bit is at most \(v_2(z)\), and its last is at least \(\lfloor\log_2|z|\rfloor-1\). Every cut between those endpoint bits must retain the site, regardless of the two written low lanes.

## A high strict level is attained on every nonzero grade

For the natural sign split of the centered score at carry target zero, put \(A=\sum_i(w_i x_i)_+\) and \(B'=\sum_i(-w_i x_i)_+\). For every integer grade \(1\le e\le n^{O(1)}\) with \(n\ge 5\), there is a path for which the strict separator bit \(j\) is in the range \(n/4+O(\log n)\).

In fact the negacyclic multiplication matrix of \(w=\sum_i w_i X^i\) has rank one modulo \(p\). Evaluating at the split roots gives the geometric sum \(t\sum_i(\omega z)^i\), nonzero only at \(z=\omega^{-1}\). The determinant has \(p\)-valuation at least \(n-1\), as follows also by Smith form, and is nonzero by irreducibility. Hadamard on the signed rotation rows gives \(\|w\|\ge p^{1-1/n}\). Thus one coefficient has absolute value at least \(p^{1-1/n}/\sqrt n\). Choose the unit digit of matching sign on that site and write \(e-1\) as four squares in other sites. Give these digits matching signs as well. This makes \(B'=0\), with
\[
                 p^{1-1/n}/\sqrt n\le A\le pe/2 .
\]
The highest set bit \(j=\lfloor\log_2 A\rfloor\) is an attained high separator. The uniform low-bit bound applies at \(J=j+1\). Omitting a polylogarithmic number of lowest levels still leaves this level in the natural sweep.

At a linear exact grade \(e\ge c n\), the unpruned low-bit transfer that retains the actual live choices has exponentially many attainable states before the separator bit is tested. At a wide cut reserve any four sites for a fixed four-square solution and use \(k=\min(e,\lfloor(w-4)/2\rfloor)\) unit digits on the other live sites, where \(w\) is their live count. Set all other nonreserved sites to zero. For every choice of the \(k\) sites the first part of the sweep reaches the indicated cut, and the reserved digits realize the remaining energy \(e-k\). These are \(\binom{w-4}{k}\) or more distinct live assignments, with \(w=\Omega(n)\) and \(k=\Omega(n)\). No higher output constraints have been tested by that cut in the low-bit transfer. Pruning based on future arithmetic feasibility or a representation that forgets individual live choices can have a different cost.

At degree 128, the replay tests 52 centered multipliers of the same native input at actual grade-six separator bits. The peak is 127 or 128 both for the natural encoding and after distributing the low differences between the two lanes. The unavoidable intervals give the same range. This sparse test measures static width and does not test exponential growth at a linear grade. [Replay](../code/experiments/dyadic_carry_live_width.py)

Replacing live-site assignments by their pooled future row evaluations can still require exponential state space. [Future row rank and exact pooling](DYADIC_CARRY_FUTURE_RANK.md)
