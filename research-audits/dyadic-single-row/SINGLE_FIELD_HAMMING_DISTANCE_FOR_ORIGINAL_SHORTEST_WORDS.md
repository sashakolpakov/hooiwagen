# A minimum-distance reduction with messages in one Gaussian residue

Let \(L\) be the normalized retained prefix of a positive rational dyadic cyclotomic lattice of fixed native rank, of ordinary dimension \(D\le d=rn\). It contains all original shortest words, and its normalized squared minimum \(\mu\) lies in \([1/4,4d]\). For an integral unimodular input use the original lattice and \(1\le\mu\le d\). The [two-field finite code](ONE_POLYNOMIAL_PRIME_AND_MINIMUM_DISTANCE_IN_A_SIGNED_CYCLIC_CODE.md) compares ordinary residue lines modulo \(p\) and can read a supplied winner at one prime above \(p\). Here the **optimization itself** uses messages in \(L/\pi L\), where \(p=\pi\bar\pi\) splits in the Gaussian integers. The second local message is eliminated before any word is chosen.

For \(0<\eta\le1\) with \(\log(1/\eta)=O_r(\log^2(2n))\), construct a polynomial-alphabet linear code over \(\mathbb F_p\) of length \(\eta^{-2}\operatorname{poly}(d)\) and ordinary message dimension \(D/2\). With bounded error every minimum-weight nonzero codeword yields an actual word of normalized squared norm at most \((1+\eta)\mu\). In the integral case \(\eta=1/(2d)\) gives exact recovery. An original relative squared gap exceeding \(\eta\) also gives exact recovery. In unary native rank the entire message space is one field of size \(p^{n/2}\). This constructs the code and its inverse in \(2^{O_r(\log^2(2n))}\operatorname{poly}(\beta)\) time. Distance optimization remains a separate task.

## A dual congruence with a Gaussian plane of short lifts

Take \(n\ge4\), \(w=16\sqrt d\), \(T=2w\sqrt d=32d\). Choose an absolute constant \(C\) sufficiently large and a prime \(Cd^4\le p\le2Cd^4,\ p\equiv5\bmod8\), by the polynomial scan and fixed-progression theorem of the linked reduction. Compute \(\pi\in\mathbb Z[i]\) of norm \(p\), where \(i=J^{n/2}\) acts on the lattice. Both \(\pi\) and \(\bar\pi\) are similarities of length \(\sqrt p\) in the original metric. The field \(F=R/\pi R\) has degree \(f=n/2\) over \(\mathbb F_p\), since \(v_2(p-1)=2\) and \(p\) has order \(f\) modulo \(2n\). The quotient of the actual projective module \(L\) is a vector space of its native rank over \(F\). Choose an ordinary \(\mathbb F_p\)-basis by integer normal form; this needs no global ideal generators. Use bounded-dimensional exact optimization for exceptional small degrees.

Write \(\rho_w(A)=\sum_{z\in A}\exp(-\pi_{\rm circ}\|z\|^2/w^2)\), where \(\pi_{\rm circ}\) denotes the circle constant. For a nonzero **prime-field** projective line \(\ell\subset L/\pi L\), let \(A_\ell\subset L\) be its entire preimage. Take \(U\sim D_{L^\#,s}\), \(s=\sqrt p/w\). For any nonzero representative of \(\ell\) with lift \(x\in L\), test \(\langle U,\bar\pi x\rangle=0\bmod p\). The test is independent of the lift since \(\bar\pi\pi=p\); its row is nontrivial since \(\bar\pi x\notin pL\). The kernel in \(L^\#\) has index \(p\) and its ordinary dual equals \(L+\mathbb Z\bar\pi x/p=(1/\pi)A_\ell\). Poisson summation gives the exact probability
\[
        z(\ell)=\frac{\rho_w(A_\ell)}{p\,\rho_{1/s}(L)} .
\]
The denominator is common, with \(\rho_{1/s}(L)=1+O(\exp(-c d))\) by packing at separation \(\sqrt\mu\ge1/2\).

All nonzero vectors of \(A_\ell\) through length \(T\) lie on **one** \(\mathbb Q(i)\)-line, if any exist. Suppose \(u,v\) through \(T\) are independent over \(\mathbb Q(i)\). The saturated \(B=L\cap\operatorname{span}_{\mathbb Q(i)}(u,v)\) is free of rank two over \(\mathbb Z[i]\), and \(B/\pi B\to L/\pi L\) is injective by saturation. The residues of \(u,v\) are dependent over \(\mathbb F_p=\mathbb Z[i]/\pi\); hence their determinant in a Gaussian basis of \(B\) is divisible by \(\pi\). The ordinary index of \(\mathbb Z[i]u+\mathbb Z[i]v\) in \(B\) is at least \(p\), as it is the norm of this determinant. Packing a four-dimensional open ball of radius \(\sqrt\mu/2\) modulo \(B\) gives ordinary covolume at least \(\pi_{\rm circ}^2\mu^2/32\ge\pi_{\rm circ}^2/512\). Yet the four vectors \(u,iu,v,iv\) have parallelepiped volume at most \(T^4\). Taking \(C\) such that \(T^4/p<\pi_{\rm circ}^2/512\) is a contradiction.

If a short lift exists, saturate its Gaussian line to \(B_1=\mathbb Z[i]v\) in \(L\), using principality of \(\mathbb Z[i]\) for this mathematical description. Some nonzero \(a v\) lies through \(T\), and \(a\) is a unit modulo \(\pi\) because \(|a|\|v\|\le T<\sqrt{p\mu}\). Therefore \(v\bmod\pi L\) spans \(\ell\), and **all** of \(B_1\) belongs to \(A_\ell\). The orthogonal vectors \(v,iv\) have identical lengths, so \(\rho_w(B_1)=\Theta(q(v)/w^2)\) for
\[
              \Theta(t)=\sum_{a,b\in\mathbb Z} e^{-\pi_{\rm circ}(a^2+b^2)t}.
\]
For every lattice \(A\) of rank at most \(d\), the fraction of \(\rho_w(A)\) outside \(T\) is bounded by \(\epsilon_d=e^{-2\pi_{\rm circ}d}2^{d/2}\), by extracting half the exponent and applying Poisson at \(\sqrt2 w\) and \(w\). Consequently \(\rho_w(A_\ell)\) lies between \(\Theta(q(v)/w^2)\) and \(\Theta(q(v)/w^2)/(1-\epsilon_d)\). If the ball has no nonzero lift use \(1\) in place of \(\Theta\). For every original shortest word \(v\), the scalar \(\pi\) cannot divide it, and the saturated Gaussian line it determines is generated by an original first.

## The probability gap and the code

For \(0<t\le1/16\), termwise differentiation shows \(-\Theta'(t)\ge c_0/t^2\) for an absolute positive \(c_0\): restrict both positive coordinates to \([1/(2\sqrt t),1/\sqrt t]\), containing at least \(1/(4\sqrt t)\) integers. Each term then has \(a^2+b^2\ge1/(2t)\) and exponential weight at least \(e^{-2\pi_{\rm circ}}\). Also \(\Theta(t)\le(1+t^{-1/2})^2\) by integrating each decreasing one-dimensional half-line sum. At \(t=\mu/w^2\le1/64\), monotonicity and integration give
\[
             \Theta(t)-\Theta((1+\eta)t)\ \ge\ c_0\eta/(2t).
\]
Since \(\Theta((1+\eta)t)\ge1\), this separation applies also to empty directions. The possible truncation error is \(O(\epsilon_d/t)\), negligible at the allowed \(\eta\). By the exact Poisson expression every shortest direction beats every direction without a word through squared length \((1+\eta)\mu\) by probability at least
\[
                      c_1\,\frac{\eta}{p t}
                       =c_1\,\frac{\eta}{s^2\mu}
                       \ \ge\ c_2\,\frac{\eta}{s^2d} .
\]
Using the exact derivative allows \(w^2=256d\), including at inverse-quasipolynomial \(\eta\). The largest incidence is \(O(1/(s^2\mu))=o(1)\).

Independently sample \(M=O(\eta^{-2}s^4d^2(D\log p+\log(2/\delta)))\) dual rows, where \(\delta\) is the allowed statistical failure. For every \(x\in L/\pi L\) use the entries
\[
                  E(x)_{kj}=\langle J^jU_k,\bar\pi x\rangle\bmod p,
                         \qquad 0\le j<n .
\]
The average zero fraction within one block is bounded by one and has expectation \(z(\mathbb F_p x)\), by mark invariance. Hoeffding across blocks and a union bound over at most \(p^{D/2}\) message lines give accuracy below one third of the gap. This guarantees injectivity and the minimum-weight assertion. Independence among positions of one block is unnecessary. The full length-\(n\) block is signed cyclic. It suffices to keep just \(f=n/2\) positions: writing \(i_0=i\bmod\pi\in\mathbb F_p\), entry \(j+f\) equals \(-i_0\) times entry \(j\). The shorter block has identical zero fraction and constacyclic wrap \(i_0\).

The [short dual flag and classical Gaussian sampler](CLASSICAL_DUAL_SAMPLING_AFTER_SHORT_FRAME_PREPROCESSING.md) applies after quantum short-frame acquisition. The maximum dual Gram–Schmidt length is \(O(d)\). At the present width \(s\asymp d^{3/2}\) the product of one-dimensional sampling normalizers has relative error \(O(d\exp(-c d))\), sufficient over the whole row portfolio. Truncation at \(2s\sqrt d\), finite-precision acceptance and polynomial-bit sampling retain the stated guarantees. The rational squared width is \(p/(256d)\). Form the generator matrix in the actual quotient; equality rows are ordinary finite arithmetic.

Given any winning codeword, invert the injective matrix, and try the \(p-1\) nonzero lifts of its prime-field projective message. For each representative \(a\in L\), round \(a/\pi\) in the reversed reciprocal basis of the short dual flag and return the verified candidate \(a-\pi b\). For the representative of a desired \(v\), the displacement of \(a/\pi\) from \((a-v)/\pi\in L\) has length \(O(\sqrt d/\sqrt p)=O(d^{-3/2})\), below half the minimum Gram–Schmidt length \(\Omega(1/d)\) of this primal basis. This recovers an original word in the stated range. Compare the physical costs of all candidates in the original Gram. The [projective subgroup algorithm](PROJECTIVE_SUBGROUP_READOUT_AT_ONE_LARGE_GAUSSIAN_PRIME.md) may instead be used directly when an actual short label belongs to an acquired small local menu, with the same displacement check at the present prime. Unrestricted minimum-distance search does not follow from the size of the finite code description.
