# A first-minimum bit in a nontrivial rotation sector

Alexander Kolpakov

Two explicit dyadic scalar graphs have different exact first-minimum bits. In every nontrivial rotation-character sector, their entire normalized energy distributions admit a coupling with error at most \(5/t\), where \(t\) has only \(O(\log t)\) input bits. A single correlation in the same sector separates the two graphs at precision \(1/(500n)\). The correlation uses two specified positions whose difference has size \(t-1\). This gives an exact example of the information lost by retaining only the normalized spectral distribution at coarse precision.

## The source bit and its exact character sector

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), \(t\ge65\) odd, and \(Q=t^2\). For \(c=1,2\), put \(h_c=t-c\) and take
\[
 L_c=\{(u,v)\in R^2:v\equiv h_cu\bmod QR\},
 \qquad q(u,v)=\|u\|_2^2+\|v\|_2^2
\]
in coefficient coordinates. Through squared length \(1+h_c^2<Q\), each \(Q\)-divisible integer \(v_i-h_cu_i\) has absolute value at most \(\sqrt{1+h_c^2}\sqrt{u_i^2+v_i^2}<Q\). Consequently it vanishes. The exact minimum is \(\mu_c=1+h_c^2\), with exactly the \(2n\) signed words \((\pm e_j,\pm h_c e_j)\) with matching signs. At the common threshold \(1+(t-2)^2\), only the second graph has a nonzero word. This proof prices the global comparison before using spectral data. [Earlier scalar-row first-shell argument](TWO_MARKED_GENERA.md#separated-global-minima-within-each-genus)

Use \(A=(\mathbb Z/Q)^n\) for the position group and identify its characters with \(x\in A\) by the usual dot product. Write \(r_Q\) for the centered integer residue in \([-(Q-1)/2,(Q-1)/2]\). The convolution operator \(F_c\) has normalized Fourier eigenvalues
\[
                    F_c(x)=\frac{\sum_i\big(r_Q(x_i)^2+
                              r_Q(h_c x_i)^2\big)}{nQ^2}
                     \ \in [0,1/2].
\]
The two lifts in this expression are the least-energy physical representatives at \(x\); every actual shortest word occurs. The zero residue has no positive representative below \(Q^2\). Multiplication by \(X\) acts by the same signed shift \(J\) in position and frequency and preserves \(F_c\). Every nonzero orbit modulo odd \(Q\) is free. Indeed a nontrivial stabilizer in the cyclic group of order \(2n\) would contain its involution \(J^n=-1\).

Write \(P_\chi\) for the projector onto a nontrivial complex character \(\chi\) of this cyclic group. Every nonzero orbit contributes one copy of each character, and the zero residue contributes only to the trivial character. Hence on every nontrivial sector the normalized trace of any function of \(F_c\) is its mean over uniform \(x\ne0\). The sector dimension is \((Q^n-1)/(2n)\); its first eigenvalue has multiplicity one. Its proportion at that eigenvalue is exactly \(2n/(Q^n-1)\).

## Coupling the complete spectra

For each coefficient take independent uniform \(a,k\in\{0,\ldots,t-1\}\), and set \(b_c=(k+ca)\bmod t\) in this same interval and \(x_c=ta+b_c\). Each \(x_c\) is uniform modulo \(Q\). Its position \(x_c/Q\) on the circle differs from \(a/t\) by less than \(1/t\). Its second position satisfies
\[
                  h_c x_c/Q\equiv k/t-cb_c/t^2 \pmod1 .
\]
Thus it differs from \(k/t\) by at most \(c/t\) in circle distance. Since \(y\mapsto\operatorname{dist}(y,\mathbb Z)^2\) is 1-Lipschitz, the two normalized energies differ by at most \(5/t\) on every draw. The all-zero label corresponds to exactly the same digit tuple on both sides, so conditioning on \(x\ne0\) preserves the coupling.

It follows that any common real \(K\)-Lipschitz spectral test changes its normalized trace by at most \(5K/t\). In particular a real degree-\(k\) polynomial bounded by one on \([0,1/2]\) has derivative bounded there by \(4k^2\), by Markov's polynomial inequality. Its normalized sector traces differ by at most \(20k^2/t\). With \(t=2^n+1\), this excludes a constant-margin readout from a single such trace for every \(k=\exp(\operatorname{polylog}n)\) with \(\log k=o(n)\). For \(K\) separately bounded tests the coordinatewise bounds still apply; postprocessing can amplify small differences if its sensitivity or its input precision permits. Resolving a difference of order \(k^2/t\) can require \(O(\log t)\) extra *binary digits*. That is not by itself a lower bound on the bit complexity of an analytic evaluator. [Markov's inequality for polynomials](https://mathanalysis.knu.ua/wp-content/uploads/2020/07/at-study-guide-january-22-2018-1-1.pdf#page=59)

## A correlation that recovers the bit

For a nonzero position \(a\), use the unit vector
\[
            |a_\chi\rangle=(2n)^{-1/2}
               \sum_{j=0}^{2n-1}\overline{\chi(J^j)}\,|J^j a\rangle .
\]
A low-frequency orbit seed obeys a related bound. Its spectral measure weights uniform \(x\in A\) by \(w_{a,\chi}(x)=(2n)^{-1}|\sum_j\overline{\chi(J^j)}\exp(2\pi i(J^j a)\cdot x/Q)|^2\). This weight has mean one and is zero at the trivial character. Under the coupling, each coordinate of the two \(x_c/Q\) differs by less than \(1/t\). Each exponential therefore changes by at most \(2\pi\|r_Q(a)\|_1/t\). Bounding the change of the squared sum gives \(|w_{a,\chi}(x_1)-w_{a,\chi}(x_2)|\le8\pi n\|r_Q(a)\|_1/t\). For a common test bounded by one with Lipschitz constant \(K\), the difference of the two seeded expectations is at most \((5K+8\pi n\|r_Q(a)\|_1)/t\). This calculation keeps the character projection throughout.

Choose the same \(a=e_0\) and \(b=t e_0\) for both inputs, for every \(\chi\). Let \(f(x)=r_Q(x)^2\) and normalize its Fourier transform by \(1/Q\). For nonzero centered \(s\),
\[
           \widehat f(s)=
                \frac{(-1)^s\cos(\pi s/Q)}{2\sin^2(\pi s/Q)}.
\]
For example, this follows by differentiating \(\sum_{j=-(Q-1)/2}^{(Q-1)/2}e^{ij\theta}=\sin(Q\theta/2)/\sin(\theta/2)\) twice at \(2\pi s/Q\), and multiplying by \(-1/Q\). Both \(h_c\) are invertible modulo \(Q\). At a nonzero frequency \(s e_i\) the Fourier coefficient of \(F_c\) is
\[
                g_c(s)=\frac{\widehat f(s)+\widehat f(s h_c^{-1})}{nQ^2}.
\]
All frequencies supported on two or more coordinates vanish by additivity. In the scalar product of the two orbit states, invariance removes the first rotation sum and its normalization. Only relative rotations \(0\) and \(n\) keep both points on a single axis. Since \(f\) is even and \(\chi(J^n)=\pm1\), this gives the real number
\[
                \langle a_\chi,F_c b_\chi\rangle
                     =g_c(t-1)+\chi(J^n)g_c(t+1).                    \tag{1}
\]

When \(c=1\), one of the four terms is \(\widehat f(1)/(nQ^2)\), which is negative and has magnitude at least \(1/(4\pi^2n)\). Every other term for \(c=1\), and all four for \(c=2\), have centered frequency of magnitude at least \(t/3\). Indeed if \(|r|<t/3\) and \(rh_c\equiv t\pm1\bmod Q\), the congruence is equality of integers. For \(t\ge65\) this is possible only for \(r=1,c=1\) and the minus sign. At nonzero centered \(s\), \(|\widehat f(s)|/Q^2\le1/(8s^2)\), by \(\sin(\pi |s|/Q)\ge2|s|/Q\). Thus (1) is below \(-0.02/n\) for \(c=1\) and has magnitude below \(0.002/n\) for \(c=2\). Accuracy \(1/(500n)\) and threshold \(-1/(100n)\) recover the actual source bit in every chosen nontrivial sector.

Computing the modular inverse, reducing the four frequencies, and evaluating (1) to \(L\) bits cost polynomial time in \(n,\log t,L\). The smallest nonzero sine is of order \(1/Q\), so \(O(\log Q+L+\log n)\) internal precision bits suffice. One can also estimate (1) by taking the difference of two diagonal expectations on the superpositions of the two orthogonal orbit states. A direct one-coordinate enumeration gave the following independent comparisons. Each row lists the two signs of \(\chi(J^n)\) in the order minus, plus. The orbit normalization is removed only for printing the values \(n\langle a_\chi,F_c b_\chi\rangle\).

| \(t\) | \(\mu_1,\mu_2\) | \(c=1\) correlations, times \(n\) | \(c=2\) correlations, times \(n\) |
|---:|---:|---:|---:|
| 65 | 4097, 3970 | −0.050656902, −0.050639546 | 0.000000821, 0.000023983 |
| 129 | 16385, 16130 | −0.050659742, −0.050655257 | 0.000000100, 0.000006089 |
| 257 | 65537, 65026 | −0.050660389, −0.050659249 | 0.000000012, 0.000001534 |

Here a single high-frequency probe detects the multiplier's residue, and the short-row argument makes that feature a correct first-minimum decision. For an unrestricted dense graph or a general invariant Gram matrix, identifying a row by a Fourier correlation supplies no corresponding guarantee that the row specifies a shortest word. The spectra in this example concern full quadratic energies, not an artificially modified threshold oracle.
