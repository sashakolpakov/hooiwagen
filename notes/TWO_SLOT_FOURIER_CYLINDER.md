# Conditional Fourier preparation on one Gaussian coordinate pair

On the native input \(n=64,\ p=65537,\ \omega=13987\), prepare the 62 outside coefficients first, then enforce the full native condition on two fixed sites. With an input cap of three, the unconditional probability of an original minimum is **0.00823026112304**. From the cap and rotation symmetry alone one can certify **0.000488597386925** before auditing the first shell. A degree-two closest-point decoder on the same outside state gives probability **0.00829587519831**. [Executable replay](../code/experiments/two_slot_fourier_cylinder.py)

## Preparing the two registers

Write \(h_j=\omega^j\bmod p\), choose the active sites \(0,n/2\), and put \(i_p=\omega^{n/2}\), so \(i_p^2=-1\bmod p\). For a known integer physical cap \(B\), first prepare equal amplitudes for the outside energy \(t=0,\ldots,B\), then uniform amplitudes on the \(N_{n-2}(t)\) outside integer words of squared norm \(t\). The energy register can be erased from the outside word. Here all these shells are nonempty. Generally one can give empty arms a failure flag for the same formula. Counts and reversible rank/unrank follow from the coefficient-digit recurrence
\[
 N_d(t)=\sum_{j^2\le t}N_{d-1}(t-j^2),\qquad N_0(t)=\mathbf1_{t=0},
\]
using \(O(n(B+1)(1+\sqrt B))\) integer additions and polynomial output bit length. The coordinate split has a unique physical parse.

For a given outside word, let \(g\) be the negative of its native syndrome. On two active sites independently prepare uniform \(d\in[-L,L]^2,\ z\in\mathbb F_p\) and insert the phase \(\exp(2\pi i zg/p)\) before computing \(v=d+z(1,i_p)\bmod p\). Let \(a=(a_0,a_1)\) be a shortest Gaussian kernel row, found by Gauss reduction on \((p,0),(-i_p,1)\). Choose the strict half-width \(L=\lfloor(p-1)/(2\|a\|_1)\rfloor\), \(b=2L+1\). The two rows of \(A\) are \(a,(-a_1,a_0)\). Both annihilate \((1,i_p)\) modulo \(p\), and \(L\|a\|_1<p/2\). Thus \(d=A^{-1}\operatorname{center}_p(Av)\), \(z=v_0-d_0\bmod p\), which clears the input registers. Fourier transformation with the negative exponential outputs a pair \(y\) satisfying \(y_0+i_p y_1=g\). Its probability at a particular such pair is exactly
\[
 \frac{b^2}{p}w_{|y_0|}^2 w_{|y_1|}^2,\qquad
 w_j=\left|\frac{\sin(\pi bj/p)}{b\sin(\pi j/p)}\right|,\qquad w_0=1 .
\]
Indeed summing the phase in \(z\) enforces the affine constraint, and the two remaining finite geometric sums give the factors. The resulting joint physical state is normalized before any ground-energy test. Center the two measured residues as integers. The assumption \(p>2\sqrt B\) makes this lift unique for affordable words. The finite transform and finite-interval preparations can be synthesized to the desired accuracy in time polynomial in \(\log p\) and the precision. [Input-certified Fourier box](GUARDED_DUAL_BOX.md)

For general split \(p\), the Gaussian kernel is a principal ideal of Gaussian norm \(p\). Hence \(\sqrt p\le\|a\|_1\le\sqrt{2p}\). When \(p\ge\max(100,16B)\), one has \(b\ge\sqrt p/2,\ b\le\sqrt p+1\), and \(bj/p\le1/2\) for \(j\le\sqrt B\). The sine inequalities give \(w_j\ge2/\pi\). Thus **every** affordable compatible pair, once its actual outside word has been prepared, receives conditional probability at least \((2/\pi)^4/4\). The amount of initial probability assigned to the outside remains consequential.

## A computable orbit bound

Each opposite pair \((f_j,f_{j+n/2})\) of a nonzero word appears at the two active sites under four of its \(2n\) signed rotations, up to swap and signs. The rotations are distinct because \(X\) has order \(2n\) in the field and \(f\ne0\). For energy \(E\le B\) the entire orbit has probability
\[
 \frac{4b^2}{p(B+1)}
 \sum_{j<n/2}
 \frac{w_{|f_j|}^2w_{|f_{j+n/2}|}^2}
 {N_{n-2}(E-f_j^2-f_{j+n/2}^2)} .
\]
No probability of selecting a winning split has been omitted. The active sites are always the same, and the uniform choice of outside grade has probability \(1/(B+1)\).

Minimize this expression using only \(B\) and the input. For each \(E=1,\ldots,B\), a dynamic program adds \(n/2\) pairs \((a,b')\) of nonnegative absolute digits, minimizing the accumulated cost at total energy exactly \(E\). The local cost is \(w_a^2 w_{b'}^2/N_{n-2}(E-a^2-b'^2)\). Impossible outside energies may be excluded. Round the trigonometric factors downward for a certified lower bound. This uses \(O(n(B+1)^3)\) candidates across all \(E\) and gives a lower probability for every shortest orbit through the cap. With input-priced interval arithmetic, the integer and precision costs also count. Without a bound on outside shell sizes the probability can still be small.

## Degree-64 audit

Here \(i_p=-256\) and Gauss reduction gives \(a=(256,1)\). The strict half-width is 127 and \(b=255\). For a cap independent of a minimizing word, take the least \(1+\operatorname{center}_p(\omega^j)^2\), \(1\le j<n\). The binomial \(X^{44}+2\) gives five. As a second input control, ordinary native-basis LLL gives cap three; eight rows already attain it. The outside counts through five are \(1,124,7564,302560,8925644,207087192\).

| Input cap | Orbit floor through cap | Actual ground probability | Direct two-slot completion |
|---|---:|---:|---:|
| 5, binomial | 0.000000456760603854 | 0.00548684074869 | 0.00553058346554 |
| 3, native LLL | 0.000488597386925 | 0.00823026112304 | 0.00829587519831 |

The cap-five and cap-three floor calculations tried 1,530 and 565 admissible transitions respectively. All sine factors were enclosed with 192-bit ball arithmetic and rounded to a 96-bit dyadic mesh. The final interval for each actual probability has width below \(2^{-90}\). After setting both policies, an independent audit looked up a complementary signed site on each of 8,064 signed two-site sums. Distinct nonzero signed powers exclude energies one and two. The audit found all 128 words of energy three in a single orbit. Of these words, 120 have zero occupied active sites, four have one and four have two. This concentration on one pair is why the actual mass exceeds the orbit floor; without that data the floor also covers three nonzero sites in three different opposite pairs. [Exact replay](../code/experiments/two_slot_fourier_cylinder.py)

For the direct completion column, solve the affine Gaussian closest-point problem using orthogonal kernel basis \(a,(-a_1,a_0)\) of squared length \(p\). Round the coordinates of \((g,0)\) in this basis and subtract the rounded kernel point to obtain a shortest representative for the syndrome. With \(p>4B\), every affordable pair is the unique closest representative. On the same outside register, accept that pair only if the actual total energy passes the mark. This obtains the displayed probability by replacing the conditional Fourier factor by one on each genuine ground word. It is a reversible arithmetic baseline and also permits classical sampling. The source and the audit use no syndrome table of size \(p\). On this fixture the source gives a certified normalized state even though elementary degree-three search and ordinary LLL can already produce a minimum.
