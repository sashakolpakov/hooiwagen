# Sampling affordable field lines by their exact first words

Alexander Kolpakov

Let \(E=\mathbb Q(\eta)\) have dyadic degree \(m\), let \(O=\mathbb Z[\eta]\), and let \(C\) be a full \(O\)-lattice in \(E^2\) with positive \(E\)-invariant rational Gram form. For a supplied squared cap \(B\), call a field line affordable if it contains a nonzero \(C\)-word through \(B\). Write \(N\) for the number of these lines. Given a bound \(W\) on the number of cap words on each line, a randomized approximate counter and sampler uses \(W\operatorname{poly}(\beta,1/\delta,\log(1/\epsilon))\) bit operations and homogeneous rank-two SVP oracle calls for relative accuracy \(O(\delta)\) and counting failure probability \(\epsilon\). Here \(\beta\) includes the input, cap and binary length of \(W\). Each sample returns a true shortest word on its reported line. Individual output line probabilities are within a factor \(1+O(\delta)\) of uniform. On the canonical near-first panel families \(W=\exp(O(\log^2 m))\). [Near-first lines and per-line occupancy](AFFORDABLE_FIELD_LINES_AT_THE_FIRST_GRADE.md) · [Ordinary primitive-vector sparsification, Stephens-Davidowitz](https://doi.org/10.4230/LIPIcs.APPROX-RANDOM.2016.19)

## One projective filter

Embed \(C\) in \(O^2\) by clearing scalar denominators and transport the Gram. Put \(d=[O^2:C]\). Let \(R\ge1\) be an integer bounding the absolute values of all power-basis coefficients of cap words. Integer normal forms and the coordinate inequalities \(|z_i|\le\sqrt{B(G^{-1})_{ii}}\) in ambient coefficient coordinates give \(d,R\) with polynomial bit length. An explicit bound is \(N_{\max}=(2R+1)^{2m}\). Choose an integer \(L\) bounding \(\log(2d)\), \(m\log(2mR)\), and \(m\log(2(mR)^2)\). Then every nonzero coordinate of a cap word, and every nonzero two-by-two determinant of cap words, has absolute field norm between one and \(e^L\).

At a dyadic scale \(X\), draw a uniform rational prime \(p\in[X,2X]\) congruent to one modulo \(2m\), then an order-\(2m\) root giving a place \(\mathfrak p\) above \(p\). For effective absolute \(A,c>0\) and \(X\ge(2m)^A\) sufficiently large there are at least \(cX/(m\log X)\) eligible primes. Apply Thorner–Zaman's Theorem 1.4 to \(E/\mathbb Q\) with the entire abelian group, fixed field \(\mathbb Q\) and conductor parameter at most \(2m\). The two relative errors are bounded by \(O(e^{-c'A}+e^{-c'\sqrt{\log X}})\). Primitive real Dirichlet characters of power-of-two conductor have conductor at most eight, including the trivial character. An exceptional term from any of these fixed functions is negligible for large \(X\). Subtracting the estimates at the interval endpoints proves the claim. Random rejection in the progression and the order test after powering take expected polynomial bit time. Any fixed nonzero integer of absolute value at most \(e^L\) is therefore divisible by the sampled \(p\) with probability at most \(C_0mL/X\), with an effective absolute \(C_0\). [Thorner and Zaman, Theorem 1.4](https://msp.org/ant/2019/13-5/ant-v13-n5-p02-p.pdf#page=6)

Reject if \(p\mid d\) or \(\mathfrak p C\) contains a nonzero word through \(B\). The latter test uses one homogeneous SVP call. Otherwise \(C/\mathfrak p C\cong\mathbb F_p^2\) in ambient coordinates and every cap word reduces to a nonzero vector. All cap words on one line reduce to the same projective point, since their determinant vanishes integrally. Draw an independent uniform point \(b\) of \(\mathbb P^1(\mathbb F_p)\). Take an exact shortest word of
\[
                    C_b=\{x\in C:x\bmod\mathfrak p\in b\}.
\]
If its squared cost is at most \(B\), accept it with independent probability \((p+1)/(2X+1)\). Otherwise return no sample. The two test modules have polynomial-bit normal forms, rank two over \(E\), and indices \(p^2,p\) in \(C\). If a word of line \(U\) is accepted, the entire \(C\cap U\) lies in \(C_b\), so the word is cheapest on its original line as well as on \(C_b\). Collisions between different lines can influence which one is returned.

Fix an affordable line \(U\) before the draw. The probability of a rejected prime or a projective collision of \(U\) with another affordable line is at most
\[
                    C_0m L(1+NW+N)/X.                                \tag{1}
\]
For a word in \(\mathfrak p C\), the rational prime divides the norm of every nonzero coordinate. There are at most \(NW\) words to charge. A collision with another line requires \(p\) to divide the nonzero determinant norm of one fixed representative from each line. This uses only \(N-1\) determinants for the specified \(U\). The remaining event \(p\mid d\) contributes one integer.

Let \(0<\delta\le1/16\) and choose an integer
\[
             M\ge\max\{(2m)^A,\ C_0mL(W+2)/\delta,\ 2\}
\]
within a constant factor of the right side and above the absolute prime-sampling threshold. For \(N\ge1\) and \(X\ge MN\), the probability that one trial outputs \(U\) lies in
\[
             [(1-\delta)/(2X+1),\quad 1/(2X+1)].                     \tag{2}
\]
The lower endpoint counts primes good for this \(U\). At every un-rejected prime, only one projective point can produce \(U\). The independent acceptance factor cancels the variation of \(p+1\). Thus an \(\alpha\) fraction of the affordable lines is promoted to an actual minimizing line with probability \(\Omega(\alpha/M)\) at \(X\in[MN,2MN]\). An arithmetic property that holds only for some nonminimal word on a line requires a separate argument.

One may omit the preliminary SVP test on \(\mathfrak p C\). Reject instead whenever the shortest word returned for \(C_b\) has zero residue. The lower endpoint of (2) still counts precisely the same good-prime event. At every other prime an accepted word must have nonzero residue, and all such words on the same field line reduce to the same point. This retains the upper endpoint of (2) with just one homogeneous oracle call per trial.

## Finding the scale, estimating the count and producing a sample

From the least power of two at least \(MN_{\max}\), scan successive halved scales down to the least power of two at least \(M\). Let \(K_0\) be the number of scales. Its logarithm and \(K_0\) itself are polynomial in \(\beta\). At each scale estimate the hit probability \(h_X\) by \(C_2M\log(K_0/\epsilon_0)\) independent trials, for sufficiently large absolute \(C_2\). Stop at the first empirical hit frequency at least \(1/(10M)\). Use \(\epsilon_0\le\min(\epsilon/10,\delta/(10N_{\max}))\).

With probability at least \(1-\epsilon_0\), the chosen scale satisfies \(X\ge MN\) and \(h_X\ge1/(16M)\). Indeed the least dyadic scale \(X_*\ge MN\) has \(h_{X_*}\ge(1-\delta)N/(2X_*+1)\ge 1/(6M)\) by (2). Multiplicative Chernoff bounds and a union bound prevent missing this scale or accepting any earlier scale of hit probability below \(1/(16M)\). This also accounts for all rejected work at larger scales. If no scale passes, report zero and return no sample. When \(N=0\), every filter fails with certainty under an exact oracle. For \(N>0\) the preceding missed-scale bound charges a false zero. The calibration makes no direct query about the first shell of \(C\).

At the selected scale use an independent batch of \(O(M\delta^{-2}\log(1/\epsilon))\) trials to estimate \(h_X\) to relative error \(\delta\). By (2), multiplying this estimate by \(2X+1\) gives relative error \(O(\delta)\) for \(N\) with failure probability at most \(\epsilon\). For the sampler use fresh independent trials until the first success, with an \(O(M\log(1/\epsilon_0))\) cutoff. On any correctly calibrated scale with a successful sample, (2) gives each affordable line a conditional probability between \((1-\delta)/N\) and \(1/((1-\delta)N)\), also for the first accepted trial before the cutoff. The probability of calibration or sampling failure contributes at most \(O(\epsilon_0)\) to any one output probability, hence \(O(\delta/N)\) even pointwise. The relation remains true conditional on returning a sample. The factor \(N_{\max}\) enters only the logarithmic precision budget. Prime rejection can be capped, and bounded-error SVP calls amplified, with total additional error at most \(\epsilon_0\). Each returned word can be tested for membership and grade. The compiler and oracle together approximately sample the lines; constructing a filter alone does not identify its cheapest word.

## Keeping several lines on one exact first grade

Fix a grade \(G\le B\). Suppose \(N_-\) field lines carry a word of positive cost below \(G\), each with at most \(W\) such words, and \(D_+\) further specified lines each have a word of cost \(G\). Put \(A_0=\max(1,C_0mL)\). Choose \(X\) in the prime-sampling range with \(X\ge c_3W A_0^2\max(1,N_-)\) and \(D_+\ge X\), for a sufficiently large absolute \(c_3\). A single projective filter with probability \(\Omega(1/A_0)\) has squared minimum exactly \(G\) and at least \(D_+/(6X)\) target lines on that first grade. Constructing this random module requires no shortest-word or counting oracle.

Fix one representative of grade \(G\) per target. At a sampled place use its projective reduction, assigning an arbitrary projective point if the representative reduces to zero. Whenever the assigned point equals the random \(b\), its representative survives. Let \(Z\) count these matches. Then \(\mathbb EZ\ge D_+/(2X+1)\). For two different targets, coincidence at a place implies that \(p\) divides their nonzero determinant norm, including when one was assigned an arbitrary point. The chance of that divisibility is at most \(A_0/X\), and the conditional probability of matching the common point is at most \(1/(X+1)\). Hence
\[
        \mathbb EZ^2\le D_+/X + A_0D_+^2/X^2 .
\]
Paley–Zygmund gives \(Z\ge D_+/(6X)\) with probability at least \(c_4/A_0\) for some absolute \(c_4>0\). The chance of \(p\mid d\), an automatically surviving earlier word, or a match with a nonzero earlier reduction is at most \((1+N_-W)A_0/X+N_-/(X+1)\). In the last term all nonzero reductions on a fixed line specify one point. Choosing \(c_3\) large makes the total below \(c_4/(2A_0)\). Removing those outcomes proves the assertion. A dyadic grid covers the unknown earlier count up to a factor of two; picking one scale uniformly costs the number of scales in success probability. This promotion needs a grade with many more designated new lines than earlier lines after the displayed factors. The cumulative near-first lower bound alone gives no such ratio.

## Adaptive filters and the canonical filtration

There is a different price for attempting to recover a short line by the canonical filtration of progressively thinned modules. Take the high-minimum unitary base \(I_0\) in degree \(n=2m\) and any panel submodule \(C\subset I_0\) of index \(\exp(O(n))\), in the unscaled coefficient metric. Use a cap at most \(n\). For \(0\ne x\in C\) define its \(O\)-content in a full lattice \(D\) containing it as the integral ideal \(\mathfrak c_D(x)=\{f(x):f\in\operatorname{Hom}_O(D,O)\}\). Locally its valuation is the common minimum valuation of the coordinates in a local basis.

All such \(x\) through cap \(n\) satisfy \(N_E\mathfrak c_C(x)^2\le e^{O(n)}\). Indeed let \(U=xE\), \(S=I_0\cap U=xJ\) and \(D_U=(x)JO_K I_0^{-1}\). The quotient \(I_0/S\) is torsion-free, so locally the line splits as a direct summand. Thus \(\mathfrak c_{I_0}(x)=J^{-1}\), and restricting the lattice to \(C\) can only enlarge the content ideal and lower its norm. Since \(N_K I_0=1\),
\[
               (N_E J^{-1})^2=|N_K x|/N_K D_U\le e^{O(n)}.
\]
The last inequality uses the full-scale bound \(N_KD_U\ge n^{n/2}e^{-O(n)}\) and \(|N_Kx|\le n^{n/2}\). This also gives \(\operatorname{covol}(I_0\cap U)\ge n^{n/4}e^{-O(n)}\). [Affordable line cofactor and covolume](AFFORDABLE_FIELD_LINES_AT_THE_FIRST_GRADE.md#how-many-affordable-words-can-share-a-line)

From \(D=C\), at each step choose any integral ideal \(\mathfrak q\) using the preceding history. Set \(D'\) to the kernel of a fresh uniform primitive scalar row on \(D/\mathfrak q D\), of index \(N_E\mathfrak q\). This finite module is free of rank two over \(O/\mathfrak q\) by its local bases and CRT. The uniform choice may equivalently be made among its projective rows.

At a place of norm \(p\), take exponent \(e\) in \(\mathfrak q\), and let \(x=\pi^a u\) with \(u\) primitive. For the random row \(\chi\), put \(\ell=\min(e,v_\pi\chi(u))\). For \(1\le j\le e\), direct counting of primitive pairs modulo \(\pi^e\) gives
\[
 \Pr(\ell\ge j)=p^{1-j}/(p+1),\qquad
 \mathbb E[p^{2\ell}]=1+\sum_{j=1}^e(p^{2j}-p^{2j-2})
                                 \frac{p^{1-j}}{p+1}=p^e.
\]
The word survives locally exactly when \(a\ge e-\ell\). In that case its new content valuation is \(a-e+\ell\), by testing divisibility of \(\pi^{-t}x\) inside \(D'\). Hence the expected surviving squared content norm is at most \(p^{2a-e}\). For a single step the survival probability itself is one if \(a\ge e\), and otherwise \(p^{-(e-a)}/(1+1/p)\).

Multiplying the expectation bounds over all places, for each fixed \(x\) the process
\[
          [C:D_i]\,N_E(\mathfrak c_{D_i}(x))^2
                    {\bf1}_{x\in D_i}
\]
is a nonnegative supermartingale, set to zero after loss. Stopping at the first crossing, or applying Ville's inequality, gives probability at most \(N_E(\mathfrak c_C(x))^2/M_0\) that \(x\) survives at any stage of index at least \(M_0\). This includes repeated primes, composite moduli and unbounded stopping times. The ball through \(n\) has at most \(\exp(O(n))\) words by packing balls of radius \(\sqrt{\mu(I_0)}/2\), since \(\mu(I_0)\ge cn\). A union bound gives \(e^{O(n)}/M_0\) for any affordable survivor beyond that index.

If a proper first canonical-filtration subspace of \(D_i\) contains a cap word, it is the \(E\)-line \(U\) of that word. Its ordinary rank is \(m\), and its normalized determinant is at most that of the whole module. Thus
\[
   n^{n/2}e^{-O(n)}
      \le\operatorname{covol}(I_0\cap U)^2
      \le\operatorname{covol}(D_i\cap U)^2
      \le\operatorname{covol}(D_i)
      =[C:D_i]\operatorname{covol}(C).
\]
Since \(\operatorname{covol}(C)=e^{O(n)}\), this requires \(M_0=n^{n/2}e^{-O(n)}\). The probability of acquiring an affordable line by this procedure is therefore at most \(n^{-n/2}e^{O(n)}\). This bound concerns a nested sequence with a fresh uniform row after each history-dependent modulus selection. Choosing a row using a known target, inspecting several candidate rows before retaining a child, and computing shortest words by other methods are outside this experiment. The earlier random marked superideal estimate concerns a single rank-one Hecke operation and the dual Gaussian mass. [Random marked superideal](RANDOM_MARKED_SUPERIDEAL.md)
