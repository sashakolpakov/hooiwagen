# Classical shortest-word search at a linear normalized minimum

Fix an integer \(C\ge1\). For every sufficiently large dyadic degree \(n\) there are integral ideals \(I\) in the canonical coefficient metric for which
\[
                    \mu(I)/g(I)=\Theta_C(n).
\]
Here \(\mu\) is the squared minimum and \(g=(\det G)^{1/n}\) for the ordinary Gram \(G\). From any marked integral basis of such an ideal, a deterministic classical polynomial-time algorithm computes \(\mu(I)\), all shortest words, and the entire closed ball about any given rational target through squared radius \(C\mu(I)\). The algorithm accepts a family built for that fixed \(C\). It also handles any smaller supplied radius. The ideals are nonunimodular. Constructing a member from \(n\) takes expected polynomial time with a verified output, or deterministic \(2^{O(\log n\log\log(2n))}\) time. The solver on a promised marked input is deterministic even when the construction used random choices.

## Choosing one lower ideal and the nested checks

Write \(n=2^k\), take \(m\) the largest dyadic integer at most \(k\), and set \(d=n/m\). Let \(K=\mathbb Q(\zeta_{2n})\), \(\zeta=\zeta_{2n}\), \(E=\mathbb Q(\zeta^d)\), and \(R=O_K\). The canonical energy \(q_0(x)=\operatorname{Tr}_{K/\mathbb Q}(x\bar x)/n\) is the sum of the corresponding lower energies of the \(d\) coefficients in the relative power basis. Let \(p\) be the least prime congruent to 1 modulo \(2n\). Linnik's theorem gives \(2n<p\le n^{O(1)}\), so a deterministic numerical scan finds \(p\) and all its cyclotomic roots in polynomial time. Write \(s=p^{2/m}\). Both \(s\) and \(1/(s-1)\) are bounded by absolute constants. Fix a lower prime \(P\) above \(p\), and let \(H\) be the largest integer with \(s^H\le d\). Thus \(H=O(\log n)\). [Prime supply and split-site charts](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md)

Apply the [simultaneous lower-ideal prime sieve](SIMULTANEOUSLY_DENSE_LOWER_IDEALS_FROM_ONE_AUXILIARY_SPLIT_PRIME.md) to the written lower ideals \(O_E,P,\ldots,P^H\) in coefficient norm. It gives a prime ideal \(A\) of degree one over a prime \(\ell\) in \([(2m)^{2m},2(2m)^{2m}]\), with \(\ell\equiv1\bmod 2m,\ \ell\equiv2\bmod3\). For sufficiently large \(n\), \(\ell>p\). Define \(G_A=\ell^{2/m}\) and \(\mu_j=\mu(P^jA)\). For an absolute \(c>0\),
\[
                   c m G_A s^j\le\mu_j\le m G_A s^j
                   \qquad(0\le j\le H).
\]
The upper bound is Minkowski's bound in dimension \(m\). All \(\mu_j\) can be computed by deterministic exact SVP in \(2^{O(m)}\operatorname{poly}(\text{bit length})\). The sequence is nondecreasing since the ideals are nested. [Micciancio–Voulgaris exact SVP and CVP](https://doi.org/10.1137/100811970)

Take \(h\) maximal with \(s^h\le d\mu_0/(32CmG_A)\). For large \(n\), \(1\le h\le H\), \(s^h=\Theta_C(d)\), and \(h=\Theta(\log n)\). Put
\[
       B=C\mu_h,\qquad w_j=\left\lceil 8B/\mu_j\right\rceil
             \quad (0\le j<h).
\]
These are nested widths, with \(1\le w_j\le w_0<d\) since \(B\le d\mu_0/32\). Algebraic comparisons for \(s^h\) and \(G_A\) use integer powers. The \(d\) primes of \(R\) above \(P\) correspond to the roots \(\omega\rho^i\) of \(X^d-\bar\eta\) over \(\mathbb F_p\), where \(\bar\eta\) is the residue of \(\zeta^d\) and \(\rho\) has order \(d\). Write \(Q_i\) for these primes in this order. Any cyclic start and primitive step are permitted. Form
\[
       b_i=\#\{j<h:i<w_j\},\qquad D=\prod_{i<d}Q_i^{b_i},
              \qquad I=(A R)D,\qquad W=\sum_{j<h}w_j .
\]
All stages refer to this one ordering. The determinant is measured on the actual word lattice. The index of \(I\) in \(R\) is \(\ell^d p^W\), and therefore
\[
              g(I)=G_A\,s^{W/d}.
\]
In particular \(G_A\le g(I)=O_C(G_A)\), since
\[
    W\le h+\frac{8B}{c mG_A}\sum_{j=0}^{h-1}s^{-j}=O_C(d).
\]

## Recovering an actual coset at every stage

Let \(J_j=I\cap(P^j A)R\), so \(J_0=I\) and \(J_h=(P^h A)R\). Prime valuations give
\[
           J_j=(P^j A)R\prod_i Q_i^{\max(0,b_i-j)}.
\]
On the \(j\)-th layer, reduce the \(d\) packets modulo \(P^{j+1}A\), using a common local generator to identify \(P^jA/P^{j+1}A\) with \(\mathbb F_p\). Such a generator is the first ordinary basis element of \(P^jA\) with nonzero image. The reduction of \(J_j\) has zeros at the first \(w_j\) consecutive roots, by the displayed ideal equality or by the split CRT. Its kernel is exactly \(J_{j+1}\).

Start with \(v_0=0\). On a current coset \(v_j+J_j\), express \(t-v_j\) in lower packets and round each to a closest point of \(P^jA\). Erase positions at squared distance greater than \(\mu_j/4\). Every erased position costs more than \(\mu_j/4\) for any candidate. At a retained position, a different point from the chosen nearest costs at least \(\mu_j/4\), including a midpoint tie. Hence if a candidate exists at squared distance at most \(B\), the number \(e\) of wrong retained residue symbols and number \(l\) of erasures satisfy \(2e+l\le 2\lfloor4B/\mu_j\rfloor\le w_j\). In particular \(l>w_j\) permits immediate rejection. Every candidate has the same residue word by the distance \(w_j+1\) of the consecutive-zero code. Recover this word by the errors-and-erasures Berlekamp–Welch linear system and verify it in the actual lattice image. For completeness, after removing known coordinate multipliers and the erasures the code polynomial has degree \(<d-w_j\). An error locator of degree \(\lfloor(w_j-l)/2\rfloor\) times that polynomial is fixed by the correct evaluations. Polynomial division and a mismatch check reject spurious solutions. The earlier [one-layer proof](DECODING_TO_THE_ACTUAL_IDEAL_KERNEL_AT_A_NEAR_LINEAR_NORMALIZED_MINIMUM.md) includes the closed-boundary and false-trial details.

Use integer normal forms to lift the attained residue, add the lift to \(v_j\), and reduce the representative modulo \(J_{j+1}\). All remaining candidates belong to this one coset. Iterate for \(j<h\). The residual target always comes from the original \(t\) and the current representative. The indices of all \(J_j\) are bounded by \([R:J_h]=\ell^d p^{hd}\); reducing modulo an integral HNF of \(J_j\) keeps the representative's bit length polynomial uniformly in \(j\). There is no branching over the successively decoded labels.

At the terminal coset \(v_h+(P^hA)R\) choose a closest point in each lower packet to \(t-v_h\). Every packet disagreeing with this choice costs at least \(\mu_h/4\), so at most \(4C\) packets can disagree. Fix an integer \(a>2\sqrt C\). For each target packet one can list all lower points through \(B=C\mu_h\) by one exact CVP per coset modulo \(aP^hA\); two such points in the same coset would have distance strictly larger than \(2\sqrt B\). There are \(a^m\) calls and at most \(a^m\) points per lower list. Try all choices at up to \(4C\) exceptional positions, use the chosen nearest points elsewhere, and check the candidates in the original physical ball. This costs \(d^{O(C)}2^{O_C(m)}\operatorname{poly}(\beta)\), with \(\beta\) including the rational target. All ties are retained. The same test at the origin returns only the zero residue at each layer, as zero is itself a candidate. Since the product ideal \(J_h\) contains a lower minimum on one packet and has minimum \(\mu_h\), it follows that \(\mu(I)=\mu_h=\Theta_C(nG_A)\). This proves the normalized-minimum claim.

## Bare marked input and bit cost

For any marked integral basis of the promised model, \(\sqrt{\det G_{\rm in}}=[R:I]\) is a positive integer. Strip the full power of the known \(p\), and recover \(\ell\) by an exact integer \(d\)-th root. Verify its interval, primality and congruences. In particular \(\ell\equiv5\bmod12\), so 3 is a quadratic nonresidue. The residue \(3^{(\ell-1)/(2m)}\) has exact order \(2m\); its \(m\) odd powers enumerate all lower prime sites \(A\) without a numerical search to \(\ell\). Enumerate the lower sites \(P\) at \(p\), these \(m\) options for \(A\), and all common starts and primitive steps over \(P\). These banks are polynomial numerical in \(n\). For each trial compute the actual lower minima, \(h,w_j\), and the candidate ideal. Invalid parameters, a failed norm/index check, or an insufficient zero run can be rejected directly.

In the input mark's cyclic rational basis acquire its fractional ideal \(I_{\rm in}\) and trace weight \(\alpha\). A proposed model \(I_{\rm mod}\) yields the fractional ideal \(U=I_{\rm mod}/I_{\rm in}\). Test \(U\bar U=(\alpha)\), then apply the deterministic prescribed-generator algorithm to obtain \(c\) with \(U=(c),\ c\bar c=\alpha\), if it exists. This identifies an isometry from the input to the candidate, including the physical metrics and affine targets. Stop at the first verified model and use its decoder. A promised input always has a passing trial. A general input on which recognition fails has no answer from this test. The largest lower SVP/CVP dimension is \(m\le\log_2 n\); all upper ideal arithmetic, HNF, original-bit sizes and the number of trials are polynomial. The separate generation clocks follow from the lower prime sieve and the numerical scan for \(p\). [Lenstra–Silverberg, Theorem 1.3](https://www.math.uci.edu/~asilverb/bibliography/CMorders.pdf#page=2)

This construction composes many detected affine congruences on one word while retaining its original metric. The two ingredients beyond the single-window family are the simultaneous lower minima and the increasing depth of the prime-power modulus. General marked ideals can have different lower ideal classes, prime profiles and physical metrics. An unrestricted search would still need a theorem that the input supplies a suitable sequence of certified reductions.
