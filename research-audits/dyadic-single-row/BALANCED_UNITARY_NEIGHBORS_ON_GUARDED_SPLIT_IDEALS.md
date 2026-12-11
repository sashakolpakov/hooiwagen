# Testing guarded split-prime orientations with one unitary neighbor

On the guarded split ideals, one homogeneous **canonical unitary** neighbor in the original cyclotomic field can test an arbitrary assignment of some mask bits. Its coefficient at a known grade is an explicitly known positive integer when every specified bit matches, and zero on every mismatch. This works even when all the primes being tested remain inert in every higher standard dyadic conductor.

The earlier gap test used one index-\(p\) subideal per bit. Here each positive multiplication at a prime is paired with inverse multiplication at its conjugate. The new denominator valuations require longer guards. A public shift determined by the lower first shell works even when its prime valuations vary. A separate prescribed-norm procedure below computes the coefficient and an associated cold theta value on its stated input families, including on neighbors failing the mask test. [Index-\(p\) comparison and guarded model](READING_GUARDED_SPLIT_ORIENTATIONS_BY_NEIGHBOR_MINIMA.md) · [Norm-one recognition with its numerical criterion](NORM_ONE_RECOVERY_ON_GUARDED_SPLIT_IDEALS.md)

## One canonical query

Write \(K=\mathbb Q(\zeta_{2n})\), \(F=\mathbb Q(\zeta_{2d})\), \(e=n/d\), with proper dyadic \(d\mid n,\ d\ge2\). Let \(R=O_K\), \(p\equiv1\bmod 2n\) prime, and \(Q\ne\bar Q\) a prime of \(F\) above \(p\). Number the primes \(P_j\) of \(K\) over \(Q\) by roots \(r_0\delta^j\) with \(\delta\) of order \(e\). Their conjugates have the reciprocal ordering. The grade \(q_0\) is the normalized trace of \(x\bar x\), in the relevant field. Define

\[
 I_S=\prod_{j\in S}P_j/\bar P_j,\qquad
 t=p^{2/d},\qquad E=\mu(Q,q_0),\qquad \mathcal W=\operatorname{Min}(Q,q_0).
\]

Assume the source \(U=uI_S\) with \(u\bar u=1\), with unknown \(u,S\). Two disjoint public runs of \(W\) sites are fixed, the first in \(S\) and the second outside \(S\). Reserve two more public sites outside the runs, one known zero \(j_0\notin S\) and one known one \(j_1\in S\). Other fixed sites are allowed. The source chart, prime, numbering and guard locations are understood as part of this promise. Computing \(\mathcal W\) costs \(2^{O(d)}\operatorname{poly}(\beta)\) in the written length \(\beta\), by exact SVP and the nearest representatives in \(Q/3Q\).

Select the lexicographically maximal pair \((a,b)=(v_Q(z),v_{\bar Q}(z))\) attained by \(z\in\mathcal W\), and let \(\mathcal W_{ab}\) be the words attaining it. Thus \(a\ge1,\ b\ge0\). The norm bound \(p^{a+b}\le |N_F z|\le E^{d/2}\) gives \(t^{a+b}\le E\). Require

\[
             W\ \ge\ 2E\,t^{a+b+2},\qquad 2W+2\le e.                 \tag{1}
\]

To ask for zeros on \(T_+\) and ones on \(T_-\), take disjoint subsets of the free sites and put \(L_+=T_+\cup\{j_0\}\), \(L_-=T_-\cup\{j_1\}\). Compute

\[
 \Delta=\prod_{j\in L_+}(P_j/\bar P_j)^a
         \prod_{j\in L_-}(P_j/\bar P_j)^{-(b+1)},\qquad V=\Delta U .
\]

Then \(V\bar V=R\). It has no positive grade below \(E\). At grade \(E\) the exact coefficient is

\[
 [q^E]\Theta_V=
 \begin{cases}
 e\,|\mathcal W_{ab}| & T_+\cap S=\varnothing,\quad T_-\subseteq S,\\
 0 & \text{otherwise}.
 \end{cases}                                                         \tag{2}
\]

For the proof remove the isometric scalar \(u\), writing the modified exponents \(s_j\) over \(Q\) and \(-s_j\) over \(\bar Q\). They satisfy \(-b-1\le s_j\le a+1\). In the relative expansion \(x=\sum_{k<e}\zeta_{2n}^k x_k\), each packet \(x_k\) belongs to \(Q^{-(b+1)}\bar Q^{-(a+1)}\). This follows by extending that lower ideal and using the relative integral power basis. Every nonzero packet costs at least \(t^{-(a+b+2)}\) by AM–GM. Orthogonality of the packets leaves at most \(W\) occupied positions through \(2E\).

On the unchanged zero run the upper word \(x\) is integral on *both* fibers. At \(Q\), begin with \(p^{b+1}x\). Its lower coefficients are integral at \(Q\), and its evaluations vanish on that run. On the occupied coefficients the first consecutive evaluation rows give a square Vandermonde minor on the distinct \(\delta^k\), times units. Hence all those coefficients vanish modulo \(Q\). Repeat with powers \(b,b-1,\ldots,1\) to remove every \(Q\)-pole. At \(\bar Q\) use powers \(a+1,a,\ldots,1\) and the reciprocal run. All coefficients are now integral. The unchanged one run gives one final set of zero evaluations at \(Q\) for \(x\) itself, placing every packet in \(Q\).

Strictly below \(2E\), a nonzero word must therefore have a single packet \(\zeta_{2n}^k z\). At grade \(E\), \(z\in\mathcal W\). The two reserved sites require \(v_Q(z)\ge a\) and \(v_{\bar Q}(z)\ge b\), hence equality in both by the lexicographic choice. An incorrect bit requires one more valuation in one of these coordinates. On a correct test every \(z\in\mathcal W_{ab}\) meets all local orders. The \(e\) packet positions are disjoint. This proves (2), including the off-model NO case.

If \(t^2>2E\), every lower word of grade less than \(2E\) in \(Q\) has valuation pair \((1,0)\). An extra \(Q\) or \(\bar Q\) factor would cost at least \(t^2\). Thus ordinary \(+1,-1\) shifts suffice, and **every NO neighbor has squared minimum at least \(2E\)**. For one-sided zero tests in this regime the weaker \(W\ge2Et^2\) suffices, using \(V/u\subseteq\bar Q^{-2}R\). Without the extra inequality, (2) gives the integral separation \(E\) versus at least \(E+1\).

## Computing the coefficient and a theta value

The following algorithms do not use a theta or shortest-word oracle on \(V\). They assume the promised origin \(U=uI_S\) and the public query data above. Given \(V\) alone with these data, recover the original input as \(\Delta^{-1}V\). Fix any constant \(c<4\cdot3^{16/27}\).

* If \(t\le c\), use the prescribed-norm list on \(U/(QR)\) with target \(1\). Its numerical norm parameter is exactly \(t\). A true \(u\) occurs. For each candidate, read the proposed mask from valuations, then verify its entire ideal equality and both runs. A passing model gives the actual mask: a norm-one isometry between any two allowed models permutes their common finite nonzero first shell, hence is a root of unity. Read (2) using this mask. The lower computation and all false branches cost bounded-error expected quantum \(2^{O_c(\log^2(2n))+O(d)}\operatorname{poly}(\beta)\).
* If \(t^2>2E\), a separate YES-recognition test works even for \(t\) growing. On a YES, the shifted exponents are again all zero or one. **All tested output bits are known**: a prescribed zero becomes one and a prescribed one becomes zero. Include these, the runs and other known bits in an output mask template, leaving \(s\) sites free. Its common subideal is \(C=G\prod_{\mathrm{free}\ j}P_j\), where \(G\) contains precisely the known positive ratios \(P_j/\bar P_j\). If \(p^{2s/n}\le c\), run the prescribed-norm list on the *queried* \(V/C\) and check exact ideal equality to this output template. The list parameter is \(p^{2s/n}\) on either outcome since \(V\bar V=R\). A YES has the required true gauge. On a NO the \(2E\) gap excludes every such model, so no spurious candidate can pass. This gives the same complexity with the explicit list-error probability on YES, which can be reduced by independent repetition. It needs no initial model solver on unrestricted \(S\). A collection of nearly complete templates need not contain a match.

In both cases, the exact coefficient in (2) computes an actual scaled theta value at a precision sufficient to read that coefficient. Put \(y=(n+1)/n\), \(k=\lceil\sqrt{n\lceil\log_2(8E+24)\rceil+10}\rceil\), \(z=\exp(-\pi yk^2)\). Choose an integer \(P\) with \(E\log_2(1/z)+2\le P\le E\log_2(1/z)+4\), by constant-absolute-error approximation at the midpoint. With \(A=[q^E]\Theta_V\), return \(1+A z^E\) rounded to absolute error \(2^{-P-2}\). Relative to \(z^E\) the omitted positive tail is bounded by \((2E+5)^n\sum_{j\ge1}(2^n z)^j<1/64\) using integral-lattice packing. Thus the answer approximates \(\Theta_{kV}(iy)\) to absolute error \(2^{-P}\), with \(P=O(n E\log(2E))\). The lattice \(V\) itself is canonical; the same cold value is \(\Theta_V(ik^2y)\). A separately supplied unscaled interior CM value at the precision of the CM theorem would also read (2). The present evaluation computes the stated cold precision. [Packing tail and absolute errors](SEARCH_FROM_SCALED_CONGRUENCE_THETA_VALUES.md) · [Single CM scalar readout](THETA_READOUT_AT_A_RATIONAL_IMAGINARY_TIME.md)

## Families with no further splitting

Choose \(p\equiv1+2n\bmod4n\). It splits completely in \(K\), while its order modulo \(2nt'\) is \(t'\) for every dyadic \(t'>1\), by the valuation of \(p-1\). Each site over \(p\) therefore has just one lift to the upper field of degree \(nt'\). Statements (1) and (2) take place entirely downstairs.

For fixed sufficiently large dyadic \(d\), take \(p\le n^L\) in this progression using a fixed effective dyadic progression exponent \(L\), and choose \(d>8L\). Since \(t\le E\le dt\), eventually \(t^2>2E\) and \(W=\lceil2Et^3\rceil=o(e)\). There are \(2^{e-2W-2}=2^{\Theta_d(n)}\) distinct allowed nonprincipal ordinary classes with \(E\ge(2n+1)^{2/d}\). The unitary class and distinctness argument is the common-shell argument in the cited source. The output-template evaluator applies on all these source masks whenever the test leaves at most \(\lfloor n/\log_2p\rfloor\) sites free, taking \(c=4\). Equally, an initial promise of that many unspecified sites covers every query on those bits.

For unrestricted masks *and* unrestricted tests take \(d\) the least dyadic integer at least \(\log_2^2 n\) and \(2^d<p\le2^{d+1}\) in the same progression. The effective prime count and lower short-word exclusions in the prescribed-norm paper apply with modulus \(4n\) and residue \(1+2n\): the class belongs to the same abelian Galois group, the only possible primitive real characters still have conductor dividing eight, and the main term changes by a factor of two. After omitting primes dividing norms of nonzero lower words through \(d/32\), many choices remain. Then \(d/32<E\le5d,\ t<5\). In general \(t^2>2E\) need not hold here. Use the measured \((a,b)\) of (2) and \(W=\lceil2E^2t^2\rceil=O(d^2)\), which implies (1). The first evaluator with \(c=5\) covers every transported source in \(2^{\Theta(n/\log^2 n)}\) distinct nonprincipal classes at normalized minimum \(\Theta(\log^2 n)\). The scan for a generating prime and all lower computations take \(2^{O(d)}\operatorname{poly}(n)\). [Effective progression and exclusions](NORM_ONE_RECOVERY_ON_GUARDED_SPLIT_IDEALS.md#an-infinite-family-with-growing-minimum) · [Effective dyadic prime estimate](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#choosing-the-prime-at-fixed-lower-degree)

For a finite instance take \(n=32768,\ d=16,\ p=65537,\ Q=(2-\zeta_{32})\). The earlier lower enumeration gives \(E=5,\ |\mathcal W|=32\). With \(e=2048\), the element \(3491\bmod p\) has \(3491^e=2\) and \(3491^n=-1\bmod p\). Here \(W=\lceil10p^{3/8}\rceil=641\) leaves \(764\) free bits after both reserved sites. The grade-five coefficient is \(65536\) on a match, and every mismatch has no positive grade below ten. The arithmetic and the proven lower shell yield these counts without executing the quantum list at degree 32768. [Verified degree-16 lower shell](READING_GUARDED_SPLIT_ORIENTATIONS_BY_NEIGHBOR_MINIMA.md#a-degree-4096-example)
