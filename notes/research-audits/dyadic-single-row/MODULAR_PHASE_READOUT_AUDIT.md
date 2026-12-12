# Modular energy phases and a winning physical parity

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\), and let \(q(x)\) denote squared coefficient length. The input graph is
\[
 \Gamma_H(Q)=\{(x,y)\in R^2:y=Hx\bmod QR\},\qquad H=1\bmod 2R,\quad Q=2^t .
\]
For a supplied physical input residue \(a\in R/QR\), its minimum lift energy is
\[
 E_H(a)=q(\operatorname{center}_Q a)+q(\operatorname{center}_Q Ha).
\]
Either centering convention at \(Q/2\) has the same energy. One negacyclic product and scalar rounding compute this integer in polynomial bit time. The following two graphs have identical functions \(a\mapsto E_H(a)\bmod 2Q\), different first occupied energies, and disjoint sets of minimizing physical input parities. The phases tested here use the **total Euclidean energy** with denominator dividing \(2Q\). An observer can choose arbitrary common weights on \(a\), including conditioning on its parity.

## A pair with exact first shells

Take \(n\ge16\), put \(i=X^{n/2}\) and \(P=X-X^{-1}\), and choose any even integer \(b\ge0\). Write \(C=1+bi\), \(D=1-bi\), \(N=1+b^2\). Then \(CD=N\) is odd and \(P+\bar P=0\). Choose any power of two \(Q>8N\). Compare \(H_0=1\) to
\[
 H_1=(C/D)\bigl(1+(Q/2)P\bigr)\pmod{2QR}.
\]
The inverse of \(D\) is \(C/N\bmod 2QR\). When writing the graph basis below, take an integral lift of the displayed class modulo \(2QR\). The graph itself uses only its reduction modulo \(QR\). Both slopes are one modulo two. The choice \(b=0\) gives the elementary pair \(1,1+(Q/2)P\), already at \(Q=16\).

**Pointwise phase equality.** We have \(H_1\bar H_1=1\bmod 2QR\). The factor \(C/D\) has norm one, the linear terms from \(P\) cancel, and \(2Q\) divides \(Q^2/4\). For every lift \(x\) of \(a\), changing its coordinates by multiples of \(Q\) changes \(q(x)\) by a multiple of \(2Q\). Taking constant terms in \(x\bar x H_1\bar H_1\) therefore gives
\[
                 E_{H_1}(a)=E_{H_0}(a)=2q(x)\pmod {2Q}
                 \quad\text{for every written }a.
\]
Thus the two graphs give the same weighted sum of \(\exp(2\pi i k E_H(a)/(2Q))\) for every integer \(k\) and every common weight function on the input residues. This includes every physical input parity and, since \(Hx=x\bmod2\), every parity restriction on both tracks. The standard graph basis has columns \((e_j,H e_j)\) and \((0,Q e_j)\). Its two written Gram matrices agree entry by entry modulo \(2Q\), using \(H_1=1\bmod2R\) in the cross block. Finer output-coordinate data or changing the relative energy price of individual axes is a different observation.

**Minimum and parity.** Slope one has minimum \(2\), attained precisely at \((e,e)\) for the \(2n\) signed coordinate vectors \(e\). For slope \(H_1\), consider a word through \(q(x)+q(y)\le8N\). The graph forces \(Dy-Cx\in(Q/2)R\), whereas
\[
        \|Dy-Cx\|\le\sqrt{2N(q(x)+q(y))}\le4N<Q/2 .
\]
Hence \(Dy=Cx\). The ideal \((C,D)\) contains \(C+D=2\) and \(CD=N\), so it equals \(R\). Consequently \((x,y)=(Dw,Cw)\) for some \(w\in R\), even if \(R\) has nontrivial class group. After substitution the graph congruence is exactly \(Pw=0\bmod2R\), since \(C\) is a unit there. The physical energy is \(2Nq(w)\).

In characteristic two the kernel of \(P\) consists of the four coefficient strings of period dividing two. A nonzero such string has weight at least \(n/2>4\). Hence a nonzero \(w\) through \(q(w)\le4\) must be even, and all possibilities are \(w=\pm2X^j\). These all satisfy the graph. The minimum is \(8N\) with \(2n\) minimizing words, each with even physical input. Taking the smallest dyadic \(Q>8N\) gives \(Q\le16N\) and a ratio of minima \(4N=\Theta(Q)\). In degree eight the minimum is still \(8N\), with additional ties from the two period-two parities of weight four.

## What the modular and positive theta sums cost

There is a priced global computation on these examples. Each unweighted phase sum above is \(g(k,Q)^n\), where \(g(k,Q)=\sum_{j\bmod Q}\exp(2\pi i k j^2/Q)\). For even \(k\) and \(Q\ge2\) use \(g(k,Q)=2g(k/2,Q/2)\), with \(g(k,1)=1\). For odd \(k\) use \(g(k,2^t)=2g(k,2^{t-2})\) when \(t\ge4\). The even indices contribute the right side and translation by \(2^{t-2}\) cancels the odd terms. Directly sum the at most eight terms at \(t\le3\). This computes the value exactly in \(\mathbb Z[\zeta_8]\) in \(\operatorname{poly}(n,\log Q,\log(2+|k|))\) bit operations, including the final power with output coefficients of \(O(n\log Q)\) bits. For a specified input parity in each coordinate, the even-coordinate factor is \(2g(k,Q/4)\) and the odd factor is its difference from \(g(k,Q)\), in the order \(g(k,Q)-2g(k,Q/4)\). The product is equally affordable. Pointwise equality for arbitrary weights does not require an efficient representation or summation algorithm for those weights.

For a positive or formal theta variable \(z\), let \(\theta_{u,Q}(z)=\sum_{j=u\bmod Q}z^{j^2}\). The full physical series is exactly
\[
  \Theta_H(z)=\sum_{a\in R/QR}\prod_{j=0}^{n-1}
             \theta_{a_j,Q}(z)\theta_{(Ha)_j,Q}(z).
\]
Restricting \(a\) to a specified parity gives the corresponding conditional series. A direct implementation enumerates \(Q^n\) residues. Through energy \(T\), ordinary truncated multiplication takes \(O(n(T+1)^2)\) integer operations per row after forming its factors, on coefficients with \(O(n\log(2+T))\) bits. Extracting only the minimum simplifies the row price to the single integer \(E_H(a)\), with \(Q^2\) the shortest nonzero lift of \(a=0\). The outer minimization over \(a\ne0\) remains. The modular phase computation above removes that enumeration for its particular scalar observables and loses the Euclidean ordering. At finer phases the result can depend on the centered representatives. Indeed \(2Q\) is the gcd of all differences \((x+Q)^2-x^2\) for integer \(x\). A cost-aware computation there, or at positive \(z\), remains possible in principle.

The distinction also applies to duplication in lattice coordinates. For any lattice \(L\) the change \(u=x+y,v=x-y\) gives
\[
 \Theta_L(z)^2=\sum_{c\in L/2L}\Big(\sum_{u\in c+2L}z^{\|u\|^2/2}\Big)^2 .
\]
The two variables on the right have the same class modulo \(2L\). The identity has \(2^{2n}\) such classes on a two-track graph, compared to \(2^n\) physical input parities in the preceding decomposition. A price for the sum or for a winning term must account for this distinction. Integral even lattices admit exact low-coefficient recovery from positive theta values at explicit precision, using \(2T\) positive evaluations and \(O(T\log(2n+1))\) precision bits through Fourier degree \(T\). This prices interpolation given the values. At binary thresholds the number of calls and precision can themselves be large. [Theta evaluation audit](../sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md)

## Relationship to local equivalence and other graph readouts

The repo already gives examples with matching intrinsic finite Gram distributions and separated minima in each of the two marked graph genera. For the present pair the same all-modulus conclusion holds when local coordinates may change. At the dyadic place put \(A=1+H_1\bar H_1=2V\). The real unit \(V\in1+Q\mathcal O_{K^+,2}\) has an integral square root \(v\), by the convergent binomial series for \(1+8\mathcal O_{K^+,2}\). In the two-column graph basis complete the Hermitian square using \(Q\bar H_1/A\), integral since \(Q/2\) is integral and \(V\) is a unit. This gives \(\operatorname{diag}(A,Q^2/A)\). Rescaling the basis by \(v^{-1},v\) gives \(\operatorname{diag}(2,Q^2/2)\), the corresponding form for \(H_0\). At odd places both graphs equal the full ambient lattice. These isometries identify intrinsic unweighted finite quadratic sums at every modulus. The pointwise comparison above instead keeps the same physical input \(a\), for phases of denominator dividing \(2Q\). Both graphs have elementary minimum algorithms. The separation concerns the specified observations. [Marked graph genera](TWO_MARKED_GENERA.md) · [Earlier theta local data gap](../../THETA_LOCAL_DATA_GAP.md)

Three existing bounds concern different operations. A physical prefix trellis can require \(2^{\lfloor n/64\rfloor}\) affordable states on a folded graph at its actual minimum. Unrestricted carry-parity occupancy is NP-complete at a cap that can exceed the true minimum. With a supplied constant-norm multiplier on a signed-radix cycle and a verified short-word guard, one near-shell signed-orbit parity really is computable with two integer square roots. This last computation uses the integral multiplier and guard to reduce the actual ball to a scaled orthogonal lattice. [Binary trellis](HALVING_AND_BINARY_TRELLIS.md) · [Carry parity](BULK_CARRY_PRICING.md) · [Signed-radix scalar computation](../../BALANCED_BINARY_THETA_SECTIONS.md)

The frozen replay checks the full written Gram congruence and the complete guarded shell in six cases. At degree 16 with \(b=2,4\) it gives squared minima \(40,136\), each with 32 even-input minimizers. In degree eight at \(b=0\) it finds all 48 ties, including 32 with nonzero input parity. Its exhaustive step uses only integer words of squared norm at most four. [Protocol](modular-phase-replay/PROTOCOL.md) · [Standard Python replay](../../../code/research-audits/dyadic-single-row/modular-phase-replay/check.py) · [Exact results](../../../code/research-audits/dyadic-single-row/modular-phase-replay/results.json)
