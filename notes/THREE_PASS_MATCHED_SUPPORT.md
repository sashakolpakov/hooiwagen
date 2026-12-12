# Three shuffled shear passes with sparse dual coordinate pairs

Let \(D=rn\), with \(n\) dyadic, and let \(S=S_1S_2S_3\) be an ordinary integral change of basis on a marked systematic graph of ring rank \(r\). Each pass updates each target column once by adding or subtracting a different current column. Coordinates on the native and written sides obey \(u=Sw\). The marks obey \(SJ=J_0S\), with the signed block shift \(J_0\) known. Consider the three schedules defined below.

* For all sufficiently large \(D\), a positive proportion of these schedules force every nonzero integral pair \(u=Sw\) to have at least \(\lfloor D^{1/3}/32\rfloor\) occupied coordinates on one side.
* Every schedule in this family, including every choice of signs and the schedules satisfying the lower bound, has \(D\) independent integral dual pairs \(S^{-T}w^*=u^*\) with \(\|u^*\|_1\le9\) and \(\|w^*\|_1\le3\). Enumerating dual pairs thus recovers a verified systematic chart deterministically in \(D^{O(r)}\operatorname{poly}(\beta)\) time from the public marks and Gram of bit length \(\beta\). The usual graph enumeration then gives the complete shortest shell in an additional \(D^{O(m^2)}\operatorname{poly}(\beta)\) for modulus \(m\). This is polynomial for fixed \(r,m\) and quasipolynomial for polylogarithmic \(r,m\). The orders realizing the lower bound are private in the existence proof.

## The schedules and the binary lower bound

Use \(t\) for middle coordinates after \(S_1\), and set \(A=S_1,\ C=S_2^{-1},\ B=S_3^{-1}\). The primal pairs are precisely
\[
                    (u,w)=(At,BCt),\qquad S=AC^{-1}B^{-1}.
\]
Choose two independent uniform orders of the \(D\) indices. On either ordered cycle each target uses its successor as donor, with the last targeting the first as donor. Schedule the first cycle's updates in reverse visit order and the third cycle's updates in forward visit order. This makes both \(A\) and \(B\) prefix accumulators in their respective orders, with signs at each update. Modulo two an accumulator outputs the ordinary prefix-sum word, then adds its final bit to its first position. In the middle pass, update targets \(1,\ldots,D\) in this order, using respectively donors \(D,1,2,\ldots,D-1\). Its chronological inverse update of the coefficient vector gives
\[
        Ct=\partial t+t_1 e_{D-1}\pmod 2,\qquad
        (\partial t)_i=t_i+t_{i+1}
\]
with cyclic subscripts. Indeed, the update at target 1 has already changed coordinate \(D\) when that last target adds its value to coordinate \(D-1\). All signs give the same formulas modulo two. The probability below concerns only the orders of the two outer cycles.

For a fixed binary word of weight \(w\), the random order puts its ones at uniform positions. Write \(l=\lceil w/2\rceil,\ u_0=\lfloor w/2\rfloor\). An ordinary prefix-sum word has \(l\) nonempty runs of ones; when \(w\) is odd the final run reaches the last position. If its weight is at most \(K\), then \(w\le2K\). There are at most \(\binom K l\) choices of the ordered positive run lengths with total at most \(K\), and \(\binom D {u_0}\) choices of their free start positions (the last start is determined by its length for odd \(w\)). For \(K\le D/4\), the resulting probability is at most
\[
 \frac{\binom D{u_0}\binom K l}{\binom D w}
 =\binom w{u_0}\frac{\binom K l}{\binom{D-u_0}l}
 \le 2^w(2K/D)^l .
\]
This also bounds the probability that the *corrected* word has weight at most \(K-1\), since the last update changes at most one bit.

For a nonconstant middle word of weight \(s>0\), let \(b\) be the number of cyclic runs. Then \(2b-1\le\operatorname{wt}(Ct)\le2b+1\). The number of these words is at most \(\binom D b\binom{s-1}{b-1}\), by specifying their starts and lengths. Independence of the outer orders bounds the probability that both corrected endpoints have weight at most \(K-1\), for an individual such word, by
\[
        2^{s+2b+1}(2K/D)^{\lceil s/2\rceil+b}.
\]
The all-ones input is ruled out by its alternating ordinary prefix when \(K<D/2\). With \(\binom D b\le D^b\) and \(K\ge1\), the union bound is therefore
\[
 \sum_{s\ge1}2\bigl(2\sqrt{2K/D}\bigr)^s
       8K(1+8K)^{s-1}
 \le \sum_{s\ge1}2\bigl(18\sqrt2\,K^{3/2}/\sqrt D\bigr)^s .
\]
For \(K=\lfloor D^{1/3}/32\rfloor\) the ratio is at most \(9/64\), and the sum is at most \(18/55\). On a passing draw every nonzero binary pair has an endpoint of weight at least \(K\). For any nonzero integral pair, divide \(t\) by its common power of two before reducing. Both endpoint supports stay unchanged under this division; reducing modulo two can only decrease them. This proves the integral claim. An earlier two-pass construction bounded written support only on the native pure coordinate lines. [Pure-line lower bound and references on accumulators](TWO_PASS_LANE_SUPPORT.md)

## Dual coordinate reconstruction

In visit order write the running sums of a signed accumulator as \(q_1=x_1,\ q_i=x_i+\epsilon_{i-1}q_{i-1}\) for \(i\ge2\). Its outputs are \(z_i=q_i\) for \(i\ge2\), and \(z_1=q_1+\epsilon_Dq_D\). Recover \(x_1=z_1-\epsilon_Dz_D\), \(x_2=z_2-\epsilon_1x_1\), and \(x_i=z_i-\epsilon_{i-1}z_{i-1}\) for \(i\ge3\). Every row of either inverse accumulator \(A^{-1}\) or \(B^{-1}\) therefore has coefficient one-norm at most 3, independent of both permutations. For the middle inverse \(C\), only the row at \(D-1\) uses three terms, one transmitted from target 1 via target \(D\). Each term has coefficient \(+1\) or \(-1\). Thus every row of \(C\) also has one-norm at most 3.

For each standard \(e_j\) take
\[
           u_j^*=A^{-T}C^Te_j,\qquad w_j^*=B^{-T}e_j .
\]
They satisfy \(S^Tu_j^*=w_j^*\), by the factorization of \(S\), with the claimed one-norm bounds 9 and 3. Each list is an integral basis by unimodularity. This applies without a randomness or dimension threshold.

The public algorithm lists all pairs within those two one-norm bounds. The written and native dual marks are \(J^{-T}\) and \(J_0^{-T}\). Among the true pairs there are \(r\) written members independent over \(\mathbb Q[X]/(X^n+1)\), because all \(D\) span the entire rational space. For each \(r\)-tuple form the matrices \(W_*,U_*\) of its written and native marked power orbits. When both are invertible try \(P=U_*W_*^{-1}\) and the primal chart \(P^{-T}\). The true tuple gives the actual \(S\). Check integrality, unimodularity, the marking and the systematic Gram identities on each chart. When the modulus is supplied, keep a chart at that modulus. When it is omitted, check all chart candidates and splits and choose the least passing modulus before the final enumeration. This bounds the final cost even when several valid charts have different moduli. The candidate list contains at most \(D^{O(1)}\) pairs because each signed unit reading uses only one index and one sign. Rational systems and verification use polynomially many input bits. The number of tuples is \(D^{O(r)}\); no traversal of the private orders occurs. [Systematic chart certificate and final enumeration](WEIGHTED_TWO_PASS_SHEAR_CHARTS.md)

The standard-Python replay makes 564 exact comparisons with the prefix-count bound and exhausts all nonzero middle words at \(D=8,12,16,20\). The respective least maximum endpoint weights on the frozen draws are \(1,2,2,2\). A separate signed integral \(D=96\) draw checks all 96 dual pairs against the full shear product and sends each list back to the integer identity basis. The largest observed one-norms are 7 native and 3 written. This finite test uses the schedules to check the witnesses; the blind enumeration guarantee follows from the proof. [Exact replay](../code/research-audits/two-pass-chart/three_pass_bilateral.py)
