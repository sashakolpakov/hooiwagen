# Complete a native pivot on the quotient's digit tape

Let \(P=\{x\in\mathbb Z^n:\sum_i\omega^ix_i=0\bmod p\}\), with \(n\) even and \(\omega^n=-1\bmod p\). Use ordinary squared coefficient cost \(q\) and an input ceiling \(B\). The pivot can be optimized without acquiring either half catalogue when the modulus has a sufficiently narrow digit constraint layout. The raw quotients are unknown and are never listed. [Completion from supplied light lists](PIVOT_COMPLETED_NATIVE_JOIN.md)

## A fixed middle pivot for the full native input

Let \(n=2m\) and fix pivot \(m\) in the ordinary coefficient order. For a shortest physical word \(f\), let \(L_t\) be its square mass on the \(m\) cyclic positions starting at \(t\), and \(e=q(f)\). Then \(L_{t+m}=e-L_t\). If some \(L_t=e/2\), both sides after removing the following pivot cost at most \(e/2\). Otherwise there is a cyclic step \(L_t<e/2<L_{t+1}\). Since \(L_{t+1}=L_t-|f_t|^2+|f_{t+m}|^2\), this gives \(L_t+|f_{t+m}|^2\ge\lceil e/2\rceil\). The other side also costs at most \(\lfloor e/2\rfloor\). A signed negacyclic rotation brings the chosen block and pivot into the fixed order, preserving original membership and physical cost.

Thus one fixed pivot with side caps \(\lfloor B/2\rfloor\) suffices to find **one** original shortest word in the full native input. A guarded chart needs a separate coverage argument if its guards fail under rotation. A uniform preparation of all original minima also needs multiplicity accounting.

## Replace the raw carry list by unknown quotient digits

Try the \(n\) positive residues \(b=\omega^k\bmod p\) for odd \(k\), with \(2\le b<p\). At exponent \(i\), \(ki\bmod 2n\) determines an original physical site and its sign. This gives exact raw lifts \(b^i\), with the sign absorbed into \(x_i\). The original pivot and side caps are still checked using each variable's original site.

Put \(M=\lfloor\sqrt B\rfloor\), \(U=M\sum_{i<n}b^i\), and choose \(J\) to encode every \(K\in[0,\lfloor U/p\rfloor]\) in base \(b\). A native word satisfies
\[
                 \sum_{i<n}b^i x_i=\epsilon pK,
                       \qquad K=\sum_{j<J}b^j k_j,\quad 0\le k_j<b .
\]
For existence in symmetric alphabets and side caps, keep only \(\epsilon=1\) by allowing negation of the whole word. To count both signs of the raw quotient, use both branches and require \(K>0\) in the negative branch. The possible encodings beyond \(\lfloor U/p\rfloor\) cannot add a physical solution to the equality.

Write the known \(p=\sum_a p_a b^a\) in ordinary digits or another checked signed representation. At row \(i\) impose
\[
                  x_i-\epsilon\sum_a p_a k_{i-a}+c_i=b c_{i+1},
                              \qquad c_0=c_N=0 ,
\]
with outside digits zero and \(N\) covering the two finite supports. All genuine completions satisfy
\[
                  |c_i|\le C=\left\lceil\frac{M}{b-1}\right\rceil+\sum_a |p_a|.
\]
The contribution before \(c_i\) has absolute value at most \((b-1)C\), so induction starting at \(c_0=0\) proves the bound. Conversely, summing the rows with weights \(b^i\) proves the original equality. A quotient alphabet of size approximately \(U/p\) is never a state.

## An exact preflight for the committed physical search

For any digit row order, keep variable assignments whose occurrences straddle the current cut. Each row sees its two carries and the \(k_{i-a}\) for nonzero \(p_a\). Given these values, its one original physical coefficient is determined, including at the pivot. Check the local alphabet, charge its actual square, and update the nonzero flag. Store the minimum accumulated energy per state and retain a backpointer. If side caps are imposed, keep their two numerical grade counters in the state. Lower energy dominates for the same state and grades. At the end verify the original native equation on the returned coefficients.

A preflight transition bound is the sum, over the rows, of the product of the variable domain sizes in the union of the previous live set and the current row scope. Multiply by any requested grade-counter bounds. This uses only the incidence pattern and the sizes \(b\), \(2C+1\) of the written domains. A refused work cap does not certify emptiness. Additional global guards require their own state budget.

In least-significant order, \(p_0\) is a unit modulo \(b\) because \(p\) is prime and \(b<p\). At \(i<J\), the incoming carry, the older quotient digits and a trial \(x_i\) determine \(k_i\bmod b\) uniquely. They then determine \(c_{i+1}\). This lets each live state try only its physical alphabet instead of introducing all new quotient and carry values independently. Older live \(k_j\) are still charged.

## A long modulus span can have a cheap residue sweep

Try also the row orders sorting by \(i\bmod L\) and then \(i\), for \(1\le L\le N\). Suppose the support of \(p_a\) modulo \(L\) lies in one cyclic arc of \(w+1\) residues. The rows incident to \(k_j\) have residues in a translate of that arc. For \(k_j\) to straddle a cut, its arc must cross the current residue boundary or the cyclic seam, including endpoints while the sweep is within a residue class. Only \(O(w+1)\) residue classes of \(j\) can do this. They contribute \(O((w+1)(1+J/L))\) live quotient variables. The adjacent rows incident to a carry give \(O(1+N/L)\) live carries by the same argument with width one. The union with the current row scope has the same estimates, as its newly touched variables have arcs meeting that row.

This gives an input width test for modulus digits in short clusters separated by large common lags. Its cost is not governed just by the largest digit exponent. A small repriced base, small domains and small live counts suffice for a quasipolynomial cost. This is an input-computable condition, without a width guarantee across arbitrary native primes. In particular, a positive integer \(b\) supplying the primitive lift requires \(p\mid b^n+1\). A quasipolynomial menu of small such integers accounts for only quasipolynomially many rational primes in the usual exponential-height interval, by the norm-size divisor count.

## Exact native tests

At \(n=16,p=641,\omega=160\), the input primitive-power scan acquires \(b=4\), with \(641=1+2\cdot4^3+2\cdot4^4\). The numeric ceiling ten follows by pigeonhole from the first ten binary slots. The fixed physical pivot is 8. The raw quotient bound is 6,700,416. The natural transfer visits 22,782 peak states and 618,821 local digit trials, returns original energy four and verifies native membership. A separate comparison at cap four uses 2,325 peak states and 40,800 trials. Independent unrestricted enumeration certifies the 96 native minima and no lower grade, and checks the fixed-pivot rotation for every minimum.

At \(n=32,p=641,\omega=2\) use the known native \(X-2\) of cost five as the input ceiling. The same prime now gives \(641=1+2^7+2^9\). The fixed-pivot transfer returns original energy three with raw quotient bound 13,400,833, using 5,408 peak states and 202,918 digit trials. Unrestricted independent enumeration through three certifies the energy. These two checks use the natural order. The residue-sweep result is a separate width theorem. [Exact replay](../code/experiments/quotient_stencil_pivot.py)
