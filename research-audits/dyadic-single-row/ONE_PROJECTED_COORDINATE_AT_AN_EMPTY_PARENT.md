# One projected output coordinate at a provably empty parent cap

Alexander Kolpakov

Ordinary exact Euclidean SVP reduces in deterministic polynomial bit time to pricing **one fixed output coordinate** of a dyadic systematic graph. All nonzero source words through a supplied cap correspond bijectively to the nonzero projected pairs through the new cap, with one exact squared scale. The full graph has no nonzero word through that cap.

Let \(R=\mathbb Z[X]/(X^N+1)\), \(N\) dyadic, and let \(Q\) be a power of two. The graph consists of \((x,y)\in R^2\) satisfying \(y=Hx\bmod QR\), with \(H\equiv1+2X\bmod4R\). Retain all input coordinates and only \(t=y_0\) at the output. An attained projected pair has \(t=(Hx)_0\bmod Q\) and squared cost \(\|x\|^2+t^2\). Exclude the zero **projected pair**; nonzero full lifts of that pair can have zero projected cost. Equivalently, require \(x\ne0\) at our cap, since \(x=0\) forces \(t\in Q\mathbb Z\).

## Encoding the exact source metric

Clear the denominators of an ordinary rational positive Gram, obtaining integral \(G\) in rank \(d\). The known denominator rescales all squared grades. Choose an integer incumbent \(U\) such as the smallest diagonal entry. Put \(B_0=I+e_1e_1^{\mathsf T}\) and take an integer \(T\) with \(TG-B_0\succ0\). For instance take \(T>2/\ell\), with \(\ell=\det G/(d\max|G_{ij}|)^{d-1}\le\lambda_{\min}(G)\).

Compute rational \(LDL^{\mathsf T}\) of \(TG-B_0\) and express each positive rational pivot \(a/b\) as a sum of rational squares. For each even binary power \(2^{2j}\) in \(ab\), use \((2^j/b)^2\); for each odd power \(2^{2j+1}\), use that square twice. The resulting rectangular factor \(F\) satisfies \(F^{\mathsf T}F=TG-B_0\). Clear denominators to obtain \(S=hF\) integral, \(h\ge1\). By the same binary construction write \(h^2-1=\sum_j c_j^2\), allowing an empty list. This is the exact coefficient-embedding method with an extra copy of the first coordinate budgeted for the projected output. [Related exact Gram embedding](../../EXACT_GRADE_ONE_CHECK.md)

Use \(v\in\mathbb Z^d\) as the first input coordinates, with \(x_0=v_1\). The remaining intended input coordinates are the entries of \(Sv\), a copy of \(c_jv\) and a scalar copy of \(c_jv_1\) for each \(j\), followed by zero padding. Choose the least dyadic \(N\) strictly larger than the number of intended coordinates, with \(N\ge4\). In particular \(p=x_{N-1}\) is a forced zero. Writing \(t=v_1\), the grade of the intended projected pair is
\[
 B_0[v]+\|Sv\|^2+(h^2-1)B_0[v]= h^2 T\,G[v].
\]
Set \(\sigma=h^2T\) and \(C=\sigma U\). All arithmetic and the number of inserted coordinates have polynomial bit cost. The rationals in \(LDL^{\mathsf T}\) are ratios of minors of an integral positive matrix; the bit length of a common denominator is bounded by the sum of the individual bit lengths.

## One retained row and the full rotated graph

Let \(E_0(x),\ldots,E_{m-1}(x)\) be the integral residuals for each required input equality, including every zero pad. Choose a power of two \(K>8(C+1)(1+\max_j\|E_j\|_1)\), using the coefficient \(\ell^1\)-norm of the linear forms. Put \(Q=K^{m+1}\) and prescribe the output row
\[
 (Hx)_0=x_0-2p+K\sum_{j=0}^{m-1} K^j E_j(x)\pmod Q .
\]
Every integral row \(a\) is the constant output coordinate of negacyclic multiplication: take \(H_0=a_0,\ H_{N-i}=-a_i\) for \(1\le i<N\). Thus the prescribed row gives \(H\equiv1+2X\bmod4R\), in particular a unit modulo \(Q\). The written row and modulus have \(O(m\log K)\) bits per coefficient.

Through projected cap \(C\), both \(|t-x_0+2p|<K\) and every \(|E_j(x)|<K\). Reduction modulo \(K\) first forces \(t=x_0-2p\). Dividing the row by \(K\) and reducing successively modulo \(K\) forces every \(E_j=0\), starting at \(j=0\). In particular \(p=0\). Conversely every intended pair satisfies the row, and all other coordinates of \(Hx\bmod Q\) can be lifted integrally without affecting its projected cost. The exact projected ball is therefore the scaled source ball, including all ties. A search output gives \(v\) in its first \(d\) input coordinates; its value divided by \(\sigma\) gives the cleared source grade. For a decision threshold \(V\le U\), use \(\sigma V\). Larger decision thresholds are already met by the incumbent.

If a **full** graph word had cost at most \(C\), every simultaneous signed rotation of that word would also have full cost at most \(C\). Its retained pair satisfies the same row bound, hence its designated input pad vanishes. As rotations visit every input site, this forces \(x=0\). Then \(y\in QR\) and \(Q^2>C\), so the sole full word through \(C\) is zero.

[The pointwise projection algorithm](POINTWISE_CARRY_PROJECTION_CERTIFICATES.md) prices a fixed output bank by its attained syndrome image; here that image for the single coordinate can have order \(Q\). The complete residue family \((x,t)\) in this construction has \(N\) additive generators, since it projects onto every input residue. A genuinely low-generator family, such as the restriction to one ordinary axis of **full** allowed outputs, has a different low-cap algorithm. [Low-generator residue families](SMALL_RESIDUE_FAMILIES_AT_PARENT_CAP.md)
