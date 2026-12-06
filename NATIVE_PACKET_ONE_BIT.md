# Price one bit of a native norm ratio by a folded carry order

Let \(n=4m\) be dyadic with \(m\ge16\), \(X=\zeta_{2n}\), \(Y=X^2\), and \(\gamma(X)=-X\). Use the relative norm of the ratio \(h=f^2/(\sigma(f)\tau(f))\), with \(\sigma(X)=X^5\) and \(\tau(X)=X^{-3}\). Write
\[
 \chi=h\gamma(h),\qquad
 f=1+2Xc(Y),\qquad
 c(Y)=A(Y^2)+Y B(Y^2).
\]
Here \(A,B\) have \(m\) integral power coefficients each. This is a written affine physical profile. It gives one detector that can be priced exactly on some original split primes, before a ratio chart or candidate word is given.

## A one-bit report and its rank on an ordinary split

The norm \(G=f\gamma(f)=1-4Yc(Y)^2\) is a dyadic unit, and
\[
 \chi=G^2/(\sigma(G)\tau(G))
       \equiv 1-4(2-\sigma-\tau)\bigl(Yc(Y)^2\bigr)\pmod {16R}.
\]
At the even coefficient \(Y^{30}\), the three quadratic expressions have no diagonal squares. The coefficient of \(2Yc^2\) therefore contributes zero to the reported bit. The other two expressions give the matching sums of indices \(i+j\equiv5\) and \(i+j\equiv-11\bmod 2m\). Negacyclic signs disappear modulo two after division by eight. The report is exactly
\[
 \beta(f)=[Y^{30}](1-\chi)/8\bmod2
     =\sum_{j\bmod m} A_j\bigl(B_{2-j}+B_{-6-j}\bigr)\bmod2 .
\]
In the expression on the left, division by eight is on the single coefficient. It is well defined from \(\chi\bmod16R\).

Across the physical \(A\mid B\) split on binary digits, the signed matrix \((-1)^\beta\) is a bilinear character matrix over \(\mathbb F_2\). Its bilinear matrix is the sum of two permutation matrices whose quotient translates by eight. Its rank is \(m-\gcd(m,8)=m-8\) over \(\mathbb F_2\), and the sign matrix has rank \(2^{m-8}\) over the rationals by orthogonality of distinct characters.

The obstruction persists at one exact physical grade. For any \(1\le t\le\lfloor m/5\rfloor\), choose \(t\) induced matching edges from the first permutation. In its conflict graph each edge conflicts with at most two other edges from the first permutation, so greedy selection suffices. Give each active bit a distinct buddy on its side carrying its complement. Choose the left buddies outside the at most \(2t\) neighbors of the active right vertices. Choose the right buddies outside the at most \(4t\) neighbors of all used left vertices. All buddy sites are invisible to the reported bilinear form. Each arm now has weight \(t\), giving true energy \(1+8t\) and an exact \(2^t\)-rank Walsh submatrix. This bound concerns the literal report on the physical chart before prime filtering. It does not give a scalar-count lower bound or a rank lower bound after imposing the original prime.

## Exact native counts on an input-selected binary-base family

Assume that the **original** input satisfies \(p\mid 2^m+1\) and \(\omega^4=2\bmod p\). Write \(v=(2^m+1)/p\), \(p_0=2^m+1\), and \(T=-1/(2\omega)\bmod p\). For this physical profile the native equation is
\[
           A(2)+\omega^2B(2)=T\pmod p.
\]
Let \(z=2^{m/4}\bmod p\), which has order eight since \(2^m=-1\bmod p\). The two square roots of two are \(\pm(z+z^{-1})=\pm(z-z^3)\). Comparing to \(\omega^2\) gives an input sign \(\epsilon\). Form the short-coefficient negacyclic word
\[
    C(U)=A(U)+\epsilon (U^{m/4}-U^{3m/4})B(U)\bmod(U^m+1).
\]
Then original membership is precisely \(C(2)=T\bmod p\). If the local digits of \(A,B\) have magnitude at most \(D\), those of \(C\) have magnitude at most \(3D\).

Take the \(v\) lifts \(T_0\) modulo \(p_0\) of \(T\). Use their ordinary binary digits \(z_i\) of length \(m\), substituting the signed representative \(-1\) for \(2^m\). For a fixed lift the equation \(C(2)=T_0\bmod p_0\) is exactly the signed cyclic carry system
\[
     C_i-z_i=2u_i-u_{i-1},\qquad u_{-1}=-u_{m-1}.
\]
Telescoping proves necessity of the congruence. Conversely, from the integer quotient of \(C(2)-\sum_i z_i2^i\) by \(p_0\), set \(u_{m-1}\) to that quotient and run the recurrence backwards. The congruence gives the required final boundary. The carry is unique and \(\max_i|u_i|\le3D+1\) since the recurrence bounds its maximum by half of itself plus \((3D+1)/2\). Distinct lifts are disjoint. This avoids the original p-sized residue table.

Group the four indices \(j+j_0m/4\), \(0\le j_0<4\), in one column for each \(j\bmod m/4\). The two shifts in \(C\) are internal to a column. The carry interaction is between adjacent columns, including the cyclic seam. Fold the column order by circular distance to zero. For a reflection edge \(i+i'\equiv c\bmod m/4\), the two distances to zero differ by at most the distance of \(c\) to zero. The two matching offsets \(2,-6\) therefore have span at most six in this folded order. Each distance contains at most two columns. Remembering the touched local variables in the last bounded number of columns now prices the exact signed report by an ordinary finite-state transfer, with the physical energy counter and original carry equations intact. Cost is polynomial in \(n,D\), the numerical energy cap and \(\log p\), multiplied by the written cofactor \(v\). No count is obtained from a relaxed p-reading.

A raw interval on \(A(2)\), \(B(2)\) or \(C(2)\) can also be imposed exactly. For \(L\le S\le U\), add the nonnegative binary slack words for \(S-L\) and \(U-S\). Their digits and the base-two equality carries are unique. Clamp the interval to the physical score range before choosing enough bits, so the trailing counts cost only logarithmically many bits in \(n,D\). The new carries advance along the same adjacent columns and leave the folded width bounded. Fixed physical digit pins and any fixed number of additional additive grades do not change the argument. Thus exact signed counts condition on the original prime, chosen energy and actual intervals. Their unmarked and signed totals give the two bit counts. Reusing the counts with physical prefix pins also gives uniform rank/unrank of a chosen nonempty class, or an initial-state preparation by reversible count ratios.

## Variant for a small integer or rational original root

If \(\omega=a\bmod p\) with bounded integer \(a\ge2\), and \(v=(a^n+1)/p\) is affordable, use the raw score \(\sum_j f_j a^j\). Its native multiples number \(O((1+\sqrt{\mathrm{cap}})v)\). Adjacent base-\(a\) carry chains remain compatible with the bit report by folding the physical exponents \(j\) by distance to zero. Its two pair sums are \(12,-20\bmod n\), so their span is at most twenty. The same slack construction prices integer raw intervals. This restriction is independent of the binary-base family above.

For a written coprime \(a>b\ge1\) with \(\omega=a/b\bmod p\) and \(v=(a^n+b^n)/p\) affordable, use \(S=\sum_j f_j a^j b^{n-1-j}\). The same count of native multiples applies. At a named multiple \(T\), greedily pick target coefficients \(z_i\in[0,a-1]\) for \(i<n-1\) by reducing the remainder modulo \(a\) and dividing, and let the last coefficient be the final remainder. Its magnitude is bounded by \((aD'+(a-1)b)/(a-b)\) when \(|f_i|\le D'\), since \(|T|/a^{n-1}\le aD'/(a-b)\). After this representation, exact equality is divisibility of \(\sum_i(f_i-z_i)X^i\) by \(bX-a\); the latter is primitive, so divisibility holds over \(\mathbb Z[X]\). The quotient coefficients give adjacent carries \(f_i-z_i=b u_{i-1}-a u_i\) with zero endpoints and magnitude at most \(\max_i|f_i-z_i|/(a-b)\). This prices the named multiples, with interval filtering on their scalar values. It does not require a rational-base comparison for arbitrary unprescribed scores.

## Exact controls

Run `python3 experiments/packet_one_bit.py` with python-flint. The replay independently evaluates the original field expression for the report modulo 16 and checks the exact-grade Walsh submatrix. At \(n=64\) the full literal signed flattening has rank 256. The replay checks a rank-eight restriction at true physical grade 25.

The hard-band fixture \(n=64,p=65537,\omega=4938\) has \(\omega^4=2\) and \(v=1\). The signed ternary profile has no native words at admitted grades below 21. At grade 21 it gives 4 bit-zero and 6 bit-one records, of which 1 and 4 lie in the interval \(A(2)\in[-8192,8192]\). At grade 25 the counts are 151 and 158, with interval counts 68 and 86. The finite replay specializes the carry step by enumerating the lower-energy arm and using exact signed binary carries in the other arm. It checks every emitted record against the cyclic carry system and the original prime. It does not require the full constant-width folded dynamic program for this small input. The unrestricted minimum is three, certified by \(1+X^{14}-X^{46}\) and the order of \(\omega\). More generally this profile misses the unrestricted minimum throughout the binary-base family. The word \(2-X^4\) is always native at energy five. The profile at energy five would require \(\omega^j=\pm1/2\) at one odd \(j\), which forces \(2^n=-1\bmod p\) and contradicts \(2^m=-1\bmod p\) when \(n=4m\).

At \(n=64,p=67280421310721,\omega=2\) the other variant has cofactor 274177. Scanning balanced quaternary carries at 182785 input-derived possible multiples yields 100 genuine words in the signed ternary profile. The report counts are 46 and 54. Its first occupied grade is five. An independent join of signed-pair sums excludes every original word through four, so this profile contains a true minimum. This replay uses the uniqueness of the balanced quaternary digit at each feasible residue, so it can avoid materializing the general folded automaton.

These constructions price one measured bit before choosing a ratio or a native word. They depend on written input structure and an explicit physical profile. Neither the existence of a cheap profile covering an unrestricted minimum nor acquisition of a complete useful ratio chart follows from the single-bit readout.
