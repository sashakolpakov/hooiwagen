# Recovering a native graph ball from a rational check

Alexander Kolpakov

Let \(R=\mathbf Z[X]/(X^n+1)\), with \(n\) dyadic, in its Euclidean coefficient norm. Consider the rank-two graph
\[
 \Gamma=\{(x,y)\in R^2:y=Hx\bmod QR\},\qquad
 Q=Md,\quad H=1+MG,\quad G\in(R/dR)^\times ,
\]
where \(M,d\) are powers of two and \(M,d\ge2\). Put \(r=d/M\). The vectors \((dX^j,dX^j)\) have squared grade \(2d^2\). The squared determinant scale is \(Q\), since the ordinary index is \(Q^n\).

For some absolute \(\delta>0\) we construct and recognize graphs in every sufficiently large dyadic degree with squared minimum divided by \(Q\) of order \(n^{1/2+\delta}\). A deterministic algorithm lists their entire original graph ball through \(2d^2\) in polynomial bit time. One can arrange that the diagonal supplies the whole first shell or that every first word is off the diagonal. The precision \(M\) can be arbitrarily large. The earlier graph reduction rounds a rational check and separates nonzero check values by their absolute norm. Here reciprocal split-prime windows identify the actual short words in two complementary ideals. [Dyadic graph reduction](../../DYADIC_GRAPH_LIFT.md) · [Split-window reference balls](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#both-original-minima-above-the-square-root-scale)

## An exact test on the given graph

Recover \(M\) as the greatest rational power of two dividing all coefficients of \(H-1\) modulo \(Q\), and verify that \(G\) is a unit modulo \(d\). Compute an integral lift \(A_0\) of \(G^{-1}\). For a proposed field element \(c\) set
\[
 F=R+cR,\qquad I=(R:c)=F^{-1},\qquad E=A_0+M/2-dc.
\]
Let \(C\) bound the multiplication operator norm of \(E\), for instance by the coefficient \(\ell_1\) norm. Assume
\[
                    2C/M<1,\qquad M>8rC.                           \tag{1}
\]
Suppose all \(s\in F\) of norm at most \(1+2C/M\) are integral. Besides zero and the signed diagonal words, the complete ball through \(2d^2\) is then obtained by enumerating \(0\ne e\in I\), \(\|e\|\le2r\), forming
\[
 (x,y)=((E-M/2)e,(E+M/2)e),\qquad
 q(x,y)=2\|Ee\|^2+(M^2/2)\|e\|^2,                                 \tag{2}
\]
and filtering by the cap.

Indeed \(e=(y-x)/M\in R\) and \(x=A_0e-dk\) for \(k\in R\). With \(s=ce-k\in F\), the physical grade is \(2\|ds+Ee\|^2+(M^2/2)\|e\|^2\). The cap gives \(\|e\|\le2r\) and \(\|s\|\le1+2C/M\), so \(s\in R\) and \(e\in I\). If \(s,e\ne0\), then \(\|Ee\|<d,\ \|s\|\ge1\). The grade exceeds the cap by at least \((M^2/2)\|e\|^2-4dC\|e\|>0\). When \(s=0\), every \(e\in I\) gives the actual integral \(k=ce\). When \(e=0\), exactly zero and the signed diagonal words lie through the cap.

## Reading the check directly

Give a bound \(D\ge1\) for each reduced coefficient denominator of \(c\), and a bound \(L\) for the absolute value of each coefficient of \(E\). If \(2LD^2<d\), search the continued-fraction convergents of each coefficient of \((A_0+M/2)/d\) for a fraction with denominator at most \(D\) within \(L/d\). Include the exact rational if eligible. Distinct eligible fractions differ by at least \(1/D^2\), and distance strictly below \(1/(2D^2)\) ensures a convergent. This also works for integral and negative coefficients. Adding \(dR\) to the lift of \(A_0\) adds an integral polynomial to \(c\) and preserves \(E,F,I\). The reduced denominators can differ. Their least common multiple costs at most \(n\log_2(2D)\) bits. Compute \(F,I\) by HNF and reject on a failed reconstruction or error test. All these operations cost polynomial time in the written quantities. One can increase \(M\) at fixed \(r\) to meet the reconstruction inequality.
## Complementary ideals with a priced cap

Fix a sufficiently large absolute dyadic \(m\), let \(h=n/m\), and put \(R_m=\mathbf Z[X^h]\). The split-window construction with a fixed enlargement \(T\) gives a split prime \(p_0=n^{O_m(1)}\), a lower ideal \(\mathfrak a=\mathfrak p\bar{\mathfrak p}\) of norm \(p_0^2\), and an upper fractional ideal \(W=S/\bar S\). Put \(v=p_0^{4/m}\). In all sufficiently large degrees they satisfy
\[
 \mathfrak aR\subset W\subset\mathfrak a^{-1}R,\qquad
 W\bar W=R,\qquad v\le\mu(W)=\mu(\mathfrak a)\le4mv,\qquad
 v=\Theta_{m,T}(n^{1/2+1/(m+2)}).
\]
Here \(\mu\) is the squared coefficient minimum. Every word of \(W\) through \(T\mu(W)\) lies in \(\mathfrak aR\). The same holds for \(\bar W\), since \(\bar{\mathfrak a}=\mathfrak a\). Check these properties using the split root, the two windows with \(T\mu(W)+1,T\mu(W)\) positions, and inequality (10) of the reference construction. That argument works for every fixed \(T\): the factor depending on \(T\) changes the constant in the prime interval, while its exponent stays fixed. [Window construction and exact full-ball test](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md#both-original-minima-above-the-square-root-scale)

Take \(F=W/(\mathfrak aR)\) and \(I=F^{-1}=(\mathfrak aR)\bar W\). Obtain full bottom ideal bases \(a_i\) for \(\mathfrak a\) and \(t_i\) for \(\mathfrak a^{-1}\) with
\[
       \max_\sigma|\sigma a_i|\le C_m\sqrt v,\qquad
       \max_\sigma|\sigma t_i|\le C_m/\sqrt v.
\]
For any bottom ideal of coefficient covolume \(b\), Minkowski gives a nonzero vector of length at most \(\sqrt m\, b^{1/m}\). Its \(m\) signed rotations are rationally independent. LLL therefore supplies a basis of length at most \(2^{O(m)}\sqrt m\, b^{1/m}\). House is at most \(\sqrt m\) times coefficient length. Fix an effective \(C_m\) accordingly. Fix \(K_m=4\sqrt m\), then choose the integer \(T\ge\max(4C_m^2,4K_m^2 C_m^2)\) before choosing the prime. The absolute lower bound on \(m\) needed for split-prime supply depends on the interval exponent, which is independent of \(T\).

* If \(s\in F\) and \(\|s\|\le2\), every \(a_i s\) belongs to \(W\) and has squared grade at most \(4C_m^2v\). Thus \(s(\mathfrak aR)\subseteq\mathfrak aR\). Ideal invertibility gives \(s\in R\).
* For \(r\le K_m v\), if \(e\in I\) and \(\|e\|\le2r\), every \(t_i e\) belongs to \(\bar W\) and has squared grade at most \(4K_m^2 C_m^2v\). Hence \(e(\mathfrak a^{-1}R)\subseteq\mathfrak aR\), or \(e\in\mathfrak a^2R\). Conversely \(\mathfrak a^2R\subseteq I\). The two \(e\)-balls agree exactly.

The coefficient metric on \(\mathfrak a^2 R\) is the orthogonal sum of \(h\) bottom packets. Each occupied packet costs at least \(v^2\) by the bottom ideal norm and AM–GM. Thus \(\|e\|\le2r\) permits at most \(4K_m^2\) occupied packets. To list one bottom ball, take one closest representative to zero in each modulo-\(b'\mathfrak a^2\) class of \(\mathfrak a^2\) for an integer \(b'>4K_m\), then filter. Two points in one class have separation at least \(b'v>4r\). Every tie is included, and there are at most \((b')^m\) representatives. Enumerate the supports and their bottom values, filter their squared sums, and apply (2). The price including rejected tuples is \(n^{O_m(1)}\operatorname{poly}(\beta)\) for written graph length \(\beta\).

## Constructing both kinds of first shell

The containments give \(R\subset F\subseteq p_0^{-2}R\). At each prime above the known completely split \(p_0\), let \(j=0,1,2\) be the pole order of \(F\). Prescribe \(p_0^2c\) to be \(p_0^{2-j}\) modulo the square of that prime. The roots modulo \(p_0\) lift uniquely to \(p_0^2\); finite-ring CRT computes an integral representative \(p_0^2c\). Thus \(R+cR=F\) at every prime. Round \(dc-M/2\) coefficientwise to \(A_0\) of residue \(1\bmod 2R\), with error at most one, and set \(G=A_0^{-1}\bmod d\). This residue ensures the required unit. Choose \(M\) dyadic large enough for (1) and coefficient reconstruction with \(L=2\), \(D\) a public polynomial bound on \(p_0^2\). This choice has polynomial written height. Larger \(M\) works at the same \(r\).

On an input \((H,Q)\), recover the rational check and its ideals as above. Try the polynomial range of reference primes \(p_0\), all roots of order \(2n\), and their two prescribed windows. Compute the lower minimum in fixed dimension and verify the window inequality, equality of the recovered \(F\) with \(W/(\mathfrak aR)\), (1), and \(r\le K_m v\). These tests cost polynomial time at fixed \(m,T\), including every failed trial. Any match certifies the complete physical list; the method can report a miss if the bank is exhausted.

Choose dyadic \(v/8\le r\le v/4\). Then \(2r<v\) and only zero and the diagonal words occur through the cap. Alternatively, let \(b_2=\sqrt{\mu(\mathfrak a^2)}\), computed in the fixed bottom degree. AM–GM and Minkowski give \(v\le b_2\le\sqrt m\,v\). Choose dyadic \(b_2\le r\le2b_2\). A shortest bottom packet has grade in (2) at most \((M^2/2+2C^2)b_2^2<2d^2\) by (1). Thus every first word is off the diagonal. In both choices, any nonzero off-diagonal word through the cap costs at least \(M^2v^2/2\). Since \(Q=Md\) and \(r=\Theta_m(v)\), the physical normalized squared minimum is \(\Theta_m(v)\). The same exact listing handles the transition where the two grades could tie.

The ideal gap and the \(I\)-ball are separate requirements on a general instance. The split windows certify both from the recovered graph data. An unrestricted quasipolynomial supplier for these requirements remains open.
