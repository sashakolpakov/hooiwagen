# Optimizing after an exact change of coordinates on both tracks

Let \(R=\mathbb Z[X]/(X^n+1)\), where \(n\ge2\) is dyadic. Write \(Q=2^b\), \(b\ge2\), and \(A=R/QR\). Consider \(y=Hx\bmod QR\) in the Euclidean coefficient metric, with \(H=1+2T\) and \(T=X\bmod2R\). The prescribed-residue compiler can enforce this prefix starting from any marked integral unary module, including nonprincipal source modules and binary-height \(Q\). [Prescribed-residue reduction, before folding](FIXED_BINARY_LAYER_UNIVERSALITY.md)

## The full congruence has one boundary coefficient

Let \(J\) be the signed shift representing \(X\), and \(U\) the matrix with columns \(1,T,\ldots,T^{n-1}\) in coefficient coordinates, reduced modulo \(Q\). Since \(U=I\bmod2\), it is invertible modulo \(Q\). For \(x=Ua,\ y=Uz\) in \(A\), the exact equation is
\[
 z=(I+2J)a+d\,a_{n-1},\qquad d=2U^{-1}(T^n+1)\pmod Q .
\]
Multiplication by \(T\) shifts every column of \(U\) except the last, where \(J\) would put \(-1\). Modular powers and linear algebra compute the change of coordinates in polynomial bit time. The integer lift of \(U\) can have odd determinant of large absolute value.

Write \(T=X(1+2D)\). Successive squaring gives \((1+2D)^n=1\bmod 2nR\), so \(d=0\bmod \gcd(Q,4n)\). There are at most \(Q/\gcd(Q,4n)\) possible boundary terms. The term vanishes exactly when \(T^n=-1\bmod (Q/2)R\). This criterion also characterizes the existence of **any** common invertible linear change taking multiplication by \(H\) to \(I+2J\). Such a conjugacy takes multiplication by \(T\) to \(J\) modulo \(Q/2\), whose \(n\)-th power is \(-I\). The displayed \(U\) proves sufficiency. The substitution \(X\mapsto T\) is additionally an algebra automorphism of \(A\) whenever \(T^n=-1\bmod QR\), in particular at \(Q\le2n\).

Both uniform modulus bounds are sharp. Take \(T=X(1+2X)\). After the first squaring the residual \(((1+2X)^2-1)/4=X+X^2\) is nonzero modulo \(2R\). Subsequent squarings add exactly one to the common coefficient valuation, since \((1+2^jD)^2-1=2^{j+1}(D+2^{j-1}D^2)\) for \(j\ge2\). Thus \(2n\) is the exact common power of two dividing the coefficients of \(T^n+1\). [Small-degree arithmetic](../../../code/research-audits/dyadic-single-row/check_companion_boundary.txt) · [Checker](../../../code/research-audits/dyadic-single-row/check_companion_boundary.py)

For a residue \(v\), let \(c_Q(v)\) be the sum of squares of its least-absolute coefficient representatives. The physical optimum is exactly
\[
 \min\left\{Q^2,\ \min_{a\ne0}
       \left[c_Q(Ua)+c_Q\!\left(U\big((I+2J)a+d a_{n-1}\big)\right)\right]\right\}.
\]
The first entry covers the nonzero words of zero residue. Each cost is computable in polynomial bit time. The cost depends jointly on the coefficients of \(a\), even when \(d=0\). A unit multiplier can always be removed by changing one track by \(H^{-1}\). Using the same transformation on both tracks gives them the common cost function \(c_Q\circ U\).

## Joint reconstruction from the public row

Assume \(Q\ge16\). Compute \(F=(1+2X-H)/(4X)\bmod(Q/4)R\). When \(F\) is a unit modulo \(Q/8\), take \(g'\) to be the centered lift of its inverse there. Set \(f'=(1+2X)g'-4X\). Every integral pair on the field line of \((g',f')\) is an \(R\)-multiple of that pair, since \((g',f')=(g',4X)=R\).

Put \(\pi=1-X\). Compute \((QR:Hg'-f')=\pi^v R\) from the dyadic valuation. Since \(F g'=1\bmod(Q/8)R\), the residual belongs to \((Q/2)R\), so \(0\le v\le n\). If \(v<n\), form \(B_v=\prod_{j:\,v_j=1}(1+X^{2^j})\) using its binary digits. Each factor generates \(\pi^{2^j}R\), since it has that dyadic valuation and absolute norm precisely \(2^{2^j}\). For \(v=n\) use \(B_v=2\). The whole line in the graph is \(R(c,d')\) for \((c,d')=B_v(g',f')\).

Set \(E=\|c\|^2+\|d'\|^2\). If \(E<Q\), every graph word through \(E\) lies on this line. Each coefficient of \(d'x-cy\) is divisible by \(Q\) and has magnitude at most \(\sqrt{E}\sqrt{\|x\|^2+\|y\|^2}\) by Cauchy–Schwarz.

A second polynomial-bit test prices the resulting unary minimum. Let \(k\) be the constant coefficient of \(c\). Test \(k\ne0\) and
\[
    128\bigl(\|c-k\|_1^2+\|d'-k(1+2X)\|_1^2\bigr)\le k^2 .
\]
Multiplication by a polynomial has operator norm bounded by its coefficient one-norm. The reference pair \((1,1+2X)\) has squared norm on \(t\) equal to \(2\|t\|^2+2\|(1+X)t\|^2\). Hence the test bounds the relative length error against \(k(1,1+2X)\) by \(1/16\). For each nonzero \(t\), the word \((1+X)t\) has even coefficient sum and squared norm at least two. The reference energies are six on the signed monomials and at least eight elsewhere. Since \(6(17/16)^2<8(15/16)^2\), the physical first shell is exactly the signed rotations of \((c,d')\). Failure of either test leaves the general optimization open.

## Exponential work in sparse-graph energy order

Let \(w\ge2\) be dyadic, \(K=256w\), \(n=16K\), \(Q=nK\), and put
\[
 B=1+X+\cdots+X^{w-1},\quad g=K+B=B g',\quad
 f=(1+2X)g-4XB=B f'.
\]
Here \(BR=\pi^{w-1}R\), \(2/B=(1-X)\sum_{j<n/w}X^{jw}\) is integral, and \(g'=1+K/B\) is a unit modulo \(Q\). Choose \(H=(f'+Q/B)/g'\bmod QR\). Then \(H=1+2X\bmod4R\), and the annihilator \((QR:Hg'-f')\) is exactly \(BR\). Indeed \(Hg'-f'=(Q/B)(1+B h)\) for some \(h\in R\), with \(1+B h\) a dyadic unit.

For this input the reconstruction recovers \(g'\) from the full \(H\): \(F g'=1\bmod(Q/8)R\) because \(2/B\) is integral. Every coefficient of \(g'\) has absolute value at most \(1+K/2<Q/16\). Since \(v=w-1\), the product of the positive binary factors is \(B\) itself. The computed \(k\) is \(K+1\). The errors \(c-k=B-1\) and \(d'-k(1+2X)=(1-2X)B-(1+2X)\) have one-norms at most \(w+1\) and \(3w+3\). These pass the unary test. Also \(E\le (K+w)^2+(3K+3w)^2<Q\). Thus the recovered signed orbit is the entire physical first shell.

This family has no boundary term even though \(Q>4n\). Indeed \(F=1\bmod (K/2)R\), so \(T/X=1-2F=-1\bmod KR\). Taking its \(n\)-th power gives one modulo \(Kn=Q\). Thus the full sparse graph is available by an algebra automorphism.

Let \(P\) be any common invertible change from the sparse graph to the physical graph. From \(HP=P(I+2J)\bmod Q\), division by two and reduction modulo two give \(JP=PJ\bmod2\). A matrix commuting with the cyclic shift is multiplication by the polynomial in its first column. Invertibility makes that polynomial a unit in \(\mathbb F_2[X]/((1+X)^n)\). Every preimage of a physical minimizing first track therefore has exact \((1+X)\)-adic valuation \(w-1\), independently of the choice of \(P\). Reduction modulo \(X^w+1=(1+X)^w\) gives \(1+X+\cdots+X^{w-1}\), so each coefficient class modulo \(w\) has odd support and the squared template cost is at least \(w\).

In the sparse graph choose a binary first track on \(h=\lfloor(w-1)/6\rfloor\) even sites and its second track \((1+2X)a\). These \(\binom{n/2}{h}\) distinct residues have total cost \(6h<w\). Since \(n=4096w\), this is \(2^{\Omega(n)}\) as \(w\) grows, even after division by the signed rotation count \(2n\). An algorithm visiting all candidates in this energy order encounters exponentially many before it can return any physical shortest word, for **every** simultaneous intertwiner. The valuation is itself computable, so the count applies specifically to unfiltered energy ordering. Uniform random unit multipliers within the correct valuation also have a sharp readout cost: exactly \(2n\) of \(Q^n/2^w\) first-track residues attain the physical minimum. This statement concerns uniform units, since their action is transitive on each exact valuation class.

The input-only inverse calculation succeeds on these same examples. Expanding the two squared coefficient lengths gives \(E=6K^2+2w+4\). For example, the cross term in \(\|K(1+2X)+(1-2X)B\|^2\) is \(-2K\), which cancels the \(2K\) in \(\|K+B\|^2\). The four exact replays and an exhaustive input on which the selected line misses every shortest vector are recorded in [the results](companion-search/RESULTS.md).

The earlier quantum filtration and trace algorithms already solve the inputs satisfying the two certificates in quasipolynomial time. The saturated free line has squared normalized covolume at most \(E<Q\), so it destabilizes the full graph, whose squared normalized covolume is \(Q\). Every other line projects injectively into the quotient and has squared normalized covolume at least \(Q^2/E>Q\). Thus the first filtration term recovers the line. On it the reference metric has arithmetic mean six. Its geometric mean is greater than five by \(\mathrm{GM}(1+v)\ge1+\mathrm{GM}(v)\) for \(v=|1+2\zeta|^2\), with \(\mathrm{GM}(v)=(2^n+1)^{2/n}>4\). The measured relative perturbation bounds the minimum divided by the squared normalized covolume by \((17/15)^2(6/5)<1.542\), within the earlier trace threshold. The direct reconstruction strengthens this cost to deterministic polynomial time. The determinant test can certify an isolated line only from an incumbent below \(Q\). Returning one minimizing word on an arbitrary graph still requires a way to select it and certify its cost when the tests decline. [Canonical filtration](../../REAL_SLOPE_FILTRATION.md) · [Trace algorithm](../../TRACE_BOUND_EXACT_SVP.md)
