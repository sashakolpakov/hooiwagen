# Certifying a graph minimum with several primitive rows

Let \(R=\mathbb Z[X]/(X^n+1)\), where \(n\ge4\) is a power of two, and let \(K\) be its fraction field. Write \(\pi=1-X\). For any dyadic \(Q\) and any \(H\in R/QR\), put
\[
 L=\{(x,y)\in R^2:y=Hx\bmod QR\}.
\]
Use the ordinary Euclidean inner product in the coefficient basis and write \(\mu\) for the **squared** first minimum. Given an incumbent \(w\in L\setminus\{0\}\), the certificate below can prove it shortest. It also gives an upper bound on what can be proved this way, even with a different portfolio of rows for every affine cell.

## A certificate on one cell

Choose nonzero rows \(r_i(x,y)=a_i x+b_i y\) with \(a_iR+b_iR=R\), and nonnegative rational weights \(c_i\). Regard each \(r_i\) as a real \(n\)-by-\(2n\) coefficient matrix. Verify
\[
                   \sum_i c_i r_i^{\mathsf T}r_i\preceq I_{2n}.                 \tag{1}
\]
The unconditional cell is \(\mathcal C=L\). More generally take a nonempty cell \(\mathcal C=w_0+L_c\subseteq L\), where \(L_c\) is an \(R\)-submodule and \(2^sL\subseteq L_c\) for a known integer \(s\ge0\). Fixing either or both tracks modulo \(2^sR\) gives such a cell. Prescribing \(v_\pi(x)=t<n\) also gives a single cell with \(s=1\), since the nonzero residue of \(x/\pi^t\) modulo \(\pi\) is unique and \(2R=\pi^nR\). Rational primitivity \(x\notin2R\) is a union of nonzero first-track parity cells.

For every row compute its cheapest **nonzero** projected value on the cell,
\[
             d_i=\min_{z\in r_i(\mathcal C),\,z\ne0}\|z\|^2.
\]
Group the rows by proportionality over \(K\). Call a group eligible if \(\mathcal C\) meets its common kernel in a nonzero word, and also allow the empty group. Then every nonzero word in \(\mathcal C\) has squared cost at least
\[
       B_{\mathcal C}=\sum_i c_i d_i-
            \max_{G\ {\rm eligible}}\ \sum_{i\in G}c_i d_i.                    \tag{2}
\]
Indeed a nonzero element of \(K^2\) can be annihilated only by rows on a single projective line. All other rows contribute at least their indicated cost in (1). If the cell misses every row kernel, the whole sum is retained. In the unconditional cell every nonempty group is eligible. One may include extra groups in the maximum for a looser bound.

Checking \(B_{\mathcal C}>\|w\|^2-1\) on cells covering every possible nonzero competitor certifies \(w\) shortest, by integrality of squared length. Only a single cell needs checking if it is all of \(L\). If other arguments handle some cells, apply (2) on the remainder. Explicitly checking a list of cells costs the sum of its individual verification costs; a complete first-track residue partition modulo \(2^s\) has \(2^{sn}\) cells.

## Exact prices and verification cost

The image of the whole graph is
\[
        J_i=r_i(L)=(a_i+b_iH,Qb_i)=(a_i+b_iH,Q)=\pi^{e_i}R .
\]
For the second equality, \(b_i\) and \(a_i+b_iH\) generate the unit ideal. The last equality follows because \(Q\) is dyadic and \(2R=\pi^nR\). The cell image is \(z_i+J_{i,c}\) for \(z_i=r_i(w_0)\), with
\[
                2^sJ_i\subseteq J_{i,c}=r_i(L_c)\subseteq J_i.
\]
Thus \(J_{i,c}\) is also a pure dyadic ideal. Integer HNF computes its coefficient lattice and tests membership of \(z_i\); its index gives the exponent because \([R:\pi^eR]=2^e\). If the projected coset contains zero it equals \(J_{i,c}\), and \(d_i\) is its nonzero SVP value. Otherwise \(d_i\) is ordinary CVP in \(J_{i,c}\) with target \(-z_i\). Using a zero-cost closest point in the first case would lose the nonzero charge in (2).

For completeness, write the exponent \(kn+r\), \(0\le r<n\), so \(J_{i,c}=2^k\pi^r R\). Divide the target by \(2^k\). The allowed coordinate parities form the binary code \(C_{n,r}=(1+X)^r\mathbb F_2[X]/(1+X)^n\). Each leaf prices both parities by rounding on an integer progression. For length \(2h\), the two halves \(u,v\) obey \(u+v\in C_{h,r}\) when \(r\le h\), or \(u=v\in C_{h,r-h}\) otherwise. This follows on writing \(u+X^h v=(u+v)+(1+X)^h v\). Pair coordinates \(j,j+h\), minimizing the summed cost at each permitted output bit, and recurse. For SVP keep a flag recording whether some physical coefficient is nonzero, including both zero and nonzero choices for even parity at a leaf. The \(n-1\) pair operations use a constant number of table entries each. Scaling the minimum back by \(4^k\) uses polynomially many bits. [Dyadic unary SVP and CVP with traceback](../../manuscript/src/dyadic-decoding/ramified.tex)

Group equality is a field cross-product test. Eligibility is an integer linear system for the cell and one row kernel. A nonempty intersection contains a nonzero word since \(L_c\) is full rank and the rational kernel has positive dimension. Exact rational symmetric elimination checks (1). The complete verification is polynomial in the binary input lengths of the graph, the cell bases, the rows, and the rational weights, including \(\log Q\). This verifies proposed rows and weights; their discovery and the number of cells have separate costs.

## A ceiling even with exact affine prices

Let \(L^\#\) denote the ordinary Euclidean dual. For \(u_i=\lfloor e_i/n\rfloor\),
\[
                   2^{u_i+1}R\subseteq J_i\subseteq2^{u_i}R .
\]
Each coordinate functional of \(2^{-u_i}r_i\) is integral on \(L\), so its representing vector belongs to \(L^\#\). All \(n\) are nonzero since the field row has full image over \(K\). Their squared norms give
\[
         \|r_i\|_{\rm HS}^2\ge n4^{u_i}\mu(L^\#),\qquad
         \sum_i c_i\|r_i\|_{\rm HS}^2\le2n,                                  \tag{3}
\]
where the second inequality is the trace of (1).

On the unconditional cell \(d_i=\mu(J_i)\le4^{u_i+1}\) by the grid inclusion. On any of the stated depth-\(s\) cells, the projected coset contains a translate of \(2^{s+u_i+1}R\). Rounding zero to this grid gives a word of squared norm at most \(n4^{s+u_i}\). If rounding returns zero, one grid step gives a nonzero word of squared cost \(4^{s+u_i+1}\le n4^{s+u_i}\). Thus (3) gives the following bounds even before subtracting the vanishing group:
\[
 \begin{aligned}
   B_L &\le \sum_i c_i\mu(J_i)\le \frac{8}{\mu(L^\#)},\\
   B_{\mathcal C} &\le \sum_i c_i d_i\le \frac{2n4^s}{\mu(L^\#)}.
 \end{aligned}                                                               \tag{4}
\]
The row count, the choice of weights, and the number of cells do not appear on the right.

In the present metric \(Q L^\#=\{(u,v)\in R^2:u+\bar H v=0\bmod QR\}\). Indeed \(Q R^2\subset L\) makes \(Q L^\#\) integral, and testing against \((x,Hx)\) gives the displayed congruence since multiplication by \(\bar H\) is adjoint to multiplication by \(H\). The orthogonal map \((x,y)\mapsto(-\bar y,\bar x)\) carries \(L\) onto \(Q L^\#\), hence \(\mu(L^\#)=\mu(L)/Q^2\). [Scaled dual calculation](ALL_BASES_KLEIN_REJECTION.md)

For the graphs with the verified four-line first shell, \(\mu(L)=3Q^2/8\), so \(\mu(L^\#)=3/8\). The unconditional ceiling is \(64/3\); the cell ceiling is \((16/3)n4^s\). Taking \(Q\) proportional to \(n\), the latter is \(O(n)\) even when every exact first-track parity pattern or every primitive \(\pi\)-valuation is separately available. To reach the true minimum up to the final integer rounding requires \(s\ge\log_2(Q/\sqrt n)-O(1)\). These bounds apply to weighted sums of individually exact primitive-row prices. They leave open how to price simultaneous choices of projected words satisfying the original graph relation. [Four-line first-shell theorem and exact checks](FOUR_LINES_AFTER_LIFT.md)
