# Recovering a dyadic scalar graph from exact grade counts on three coordinates

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\), let \(Q=2^k\), and let the unknown multiplier \(H\bmod Q\) satisfy \(H=I+2T\) in the coefficient basis. For any dyadic \(4\le q\le Q\), a query names a grade modulo \(2q\) and exact residues modulo \(q\) on at most three physical coordinates. Its answer is the integer number of \(x\in(\mathbb Z/q)^n\) whose graph word \((x,Hx\bmod q)\) meets those specifications. Centering the physical representatives preserves their squared grade modulo \(2q\). If the convention excludes the zero label, add its known contribution to the corresponding counts.

**Theorem.** Deterministic reconstruction of \(H\bmod Q\) takes \(O(n\log Q)\) individual count queries and polynomial additional bit time in \(n,\log Q\). The algorithm uses the registers \(4,8,\ldots,Q\). At \(Q=2\) the hypothesis gives \(H=I\bmod 2\). If only the native register is available, a separate finite Fourier inversion below costs \(\operatorname{poly}(n,Q)\). The support and relative accuracy of the same counts have weaker consequences. [Projected modular grades](NATIVE_PROJECTED_MODULAR_GRADES.md) · [All-period moment comparison](ALL_PERIOD_MODULAR_MOMENT_OBSTRUCTION.md)

## The quadratic form observed by the counts

Use a common integral lift of \(H\). The physical grade is even and its half modulo \(q\) is
\[
 F(x)=x^{\mathsf T}Ax,\qquad
 A=(I+H^{\mathsf T}H)/2=I+T+T^{\mathsf T}+2T^{\mathsf T}T .
\]
The binary convolution polynomial of \(A\) takes the value one at \(X=1\). The binary ring is \(\mathbb F_2[X]/((X+1)^n)\), so \(A\) has an inverse \(B\) over \(\mathbb Z_2\). Write \(e_q(u)=\exp(2\pi i u/q)\). For odd \(\tau\) and \(v\in\mathbb Z^n\), completing the square gives
\[
 \sum_x e_q\bigl(\tau F(x)+2v^{\mathsf T}x\bigr)
       =\Psi_\tau e_q(-\tau^{-1}v^{\mathsf T}Bv),\qquad
 \Psi_\tau=\sum_xe_q(\tau F(x)).
 \tag{1}
\]
Here \(|\Psi_\tau|^2=(2q)^n\) for \(q\ge4\). In the squared sum the surviving differences satisfy \(2Ah=0\bmod q\), hence are exactly \(h\in(q/2)\{0,1\}^n\), and each has phase one.

At a single register the explicitly enumerated joint table recovers (1) for \(v=e_i,e_j,e_i+e_j\). It also recovers it for \(v=T_{i*}^{\mathsf T}\) and \(v=T_{i*}^{\mathsf T}+e_j\), since \(2(Tx)_i=y_i-x_i\bmod q\). Division by \(\Psi_1\) recovers \(v^{\mathsf T}Bv\bmod q\). Polarizing the result gives \(B_{ij}\) and \((TB)_{ij}\bmod q/2\). Inverting \(B\bmod q/2\) then recovers \(H\bmod q\). Scanning the table and doing exact arithmetic in \(\mathbb Q(\zeta_q)\) have polynomial cost in numerical \(q\). The tower algorithm replaces this scan by a bounded number of individual entries per bit.

## A local table with at most three pins

Choose distinct input sites \(i_1,\dots,i_h\). Use their coordinate rows, optionally followed by the row \(T_{i*}\) at one of these same sites. Let \(\epsilon\in\{0,1\}\) indicate the extra row, \(d=h+\epsilon\le3\), and write \(W\) for this \(d\)-row matrix. The proof makes no independence assumption on the row of \(T\). Its entries are unknown. For \(N=q/2\), a tuple \(b\in(\mathbb Z/N)^d\) and a grade \(g\bmod q\), one query gives the count \(C_q(b,g)\) with the following pins and grade.

* Pin the \(h\) input coordinates to the representatives of their \(b\)-values in \([0,N)\), as exact residues modulo \(q\).
* If the extra row is used, pin \(y_i=x_i+2b_d\bmod q\), using the already specified \(x_i\).
* Request physical grade \(2g\bmod 2q\).

For the matrix \(C=WBW^{\mathsf T}\), the unknown local information at height \(q\) is the polynomial \(s^{\mathsf T}Cs\bmod q\). It consists of the diagonal entries modulo \(q\) and the polar entries \(2C_{ij}\bmod q\). The powers of two here make the polynomial well defined under all choices of lift of the input. We will recover it inductively.

Set \(D(b,g)=C_q(b,g)-C_q(b,g+N)\). The grade difference retains exactly the odd grade frequencies. Inverting the characters of the \(h\) exact pins and the optional pin modulo \(N\) gives
\[
 D(b,g)=\frac{2}{q^{h+1}N^\epsilon}
 \sum_{\tau\bmod q\ \mathrm{odd}}\Psi_\tau e_q(-\tau g)
 \sum_{s\in(\mathbb Z/N)^d}
       e_q(-2b^{\mathsf T}s-\tau^{-1}s^{\mathsf T}Cs).
 \tag{2}
\]
Indeed, before completing the square, the linear term is
\(\sum_{j\le h}\lambda_j x_{i_j}+2\lambda_d(Tx)_i\), omitting the last summand when \(\epsilon=0\). Translating \(x\) by \(N e_{i_j}\) preserves its quadratic phase and multiplies the linear phase by \((-1)^{\lambda_j}\). Thus each of the first \(h\) frequencies must be even. Write it as \(2s_j\) and retain \(s_d=\lambda_d\) on the optional row. Formula (1) gives (2), including when some of the physical counts vanish identically.

## Recovering the next bit with individual queries

At \(q=4\) enumerate the constant-size table on the chosen physical pins and grade, allowing all four residues on the input pins for this initialization. Its Fourier sum in (1), divided by \(\Psi_1\), recovers \(s^{\mathsf T}Cs\bmod4\) at \(s=e_i\) and \(s=e_i+e_j\) in the \(d\) local variables. Only Gaussian integers and fourth roots of unity occur.

Now let \(q\ge8\). From the result at \(N=q/2\), choose an integral symmetric \(C_0\) with the known diagonal modulo \(N\) and off-diagonal entries modulo \(N/2\). There is a Boolean quadratic function \(\chi_1\) such that
\[
 s^{\mathsf T}Cs=s^{\mathsf T}C_0s+N\chi_1(s\bmod2)\pmod q,\qquad \chi_1(0)=0.
 \tag{3}
\]
This follows term by term, including the factor two on each off-diagonal entry. For \(u\in\mathbb F_2^d\) form the integer
\[
 B_u(b,g)=\sum_{w\in\mathbb F_2^d}(-1)^{u^{\mathsf T}w}
                    D(b+(q/4)w,g).
 \tag{4}
\]
Reduce every pin argument modulo \(N\) before making its query. Orthogonality of the binary characters in (4) restricts the inner sum of (2) to \(s\bmod2=u\), with a common factor \(2^d\). Since \(\tau\) is odd, (3) changes its phase by the single sign \((-1)^{\chi_1(u)}\).

For any \(b_0\) put \(b_u=b_0-C_0u\bmod N\) and \(h_u=u^{\mathsf T}C_0u-2b_0^{\mathsf T}u\). Substituting \(s=\tau u+2v\), with \(v\bmod q/4\), gives the exact identity
\[
                   B_u(b_u,g+h_u)=(-1)^{\chi_1(u)}B_0(b_0,g).
 \tag{5}
\]
The exponent \(-2b_u^{\mathsf T}s-\tau^{-1}s^{\mathsf T}C_0s\) becomes
\(\tau h_u-4(b_0^{\mathsf T}v+\tau^{-1}v^{\mathsf T}C_0v)\). This proves (5) for all \(b_0,g\).

It suffices to search \(b_0=(q/8)\theta\), \(\theta\in\mathbb F_2^d\), and the eight grades \(g\in(q/8)\mathbb Z/q\) for a nonzero right side. To prove this, set \(m=q/4\). At \(\tau=1\) the inner sum for \(u=0\), up to the common factor, is
\[
 G_\theta=\sum_{v\bmod m}(-1)^{\theta^{\mathsf T}v}e_m(-v^{\mathsf T}C_0v).
\]
Put \(K=\ker(2C_0\bmod m)\). Squaring the absolute value and summing first over a translate gives
\[
 |G_\theta|^2=m^d\sum_{z\in K}(-1)^{\theta^{\mathsf T}z}e_m(-z^{\mathsf T}C_0z).
\]
On \(K\) the last phase is a sign character. It is one on every \(z\in K\) with all coordinates even, since \(C_0z\in(m/2)(\mathbb Z/m)^d\). Thus it factors through the image of \(K\) modulo two and extends to a character \((-1)^{\theta^{\mathsf T}z}\) of \(\mathbb F_2^d\). For that \(\theta\) the squared sum is \(m^d|K|>0\). This covers singular and zero matrices \(C_0\bmod m\).

The odd-frequency coefficient of \(B_0(b_0,g)\) at \(\tau\) is proportional to
\[
       \Psi_\tau\sum_{v\bmod m}(-1)^{\theta^{\mathsf T}v}
                                      e_m(-\tau^{-1}v^{\mathsf T}C_0v).
\]
It is constant on each odd residue class of \(\tau\bmod8\). Rescaling the variables in each quadratic sum proves the claim because every unit \(1\bmod8\) is a square modulo \(q\). For completeness, an odd square root of such a unit starts at one modulo eight. At precision \(2^j\), \(j\ge3\), adding \(2^{j-1}\) to the root toggles bit \(j\) of its square. Summing the additive character over a frequency class now makes \(B_0(b_0,g)\) zero unless \(q/8\mid g\). Its coefficient at \(\tau=1\) is nonzero for the chosen \(\theta\), since both \(G_\theta\) and \(\Psi_1\) are nonzero. Hence at least one of the eight queried grades has nonzero value.

With this baseline, (5) reads \(\chi_1(u)\) by an exact comparison to the baseline or its negative. Take \(u\) successively from the standard basis and its distinct two-element sums. Equation (3) gives the next bit of each diagonal and each polar entry, which determine the entire quadratic polynomial at \(q\). These comparisons use \(O(8\cdot4^d+d^2 2^d)\) individual counts per precision. They require exact signed subtraction of counts.

## Reading the scalar multiplier

For each \(j\ne0\) use the three physical pins \(x_0,x_j,y_0\). They supply the local form on \(e_0,e_j,T_{0*}^{\mathsf T}\), and so recover \(B_{0j}\) and \((TB)_{0j}\) modulo \(Q/2\). Use \(x_0,y_0\) alone for \(j=0\). Both \(B\) and \(TB\) are negacyclic matrices, determined by one row including its wrap signs. Invert \(B\bmod Q/2\) and compute \(T=(TB)B^{-1}\bmod Q/2\). The requested multiplier is \(I+2T\bmod Q\). The same computation works for \(n=1\).

Each oracle answer has at most \(1+n\log_2 q\) bits. All weighted sums after the four-element initialization have only a bounded number of terms with signs, and all pin arithmetic uses \(O(\log Q)\) bits per entry. Matrix inversion over \(\mathbb Z/(Q/2)\) takes polynomial bit time. The claim prices oracle calls and the additional computation. The running time for an application includes the cost of supplying those exact counts.

An in-memory exhaustive comparison checked 208 local matrices at individual precisions. In degree two the coefficient vectors of \(T\) were \((0,0),(16,-3),(3,4)\) with \(Q=64,64,128\), respectively. In degree four they were \((0,0,0,0),(3,1,-2,5),(2,3,0,1)\), each at \(Q=16\). The check built tables by enumerating every \(x\bmod q\), ran (3)–(5) for every ordered input/output pair, and compared the recovered diagonal and polar entries at each precision to direct modular matrix inversion.
