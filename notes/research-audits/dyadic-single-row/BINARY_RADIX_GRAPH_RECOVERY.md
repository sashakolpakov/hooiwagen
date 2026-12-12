# Recovering the short graph from the binary radix steps

Alexander Kolpakov

The binary-radix compiler outputs \(2r\) ordered tracks but need not supply its source basis, membership tests, rounding choices or source cap. From the steps alone, deterministic polynomial-bit arithmetic recovers the exact rank-\(r\) graph containing **every** shortest vector. It also gives its induced metric and a checkable squared cap through which the graph contains every physical word. The remaining minimization is SVP on an explicitly recovered rank-\(r\) module. [Binary-radix compiler](UNRESTRICTED_BINARY_RADIX_ENDPOINT.md)

## Read \(r\) columns and extend by the mark

Use \(D=rn\), interleaved ordinary coordinates \(rj+i\), the signed forward \(D\)-shift \(S\), the marked action \(J=S^r\), \(Q=b^D+1\), and \(F=bI-S\). The public lattice is \(V=\mathbb Z^{2D}+\mathbb Z(U,W)/Q\). Check the bottom block
\[
       U=(b^{D-1},b^{D-2},\ldots,1)=QF^{-1}e_0
\]
and the upper block relation \(JW=b^rW\bmod Q\). A common unit factor on both blocks can first be removed using the last bottom entry. These conventions use the ordered tracks and their given mark. Let \(\chi(x)=\sum_{j<D}b^j x_j\bmod Q\); its kernel is \(F\mathbb Z^D\), since evaluation kills \(F\) and \(|\det F|=Q\).

For \(0\le i<r\) take the top response at label \(b^i\),
\[
                 Y_i=[b^iW]_Q/Q .
\]
Brackets center each coordinate. Find the nearest rational to each entry of \(Y_i\) with positive denominator at most \(H_0=\lfloor b^{1/4}\rfloor\), breaking ties deterministically. This is the ordinary bounded-denominator continued-fraction algorithm (compare the two Farey neighbors when necessary). Call the resulting rational column \(M_i\) and put \(A_i=Y_i-M_i\). Extend all three column lists to ordinary \(D\times D\) matrices by \(Y e_{rj+i}=J^jY_i\), and likewise for \(M,A\). Thus \(Y=M+A\), \(Yx=\chi(x)W/Q\bmod\mathbb Z^D\), and \(YF\) is integral. In particular the entire physical lattice has the exact description
\[
 V=\{(F^{-1}x,z): x\in\mathbb Z^D,\ z-Yx\in\mathbb Z^D\}.             \tag{1}
\]
Indeed \(F^{-1}x=\chi(x)U/Q\bmod\mathbb Z^D\). Both congruences in (1) are realized using this same label. No lift of a denominator modulo \(Q\) enters the algorithm.

For a compiled input the integral matrix \(H\), rational tests \(m\), and \(T_{\rm src}=H-mF\) obey
\[
         Y_i=HF^{-1}e_i\bmod\mathbb Z^D,\qquad
         HF^{-1}=m+T_{\rm src}F^{-1}.
\]
The first identity follows from \(e_i=S^ie_0\equiv b^i e_0\bmod F\mathbb Z^D\). Each entry of \(Y_i\) therefore lies within \(\|T_{\rm src}\|_{\rm op}/(b-1)\) of an integer translate of the corresponding entry of \(me_i\). The latter rational has denominator dividing \(d=[R^r:C]\). The compiler has \(\|T_{\rm src}\|_{\rm op}\le 2g\). Its explicit scales ensure \(d\le H_0\) and \(2g/(b-1)<1/(2H_0^2)\). Two distinct rationals of denominator at most \(H_0\) differ by at least \(1/H_0^2\), so the nearest rational is unique and is the true translated entry. Consequently
\[
     M=m\bmod\operatorname{Mat}_D(\mathbb Z),\qquad
     A=T_{\rm src}F^{-1},\qquad T:=AF=T_{\rm src}.                    \tag{2}
\]
All \(r\) input columns are used. Marked rotation supplies the other \(D-r\) columns, even when the original source module is nonfree.

## Certify the graph and reprice the source

The following test uses only the recovered matrices and remains valid on any input passing the public progression checks. Let \(d'\) be the least common denominator of the entries of \(M\). Form by HNF
\[
 C'=\{x\in\mathbb Z^D:Mx\in\mathbb Z^D\},\qquad
 G'=(F^{-1})^{\mathsf T}F^{-1}+A^{\mathsf T}A .
\]
The module \(C'\) is \(J\)-stable and its graph is exactly
\[
       V\cap\{(y,z): z=Ty\}
          =\{(F^{-1}x,Ax):x\in C'\}.                                  \tag{3}
\]
In fact (1) gives \(z-Ty=z-Ax\in Mx+\mathbb Z^D\subset(d')^{-1}\mathbb Z^D\). Take
\[
 K=\max(\|T\|_1,\|T\|_\infty)\ge\|T\|_{\rm op},\qquad
 B_{\rm phys}=\min_{0\le i<r}(d'e_i)^{\mathsf T}G'(d'e_i).
\]
Each \(d'e_i\) gives a nonzero word of (3), so \(B_{\rm phys}\) is an actual incumbent. Test the rational inequality
\[
                  (d')^2(1+K)^2 B_{\rm phys}<1.                        \tag{4}
\]
At any physical word through this cap, \(\|z-Ty\|\le(1+K)\sqrt{B_{\rm phys}}<1/d'\), hence \(z-Ty=0\). Thus (4) certifies the complete closed ball and all ties in (3), in both directions. In particular
\[
         \mu(V)=\min_{0\ne x\in C'}x^{\mathsf T}G'x .
\]
If \(B_{\rm phys}<1\), each minimizer has a nonzero frequency \(\chi(x)\) and is its centered representative. On a general supplied graph the computed test can fail; the algorithm then has obtained the exact intersection (3) and a computable bound, without a full-ball certificate at that incumbent.

On the compiled family \(d'\mid d\), \(K\le g+N+D/2\le2g\) by the coefficientwise construction, and
\[
       B_{\rm phys}\le (d')^2(1+K^2)/(b-1)^2 .
\]
Thus \(b-1>d^2(1+2g)^2\) suffices for (4) and \(B_{\rm phys}<1\). This stronger inequality follows from the compiler's actual choice \(s\ge256L^2,\ b=2^s,\ d\le2^L,\ g<2^{26}2^L L^3,\ L\ge12\): the base-two logarithm of \(1+d^2(1+2g)^2\) is at most \(57+4L+6\log_2 L<s\). The same estimates give both denominator-separation inequalities used in (2). Hence the certificate succeeds on every compiler output, including shared prime factors between \(d\) and \(Q\). Equation (2) identifies \(C'\) with the original integrality-test module \(C\).

Computing the \(rD\) responses, continued fractions and the exact progression tests costs polynomial time in \(D,\log Q\). Even on a failed reconstruction, \(\log d'\le rD\log H_0\); all HNF, matrix norms, rational products and the Gram in an HNF basis of \(C'\) have polynomial bit cost in the written input. This recovers the plane and its metric without enumerating \(b\) digits or \(Q\) labels. The exact SVP call within that plane has the original ring rank. The two-stream bounded-height carry solver gives additional bounds when its projective row is affordable. [Two-stream carry solver](../../HOMOGENEOUS_INTEGER_CYCLE.md) · [Small-field row extension](../../SUBFIELD_HEIGHT_CYCLE_CVP.md)

## Exact recovery from two labels

A degree-four, rank-two example takes \(b=2^{256}\) and \(Q=b^8+1\). Its two membership tests couple both input tracks and have denominators \(7\) and \(11\). The reconstruction receives the two public top steps, \(b\), and the dimensions. It evaluates labels \(1,b\) and extends their columns by rotation. Independent comparison with the construction verified every entry of \(T\) exactly and each entry of \(M\) modulo the integers. The recovered denominator was \(77\). Even using the sum of the absolute matrix entries as an upper bound on the operator norm, the left side of (4) was less than \(2^{-400}\) at the public \(77e_0\) incumbent. This run verifies graph acquisition on a 2,049-bit modulus. The verifier does not search the recovered module for its minimum. [Reproducible graph check](../../../code/research-audits/dyadic-single-row/check_binary_radix_graph_recovery.py)

The same mixed-rank replay now checks the [single primal digit congruence](BINARY_RADIX_PRIMAL_DIGITS.md) on the displayed generators and a lifted source word.
