# Turn finer dyadic ratio constraints into physical linear cuts

Let \(R=\mathbb Z[\zeta]\), where \(\zeta\) has power-of-two order \(2n\), \(n\ge8\). Write \(R_2=R\otimes\mathbb Z_2\) and \(\pi=1+\zeta\), so \(v_\pi(2)=n\). For any odd \(a\equiv1\bmod4\) with \(D=2^{v_2(a-1)}\) satisfying \(4\le D\le n/2\), put
\[
 \alpha(\zeta)=\zeta^a,\qquad \beta(\zeta)=\zeta^{2-a},\qquad
 H(f)=\frac{f^2}{\alpha(f)\beta(f)}.
\]
This is a unit at the dyadic place and invariant under signed rotation. The standard ratio is \(a=5,D=4\). Other choices can reach \(D=n/2\).

Fix a written physical residue \(r\bmod 2^kR\) with \(t=v_\pi(r)<kn\). Consider \(f=r+2^k z\) with \(z\in R\). Put \(s=kn-t\), and assume \(s\ge D\). Then
\[
            z\longmapsto H(r+2^k z)\pmod{\pi^{2s+2D}}
\]
is an affine \(\mathbb Z\)-linear map in the original physical coordinates of \(z\). Its offset and columns are found by exact ratio evaluation at \(r\) and at its \(n\) unit increments. It is valid beyond the usual first-order cutoff \(2s\), even when the simple first-order derivative fails. The extra usable precision can be one full coefficient bit.

## Additivity past the square-zero depth

The differences \(\alpha(x)-x\) and \(\alpha(x)-\beta(x)\) on integral elements of \(R_2\) have \(\pi\)-orders at least \(D\) and \(2D\), respectively. It is enough to check this on \(\zeta\) and extend by the power-basis polynomial identity. The two orders on \(\zeta\) follow from \(v_\pi(1-\zeta^j)=2^{v_2(j)}\) for \(0< v_2(j)<1+\log_2 n\). Dividing the corresponding differences on \(\pi\) by \(\pi\) loses one unit of order.

For \(x\in\pi^eR_2\), this gives \(\alpha(x)-x\in\pi^{e+D-1}R_2\) and \(\alpha(x)-\beta(x)\in\pi^{e+2D-1}R_2\). When \(e\) is even the second bound improves to \(e+2D\). In fact \(\alpha(\pi)/\beta(\pi)\equiv1\bmod\pi^{2D-1}\), and its square is one modulo \(\pi^{2D}\), since \(v_\pi(2)=n\). Applying this to \(\pi^e\) and using the bound for an integral remaining factor proves the improvement.

For \(x\in\pi^eR_2\), \(e>0\), expand the unit ratio to first order. Its linear increment is \(2(x-\alpha x)+(\alpha x-\beta x)\). Its remaining terms have order at least \(2e\). Thus
\[
 v_\pi(H(1+x)-1)\ge \min(e+2D-1,2e),
\]
and the first entry of the minimum can be replaced by \(e+2D\) for even \(e\). The factor of two in the first summand of the increment costs no extra precision because \(n+D-1\ge2D\).

Set \(\eta_z=2^kz/r\in\pi^sR_2\), and write \(F(z)=H(1+\eta_z)\). For two increments there is an exact identity
\[
 \frac{1+\eta_{z+w}}{(1+\eta_z)(1+\eta_w)}
 =1-\frac{\eta_z\eta_w}{(1+\eta_z)(1+\eta_w)}.
\]
The fraction on the right has order at least \(2s\), an even cutoff. By the preceding bound its contribution under \(H\) vanishes modulo \(\pi^{2s+2D}\). Therefore \(F(z+w)=F(z)F(w)\) at that precision. Also \((F(z)-1)(F(w)-1)\) vanishes there, since \(2\min(s+2D-1,2s)\ge2s+2D\). Thus \(F-1\) is additive. Multiplication by \(H(r)\) gives the stated affine rule for the original ratio. The method uses literal basis differences and includes any additive contribution from the quadratic terms automatically.

## Intersect the constraints in the original digits

An independently measured fine-ratio module can constrain any written additive coordinate rows at this precision, including affine offsets and different moduli. Substitute the affine map in each constraint, with no enumeration of the individual fine ratio values. For a uniformizer modulus the rows can be written in the \(\pi\)-basis. A coefficient at position \(j\) then has modulus \(2^{\max(0,\lceil(A-j)/n\rceil)}\) at uniformizer precision \(A\). This follows because the orders \(j+n v_2(c_j)\) are distinct modulo \(n\).

Adjoin the original native congruence \(r(\omega)+2^k z(\omega)=0\bmod p\). Integer normal forms return one affine lattice of physical lifts for the chart, or certify inconsistency. Only the original quadratic bound and any remaining physical guards need pricing after this linear cut. For a centered \(r\) through original energy \(B\), the remaining squared cap on \(z\) is at most \(4B/2^{2k}\). A coarse dyadic ratio can first give a polynomial-size menu of residues via the local logarithm and exact quotient kernel. Any fine reports must still cover the same physical word, or a rotated copy when the reports and chart selection are invariant. [Coarse residue recovery](COARSE_QUOTIENT_KERNEL.md) · [Local log and partial-window constraints](DYADIC_RATIO_LOG_JOIN.md)

## Exact replay

Run the following with python-flint.

    python3 experiments/linear_dyadic_ratio_updates.py

Signed lifts in degrees 8, 16 and 32 pass at the full precision \(2s+2D\), with ramified orders 0, 1, 2 and \(n/2-1\), and both \(D=4\) and \(D=n/2\). At \(n=8,p=337,\omega=191\), an independently audited minimum supplies a coarse physical residue \(r\bmod4\) of ramified order one and its ratio for this finite control. In its integer chart through energy 18, the same ratio modulo 8 leaves three physical words. The affine rule at uniformizer precision 38 leaves one, a native minimum of energy six. HNF of the ratio constraints together with the original prime gives indices 674 and 345,088 in the unrestricted integer lift coordinates, a factor of 512. The ordinary first-order prediction fails on this chart at precision 38. Its guaranteed square-zero cutoff is only 30. The replay evaluates all chart words as an independent arithmetic check. It is a test of the cut from a supplied fine report, with no general claim that such reports can be acquired from the input.
