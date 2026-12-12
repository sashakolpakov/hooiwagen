# Exact degree-32 check of the three half-field factors

Run `gp -q -f -s 384000000 experiments/half_field_factor_separation.gp` from the repository root. The replay works in \(K=\mathbb Q(\zeta_{64})\), with \(F=\mathbb Q(\zeta_{64}^2)\), \(E=\mathbb Q(\zeta_{64}-\zeta_{64}^{-1})\) and \(M=\mathbb Q(\zeta_{64}+\zeta_{64}^{-1})\). [Program](../../code/experiments/half_field_factor_separation.gp) · [Captured output](../../code/experiments/half_field_factor_separation.out) · [General theorem](../research-audits/dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS.md)

The inputs are \(P=(193,\zeta_{64}-94)\), \((1-\zeta_{64})(1+2\zeta_{64})P\), and \((1+2\zeta_{64})(1-\zeta_{64})^{-3}P\). The relative class-number resultant is 17. PARI gives class coordinate 1 for each input \(I\), 2 for \(D=I/\bar I\), and 1 for the reduced unitary representative \(C\) of \([D]^9\). For \(J=I/C\), the program constructs a norm-one generator \(\nu\) of \(J/\bar J\) and computes \(t/\bar t=\nu\). Replacing \(\nu\) with \(-\zeta_{64}\nu\) exercises both ramified remainders \(b=0,1\). All six contractions of \(J/(t(1-\zeta_{64})^b)\) to \(M\) have rank 16 and extend back to the stripped ideal.

For each CM half-field the code constructs an integral-basis embedding and contracts the product of \(C\) and its transform under the fixing involution. It verifies the extension as an equality of fractional ideal HNFs. PARI reports a trivial class group for \(F\) and a cyclic group of order 17 for \(E\). In the reported \(E\)-coordinates the norm ideal has class 16 and its unitary ninth power has class 8. Both ninth powers are computed inside their respective half-fields, with ideal reduction checked after multiplication.

The final generator \(u\) satisfies \(u\bar u=1\). On every branch the code verifies the literal ideal equality
\[
 I=t(1-\zeta_{64})^b u\,(B_MR)(B_FR)(B_ER)
\]
and the transported weight for \(3+\zeta_{64}+\zeta_{64}^{-1}\), where \(R=\mathbb Z[\zeta_{64}]\). It also forms the additive span \(P_{\mathrm{add}}\) of products of the three lower integral bases and checks \([RP_{\mathrm{add}}:P_{\mathrm{add}}]=2\).

The finite program uses PARI's class presentation and principal generators of seventeenth powers in this field; it checks the generated ideals and unitary identities exactly. The theorem's deterministic prescribed-generator algorithm and the remaining shortest-vector searches are outside this replay. [Earlier certificate for the prime ideal class](../WITTPIC_ALLOCATION.md)
