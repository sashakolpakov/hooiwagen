# Recovering the first dyadic unit bit from a Hermitian value

The normalized Hermitian value recovered the frozen unit bit on **2,944 of 2,944** signed minimum vectors in all 30 eligible rank-one cases. Giving the exact numerical minimum and even the correct valuation left **both bits** compatible with the value ideal and trace on every word. On the degree-32 order-17 input the minimum is 3 and every minimum has relative valuation zero. Within that one fixed lattice, 768 shortest words have bit zero and 256 have bit one. These numbers count 12 and four signed rotation orbits, respectively. This verifies a readout from the actual algebraic value and an obstruction to obtaining the same word-specific readout from the scalar grade alone. [Complete ledger](../../../code/research-audits/dyadic-norm-digit/results.json) · [Previously frozen predictor and cohorts](../dyadic-first-digit/RESULTS.md)

## The exact local readout

Write \(K=\mathbb Q(\zeta_{2n})\), \(n\ge4\) dyadic, \(\pi=1-\zeta\), \(\rho=\pi\bar\pi\), \(E=K^+\), and \(m=[E:\mathbb Q]=n/2\). Fix the dyadic local generator \(a\in I\) of the frozen HNF rule. For \(x\ne0\) write \(v=v_\pi(x/a)\), \(u=x/(a\pi^v)\). When \(b=\alpha x\bar x\) is supplied, \(v=\tfrac12v_\pi(b/(\alpha a\bar a))\) can itself be recovered from \(b\).

The unit group modulo \(\pi^4\) has eight elements. The image of \(\zeta\) has order four, and \(1+\pi^3\) represents its other coset. For \(z=1+\pi^4c\), one has \(z\bar z\equiv1\bmod\pi^5\) since conjugation fixes the residue field and \(\bar\pi/\pi=-\zeta^{-1}\equiv1\bmod\pi\). Also
\(\pi^3+\bar\pi^3=\pi^3(1-\zeta^{-3})\) has valuation exactly four because 3 is odd. Thus each rotation has norm one while \(1+\pi^3\) has norm \(1+\pi^4\bmod\pi^5\). This proves
\[
        \frac{b}{\alpha a\bar a\,\rho^v}
                    \equiv1+e\pi^4\pmod{\pi^5}
\]
where \(e\in\{0,1\}\) is the previous quotient bit. The proof also applies in degree four where the quotient modulo \(\pi^5\) is of mixed characteristic.

The replay reconstructs the true coefficient of \(X^k\) in \(b\) as the exact pairing \(\langle x,J^kx\rangle_G\). In normalized trace this is the coefficient of \(X^k\) in \(b\); its zero-th coefficient is the squared length. The first written basis word defines the chart and its Hermitian value gives \(\alpha\). Independently multiplying the coefficient-chart word by its conjugate and by \(\alpha\) reproduced every coefficient. The norm-bit computation then uses the valuation of the difference after clearing the same rational chart denominator on numerator and denominator. The word-based bit is computed separately and compared on every vector. These are exact integer/rational operations. They use the existing complete reference shells for verification and do not run SVP. [Source](../../../code/research-audits/dyadic-norm-digit/run.py)

## Exactly what the trace and the value ideal can decide

Set \(V^+=(\alpha I\bar I)\cap E\), \(t=v_\rho(V^+)\), and \(s=\alpha a\bar a\,\rho^v\); then \(s\) is a dyadic local generator of \(\rho^v V^+\). The two candidates for a real value of that valuation, imposing its universal norm congruence but initially allowing every real element of its value ideal, are the cosets
\[
             s(1+e\rho^2)+\rho^{v+3}V^+,\qquad e=0,1 .
\]
Indeed \(\rho^2/\pi^4\equiv1\bmod\pi\), the valuation of a real element is even upstairs, and the other primes are unaffected by powers of \(\rho\). For the normalized trace \(\vartheta=\operatorname{Tr}_{E/\mathbb Q}/m\), the complete trace image of each coset is the translated subgroup \(\vartheta(s(1+e\rho^2))+\vartheta(\rho^{v+3}V^+)\) of \(\mathbb Q\). It can be computed as the rational gcd of normalized traces of an additive ideal basis.

At the dyadic prime the different exponent of \(E/\mathbb Q\) is \(d=m\log_2 n-1\). For example put \(\theta=\zeta+\bar\zeta\), a generator of \(O_E\). Its real cyclotomic polynomial is the \(\log_2m\)-fold iterate of \(X^2-2\). Its derivative at \(\theta\) is \(m\prod_{j<\log_2m}(\zeta^{2^j}+\bar\zeta^{2^j})\). The valuations of these factors in \(E\) are \(2^j<m\), by subtracting each from 2 and applying \(v_\pi(1-\zeta^{2^j})=2^j\). Their sum is \(m-1\), giving the asserted exponent. Trace duality now yields
\[
 \vartheta(\rho^h O_{E,2})=2^{\,1+\lfloor(h-1)/m\rfloor}\mathbb Z_2 .
\]
Indeed the unnormalized trace ideal is \(2^{\lfloor(h+d)/m\rfloor}\mathbb Z_2\), since divisibility by \(2^k\) on an ideal is equivalent to its inclusion in \(2^k\) times the codifferent.

It follows that the two trace cosets are distinct **if and only if**
\[
                           t+v+2\equiv0\pmod m.
\]
Only at this step does the trace subgroup for dyadic exponent \(t+v+2\) strictly contain the subgroup for exponent \(t+v+3\). When the step is strict it has index two. The two possible residues form the two classes of the corresponding local ideal quotient, and their traces attain both resulting classes. At odd primes the difference \(s\rho^2\) is already in the local congruence ideal. Thus the local jump is also the exact global criterion. For a grade actually attained at the specified valuation, one bit is possible at a jump and both are possible otherwise, in the trace-and-ideal relaxation. Positivity and realization as a Hermitian norm impose additional constraints. On order17-base both bits are realized by actual shortest vectors at the same grade and valuation.

All 30 inputs missed the exceptional congruence at every observed minimum valuation. The two higher-rank controls from the historical panel remain in the ledger as ineligible. To rerun from the repository root, execute the command below; it writes only this check's independent results file. [Frozen panel](../../../code/research-audits/original-target-2026-12-05/hermitian-projection/inputs.json)

~~~sh
python3 -B research-audits/dyadic-norm-digit/run.py
~~~

A homogeneous, \(J\)-stable, purely dyadic sublattice test also sees only the valuation. Such a sublattice is an \(O_K\)-submodule, and its localization inside the rank-one module \(I_\pi\) is exactly \(\pi^k I_\pi\) for some \(k\). Equivalently the \(J\)-orbit of a single input of relative valuation \(v\) already generates \(\pi^v I_\pi\) locally. Deciding whether the grade occurs in each member of the homogeneous dyadic flag can reveal the largest valuation attained at that grade. It cannot separate the two bits among words at that same valuation. An affine coset query or an additional independent Hermitian trace reading carries different information.

## Sharpness for all congruence tests at 2

The same trace criterion is exact for dyadic local words at the prescribed valuation, including the quadratic form equation. For \(k\ge2\) put \(j=2k-1\). Then
\[
       N_{K/E}(1+\pi^j)-1=\pi^j(1-\zeta^{-j})+\rho^j .
\]
Since \(j\) is odd, the first summand has upstairs valuation \(j+1=2k\) and the second has valuation \(2j>2k\). Thus this norm has first nonzero real-field digit at \(\rho^k\). The residue field has size two. To realize any target in \(1+\rho^2O_{E,2}\), successively multiply by \(1+\pi^{2k-1}\) or by 1, for \(k=2,3,\ldots\), choosing whichever agrees with the target norm through digit \(k\). The products converge to a unit in \(O_{K,2}\) with exactly that norm. The \(k=2\) choice fixes the frozen bit and every choice at \(k\ge3\) preserves it. Conversely the unit readout above shows that all unit norms belong to this subgroup.

Consequently every dyadic real value in either specified coset is the norm value \(\alpha x\bar x\) of some \(x\in I\otimes\mathbb Z_2\) with the prescribed valuation and bit. Outside the exceptional step both bits admit a dyadic local word of the exact same scalar grade as any given global word at that valuation. Approximating such a local word by global lattice points proves that both pass every finite modulus \(2^k\) test of the quadratic and residue conditions. This includes all 2,944 observed minimum vectors. Existence of the local witness does not by itself settle positive definite global representation at the grade.

For an explicit failure of local tests at all places, fresh-nonfree-6 has grade 90 and 64 global minima, all of relative valuation 3 and bit one. Bit zero passes the dyadic test since \(t=0,m=16\). A representative congruence for bit zero can be chosen as the single coset \(a\pi^3+\pi^7 I\): multiplication by a power of \(\zeta\) moves any dyadic witness of bit zero into that coset and preserves its norm. At odd primes and the real place this coset imposes no restriction, so a true shortest vector supplies a local witness there. Thus this particular coset represents 90 everywhere locally and has no global vector of grade 90. The global exclusion is certified by the previously enumerated full shell.
