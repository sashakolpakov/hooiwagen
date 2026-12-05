# Join partial dyadic ratio data and invert with one bit of loss

Let \(n\ge8\) be dyadic, \(m=n/2\), \(K=\mathbb Q_2(\zeta_{2n})\), \(R_2\) its ring of integers, and \(\pi=1+\zeta_{2n}\). Write \(\sigma(\zeta)=\zeta^5\), of order \(m\), with fixed field \(\mathbb Q_2(i)\). The standard quadratic ratio for an original native word \(f\) is
\[
            h=\frac{f^2}{\sigma(f)\tau(f)},\qquad
            \tau(\zeta)=\zeta^{-3},\qquad y=\frac{\sigma(f)}f.
\]
Both ratios are units. The results below concern exact modular data or explicitly priced constraints on those data, for one common covered signed orbit.

## Which extra ratios add information

Write \(Z\) for the Galois generator in the multiplicative group ring and let \(Q[f]=\prod_j \sigma^j(f)^{q_j}\). For this section all automorphisms fix \(i\). A multiplicative reading invariant under scalar Gaussian rescaling and signed rotation satisfies
\[
                    Q(1)=0,\qquad Q(5)=0\bmod 2n.
\]
This includes every same-band quadratic ratio \(2-Z^u-Z^v\) with \(5^u+5^v=2\bmod2n\). Write \(Q=(1-Z)S_Q\), and set \(U_m=1+Z+\cdots+Z^{m-1}\). Then \(S_Q(5)=0\bmod m\). Evaluation \(Z\mapsto5\bmod m\) is well defined on \(A=\mathbb Z_2[Z]/U_m\), since \(v_2(U_m(5))=\log_2 m\).

For the standard ratio, choose \(b\) with \(\tau=\sigma^b\). Then \(b\equiv3\bmod4\) and \(S=2+Z+\cdots+Z^{b-1}\). The ideal \((S)\) in \(A\) equals the kernel of the evaluation just described. Indeed the index of \((S)\) in \(A\) is \(m\). For completeness, \(S'(1)=b(b-1)/2\) is odd and \(S(1)\) is divisible by four. Hensel lifting gives a simple root \(\lambda\equiv1\bmod4\), and \(S=(Z-\lambda)V\) with \(V(1)\) odd. Modulo two, \(A\) is local at \(Z+1\), so \(V\) is a unit in \(A\). The quotient by \(Z-\lambda\) is \(\mathbb Z_2/U_m(\lambda)\), of order \(m\) by the elementary valuation of the geometric sum. This proves the ideal equality.

Consequently **every** such rotation-invariant multiplicative reading is \(C_Q[h]\) for a computable polynomial \(C_Q\) with 2-adic integral coefficients. Compute \(C_Q=S_Q/S\bmod U_m\) over \(\mathbb Q\); its rational coefficients have odd denominators. When operating modulo \(2^A\), reduce exponents modulo \(n2^A\), which kills the full unit group in this finite quotient. Equality then follows by multiplying the polynomial relation by \(1-Z\). Exact additional readings of the same precision are redundant. Partial observations of different readings can still be complementary.

This also proves an obstruction for regular group-ring inversion. Any identity
\[
             \sum_j C_j Q_j=L(Z-1)\pmod{Z^m-1}
\]
with 2-adic integral \(C_j\) forces \(m\mid L\). Divide out \(Z-1\), then evaluate at \(5\bmod m\). This obstruction concerns inversion inside the group ring. The actual local field admits a better readout.

## The actual field action loses only one bit

Use the Gaussian monomial basis \(1,\zeta,\ldots,\zeta^{m-1}\) over \(\mathbb Q_2(i)\). The fixed direction of \(\sigma\) is the first monomial. All other monomials split into cycles under multiplication of their indices by \(5\bmod m\), with Gaussian unit twists. For the cycle containing \(j\ne0\), put \(d=\log_2(m/\gcd(m,j))\). Its length is \(2^{\max(0,d-2)}\). The terminal twist is \(-1\) if \(d=1\) and \(\pm i\) if \(d\ge2\). To see this, write the exponent of \(i=\zeta^m\) as \(j(5^\ell-1)/m\), where \(\ell\) is the cycle length. Its 2-order is one for \(d=1\) and zero for \(d\ge2\).

On such a cycle, \(S(\sigma)=(\sigma-\lambda)V(\sigma)\), with \(V(\sigma)\) an integral unit by nilpotence of \(\sigma-1\) modulo two. The geometric inverse of \(\sigma-\lambda\) has denominator \(\mu-\lambda^\ell\), where \(\mu\in\{-1,i,-i\}\) is the terminal twist. The denominator has \(2\)-adic order one when \(\mu=-1\) and one half otherwise. In particular \(2S(\sigma)^{-1}\) is integral on the trace-zero Gaussian monomial subspace. It is computable by ordinary rational matrix inversion; all odd denominators can be inverted at the requested power of two.

The unit logarithm gives
\[
                       \log h=-S(\sigma)\log y.
\]
It converges on \(1+\pi R_2\), which includes every unit since the residue field is binary. The vector \(\log y\) is trace zero by telescoping the relative norm of \(y\). All its fixed monomial coordinates vanish. Thus \(h\bmod2^{k+1}\), \(k\ge2\), determines \(\log y\bmod2^kR_2\) with **one bit of loss**.

The logarithm can be computed directly from any literal modular representative. The difference between two representatives is in \(2^{k+1}R_2\), on which the logarithm of their quotient has the same precision. For \(x\in\pi R_2\), the \(j\)-th series term \(x^j/j\) has \(\pi\)-order at least \(j-nv_2(j)\). A common scale \(2^{1+\log_2 n}\) makes all these terms integral. For target coefficient precision \(K\), truncating at \(2n(K+\log_2 n+4)\) terms is enough, because \(j/n-\log_2 j\ge K+4\) thereafter. Only polynomially many guard bits are needed to divide each term by its power of two. This is a bit-time calculation and does not require exponentiating to force the input into a deeper unit subgroup.

Recover a unit from its logarithm using additive modular linear algebra. The \(2n\) explicit generators \(1+\pi^j\), \(1\le j\le2n\), suffice at any precision. The first \(n\) can strip the initial unit digits. The logs of the other \(n\) form a \(\mathbb Z_2\)-basis of \(\pi^{n+1}R_2\), since their distinct leading valuations give a triangular basis modulo \(2\pi^{n+1}R_2\). Scale all logs as above and solve the modular linear system for exponents. The product of the corresponding powers gives a unit \(\tilde y\) with the required logarithm. If unit logs match modulo \(2^k\) with \(k\ge2\), their quotient is a root of unity times a unit in \(1+2^kR_2\), by the convergent exponential on that deep ideal and the torsion kernel of the logarithm. The roots of unity in this local field are exactly the powers of \(\zeta\).

No torsion branch is needed when the physical readout is rotation invariant. Compute the relative norm of \(\tilde y\) modulo \(2^k\). It is one of the four roots of unity in \(\mathbb Q_2(i)\) modulo this precision, and the norm of \(\zeta\) has order four. Remove any \(\zeta^a\) with the observed norm. The remaining ambiguity is a factor \(\zeta^{4j}\), which corresponds to replacing \(f\) by \(\zeta^j f\). The original native lattice, energy, and signed-orbit-invariant pair modules are all preserved.

One bit of loss is sharp for arbitrary local units, even modulo signed rotations and with all same-band ratios. Put \(g=\exp(2^{A-2}\zeta^{m/2})\) for \(A\ge4\). For every invariant character above, \(Q(-1)\) is divisible by four, so \(Q[g]\equiv1\bmod2^A\). Yet \(\sigma(g)/g=\exp(-2^{A-1}\zeta^{m/2})\) differs modulo \(2^A\) from every torsion root. A torsion root congruent to one modulo \(2^{A-1}\) would already be one. This is a local precision statement, with no restriction on the height of possible global lifts.

## Join the remaining ordinary coefficient directions

Suppose a coarse supplied window gives \(h=h_0(1+\delta)\) with \(\delta\in\pi^sR_2\), and the target uniformizer precision is \(K\le2s\). The ideal \(\pi^sR_2/\pi^KR_2\) is square-zero. For each separately priced observed ratio \(h_j=C_j[h]\), put \(h_{j0}=C_j[h_0]\). Exact binomial expansion in this ideal gives
\[
                  h_j=h_{j0}\bigl(1+C_j(\sigma)\delta\bigr)
                                                          \pmod{\pi^K}.
\]
This identity applies also to negative or 2-adic integral exponents using finite representatives. Pull every ordinary affine coefficient constraint on \(h_j\) back to a linear congruence on \(\delta\), then intersect all of them by HNF. Different windows may constrain disjoint directions, and their original lists need not be combined by a Cartesian product. The number of residual directions or bits is measured after the joint solve. When all observations are ideal cosets at precision at most the anchor precision, their maps are nonexpansive and they cannot constrain the higher digits.

There is an exact variant for observed **pair modules**, even with an unknown common numerator scale. Normalize the common numerator to a unit \(P=f^2/\pi^{2t}\), with \(t=v_\pi(f)\), and write \(w=P\delta\). The corresponding normalized denominator of ratio \(j\) is
\[
        B_j=h_{j0}^{-1}
                 \left(P-\sum_\ell (C_j)_\ell
                           \frac{P}{\sigma^\ell P}\,\sigma^\ell(w)\right)
                                                     \pmod{\pi^K}.
\]
Only \(P/\sigma^\ell P\bmod\pi^{K-s}\) is needed, because \(w\in\pi^sR_2\). Obtain those coefficients from the coarse quotient
\(\sigma(P)/P=y^2(\pi/\sigma\pi)^{2t}\). The preceding log inversion suffices whenever the anchor carries at least one more coefficient bit than the required quotient precision. Equivalently a safe condition is \(\lfloor s/n\rfloor\ge 1+\lceil(K-s)/n\rceil\), with the quotient precision at least two coefficient bits. If oriented modules break signed rotation, include the \(m\) torsion orientations. For modules closed under \(\zeta^2\), the one norm-normalized orientation suffices.

Thus all written affine pair modules pull back to one ordinary additive module on \((P,w)\), without guessing \(P\) or its high digit vector. Intersect them before any enlargement by the ring. If no unit first coordinate survives, that arm is empty. Otherwise one may pass the joined module to the exact ideal-coset projective test. On enlarging a homogeneous joined module to an \(R_2/\pi^K\)-module, normalize one unit-first-coordinate pair and subtract its multiples. The residual ratio becomes an ordinary ideal coset, whose width is computed. Such an enlargement is a preserving superset. Further information from the smaller ordinary module can also be retained.

If the measured ratio constraints are already ideal cosets modulo powers deeper than \(\pi^n\), there is a different joint solve requiring no coarse anchor. Each such constraint becomes a linear congruence on \(\log y\) after applying \(-S_{Q_j}(\sigma)\). Intersect these with the trace-zero condition and with the allowed unit-log lattice generated as above. Enumerate only if the residual log width is paid. For each candidate log, recover the norm-normalized unit and check the original ratio congruences to remove any log-torsion ambiguity. These operations leave the task of acquiring a useful collection of partial windows open.

## Exact controls

Run with Python 3, python-flint and SymPy.

~~~text
python3 experiments/dyadic_ratio_log_join.py
~~~

The supplied-ratio controls use original native words of energy \(6,7,4\) at \((n,p)=(8,337),(8,881),(32,5953)\). Their ramified valuations are \(1,0,2\). The log routine recovers the relative quotient with one coefficient bit of loss and only \(2n\) unit generators. Exact Gaussian-line pricing returns those energy values at full input precisions \(10,10,23\). The separate low-precision original congruence enumeration uses just four input coefficient bits on each fixture, verifying the exact small quotient kernels. None of these starts from an inferred ratio.

The optional partial-window control supplies a coarse anchor and two separate directional slices of ratios of the degree-32 fixture. Each split window leaves 192 residual bits. The square-zero joint system has a unique solution and the original-word readout returns energy four. This checks exactly how large complementing windows can be joined once supplied. It does not acquire the windows on general inputs.
