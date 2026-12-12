# Odd primes of residue degree at least one eighth cannot divide a near-first word

Let \(n\ge32\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(R=O_K\). Let \(L\) be any projective \(R\)-lattice of positive native rank with positive scalar-invariant metric \(q\) and squared minimum \(\mu\). For every prime \(P\) above an odd rational \(p\), let \(f=\operatorname{ord}_{2n}p\) be its residue degree. We prove
\[
      f\ge n/8,\quad 0\ne x\in PL
       \quad\Longrightarrow\quad q(x)\ \ge\ (17/16)^{1/4}\mu .
\]
In particular no word through the closed cap \(1.01\mu\) is in any such child. In unary rank, membership in \(PI\) is precisely divisibility of the integral cofactor \((x)I^{-1}\) by \(P\). If a canonical unitary \(I\) is nonprincipal, each nonzero cofactor has an odd factor, since the unique dyadic prime is principal. Every odd factor at the first grade therefore has at least sixteen Galois conjugate primes over its underlying rational prime. The assertion does not select any of them.

## Restriction to two fields of degree eight

In the abelian Galois group write \(H=\langle p\bmod 2n\rangle\). Its index \(g=n/f\) is a power of two at most eight. The degree-eight standard subfield is \(K_8=\mathbb Q(\zeta_{16})\). If \(g\le4\), the quotient by \(H\) has exponent dividing four, so \(5^4\in H\); this element generates the kernel of restriction to \(K_8\). If \(g=8\) and \(p\equiv1\bmod4\), \(H\) is the unique subgroup of order \(n/8\) of the cyclic group \(\langle5\rangle\), and it again contains \(5^4\). In these cases \(P\) extends one prime \(Q\) of \(K_8\): the decomposition group contains the relative Galois group, and \(p\) is unramified. The residue field at \(Q\) contains a primitive sixteenth root, so \(NQ\ge17\).

For \(0\ne x\in PL\), all \(a\in Q^{-1}\) give \(ax\in L\). On a subfield \(E\), the form \(q(ax)/q(x)\) is the normalized trace of \(\beta a\bar a\) for a totally positive relative weight \(\beta\) of normalized trace one, by tracing the Hermitian value of \(x\) down to \(E\). Its Gram determinant on \(O_E\) is that of the unweighted coefficient-trace form times \(N_{E/\mathbb Q}\beta\le1\). Passing to \(Q^{-1}\) divides the determinant by \((NQ)^2\). In \(K_8\) the unweighted power basis is orthonormal. The Hermite bound \(\gamma_8=2\) now gives \(\mu/q(x)\le 2/(NQ)^{1/4}\), proving the required inequality in the standard cases. This is the quantitative form of the [standard degree-eight cofactor exclusion](../../SMALL_FIELD_COFACTOR_CUTS.md#a-sharper-test-and-descent-from-a-current-word).

It remains to treat \(g=8\), \(p\equiv3\bmod4\). Because \(f=n/8\ge4\), the identity \(v_2(p^{2^j}-1)=v_2(p+1)+j\) for \(j\ge1\) gives \(v_2(p+1)=4\). Thus \(p\equiv15\bmod32\). Modulo \(32\), \(H\) has image \(\langle15\rangle\) of order two, and its kernel has order \(n/16\), the entire kernel of restriction to \(K_{16}=\mathbb Q(\xi)\), \(\xi=\zeta_{32}\). The decomposition field is the degree-eight fixed field \(E=K_{16}^{\xi\mapsto-\xi^{-1}}\). Here \(P=Q R\) for a degree-one \(Q\) in \(E\), with \(NQ=p\). In the integral basis \(1,\xi,\ldots,\xi^{15}\) the involution fixes 1, negates \(\xi^8\), and interchanges seven signed pairs. The invariant integral basis comprises 1 and one signed sum per pair. Its normalized unweighted Gram determinant is \(2^7\), since normalized trace is preserved under extension. The preceding Hermite argument gives
\[
                q(x)/\mu\ \ge\ \left(p/(16\sqrt{128})\right)^{1/4}.
\]
For \(p\ge207\) this is greater than \((17/16)^{1/4}\). The only primes \(p<207\) in the progression \(15\bmod32\) are \(47,79\).

## Expanding generators of the primes over 47 and 79

Put \(u=\xi-\xi^{-1}\in O_E\) and \(t=u^2+2=\xi^2+\xi^{-2}\). The four conjugates of \(t\) satisfy \(F(T)=T^4-4T^2+2=0\), by squaring \(t=\zeta_{16}+\zeta_{16}^{-1}\). They are real, lie strictly between \(-2\) and \(2\), and \(u\) is purely imaginary with \(u^2=t-2\). Consequently \(\mathbb Q(t)=E^+\) and \(E=\mathbb Q(t,u)\), by the respective degrees four and eight. The relative norms of \(u,1+u\) are \(2-t,3-t\), so their absolute norms are \(F(2)=2\) and \(F(3)=47\).

The relative norm of \(t+u\) is \(t^2-t+2\). Pair the real conjugates \(t,-t\) and write \(z=t^2\), so \(z^2=4z-2\). The paired factors multiply to \((z+2)^2-z=7z+2\). The two values of \(z\) sum to four and multiply to two, giving absolute norm \(158\) for \(t+u\). Since \(2/u\in O_E\) by \(N u=2\), the element
\[
                         1+t/u=1+u+2/u
\]
is integral of norm \(79\). Each of \(1+u,1+t/u\) generates a prime ideal of its indicated rational norm; Galois conjugation gives every prime over that rational prime in \(E\).

At every embedding both generators have real part one. The squared absolute values of their imaginary parts are respectively \(2-t\) and \(t^2/(2-t)\). Since \(t^2=2\pm\sqrt2\), one has \(1/2<t^2<7/2\) and \(0<2\pm t<4\). Both \(2-t=(4-t^2)/(2+t)\) and \(t^2/(2-t)\) are greater than \(1/8\). Dividing \(x\) by its corresponding conjugate generator produces a nonzero word of \(L\) and divides each archimedean energy by a factor greater than \(9/8\). This gives \(q(x)>(9/8)\mu\) at the two remaining primes and completes the proof. The broader [universal lower-field divisor test](UNIVERSAL_LOWER_COFACTOR_TEST.md) supplies a finite decision procedure for a given lower cofactor. Here the nonstandard degree-eight field and the two explicit generators exhaust this residue-degree range at every \(n\ge32\).
