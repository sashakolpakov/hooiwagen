# The joint module and local digits of two Fermat defects

Let \(R=\mathbb Z[\zeta]\), \(\zeta=\zeta_{2n}\), with dyadic \(n\ge4\), and \(\pi=1-\zeta\). For \(p=3,5\), let \(\sigma_p(\zeta)=\zeta^p\) and \(\delta_p(x)=(x^p-\sigma_p x)/p\). These are integral on \(R\) by Frobenius modulo \(p\). For an integral ideal \(J\ne0\) consider the actual additive span
\[
 \Gamma(J)=\operatorname{span}_{\mathbb Z}
    \{(a(x),b(x)):x\in J\},\qquad
   a(x)=\sigma_3^{-1}\delta_3(x),\quad b(x)=\sigma_5^{-1}\delta_5(x).
\]
Normalization matters: rotation of \(x\) by \(\zeta\) rotates both coordinates by precisely \(\zeta\), making this additive span an \(R\)-module. Its HNF is acquired in polynomial bit time, without ideal factoring. In an ordinary basis of \(J\), evaluate the pair on every nonnegative multi-index of weight at most five, including zero. The multivariate Newton expansion has total degree at most five, all its difference coefficients are integer combinations of those joint values, and integer binomials are integral on negative arguments too. Thus the \(\binom{n+5}{5}\) physical nodes generate exactly \(\Gamma(J)\). Joint-value interpolation and earlier odd-prime Frobenius divisions give relevant precedents. [Joint polynomial value modules](../global-unconditional-audit-2026-12-06/Q_ORDERING_JOINT_E_VALUE_MODULES.md) · [Shared odd-Witt interpolation](../global-unconditional-audit-2026-12-06/SHARED_ODD_WITT_INTERPOLATION.md) · [Two-place Teichmüller readings](MIXED_TEICHMULLER_READINGS_FROM_TWO_FROBENIUS_PLACES.md)

## The integral source

On \(J=R\) the answer is
\[
 \Gamma(R)=\{(a,b)\in R^2:\ a\in\pi R,\quad 5b-3a-\pi^2a\in\pi^4R\},
 \qquad [R^2:\Gamma(R)]=32 .
\]
At primes away from 2 and 3 the two inputs 2 and 3 give the determinant \(2\cdot48-6\cdot8=48\), a unit. At any prime over 3, replacing \(x\) by \(x+3z\) gives the pair difference \((-z,0)\bmod3R\). The second coordinate at \(x=1+\zeta\) is \(t(1+t)(1+t+t^2)\), with \(t=\sigma_5^{-1}\zeta\). Its residue is a unit at every such prime because \(t\) still has order \(2n\). Thus the full residue plane is spanned there, which suffices by local generation.

At the unique dyadic prime use \(c=5b-3a=(\sigma_5^{-1}x)^5-(\sigma_3^{-1}x)^3\). The transformation from \((a,b)\) to \((a,c)\) is locally invertible. For a nonzero nonunit of valuation \(v\ge1\), the valuations of \(a,c\) are exactly \(v,3v\). If \(v=1\), the leading residues of \(c\) and \(\pi^2a\) agree in the binary residue field. At \(v\ge2\) both vanish modulo \(\pi^4\). For units, the four unit classes modulo \(\pi^3\) are represented by \(\zeta^j\): the fourth power of \(\zeta\) is one modulo \(\pi^3\), whereas its square is not. Write \(x=\zeta^j(1+y)\) locally with \(y\in\pi^3R_\pi\). Each \(\sigma_p\) is trivial on the successive binary quotients of the dyadic filtration, so \(p\sigma_p^{-1}y-y\in\pi^4R_\pi\), and all terms quadratic in \(y\) also vanish there. Both normalized defects therefore vanish modulo \(\pi^4\). This proves containment for all inputs. To compute the index, the two columns for \(x=\pi,\pi^2\) in \((a,c)\) coordinates give determinant of valuation five: the two summands have valuations seven and five. The displayed congruence submodule itself has local index \(2^5\), proving equality.

## The extra congruence for an ideal source

Scale the two coordinates to \(U=3a,V=5b\). At every \(P\nmid30\), put \(A=(\sigma_3^{-1}J)^3\), \(B=(\sigma_5^{-1}J)^5\). Then the localization of the actual scaled module is
\[
 J_P(1,1)+(A_P\oplus B_P).
\]
Indeed the three pairs for \(tx\), \(t=1,2,3\), are sums of the respective vectors \((-x,-x),((\sigma_3^{-1}x)^3,0),(0,(\sigma_5^{-1}x)^5)\) multiplied by \(t,t^3,t^5\). The integer interpolation determinant is 720. Its inversion is permitted at the indicated primes, and each pure-power family generates the indicated ideal locally by minimal valuation. The original inclusion in the sum follows directly from the value formulas.

Equivalently, the attainable module there is described by \(U\in J_P+A_P,\ V\in J_P+B_P,\ U-V\in A_P+B_P\), by the one-dimensional local ideal ordering. Write \(d,e,f\) for the respective valuations of \(J,A,B\) at \(P\). Over any attained first coordinate the ideal of second-coordinate differences has valuation \(\min(f,\max(d,e))\), compared with \(\min(d,f)\) for the unrestricted second projection. Thus the additional index over separate projections has local exponent \(\max(0,\min(e,f)-d)\). For \(J=\ell R\) with a rational prime \(\ell\ge7\), this contributes \(\ell^{2n}\) across the sites at \(\ell\). This computes an actual module index; the archimedean sizes of the two defects on a proposed first still require a separate bound.

The calculation has an algorithmic use for arbitrary integral \(J\), including at the three small primes. Compute the first projected ideal of the exact HNF and the second projected ideal of its kernel under that projection. For any attained \(a\), an HNF lift gives the full affine second-coordinate coset. One may list the complete first projection in a supplied rational invariant metric around a specified center through twice its squared determinant scale, then the second projected coset around a center computed for each attained \(a\), again through twice its own scale. This is a bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) procedure for data and per-center computations of polynomial root bit length and cost; amplify over the bounded list and retain every hit. Unequal metrics in the two steps are permitted. Rank is two over \(K\) by the good-prime formula. On a covered pair undo the two Frobenius normalizations and write \(A_0=\delta_3(x),B_0=\delta_5(x)\). Commutation of the two field automorphisms gives
\[
 (X^5-5B_0)^3-3\sigma_5 A_0-(X^3-3A_0)^5+5\sigma_3 B_0=0
 \quad\text{at }X=x .
\]
This has degree twelve with leading coefficient \(15A_0\) when \(A_0\ne0\). Factor over \(K\) and test every root in the actual source and both defect equations. If \(A_0=0\), iterating \(\sigma_3 x=x^3\) shows that \(x\) is zero or a root of unity, yielding at most \(2n+1\) tests. This returns every original reading whose two defects meet the sequential caps. An injective physical reading must be inverted and checked in its original metric, while a many-to-one reading requires a separately priced physical fiber. The finite pair equation and the general affine ideal-ball decoder are prior ingredients; the extra cutoff here uses the conditional value ideal. [Arbitrary-center affine ideal balls](AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md)

## Independent digits at their defining primes

For any \(j\ge1\),
\[
  \delta_p(x+p^j z)-\delta_p(x)
     \equiv -p^{j-1}\sigma_p z\pmod {p^jR}.
\]
The binomial expansion proves the identity on all of \(R\). Since \(\sigma_p\) is invertible, for any prescribed \(x\bmod p\), independent of the choice of \(\delta_p(x)\bmod p^e\), there is exactly one \(x\bmod p^{e+1}\) satisfying both. Start at the given first digit and solve the displayed linear formula successively. Therefore for arbitrary finite \(e,f\), the residues \(\delta_3(x)\bmod3^e\) and \(\delta_5(x)\bmod5^f\) range over their entire product, even after independently fixing \(x\bmod3\) and \(x\bmod5\). Chinese remaindering constructs a realizing word. The statement also applies to an integral ideal source \(J\) coprime to 15, since it surjects onto every one of these finite quotients. It concerns the specific two output channels without an archimedean cap. At one prime, a known defect and a paid seed \(x\bmod p\) also give a polynomial-bit inverse on coefficient-height-bounded readings: lift until the rational modulus exceeds twice the coefficient bound, take centered coefficients, and verify exactly.

## A real-source comparison

For \(F=K^+\) of degree \(m=n/2\ge4\), let \(\Lambda_F\) be the **\(O_F\)-span** of the normalized pairs on \(O_F\). Unlike rotation on \(R\), the argument here does not identify the ordinary additive span with this ideal module. Write \(\lambda=2-\zeta-\zeta^{-1}\), a uniformizer of \(F\) above two. Then
\[
       \Lambda_F=\{(a,b)\in O_F^2:a\in\lambda O_F,\quad
                              5b-3a\in\lambda^2O_F\},
       \qquad [O_F^2:\Lambda_F]=8 .
\]
Away from 2 and 3 use the same two rational inputs. At 3 the real residue field is \(\mathbb F_{3^m}\), since 3 has order \(m\) modulo sign at conductor \(2n\), by the two-adic valuation of \(3^{2^j}-1\). The horizontal differences still span there. The second coordinate does not vanish on the whole field: otherwise the fifth-power map there would be a power of Frobenius. For \(0\le i<m\), the integer 5 does not equal \(3^i\) modulo \(3^m-1\). A nonzero second residue suffices for the \(O_F\)-span.

At two every \(\sigma_p\) acts identically modulo \(\lambda^2\). In \(O_F/(\lambda^2)\cong\mathbb F_2[T]/(T^2)\), all elements have equal third and fifth powers. This proves the two displayed divisibilities. At \(x=\lambda\), \(a,c=5b-3a\) have valuations 1 and 3. For \(x=1+\lambda\), work modulo \(\lambda^3\) in characteristic two. Both automorphisms and their inverses fix \(\lambda\) there. Indeed the expressions for \(\sigma_3\lambda,\sigma_5\lambda\) start respectively with \(9\lambda-6\lambda^2\) and \(25\lambda-50\lambda^2\), from the real cyclotomic power recurrences. Consequently \(a\) is divisible by \(\lambda^2\) and \(c\equiv\lambda^2\bmod\lambda^3\). The two input columns therefore have determinant of valuation three. This proves equality and distinguishes this ideal-module calculation from the [real inverse using only one defect](A_SINGLE_REAL_FERMAT_DEFECT_RECOVERS_AN_INTEGRAL_WORD.md). Multiprime arithmetic differential operators and their commutation relations predate these module and inverse calculations. [Buium and Simanca, *Arithmetic Laplacians*](https://arxiv.org/abs/0805.0256)
