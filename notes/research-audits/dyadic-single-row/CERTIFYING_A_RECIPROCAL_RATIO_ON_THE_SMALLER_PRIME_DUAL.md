# Certifying a reciprocal ratio on the smaller prime dual

For each fixed \(r\ge2\) there are rank-\(r\) split prime checks with distinct signed lane residues whose unweighted dual has normalized squared minimum \(n^{1-o(1)}\). From the row alone, a deterministic polynomial-bit algorithm certifies the exact minimum, every first word and its nonzero residue modulo the coefficient cube on this family. An arbitrary row can fail the certificate. Dialogue round 308 supplied the reciprocal-ratio construction and the quartic example. The two-site determinant test supplies the candidate field lines. A comparison of unary minima proves that they contain every winner. [Modular grade-ratio test](RECOVERING_THE_SMALLER_PRIME_CHECK_AND_ITS_METRIC.md) · [Two discriminant coordinates](TWO_DISCRIMINANT_COORDINATES_ON_THE_SMALLER_PRIME_DUAL.md)

## Reading and certifying the lines

Let \(R=\mathbb Z[\zeta_{2n}]\) have dyadic degree \(n\), \(Q=(q,\zeta-a)\) an odd split prime of norm \(q\), and \(D=\bar Q\). Write \(q_0\) for squared coefficient norm and \(\mu\) for its nonzero minimum. Normalize the primal row to \((c_1,\ldots,c_{r-1},1)\) with every entry nonzero. The physical dual consists of \((x_1,\ldots,x_{r-1},t)\) with \(t\in D^{-1}\) and \(x_i-c_it\in R\). Try a single grade ratio, one, in each of the \(r-1\) pairs with the last lane. The pair lattice is
\[
 \Lambda_i=\{(u,v)\in(D^{-1})^2:
      u-c_i v\in R,\quad u-c_i^{-1}v\in QD^{-1}\}.
\]
In these ideal conditions use integer lifts of the two residues. Compute a basis by HNF and take its first ordinary \(3/4\)-LLL vector. For a claimed slope \(f_i=u/v\) require \(v\ne0,\ f_i\bar f_i=1\), and \(f_i(D)=c_i\), including that \(f_i\) is a unit at \(D\).

Two vectors in \(\Lambda_i\) have field determinant in \(QD^{-1}\). At \(D\) the first congruence improves the possible double pole to a simple one. At \(Q\) the second gives a zero. The ideal has norm one. Archimedean Hadamard and AM–GM bound the \(n\)-th root of the determinant's absolute norm by the product of the two ordinary vector lengths. If a nonzero pair of squared length at most \(B\) lies in the lattice, the first LLL vector has length at most \(2^{(2n-1)/2}\sqrt B\). Thus for \(2^nB<1\) both lie on the same field line. This uses only the first LLL vector in ordinary rank \(2n\). For a norm-one slope \(f_i\) with \(f_i(D)=c_i\), conjugation gives \(f_i(Q)=c_i^{-1}\). Every feasible pair on that line satisfies both congruences.

Write \(J_i=\{z\in R:f_i z\in R\}\) and \(A=D^{-1}(\bigcap_i J_i)\), an ideal product. The simultaneous line tuples are exactly \((f_1t,\ldots,f_{r-1}t,t)\) for \(t\in A\). Indeed this is the intersection of the fractional integrality conditions \(t,f_it\in D^{-1}\), and the native congruences follow at \(D\). For every dual word one has \(x_i-f_i t\in J_i^{-1}\). The native congruence and \(f_i(D)=c_i\) cancel its possible pole at \(D\), and the denominator of \(f_i\) bounds its other poles. Test the strict inequality
\[
                          2r\,\mu(A)<\min_i\mu(J_i^{-1}).                  \tag{1}
\]
A shortest \(t\in A\) supplies the grade \(r\mu(A)\). A competitor through that grade has \(q_0(x_i-f_it)\le2(q_0(x_i)+q_0(t))\le2r\mu(A)\), because multiplication by \(f_i\) is an isometry. Hence every difference vanishes. The entire first shell is the displayed graph over \(\operatorname{Min}(A)\). If \(r\mu(A)<1/4\), each word has its own nonzero cube residue, obtained as \(q\) times the constant coefficient of \(t\) modulo \(q\). Reprice this finite shell in the exact physical objective when the recovered smaller chart is used in the two-stage compiler. [Physical reconstruction and grade gap](RECOVERING_THE_SMALLER_PRIME_CHECK_AND_ITS_METRIC.md#recovering-the-smaller-unweighted-form)

## A public model for the unary tests

Use a fixed, reproducible positive rational field weight \(\alpha\) on \(R\). Write \(\mu_\alpha\) for its squared minimum and \(H=\mu_\alpha/\operatorname{GM}(\alpha)\). Choose the following model with full first shell consisting of the \(2n\) signed roots and \(H=n^{1-o(1)}\). For large \(n\), let \(s\) be dyadic of order \(\log n\). Write \(n=d_0s^h\) with \(2\le d_0<2s\), starting at the coefficient cube of degree \(d_0\). At each extension use the verified single Fourier mask in the cited amplification, choosing the first passing mask in the fixed enumeration. Relative traces preserve the pure-block grade and every mixed block costs strictly more. The rational multiplier has gain \(\Omega(s/\log^4 s)\) per step. Thus \(H\ge(c s/\log^4 s)^h=n^{1-o(1)}\), with the ordinary Hermite bound \(H\le n\). Mask selection costs \(\exp(O(s))\operatorname{poly}(n)\). The per-level multipliers combine with polynomial coefficient heights. Finitely many small degrees can use \(\alpha=1\). [Fourier model, exact multipliers and deterministic masks](FOURIER_AMPLIFICATION.md)

For each of the \(r\) ideals \(U=A,J_1^{-1},\ldots,J_{r-1}^{-1}\), run deterministic unit-index prescribed-shape recovery, using target \(\alpha\). Verify \(U=gR\). With \(d_\alpha\) a common denominator for the rational coefficient Gram of the model, require
\[
  \frac{\max_\sigma |\sigma g|^2/\sigma\alpha}
       {\min_\sigma |\sigma g|^2/\sigma\alpha}
       <1+\frac{1}{d_\alpha\mu_\alpha}.
\]
All model grades above the first increase by at least \(1/d_\alpha\), and all root multiples of \(g\) have exactly the same ordinary grade. This proves \(\mu(U)=q_0(g)\) and lists all its ties. Failed generation, shape and inequality tests can all be rejected at polynomial bit cost, including when the input ideals are fractional. The costs are \(r-1\) pair reductions, \(r\) unary acquisitions, model generation and polynomially many field operations. An unresolved unary minimum is never used in a passing test. [Unit-index recovery on arbitrary fractional ideals](RECOVERING_A_PRIME_COFACTOR_WITHOUT_ITS_SCALE.md#a-polynomial-bit-search-on-the-real-line)

## Realizing distinct lanes at large minimum

Independently sample principal degree-one split primes \(J_i=(b_i)\) at disjoint fixed-rank windows of prime norms \(s_i\asymp_r S\), and \(D=(d)\) of norm \(q\asymp_r C_r^n S^r\). For example, use windows \([4^iS,2\cdot4^iS]\) and \([C_r^nS^r,2C_r^nS^r]\). Request squared absolute values of \(b_i,d\), up to positive scalars, of shapes \(\alpha^{-1},\alpha^{-r}\), respectively. Before setting \(S\), take the log-shape tolerance as the minimum of the unit-index recovery tolerance, the model grade-gap tolerance and a fixed small constant, divided by \(10r\). Both \(1/b_i\) and \((\prod_i b_i)/d\) then have the required squared shape \(\alpha\). The narrow sampler uses expected classical polynomial bit time at every sufficiently large requested dyadic-scale window. Its height threshold is polynomial in the written shape and log precision. Choose \(\log S\) polynomially large enough also for \(2^n rn q^{-2/(rn)}<1\). [Specified norm window and narrow archimedean shape](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

Use \(Q=\bar D\) as public prime and \(c_i=(\bar b_i/b_i)(D)\). The denominator of \(f_i=\bar b_i/b_i\) is exactly \(J_i\), since all sampled primes are split and distinct from their conjugates. The denominator intersection is their product. Include \(b_r=1,s_r=1\) in the following distinctness check. If \(c_i=\eta(D)c_j\) for a signed root \(\eta\) and \(i\ne j\), the algebraic integer \(\bar b_i b_j-\eta b_i\bar b_j\) lies in \(D\). It is nonzero by its ideal valuations and has absolute norm at most \(2^n s_i s_j<q\) for the chosen windows and sufficiently large \(S\). Thus all signed lane cosets are distinct, also with evaluation at the conjugate root since both sites induce the same subgroup of order \(2n\).

The verified shapes give
\[
   \mu(J_i^{-1})\asymp Hs_i^{-2/n},\qquad
   \mu(A)\asymp H\left(\frac{\prod_i s_i}{q}\right)^{2/n}.
\]
A sufficiently large fixed \(C_r\) forces (1). Before reconstructing the lines, these planted identities prove that the original dual minimum is \(r\mu(A)\), which Minkowski bounds by \(B=rnq^{-2/(rn)}\). Every winning pair therefore lies on the line returned by its public LLL call. The dual determinant scale is \(q^{-2/(rn)}\), giving the certified normalized minimum \(r\mu(A)q^{2/(rn)}=\Theta_r(H)\). The sampler constructs this family, while the solver verifies its result using only the written row. This establishes a family of smaller checks and their subsequent physical compilations. It does not establish coverage for an arbitrary first-stage output.

## A quartic replay

In degree four put \(b=B+\zeta\), \(d=E+\zeta\), \(B=2^{24}+2\), \(E=8B^2+84\). The two rational norms \(B^4+1\) and \(q=E^4+1\) are prime. The program passes only \(q,a=(-E)^{-1}\bmod q,c=(\bar b/b)(D)\) to the reconstruction. It tests the reciprocal slope by an eight-dimensional LLL reduction, recovers its denominator ideal, and certifies the two unary minima with the model \(\alpha=1\). For this fixed field PARI principal generation and balancing by \(1+\sqrt2\) replace the general prescribed-shape algorithm. Exact ideal equality and embedding spread are checked. The measured ratio \(\mu(J_1^{-1})/\mu(A)\) exceeds \(64\). An independent eight-dimensional rational enumeration of the public dual confirms all eight first words, one with cube address \(BE^3+1\bmod q\). Doubling \(c\) in the same fixture makes every optimum have lane-grade ratio four. The ratio-one trial misses them all. [Executable exact replay](../../../code/research-audits/dyadic-single-row/check_reciprocal_ratio_certificate.py)
