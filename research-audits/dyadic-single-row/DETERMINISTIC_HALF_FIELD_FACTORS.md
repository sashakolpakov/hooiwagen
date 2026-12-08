# Computing the half-degree ideal factors in deterministic polynomial time

The half-field product reduction expresses exact SVP on a marked dyadic module of fixed ring rank \(r\) as at most \(4^r/2\) homogeneous searches. Its original preprocessing computes ideal-class orders and a principal generator quantumly. The same reduction can be prepared in deterministic classical polynomial bit time, including for nonprincipal modules and arbitrary positive invariant metrics. The searches retain the original integer dimension. [Half-field product reduction](../../HALF_FIELD_PRODUCT_ORDER.md)

Write \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(j\) for conjugation, \(\sigma(\zeta)=-\zeta\), and \(\rho=j\sigma\), with dyadic \(n\ge8\). Write \(M=K^j\), \(F=K^\sigma\), \(E=K^\rho\) and \(\pi=1-\zeta\). Call \(V\) unitary if \(V\bar V\) is the unit ideal. For every written fractional ideal \(I\) the algorithm constructs fractional ideals in the three half-degree fields and \(v\in K^\times\) with
\[
                I=v(B_F R)(B_E R)(B_M R),\qquad
                 B_F\bar B_F=O_F,\quad B_E\bar B_E=O_E.               \tag{1}
\]
All outputs have polynomial bit length. The scalar \(v\) transports the given Gram matrix.

## An explicit exponent

The image of \(1-j\) on the class group of \(K\) has odd order \(h^-=h(K)/h(M)\). This follows from oddness of the dyadic class numbers and the norm-extension identity. For \(q=2n\), \(d=n/2\), let \(a_i\) be the least positive residue of \(5^i\bmod q\) and \(g(Y)=\sum_{0\le i<d}(q-2a_i)Y^i\). The relative class number formula gives
\[
              h^-=\frac{q\,|\operatorname{Res}(Y^d-1,g)|}{(2q)^d},
              \qquad e=(h^-+1)/2 .
\]
The resultant has polynomial degree and bit length, so \(e\) is available in binary at deterministic polynomial cost. [Relative class number calculation](../../IDEAL_CLASS_MINIMUM.md#relative-class-number-to-exponential-precision) · [Class group fixed by conjugation](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

For any unitary \(V\) in \(K,F\) or \(E\), put \(D=V\cap O\). Taking positive parts of valuations shows that \(D/\bar D=V\). Compute \(D'\) in the class of \(D^e\) by binary powering with ideal reduction after each multiplication. To reduce \(J\), choose a nonzero LLL vector \(a\in J^{-1}\) in the trace metric and take \(aJ\). This integral ideal has norm at most \(2^{O(n^2)}\) times the covolume of the field integer ring in the normalized trace metric, by the LLL covolume bound and AM–GM. Its HNF has polynomial bit length. Put \(\mathcal P_e(V)=D'/\overline{D'}\). This is a written unitary ideal in class \([V]^e\). The computation needs only the reduced representatives.

## Recovering the actual transport

Every principal unitary ideal \(W\) of \(K\) has a norm-one generator. Write \(W=D/\bar D\) as above. Principality makes \([D]\) fixed by \(j\). Since this fixed class extends from \(M\), write \(D=(z)D_0R\) for an ideal of \(M\). Thus \(W=(z/\bar z)\). Apply the deterministic prescribed-generator algorithm directly to \(W\) and requested absolute square 1. This avoids computing \(z\) or \(D_0\). [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

Take \(V=I/\bar I\), \(C=\mathcal P_e(V)\) and \(J=I/C\). The ideal \(J/\bar J=V/C^2\) is unitary and principal because \(2e-1=h^-\) annihilates \([V]\). Obtain its norm-one generator \(\nu\). If \(\nu\ne-1\) take \(t=1+\nu\), otherwise take \(t=i\). In either case \(t/\bar t=\nu\). Now \(J/t\) is a conjugation-invariant fractional ideal. At split primes its exponents agree, at inert primes the exponent can be arbitrary, and only the prime over two ramifies. For the unique \(b\in\{0,1\}\) making the dyadic exponent of \(J/(t\pi^b)\) even, this ideal equals \(B_M R\), where \(B_M=(J/(t\pi^b))\cap M\). Try both choices and test equality by HNF. Negative valuations cause no change to this test.

For \(C\), compute the norm ideals \(C_F,C_E\) by contracting \(C\,\sigma C\) and \(C\,\rho C\) to the respective fields. Their extensions multiply to \(C^2\) because \(C\bar C=R\). Set \(B_F=\mathcal P_e(C_F)\) and \(B_E=\mathcal P_e(C_E)\). The unitary ideal \(C/((B_F R)(B_E R))\) is principal because \([C]^{1-2e}=1\). Compute its norm-one generator \(u\) in \(K\). Equation (1) follows with \(v=t\pi^b u\).

For a unimodular unary input \((I,\alpha)\), the same construction also produces the two-factor canonical presentation. Since \(\alpha I\bar I=R\), one has \([\bar I]=[I]^{-1}\) and \([C]=[I]\). A generator \(a\) of \(I/C\) satisfies that \(\alpha a\bar a\) is a totally positive real unit. Such units are squares in the real dyadic field. Prescribed-generator recovery in \(K\) therefore gives an \(s\) for \(I/C\) with \(s\bar s=1/\alpha\). The canonical unitary ideal \(C\) is isometric to the input. Apply the two CM factors and generator \(u\) above, with transport \(su\). [Dyadic real unit signatures](https://msp.org/pjm/2019/298-2/pjm-v298-n2-p03-p.pdf)

All ideal operations take place in written integral bases. The two norm-one generator computations in (1) have polynomial-size inputs. Their output denominators are bounded by those of their ideals, and every conjugate has modulus one. Computing \(1+\nu\) is exact field arithmetic. Its inversion, when required, has polynomial bit size by the determinant formula. Norm relations over biquadratic extensions and principal ideal reductions to real suborders have earlier algorithms. The construction above applies their arithmetic here to all three ideal factors and the scalar transport. [Biasse, Fieker, Hofmann and Page, *Norm relations and computational problems in number fields*](https://doi.org/10.1112/jlms.12563) · [Kirchner, *Algorithms on Ideal over Complex Multiplication Order*](https://arxiv.org/abs/1602.09037)

## Remaining optimization

Use \(P=B_FB_EB_M\), the additive span of products in \(K\). Its saturation \(RP=I/v\) has index two over \(P\). The four sublattices \(P,\zeta P,\pi P,\zeta\pi P\) cover \(RP\). At fixed rank use the original projective sections to split the input into ideal coordinates. Apply (1) to each coordinate, pull back the entire Gram including the cross terms, and take the four choices independently. Simultaneous rotation identifies pairs of the \(4^r\) searches. A minimizer from the cheapest search transports to an original shortest vector. The separation and transport have deterministic polynomial bit cost throughout.

Even for the canonical unimodular unary case, most classes require a tensor of rank two over the common real subfield to attain the minimum. The construction above supplies the two ideals before that optimization. It gives no bound on the number of mixed tensors to price. [Product order, covering proof and integral matrix objective](../../HALF_FIELD_PRODUCT_ORDER.md#an-integral-two-by-two-matrix-problem)

For a canonical unary input of squared minimum \(T\ge cn\), the first matrix search has exponentially many primitive determinant ideals satisfying its real and finite-place constraints at the single grade \(T-1\). Each even admits one common Hermitian value at all places. Explicitly listing the surviving determinants exceeds quasipolynomial cost. The bound leaves open a computation that treats them jointly and uses the global ideal class. [Exact-grade obstruction for mixed matrices](FULL_RANK_DETERMINANTS_AT_LAST_EMPTY_GRADE.md)

In the degree-32 arithmetic replay, three ideals and two admissible choices of phase for each give six branches. Each reconstructed the original fractional ideal exactly and gave additive index two. The nonstandard CM half-field has class number 17, so powering there exercises a nontrivial class. The replay uses PARI's principal-generator routine for this finite check. It does not benchmark the prescribed-generator algorithm or solve SVP. [Exact program, outputs and scope](../../experiments/half_field_factor_separation.md)
