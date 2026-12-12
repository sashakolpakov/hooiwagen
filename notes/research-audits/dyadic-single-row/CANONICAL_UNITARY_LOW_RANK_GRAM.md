# A rank-two change of the identity Gram for every canonical unitary ideal

Alexander Kolpakov

Let \(n\ge2\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), and \(R=\mathbb Z[\zeta_{2n}]\). Identify \(R\) with \(\mathbb Z^n\) in its power basis. The canonical squared norm \(q_0(x)=\operatorname{Tr}(x\bar x)/n\) is ordinary coefficient length, and the native mark \(J_0\) is the signed cyclic shift. A unitary fractional ideal satisfies \(I\bar I=R\).

**Theorem.** Given a basis of \(I\), deterministic classical polynomial bit time suffices to construct a rational isometry from \(I\) to a written lattice with integral unimodular Gram \(G\) and integral mark \(J\), in the original dimension, such that
\[
   \operatorname{rank}(G-I_n)\le2,\qquad
   \operatorname{rank}(J-J_0)\le2 .
\]
The algorithm supplies \(V\in{\rm GL}_n(\mathbb Q)\) with \(G=V^{\mathsf T}V\), \(J=V^{-1}J_0V\), and \(\operatorname{rank}(V-I_n)\le1\). One can take \(V\) either a transvection or an involution. In either case the Gram agrees with Euclidean length on an explicitly known primitive integer hyperplane. Whenever \(G\ne I_n\), its two exceptional eigenvalues are reciprocal, one on either side of one. Rank two is the least possible nonzero rank of \(G-I_n\) for such a positive determinant-one Gram.

The theorem also accepts an ordinary integral unimodular rank-one marked Gram. The deterministic ideal-factor algorithm first converts it to a canonical unitary ideal with an explicit isometry. An arbitrary positive nonunimodular unary metric has additional data. [Deterministic canonical-unitary conversion](DETERMINISTIC_HALF_FIELD_FACTORS.md)

## One ordinary cyclic quotient

Let \(J_+=I\cap R\). At each conjugate pair of prime ideals, \(J_+\) retains the positive valuation of \(I\), so \(I=J_+/\bar J_+\). Apply the additive-cyclic pencil to \(M=J_+^{-1}\). Its deterministic part gives \(b\in M\) with \(M/bR\) additively cyclic of odd order \(q\) and a known generator. In detail, for \(M=xR+yR\) with \(x/y\) primitive, the pencil removes all primes dividing an explicit exceptional integer \(C\) containing 2 by a single Chinese-remainder progression. At every other prime, reduction of \(x/y\) to a scalar makes the local quotient cyclic. Take the first representative of that progression. The optional subsequent roughness sieve and integer factoring are unnecessary here. [Pencil and deterministic exceptional-prime removal](ADDITIVELY_CYCLIC_ROUGH_PENCIL.md)

Put \(B=bJ_+\subset R\). It is the annihilator of \(M/bR\) since \(aM\subset bR\) if and only if \(a\in B\). The action map from \(R\) to the endomorphisms of this cyclic additive group is onto: the ordinary integers already act by every scalar modulo \(q\). Hence \(R/B\simeq\mathbb Z/q\) as rings. We know the action of any desired element of \(R\) by ordinary linear algebra. Multiplication by \(b/\bar b\) is a marked canonical isometry from \(I\) to
\[
       I'=B/\bar B .
\]

For each \(p^e\Vert q\), the cyclic local quotient has exactly one prime of \(B\) above \(p\), with residue degree one. Since \(p\) is odd and \(K/\mathbb Q\) is Galois, it splits completely and this prime has valuation \(e\) in \(B\). Its conjugate is different because \(\zeta_{2n}\) has exact order \(2n\) in the residue field. Thus the relative elementary exponents of \(I'\) versus \(R\) are \(-e,+e\) and zeros at each \(p\mid q\), and all zero elsewhere. Equivalently the ordinary Smith invariants of \(qI'\) are
\[
                       1,\underbrace{q,\ldots,q}_{n-2},q^2 .
\]
The case \(q=1\) gives \(I'=R\) directly. The argument uses local factorizations in its proof. The construction itself obtains the ideals and transformation matrices using integer normal forms.

## Two choices of a single rational move

First take \(S=I_n+e_1e_2^{\mathsf T}/q\). The active block of \(qS\) has determinant \(q^2\) and contains an entry one. Its Smith invariants therefore give the displayed list. Compute \(T\in{\rm GL}_n(\mathbb Z)\) with \(TS\mathbb Z^n=I'\) by applying Smith reduction with transformations to \(qS\) and a basis of \(qI'\). Set \(V=TST^{-1}\). Its columns are another basis of \(I'\), and more explicitly
\[
        V=I_n+uv^{\mathsf T}/q,\qquad u=Te_1,\quad v=T^{-\mathsf T}e_2,\quad u^{\mathsf T}v=0 .
\]
The two integer vectors are primitive. This construction needs no representation of \(q\) as a sum of two squares.

For an orthogonal move, use \(i=\zeta_{2n}^{n/2}\). Its known image \(s\) in \(R/B\) satisfies \(s^2=-1\bmod q\). The Gaussian ideal \((q,i-s)\) has norm \(q\), by evaluation. It is coprime to its conjugate since their sum contains \(q\) and \(2i\). A Gaussian Euclidean gcd gives its generator \(\alpha\), with \(|\alpha|^2=q\). Define \(O\) on any chosen two ordinary coordinate axes by \(z\mapsto(\alpha/\bar\alpha)\bar z\), and use the identity on all remaining axes. It fixes the line of \(\alpha\), negates the line of \(i\alpha\), and is a rational orthogonal reflection. The active block of \(qO\) represents \(\alpha^2\) times conjugation. Its entries are relatively prime because \((\alpha,\bar\alpha)=1\). Its absolute determinant is \(q^2\), so the same Smith argument gives \(TO\mathbb Z^n=I'\). Taking \(u_0=(-\operatorname{Im}\alpha,\operatorname{Re}\alpha)\) in the selected plane gives
\[
   V=TOT^{-1}
     = I_n-2 (Tu_0)(T^{-\mathsf T}u_0)^{\mathsf T}/q,\qquad V^2=I_n .
\]

In both constructions put \(G=V^{\mathsf T}V,\ J=V^{-1}J_0V\). These matrices are integral because \(I'\bar I'=R\) and \(J_0 I'=I'\). The Gram determinant is one. For \(A=V-I_n\) the two rank bounds follow from \(G-I_n=A^{\mathsf T}V+A\) and \(J-J_0=V^{-1}(J_0A-AJ_0)\). The metric is Euclidean on \(\ker A\), and a nontrivial positive determinant-one matrix has eigenvalues on both sides of one. A word \(z\) in the new basis transports to \((\bar b/b)Vz\) in the original ideal, so all grades and all ties are retained. The integer pencil, ideal arithmetic, Gaussian gcd and Smith transformation matrices have polynomial bit length and deterministic polynomial bit cost.

## An explicit chart with one distinguished coefficient

Suppose \(q>1\). Compute the image \(r\) of \(\zeta_{2n}\) in \(R/B=\mathbb Z/q\). Index coordinates from zero and choose
\[
      v_0=1,\quad v_j\equiv r^j\bmod q,\qquad s=\|v\|^2\equiv q\bmod q^2 .
\]
Indeed \(r^2-1\) is a unit modulo \(q\) and \(\sum_{j<n}r^{2j}=0\bmod q\). Starting with least residues, changing \(v_1\) by \(qk\) changes \(s/q\bmod q\) by \(2r k\), a unit multiple of \(k\). The entries can be bounded by \(2q^2\). Set
\[
      V=I_n+\frac2q(v-se_0)v^{\mathsf T}.
\]
It has determinant one because \(v^{\mathsf T}(v-se_0)=0\). Here \(B=\{x:v^{\mathsf T}x=0\bmod q\}\), and both \(V\) and \(V^{-1}\) preserve \(B\). It remains to place \(Ve_0\) in \(I'\), since \(e_0\) generates \(R/B\). Modulo each \(p^e\Vert q\), the numerator \(qVe_0\) reduces to twice \(\sum_{j<n}r^j X^j\). This geometric sum vanishes on all residue factors except \(X=r^{-1}\), the conjugate of the named place. At \(X=r\) the required divisibility is twice as deep. Lift \(r\) to a root \(\hat r\bmod q^2\) by the invertible derivative. From \(\sum\hat r^{2j}=0\bmod q^2\) and \(v_j\equiv\hat r^j\bmod q\) one gets \(2\sum v_j\hat r^j=s\bmod q^2\). Thus \((qVe_0)(\hat r)\equiv q-s\equiv0\bmod q^2\). This gives inclusion at every place. Both lattices have covolume one, so \(V\mathbb Z^n=I'\).

The remaining optimization has an exact scalar form. Put
\[
 A=4(q+s^2-s)/q^2,\quad b_0=2s/q,\quad d=1+A-2b_0,\quad
 G=I_n+A vv^{\mathsf T}-b_0(e_0v^{\mathsf T}+ve_0^{\mathsf T}).
\]
These parameters are integers and \(d=G_{00}>0\). Write \(v'\) for the last \(n-1\) coordinates of \(v\). For any nonzero \(z'\in\mathbb Z^{n-1}\), set \(k=v'^{\mathsf T}z'\). Minimizing over the first integer coordinate by rounding gives exactly
\[
   \|z'\|^2-\frac{b_0^2-A}{d} k^2+
          d\,\operatorname{dist}\!\left(\frac{(b_0-1)k}{d},\mathbb Z\right)^2 .
\]
This follows by completing the square and using \(A-b_0=d+b_0-1\). The separate case \(z'=0\) contributes minimum \(d\) through \(\pm e_0\). The first two terms form a positive definite diagonal-minus-rank-one Gram because \(b_0^2-A=4(s-q)/q^2\ge0\) and it is the Schur complement of \(d\). All ties lift by taking every nearest integer. The scalar \(k\) ranges over the projections of integral \(z'\). A cost estimate for processing these values jointly remains necessary.

The Schur bound alone can leave exponentially many distinct scalar residues at the actual minimum \(\mu\). Fix \(1\le t\le n-1\) with \(2t<\mu\). Every weight-\(t\) binary word passes the Schur bound at cost at most \(t\). For a support \(S\), put \(\theta_S=(b_0-1)v'^{\mathsf T}\mathbf1_S/d\bmod1\). The nonzero difference of two distinct such words has coefficient cost at most \(2t\). It has physical cost at least \(\mu\) after optimal first-coordinate rounding. The exact displayed formula therefore gives
\[
     \operatorname{dist}(\theta_S-\theta_T,\mathbb Z)
                         \ge\sqrt{(\mu-2t)/d}.
\]
All \(\binom{n-1}{t}\) residues are distinct, and summing their successive circular gaps yields \(d\ge(\mu-2t)\binom{n-1}{t}^2\). Taking \(t\) proportional to \(n\) on the high-minimum inputs below shows the cost of enumerating every residue admitted by the real bound, even with exact deduplication. The inequality leaves room for a joint test that uses the periodic term during search.

## What closed traces and anchored moments determine

The reflection gives two further presentations. Use the ordinary basis \(T\) for the cube and \(TO\) for \(I'\). Their full written pairs satisfy
\[
 G_1=O^{\mathsf T}G_0O,\qquad J_1=O^{\mathsf T}J_{\rm cube}O .
\]
Thus traces and characteristic polynomials agree for every word in the full Gram, mark, their transposes and their inverses. The reflection can act on the complement of any prescribed \(n-2\) ordinary axes. For all those axes and all words \(W\), every polarized moment \(e_i^{\mathsf T}W e_j\) then agrees as well. The cube has squared minimum one, while some polynomial-bit unitary ideal inputs have squared minimum at least \(cn\). The separation is linear even when one grants exact moments of arbitrary order. Directed arithmetic on the integral module still distinguishes the inputs. [High-minimum canonical classes](../../IDEAL_CLASS_MINIMUM.md)

With \(n-1\) named axes, only \(O(n^2)\) such moments suffice to reconstruct the marked Gram up to an integral sign change. Put \(C=[e_1,Je_1,\ldots,J^{n-1}e_1]\), which is nonsingular by irreducibility. The moments supply its first \(n-1\) rows, \(C^{\mathsf T}C\) and \(C^{\mathsf T}GC\). Subtracting the known row outer products from \(C^{\mathsf T}C\) leaves the last row outer product. Recover its row up to sign and reconstruct \(J=CJ_0C^{-1}\) and \(G\) by congruence. This restores the written input data in polynomial bit time.

The low-rank chart preserves the entire original minimum, even on the high-minimum classes. Search bounds that charge the numerical condition or the period of a projected lattice require a further estimate. The canonical reduction here preserves dimension, integrality, determinant, and its dyadic mark. Earlier rank-one reductions for unrestricted ordinary lattices use other hypotheses. [Periodic spectral rounding](PERIODIC_SPECTRAL_ROUNDING.md) · [Ordinary diagonal-minus-rank-one reduction](DIAGONAL_LOW_RANK_MINIMIZATION.md)
