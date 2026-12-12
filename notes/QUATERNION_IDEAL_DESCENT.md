# The canonical minimum as a quaternion norm problem

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge8\) a power of two, \(\eta=\zeta_{2n}^2\), \(F=\mathbb Q(\eta)\), \(H=F^+\), and \(d=[H:\mathbb Q]=n/4\). Write \(O=O_H\), \(s=\eta+\eta^{-1}\), \(\tau=2-s\), \(\mathfrak p=\tau O\), and \(\mathrm{av}=\operatorname{Tr}_{H/\mathbb Q}/d\). The field \(E=\mathbb Q(\zeta_{2n}-\zeta_{2n}^{-1})\) is the complementary CM half-field. Use \(j\) for complex conjugation and \(\sigma\) for the involution over \(F\).

**Theorem.** Every integral unimodular dyadic lattice of ring rank one is explicitly isometric to an index-four sublattice \(\Lambda\) of a locally principal quaternion ideal \(\mathcal L\), with squared length \(\mathrm{av}\operatorname{nrd}(x)\). The algebra over \(H\) is definite at every real place and split at every finite prime. Its maximal orders on the left and right of \(\mathcal L\) contain the two input CM orders, respectively. The single lattice \(\Lambda\) describes the entire original search.

For a specified one-sided subideal and a positive generator of its norm ideal, **three** integral norm-one searches recover every element of that norm in quantum \(n^{O(\log n)}\operatorname{poly}(\beta)\) time. One can also recover the directions of generators up to an unknown central ideal by the projective version of the test. The obstruction to enumerating all candidate subideals is quantitative. On all but an \(e^{-\Omega(n)}\) fraction of canonical classes, every word forces at least \(n^{n/8}e^{-O(n)}\) local projective choices in an exhaustive search, even after removing the full central content.

## An explicit maximal order

Let \(B=F+FJ\) with \(J^2=-1,\ Jf=\bar fJ\). Then \(\operatorname{nrd}(a+bJ)=a\bar a+b\bar b\). The map
\[
 \Phi(a+\zeta_{2n}b)=a+bJ
\]
is \(H\)-linear and left \(F\)-linear, and
\[
     \operatorname{nrd}(\Phi(v))=\tfrac12(v\bar v+\sigma(v\bar v)).
\]
Thus the normalized trace of the reduced norm is the canonical coefficient energy. Put \(u=\zeta_{2n}-\zeta_{2n}^{-1}\). There is an embedding \(\psi:E\longrightarrow B\) taking \(u\) to \((1-\eta^{-1})J\), whose square is \(-\tau=u^2\). One has \(\Phi(ve)=\Phi(v)\psi(e)\) for all \(e\in E\). It suffices to check \(e=u\) on the left \(F\)-basis \(1,u\).

In these coordinates \(R_0=\Phi(O_K)=O_F+O_FJ\) is a quaternion order. Define
\[
                 U=(1+J)/\tau,\qquad \mathcal M=O_F+O_F U.
\]
Indeed \(Uf=\bar f U+(f-\bar f)/\tau\) and \(U^2=(2/\tau)U-2/\tau^2\). The first remainder is integral since \(\eta-\bar\eta\) is divisible by \(\tau\) in \(O_F\). The second relation is integral since the unique dyadic prime satisfies \(v_{\mathfrak p}(2)=d\ge2\). We have \(\mathfrak p\mathcal M\subset R_0\) and \([\mathcal M:R_0]=|N_{F/\mathbb Q}\tau|=4\).

In the \(O\)-basis \(1,\eta,J,\eta J\) the reduced trace pairing on \(R_0\) has two orthogonal blocks. Their determinants are \(s^2-4\) and \(4-s^2\). Its reduced discriminant is therefore \((s^2-4)=\mathfrak p^2\), since \(2+s\) and \(2-s\) each generate \(\mathfrak p\). The basis of \(\mathcal M\) changes the relative determinant by \(\tau^{-2}\). Its reduced discriminant is the unit ideal. It is maximal and the algebra splits at every finite prime. At each real place its displayed norm is positive definite. [Discriminants and maximal orders, Chapter 15](https://jvoight.github.io/quat-book.pdf#page=260)

By the half-field product construction the canonical input can be put, by a computed isometry, in the form \(I=C_F O_K C_E\), with \(C_F\bar C_F=O_F,\ C_E\bar C_E=O_E\). Products below denote additive spans. The left and right actions just proved give
\[
       \Lambda=\Phi(I)=C_F R_0\psi(C_E),\qquad
       \mathcal L=C_F\mathcal M\psi(C_E).
\]
Locally choose generators \(c_F,c_E\) of the two CM ideals over the semilocal integer rings above each prime of \(H\). Multiplication on the two sides carries \(R_0\subset\mathcal M\) to \(\Lambda\subset\mathcal L\). Hence \([\mathcal L:\Lambda]=4\) and \(\mathfrak p\mathcal L\subset\Lambda\). The left and right orders of \(\mathcal L\) are locally conjugate to \(\mathcal M\), and \(\mathcal L\) is locally principal for each. The reduced norms of \(c_F,\psi(c_E)\) are local units by the unitary ideal relations. The norm value ideals of both \(\Lambda\) and \(\mathcal L\) consequently equal \(O\). The construction takes quantum polynomial time, by the half-field computation followed by HNF products of the bases displayed here. [Isometric two-ideal presentation](HALF_FIELD_PRODUCT_ORDER.md#producing-the-lower-ideals-and-metric)

## The form for an arbitrary rank-one metric

There is also a single quaternion form in the original fractional-ideal chart \(I,q_\alpha\) without a unimodularity assumption. Write \(\theta=\zeta_{2n}+\zeta_{2n}^{-1}\) and \(\alpha=a+\theta e\) in \(K^+=H+\theta H\). At every embedding \(a>0\) and \(a^2-(2+s)e^2>0\). Set
\[
        c=e(1+\eta)/a,\qquad D=1-c\bar c
                  =\frac{a^2-(2+s)e^2}{a^2}.
\]
Use the quaternion algebra \(F+FJ_D\) with \(J_D^2=-D\) and the same conjugation rule on \(F\). Then
\[
 \Phi_\alpha(f+\zeta_{2n}g)=(f+cg)+gJ_D,\qquad
 \tfrac12\operatorname{Tr}_{K^+/H}(\alpha v\bar v)
          =a\,\operatorname{nrd}(\Phi_\alpha(v)).
\]
Indeed the cross terms of the left side are \(e((1+\eta)g\bar f+(1+\bar\eta)f\bar g)\), and completing the square gives the right side. The map again respects the right action of \(E\), now by \(u\mapsto(1-\eta^{-1})(c+J_D)\). This element has trace zero since \((1-\eta^{-1})c=e(\eta-\bar\eta)/a\), and has norm \(\tau\) since \(c\bar c+D=1\). Its square is \(u^2\). The identity follows on \(1,u\) and hence by left \(F\)-linearity. In particular the original metric is exactly \(\mathrm{av}(a\,\operatorname{nrd})\) on the computable lattice \(\Phi_\alpha(I)\). The fixed-rank value-ideal procedure applies there directly. The index-four and split-algebra statements above use the unimodular presentation.

## Prescribed norm on a specified one-sided ideal

Let \(D\) be a locally principal left ideal of a maximal order \(\mathcal O_L\) in \(B\), with reduced norm ideal \((b)\) generated by totally positive \(b\). The form \(T'=\operatorname{nrd}/b\) is integral on \(D\). The projective value theorem gives a cover by fifteen integral sublattices on which squared length one for \(\mathrm{av}\,T'\) recovers the prescribed norm. Here three lattices suffice. [Integral cover and norm-one algorithm](PROJECTIVE_VALUE_IDEALS.md#recovering-every-vector-with-a-specified-primitive-value)

At \(\mathfrak p\), identify \(D\) with its locally generating copy of the maximal order. On \(D/\mathfrak pD=M_2(\mathbb F_2)\) the reduction of \(T'\) is the determinant. The possible residues of a solution are the six invertible matrices. Two distinct invertible matrices \(X,Y\) are orthogonal for the determinant polarization exactly when \(X^{-1}Y\) has eigenvalue one. In \(\operatorname{GL}_2(\mathbb F_2)=S_3\) these quotients are the three transpositions. The resulting graph joins every even permutation to every odd permutation. Match the two parts in three pairs. The span of each pair is a totally isotropic plane for the polarization, so its inverse image in \(D\) has index four and integral Gram for \(\mathrm{av}\,T'\). These three planes cover all six eligible residues. The matching is computable directly from the reduced quadratic and polar forms in the sixteen-element quotient. Run the integral norm-one algorithm on each inverse image and test original membership if required. Distinct unit pairs within any call are orthogonal, giving at most \(6n\) signed outputs in total.

This gives an ideal principality and equivalence algorithm in the same time bound. For a locally principal left ideal \(D\), first test whether its norm ideal is principal over \(O\) and, if so, compute a totally positive generator \(b\). The field arithmetic and the sign adjustment take quantum polynomial time. If \(D=\mathcal O_Lx\), then \(\operatorname{nrd}(x)/b\) is a totally positive unit, hence a square of a central unit. Thus \(D\) has a generator of reduced norm exactly \(b\). Conversely a returned \(y\in D\) of this norm generates \(D\), since \(\mathcal O_Ly\subseteq D\) and locally their generators have the same norm ideal. Their quotient generator is a unit in the local order. For right ideals \(I_1,I_2\) of the same maximal order apply the same norm test to \(\{x:x I_1\subseteq I_2\}=I_2 I_1^{-1}\). Equality of the local norm ideals ensures \(x I_1=I_2\). All comparisons here concern specified ideals. [Positive generators and the projective version](PROJECTIVE_VALUE_IDEALS.md#removing-the-generator-and-the-central-ideal-class) · [Quaternion ideal classes and local generators](https://jvoight.github.io/quat-book.pdf#page=289)

For a known norm value \(b\) on \(\mathcal L\) itself, one possible search is to enumerate all left subideals \(D\subset\mathcal L\) of norm ideal \((b)\). A word \(y\) of norm \(b\) is reached on \(D=\mathcal O_L y\). If \((b)=\prod\mathfrak q^{e}\), the number of ideals in this enumeration is \(\prod_{\mathfrak q^e\parallel(b)}(1+q+\cdots+q^e)\), where \(q=N\mathfrak q\). Indeed locally left ideals in a matrix ring correspond to row lattices of colength \(e\) in \(O_{\mathfrak q}^2\), which have this count by triangular normal form. For primitive local ideals the quotient of the row lattice is cyclic, and the count is \(q^{e-1}(q+1)\). Factorization, local projective coordinates and CRT enumerate the ideals with work polynomial in the norm and written data. For instance one can simply try bases of submodules in the rank-four finite quotient by \((b)\), retain the required indices and test left stability. [Projective parametrization of primitive ideals](https://jvoight.github.io/articles/quatideal-fixed-errata-111614.pdf#page=25)

## The size of the primitive norm ideal

Write \(v\in I\setminus\{0\}\), \(A=(v)I^{-1}\), \(x=\Phi(v)\) and \(b=\operatorname{nrd}(x)\). Let \(\mathfrak c\) be the largest common central factor in \(A\), meaning that each exponent is the maximum for which \(\mathfrak c O_K\) divides \(A\). Equivalently \(I\cap Hv=\mathfrak c^{-1}v\), by localization. The integral ideal \(A_0=A/(\mathfrak c O_K)\) determines \([I]\) modulo the image of \(\mathrm{Cl}(H)\) in \(\mathrm{Cl}(K)\). Within the canonical classes it determines \([I]\) uniquely. Indeed \(j\) fixes every class extended from \(H\) and inverts every canonical class. Their intersection is trivial, since the dyadic class group has odd order.

There are \(n^{n/4}e^{O(n)}\) canonical classes and at most \(X e^{O(n)}\) integral ideals of norm at most \(X\) for \(1<X\le n^{n/2}\). Taking \(X=n^{n/4}e^{-Cn}\) for a sufficiently large absolute \(C\), all words in all but an \(e^{-\Omega(n)}\) fraction of canonical classes therefore satisfy \(N_K A_0>X\). As \(N_K I=1\), pairwise arithmetic-geometric mean at the embeddings gives
\[
  N_H(\mathfrak c)^4 N_K A_0
       = |N_{K/\mathbb Q}v|
       \ \le\ N_{H/\mathbb Q}(b)^2 .
\]
Hence the projective value ideal \((b)/\mathfrak c^2\) on \(\Lambda\) has norm at least \(n^{n/8}e^{-O(n)}\). The bound holds for every nonzero word, independently of its trace. [Class number and canonical representatives](IDEAL_CLASS_MINIMUM.md) · [Small ideal count](SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

For the quaternion ideal \(\mathcal L\), let \(\mathfrak c_B\) instead be the coordinate content of \(x\) in \(\mathcal L\) over \(O\). The inclusions \(\mathfrak p\mathcal L\subseteq\Lambda\subseteq\mathcal L\) imply \(\mathfrak p\mathfrak c\subseteq\mathfrak c_B\subseteq\mathfrak c\), by comparison of local exponents. Thus \(N\mathfrak c_B/N\mathfrak c\le2\). The primitive one-sided subideal
\[
                     D=\mathfrak c_B^{-1}\mathcal O_Lx
                         \ \subseteq\ \mathcal L
\]
has reduced norm ideal \(\mathfrak b=(b)/\mathfrak c_B^2\). Its norm is still at least \(n^{n/8}e^{-O(n)}\). Each primitive ideal count above is at least \(q^e\), so enumerating all compatible local choices costs at least \(N\mathfrak b\), even if the norm ideal is supplied. On a correctly selected \(D\), the direction \(Hx\) has \(\nu(D\cap Hx)=\nu(D)\), because \(D\cap Hx=\mathfrak c_B^{-1}x\). The projective recovery theorem returns this direction even for nonprincipal \(\mathfrak c_B\). The class bound leaves open a selective search that uses the specific input to reach such a \(D\). [Projective recovery at fixed rank](PROJECTIVE_VALUE_IDEALS.md)

## How many classes one scalar guess can serve

A field-only list of reduced norms that includes one shortest vector on every canonical class needs at least \(n^{n/8}e^{-O(n)}\) entries. To see this, put \(h=v\bar v\), \(\theta=\zeta_{2n}+\zeta_{2n}^{-1}\), and write \(h=b+y\) with \(y=\theta c\) anti-invariant under \(\sigma\). Both \(h\) and \(\sigma h\) are positive, so the mean absolute value of \(y\) is at most \(\mathrm{av}(b)\). At a minimum this is at most \(n\). The rank-\(d\) anti-invariant integral lattice has at most \(n^{n/8}e^{O(n)}\) such values by the cell-volume bound. For each resulting \(h\), the ideal \((v)/I\) divides \((h)\), and there are at most \(e^{O(n)}\) choices through that energy, each determining \([I]\). Compare with the total class count. [Volume and ideal-divisor estimates](IDEAL_CLASS_MINIMUM.md)

The same lower bound applies to a field-only list of matrix determinants \(\delta\) for the two branches of the oriented tensor presentation, even if the presentation within a class may be chosen freely. For \(w\) in the product ideal, put \(h_w=w\bar w\), \(a_w=(h_w+\sigma h_w)/2\) and \(u=\zeta_{2n}-\zeta_{2n}^{-1}\). The determinant identity gives \(h_w=a_w+u^2\theta\delta\). The physical Hermitian value \(h\) is either \(h_w\) or \((2-\theta)h_w\). Its half-trace is then \(a=a_w\) or \(a=2a_w-u^2\theta^2\delta\). In both branches \(a\) is a totally positive integer of \(H\) of mean at most \(n\). Once \(a,\delta\) and the branch are given, these identities determine \(h\). The same volume bound for \(a\), followed by the divisor count for \(h\), proves the asserted list bound. It permits small lists computed from the two particular input ideals. [Oriented determinants and isometric presentations](HALF_FIELD_PRODUCT_ORDER.md#an-integral-two-by-two-matrix-problem) · [An input-dependent solver with both measurements](TENSOR_NORM_ALLOCATION.md)

## Exact finite replay

At degree eight the explicit maximal order has 48 norm-one vectors. Three integral sublattice searches recover all 48. At degree 32 the input has ordinary class order 17. Its quaternion ideal \(\mathcal L\) has no norm-one vector. The replay generates all 32 totally positive \(b\in O_H\) of norm 31 with constant coefficient 3 and each of the seven other cosine coefficients in \(\{-1,0,1\}\). These candidates use only the lower field. For each different prime \((b)\) tried, the code constructs all 32 local left ideals and runs the three exact integral searches on each. The second prime yields 64 original vectors of squared length 3 at the selected value of \(b\). Two positive generators of the same prime differ by a square of an \(O_H\)-unit, so testing one per prime suffices for existence.

Independent rational triangular enumeration on the original lattice gives minimum 3 and 1,024 vectors on that shell. Exactly 64 have the selected algebraic reduced norm, and their coordinate set agrees with the three-call searches. Across the entire shell, 256 have reduced norm of absolute field norm 31. The finite replay enumerates the norm-one shells classically using exact arithmetic. The asymptotic bound uses the published quantum integral-lattice subroutine. [Reproducible PARI/GP computation](../code/experiments/quaternion_norm_ideals.gp) · [Certificate for the input class](HALF_FIELD_PRODUCT_ORDER.md#exact-finite-checks)
