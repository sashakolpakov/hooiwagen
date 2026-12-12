# Three parity taps at the first mixed grade

Let \(J\) be a full unary lattice over \(O=\mathbb Z[\eta]\), where \(\eta=\zeta_{2e}\) and \(e\) is dyadic. Let \(q\) be a positive rational invariant squared metric on \(J\), with bilinear content \(c>0\) and squared minimum \(\mu\). Thus \(b/c\) is an integral pairing, including on the diagonal. Suppose \(\mu/c\) is odd. Write \(t=\eta^a+\eta^b+\eta^d\) for three distinct power-basis indices. Multiplication by \(t\) is invertible on \(J/2J\): modulo the unique maximal ideal above two its residue is one, and \(O/2O\) is local.

### A homogeneous matched lattice

Use \(J^2\) in each of two orthogonal arms, with the sum of the four original metrics. Write \(H=(J/2J)^2\). Match the reduction of the right arm to \(\kappa\) of the reduction of the left arm, where
\[
                  \kappa(x_1,x_2)=(\eta^{-1}t^{-1}x_2,t x_1)
                         \quad\text{on } H .
\]
Both projections are onto and each pure kernel is \(2J^2\). The glue order is \(2^{2e}\). Since \(\kappa^2=\eta^{-1}\), the signed rotation \((l,r)\mapsto(\eta r,l)\) preserves this lattice, has square \(\eta\) and supplies native rank two over the doubled dyadic field. All these are equalities of integral lattices or of their finite quotient maps. In an input chart with the lower slots identified with \(J\), an unspecified three-tap multiplier can be acquired by trying the at most \(e^3\) triples and checking both congruences and full source equality by integer normal forms. One may try the two slot orders. Signed root factors in the tapped multiplier amount to rotations of the support modulo \(e\) on reduction modulo two. The chart assumption includes identifying the half-field cut and lower copies. An ordinary change of basis carrying the same written maps is harmless.

A nonzero pure word costs at least \(4\mu\); a word nonzero in both arms costs at least \(2\mu\). At \(2\mu\), each arm has exactly one nonzero slot, occupied by a lower first. Its class modulo \(2J\) is nonzero. After applying the inverse or forward upper rotation when needed, the two entries are \(w,v\) on the first left and second right slots with \(v\equiv tw\bmod 2J\): a word on the other slots \((0,l;r,0)\) rotates to \((\eta r,0;0,l)\), with \(l\equiv t\eta r\). There is no nonzero candidate below this grade.

For every such pair put \(u=(v,\eta^a w,\eta^b w,\eta^d w)\). All sixteen half-sums \(\frac12\sum_i\epsilon_i u_i\) lie in \(J\). The mean of their squared norms over independent signs equals \(\frac14\sum_i q(u_i)=\mu\). If none vanished, all sixteen would be firsts. Multiplying their identical energies by \(\epsilon_i\epsilon_j\) and averaging gives \(b(u_i,u_j)=0\) for every \(i\ne j\). Pairing any \(u_i\) with the all-plus half-sum and dividing by \(c\) would then give \(\mu/(2c)\in\mathbb Z\), contradicting oddness. Therefore one half-sum vanishes and
\[
                v=T w,\qquad T=\pm\eta^a\pm\eta^b\pm\eta^d.
\]
Conversely each of these eight whole-field maps gives original words \((w,0;0,Tw)\) for every \(w\in J\). None of the maps is zero. Solve the eight unary minima for \(q(w)+q(Tw)\). A minimum equal to \(2\mu\) yields a first of the original source, including its actual coordinates. All ties at that grade follow from complete lower first-shell lists on the attaining branches and the two orientations; charge the output. If every branch exceeds \(2\mu\), this certifies emptiness through that grade. It does not determine the first higher occupied grade. The price is the original lower minimum plus at most eight weighted unary minima per verified chart, or their complete shells when requested. The quotient need never be scanned.

For comparison, with two taps the same sign average over three summands yields an exact relation whenever \(v,w\ne0\), \(v\equiv(\eta^a+\eta^b)w\bmod2J\) and \(q(v)+q(w)<5\mu/2\). Indeed \(q(v)+2q(w)\le2(q(v)+q(w))-\mu<4\mu\), so some half-sum must vanish. This is a statement about any actual two-tap relation; its multiplier is not a unit modulo two. The three-tap unit case above permits the full matched quotient at native rank two. [Two-point parity midpoint](ONE_BOUNDED_REAL_READING_OF_THE_ORIGINAL_WORD.md) · [Exact homogeneous stabilizers](HALF_DEGREE_HOMOGENEOUS_RECURSION.md) · [Affine digit objectives and quadratic sums](QUADRATIC_DIGIT_PRICES_AND_EXACT_MATCHING_IN_A_FIXED_RANK_AFFINE_GLUE.md)

### A solved calibration with an odd growing first grade

Set \(e_0=16\), \(\theta=\zeta_{2e_0}\), \(U=1-\theta+\theta^3\), and \(t=1+\theta+\theta^2\). On \(J=O_{E_0}\) use \(q(z)=\operatorname{av}(|Uz|^2)\), where \(\operatorname{av}\) is the normalized trace. The norm of \(U\) is odd and larger than one. For the latter assertion the polynomial \(X^3-X+1\) has exactly one real root \(\rho<-5/4\) (its two extrema are positive), and its conjugate pair has squared modulus \(1/|\rho|<4/5\). Taking the resultant with \(X^{16}+1\) gives absolute norm at least \(((5/4)^{16}+1)(1-(4/5)^8)^2>1\). Oddness follows from reduction at the dyadic prime. Nonzero ordinary coefficient words of squared length at most two are signed monomials or sums of two distinct signed monomials: their field norms are powers of two, since all \(1\pm\theta^j\) occurring there are supported at two. None can be a multiple of \(U\). But \(U\) and \(Ut=1+\theta^4+\theta^5\) have squared coefficient length three. Hence the minimum is three and both \(1,t\) attain it. In particular the tight mixed pair is not a signed-root ratio.

For \(e=e_0 2^s\) put \(E=\mathbb Q(\eta)\), \(J=O_E\), view the base coefficients in \(O_E\), and define
\[
    \alpha_e=U\bar U\!\!\prod_{m=2e_0,4e_0,\ldots,e}
          (65+\eta_m+\eta_m^{-1}),\qquad
    \eta_m=\zeta_{2m},\qquad q_e(z)=\operatorname{av}_E(\alpha_e z\bar z).
\]
Its bilinear Gram is integral since the normalized trace reads the constant coefficient in the power basis. At a doubling a pure lower slot has cost exactly 65 times its old cost by relative trace. When both slots are nonzero the cost is at least \(63\) times the sum of their old energies, hence strictly exceeds \(65\) times the old minimum. This proves that \(\mu_e=3\cdot65^s\) and that old firsts, including \(1,t\), remain firsts. Since \(\mu_e\) is an odd integer and the positive integral bilinear content divides it, the oddness test applies at every level. The parent has minimum \(2\mu_e\), entirely mixed. Every signed \(T\) in the eight terminal calls is in the fixed base field; the weight of its call is \((1+T\bar T)\alpha_e\). Thus the same strict pure-slot argument solves every terminal, including ties, by a fixed-dimensional base solve and rotations. Complete output has polynomial size in this family. The written parameters have polynomial bit size and all operations here are classical in the displayed chart.

Let \(g_e=(\det\operatorname{Gram}J)^{1/e}=\operatorname{GM}(\alpha_e)\) in squared units. The tap \(v_m=\eta_m+\eta_m^{-1}\) has mean zero and mean square two. The bound \((\log(65+x))''\le-1/67^2\) on \([-2,2]\) yields \(\operatorname{GM}(65+v_m)\le65\exp(-1/67^2)\). The upper lattice has index \(2^{2e}\) in the four-slot product of ordinary dimension \(4e\), so its squared determinant normalization is \(2g_e\). Its normalized minimum is at least
\[
              \frac{3}{\operatorname{GM}(U\bar U)}
                (e/e_0)^{\,1/(67^2\log 2)}.
\]
This weak-tap growth mechanism and its alternate sparse searches have earlier explicit constructions. Here the chosen base norm supplies a three-term ratio between distinct lower firsts, while the odd scaling maintains the integral half-sum certificate under every doubling. [Earlier weak-tap growing-minimum family](COMPLETE_AFFINE_READING_MENUS_AND_MIXED_FIRSTS_AT_GROWING_NORMALIZED_GRADE.md) · [Scalar-move recursion](HIDDEN_SCALAR_MOVES_AND_MIXED_SHORTEST_WORDS_IN_TENSOR_SECTIONS.md)

### Boundary examples and a restriction on homogeneous digit lifts

Oddness matters for the complete three-tap shell. In degree four take \(J=(1-\eta)O\) in the ordinary metric, the even-coordinate-sum lattice with \(\mu=2\) and bilinear content one. Set \(t=1+\eta+\eta^2,\ w=1-\eta^2,\ v=\eta^3w\). Both entries are firsts and \(v-tw=2(\eta^3-1)\in2J\), but \(v/w=\eta^3\) is none of the eight signed lifts. This shows that the eight branches can miss an actual tight pair at even normalized grade.

For a separate restriction, let \(L\) be any positive lattice with squared minimum \(\nu\), and let \(\pi:L\to\mathbb F_2^D\) be a surjective group homomorphism, \(D>0\). For each binary label \(c\) suppose there is an actual chosen lift \(F(c)\) of real Walsh degree at most \(h\ge1\) in some common basis of the label space. Write \(F(c)=\sum_S\widehat F(S)(-1)^{S\cdot c}\) in the real physical space. Then
\[
                      (D+1)\nu \ \le\ 4h\,\mathbb E_c q(F(c)).
\]
Every coordinate flip changes the physical lattice word, so \(D\nu\le\sum_i \mathbb E q(F(c)-F(c+e_i))=4\sum_S|S|q(\widehat F(S))\). Moreover \(F(c)-(-1)^h F(c+\mathbf1)\) has nonzero class \(\mathbf1\), giving \(4\sum_{|S|\not\equiv h\bmod2}q(\widehat F(S))\ge\nu\). The sum weighted by \(|S|\) is consequently at most \(h\,\mathbb E q(F)-\nu/4\). This proves the bound regardless of input-dependent choices of basis and metric. For instance lifts each of whose ordinary coordinates depends on at most \(h\) bits in one such basis qualify. Boolean degree of a modular cost alone does not bound the real Walsh degree of a physical lift. A few exceptional cheap labels do not control its mean.

The extra one in this estimate is sharp even with distinct attained labels. Take four pairwise orthogonal \(u_i\) of squared norm two and \(v=(\sum_i u_i)/2\); \(L=\sum_i\mathbb Z u_i+\mathbb Z v\) has minimum two by its two cosets. Set \(\pi(u_i)=e_i\) for \(i=1,2,3\), \(\pi(u_4)=e_1+e_2+e_3,\ \pi(v)=0\). The single relation \(2v=\sum_i u_i\) makes this a well-defined surjection. The eight lifts \(F(c)=v-\sum_{i=1}^3 c_i u_i\) are all firsts of real Walsh degree one and give equality. This obstruction concerns the homogeneous price of all labels; the half-integer centers of the [affine quadratic-bit construction](QUADRATIC_DIGIT_PRICES_AND_EXACT_MATCHING_IN_A_FIXED_RANK_AFFINE_GLUE.md) change that price.
