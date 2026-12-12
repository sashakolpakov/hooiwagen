# A reflected shortest word and an invariant binary reading

Let \(R=\mathbb Z[J]=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\ge2\), let \(K\) be its fraction field and put \(\pi=1-J\). A rank-\(r\) torsion-free \(R\)-lattice \(L\) has a positive rational Gram \(G\) invariant under \(J\). Write \(q(x)=\langle x,x\rangle\). The input includes an original shortest word \(w\), its squared grade \(j=q(w)\), and an integral row \(f\) satisfying \(fJ=f\bmod2\). The question is whether \(f\) is odd on **every** shortest word. Shortness of the supplied word is a promise.

## One orbit of a known word

An even reading on \(w\) answers the question. Suppose \(f(w)\) is odd. Test
\[
                    2\langle w,L\rangle/j\subseteq\mathbb Z.               \tag{1}
\]
This is the integrality of the reflection \(x\mapsto x-2\langle w,x\rangle w/j\), since a shortest word is primitive in the ordinary lattice. The same test holds for each \(w_a=J^a w\). The \(n\) words with \(0\le a<n\) are rationally independent. For distinct \(a,b\), the inequalities \(q(w_a\pm w_b)\ge j\) give \(|\langle w_a,w_b\rangle|\le j/2\). Under (1) any nonzero pairing is therefore \(\pm j/2\). Subtract the two words for a positive pairing and add them for a negative pairing. The result is an explicit original shortest word with even reading. This witness is valid whenever that equality holds, even if (1) fails on another vector.

When (1) holds and every such pairing vanishes, the \(w_a\) are orthogonal. Put \(V=Kw\), \(W=V^\perp\), \(S=Rw\) and \(P=\operatorname{pr}_V L\). Condition (1) gives \(S\subseteq P\subseteq \tfrac12S\). In fact
\[
                              L\cap V=S.                                  \tag{2}
\]
The quotient \((L\cap V)/S\) is killed by 2. The only prime of \(R\) above 2 is \((\pi)\), and its localization is a discrete valuation ring. A nonzero overmodule quotient would contain the unique simple \(R\)-submodule \(\pi^{-1}S/S\) of \((\tfrac12 S)/S\), making \(w\) a multiple of \(\pi\) in \(L\). This contradicts \(f(w)=1\bmod2\). Thus the pure words on \(V\) at grade \(j\) are exactly the \(2n\) signed rotations.

Compute the binary code \(C=2P/2S\subseteq S/2S\) in the ordered basis \(w_0,\ldots,w_{n-1}\). A projected point with nonzero label \(c\in C\) costs at least \(j\operatorname{wt}(c)/4\). A nonzero projection of the zero label costs at least \(j\). If \(C\) has no nonzero word of weight below four, **every shortest word is pure**. Its full shell consists of the \(2n\) rotations on \(V\) and the grade-\(j\) words in \(L_W=L\cap W\). In rank one this already answers the question affirmatively under (1) and orthogonality. At higher rank it removes \(n\) ordinary dimensions and leaves a homogeneous search for a nonzero even word through \(j\) on \(L_W\), in the original metric. Its minimum can exceed \(j\).

This code test is equivalent to \(\dim_{\mathbb F_2}C<n/2\). Indeed \(C\) is an ideal in \(\mathbb F_2[X]/((1+X)^n)\), hence has the form \((1+X)^a\), of dimension \(n-a\). Words of weight one or three are units. A binomial on distinct sites is a monomial times \(1+X^h\) with \(1\le h<n\), of \((1+X)\)-valuation \(2^{v_2(h)}\le n/2\). The latter bound is attained by \(1+X^{n/2}\). The passing projection group can have exponential order.

One further test can settle the complementary section. On a nonzero \(L_W\), divide its rational Gram by its positive rational content \(c_W\), the rational gcd of its bilinear entries in an integral basis. The resulting Gram \(G_W^0\) is integral. Its norm modulo two is the linear row given by its diagonal. If \(j/c_W\notin\mathbb Z\), the complementary section has no tie. If this diagonal row equals \(f|_{L_W}\bmod2\) and \(j/c_W\) is an odd integer, every complementary tie is odd. Either check certifies an affirmative answer. Otherwise the lower-rank search may be needed.

For any odd integral unary lattice the norm parity is the unique nonzero invariant binary row, since the module modulo \(\pi\) has dimension one. This gives a direct grade-parity answer without (1), including on canonical unitary ideals whose dyadic localization is \(R_{(\pi)}\). On an integral unimodular lattice the ordinary primitivity of \(w\) implies \(\langle w,L\rangle=\mathbb Z\), so (1) itself requires \(j\le2\). Orbit powers, pairings, projections, saturation, code ranks and parity comparisons have deterministic polynomial bit cost in \(rn\) and the original input height. All these certificates use the actual written \(G,J,w,f\).

## Two indecomposable families

For large \(n\), choose a prime \(p\equiv1\bmod 2n\) of polynomial numerical size and an element \(\omega\) of order \(2n\) in \(\mathbb F_p^\times\). Let \(b\) be the largest integer with \(p^b\le2^n\). Let \(B\subset R\) be the simultaneous kernel of evaluation at \(\omega,\omega^3,\ldots,\omega^{2b-1}\). Then \([R:B]=p^b\) by the split Chinese remainder theorem. Its coefficient squared minimum \(\mu_0(B)\) exceeds \(b\). A nonzero word through \(b\) has at most \(b\) occupied sites and all its nonzero coefficients survive modulo \(p\). Their evaluation columns are scaled Vandermonde columns on distinct \(\omega^{2k}\), so they are independent. Linnik's theorem bounds the first prime in the progression by a fixed power of \(n\). Scanning the prime and a root, taking kernels and building the following lattices have polynomial cost. This uses the earlier consecutive-root certificate. [Two-scale split ideals](../../CERTIFIED_TWO_SCALE_SPLIT_IDEALS.md) · [Consecutive odd evaluations](../../NEGACYCLIC_LEE_GRAPH.md)

Choose a positive odd \(d=\Theta(b)\) with \(d\le b\), and write \(q_0\) for squared coefficient length. Identify each unary quotient \(\pi^{-1}A/A\) with \(\mathbb F_2\). For the affirmative family take
\[
  M_+=\{(u,v)\in\pi^{-1}R\oplus\pi^{-1}B:
                           u\bmod R=v\bmod B\},\qquad
  q_+(u,v)=2d\,q_0(u)+2q_0(v).
\]
This Gram is integral. In \(\pi^{-1}R\) the nonintegral coset has all coordinates in \(\tfrac12+\mathbb Z\), since \(1/\pi=(1+J+\cdots+J^{n-1})/2\). The form \(2\langle\, ,\,\rangle_0\) is integral there, and \(\pi^{-1}B\subseteq\pi^{-1}R\). Every mixed word with nonzero common residue costs at least \(2d\,n/4>2d\). Mixed words of zero residue have a nonzero integral first component and additional positive cost. A pure \(B\)-word costs more than \(2d\). Thus all firsts are the rotations of \(w=(1,0)\), at \(j=2d\).

Here \(w\notin\pi M_+\). An invariant \(f\) with \(f(w)\) odd therefore exists and can be chosen by binary linear algebra. For **every** such \(f\), its restriction to the pure \(B\) is nonzero. Indeed \((1,b_0)\in\pi M_+\) for any \(b_0\in B\setminus\pi B\). This restriction agrees with \(q_0\bmod2\), since \(B\) has odd index in \(R\) and the coefficient norm is odd on its unique nonzero class modulo \(\pi\). The bilinear content of \(q_0|_B\) is one. Away from \(p\) this follows from \(B_\ell=R_\ell\). At \(p\) its residue image has dimension \(n-b>n/2\) and cannot be totally isotropic for the nondegenerate coefficient pairing. From the supplied Gram, (1) holds, the computed code consists of zero and the all-ones word, and the complementary primitive-grade test gives the odd integer \(j/c_W=d\). These three checks certify the answer even when \(p,B\) and their construction are withheld.

For the negative family take
\[
  M_-=\{(t,v)\in R\oplus\pi^{-1}B:
           t\bmod\pi R=v\bmod B\},\qquad
  q_-(t,v)=d\,q_0(t)+2q_0(v).
\]
The pure tag is \(\pi R\). Every nonzero-residue \(v\) has \(2q_0(v)\ge\mu_0(B)\) because \((1-i)v\in B\) for \(i=J^{n/2}\). Its tag has \(q_0(t)\ge1\), so the total exceeds \(2d\). The pure \(B\)-arm exceeds \(2d\) as well. The firsts are exactly the signed two-site words of \(\pi R\), at \(j=2d\). Use \(w=(1-J,0)\), which lies outside \(\pi M_-\), and choose any invariant \(f\) with \(f(w)\) odd. Condition (1) and \(\langle w,Jw\rangle=-j/2\) give the even first \((1-J^2,0)\) from the written word and mark.

Both lattices are ordinarily indecomposable. Every shortest word belongs wholly to one summand of any ordinary orthogonal decomposition. The tag firsts span the tag space in both families, so an integral orthogonal projector preserves each of the two rational axes. It preserves their pure lattices \(S_i\) and projections \(P_i\) and induces the same idempotent on each \(P_i/S_i=\mathbb F_2\). If this idempotent is zero, its image on \(P_i\) lies in \(S_i\). A nonzero restriction on \(S_i\) has a whole ordinary indecomposable component \(H\) of \(S_i\) in its image. Projection onto \(H\) would send \(P_i\) into \(S_i\). The mark acts transitively on the ordinary indecomposable components of the unary \(S_i\), since their orbit spans are rational invariant subspaces. The same inclusion would therefore hold for every component, forcing \(P_i\subseteq S_i\), a contradiction. The projector vanishes. When the idempotent is one apply this argument to its complement. This component argument also occurs in the odd-prime genus construction. [Component argument and pointed-genus comparison](RANK_TWO_POINTED_GENUS_AT_SUPER_SQUARE_ROOT_MINIMUM.md)

For squared determinant scale \(g=(\det G)^{1/(2n)}\), both families have \(j/g=\Theta(\sqrt{n/\log n})\). The coefficient covolumes of \(R,B\) are \(1,p^b\), respectively, and the gluing extends the pure sum by index two. The pure tag's coefficient covolume is one on \(M_+\) and two on \(M_-\). Hence
\[
      g(M_+)=2\sqrt d\,(p^b/2)^{1/n},\qquad
      g(M_-)=\sqrt{2d}\,p^{b/n}.
\]
The two constructions give opposite answers. Their determinants and local genera are allowed to differ.

At \(n=32,p=193,\omega=11,b=4,d=3\) the first grade is six. An independent enumeration of every signed support of size at most three gives zero nonzero points of \(B\) through three. The consecutive-root bound gives the strict four cutoff. The affirmative family has 64 odd firsts. In the negative family a pure two-site word on positions \(a,b\) has reading \(b-a\bmod2\), by division by \(1-J\) followed by augmentation. Flipping a coefficient sign preserves this bit because \(2/(1-J)\in\pi R\). Thus 960 firsts are even and 1,024 are odd.

## Super-square-root minimum at fixed rank three or higher

For any fixed \(r=s+1\ge2\), use \(s\) copies of \(\pi^{-1}B\) and require that their \(s\) binary residues and the tag residue all agree. Give them coefficients \(2a_i\) in the metric, with \(a_1=1\) and \(a_i=2\) for \(i>1\). Keep the tag and its coefficient as in the chosen rank-two construction. The full pure sum \(S_{\rm all}\) has index two in \(M\), regardless of \(s\). Its intersection with the complementary rational space is \(\bigoplus_i B\), also the pure complementary section of \(M\). The original grade bounds continue to exclude every word with an active high component from the first shell. At nonzero shared residue the affirmative tag alone costs more than \(j\), and on the negative input the tag and any one high component already cost more than \(j\).

Let \(b_i\in B\setminus\pi B\) in each high copy. For the positive input take the previous tag word \(w=1\). The kernel of \(S_{\rm all}/\pi S_{\rm all}\longrightarrow M/\pi M\) has just one nonzero element, represented by \((w,b_1,\ldots,b_s)\). Indeed \(\pi M\subseteq S_{\rm all}\) and multiplication by \(\pi\) identifies \(M/S_{\rm all}\) with \(\pi M/\pi S_{\rm all}\). Consequently the prescriptions
\[
 f(w)=1\bmod2,\qquad
 f(0,v_1,\ldots,v_s)=\sum_i a_i q_0(v_i)\bmod2
                   \quad (v_i\in B)
\]
extend to an invariant binary reading on \(M\), since \(\sum_i a_i\) is odd. Binary elimination supplies an integral lift. The primitive Gram on the complementary section is precisely \(\bigoplus_i a_i q_0|_B\), so the same three original-input checks certify that every first reads odd. The specified restriction of \(f\) is part of this example for \(s>1\). The negative input again gives an even first for every invariant \(f\) that is odd on \(1-J\).

The tag shell spans its rational axis, hence an ordinary orthogonal projector preserves that axis and its whole complement. The common residue there still gives the quotient \(\mathbb F_2\). Every ordinary indecomposable component of the pure complement lies in one of its \(B\) copies by uniqueness of orthogonal decomposition. Its projection from the entire projected complement sees all of \(\pi^{-1}B\) in that copy. Applying the previous component argument within the copy excludes any nonzero restriction when the quotient idempotent is zero. Thus these larger lattices are also ordinarily indecomposable. The determinant scales, computed from \(S_{\rm all}\) and its exact index two, are
\[
 g_+=2(d\mathop{\textstyle\prod}_i a_i)^{1/r}
               (p^{bs}/2)^{2/(rn)},\qquad
 g_-=(d\mathop{\textstyle\prod}_i (2a_i))^{1/r}p^{2bs/(rn)}.
\]
Both normalized first grades \(2d/g_\pm\) are \(\Theta_r((n/\log n)^{1-1/r})\). In particular the rank-three examples exceed order \(\sqrt n\). The recognition and the physical witness in the negative case retain their original polynomial bit costs under arbitrary integral changes of basis.

## Ties on a Gaussian two-arm cut

There is a related certificate for two orthogonal arms stable under a dyadic scalar \(\eta\) of degree \(m\ge2\). Set \(i=\eta^{m/2}\) and suppose \(1-i\) sends each projected lattice into its pure section. A mixed first \((u,v)\) would give pure words \(((1-i)u,0)\) and \((0,(1-i)v)\) of costs \(2q(u),2q(v)\). Minimality forces \(q(u)=q(v)=j/2\). The original lattice then also contains \((u,iv)\). Its pairing with \((u,v)\) is \(j/2\). At odd integral \(j\) on an integral Gram this excludes every mixed first.

For an even grade and a reading invariant modulo two under \(\eta\), a mixed first always implies an even first. If the second pure word reads zero it is a witness. Otherwise \((u,v)\) and \((u,iv)\) have opposite bits. When \((1-i)/(1-\eta)\) already sends the projections into the pure sections, the pure words themselves read zero. Two pure searches for an even word through \(j\) then suffice, including at equality. HNF tests each containment on the physical projections. The earlier rule at the \(1-i\) boundary returned one pure optimum for scalar SVP. [Pure minimum transfer](ADAPTIVE_GLUE_ORBIT_PRICES.md) · [Hidden small-glue acquisition](../../BLIND_SMALL_GLUE_FRAMES.md)

At this boundary a pure even witness can be absent. In \(M=\{(x,y)\in R^2:x\equiv y\bmod(1-i)R\}\) with the coefficient norm, take the invariant binary reading given by augmentation of \((y-x)/(1-i)\) modulo two. All pure firsts of grade two are \((1-i)\) times signed roots and read odd. The mixed first \((1,1)\) reads even.
