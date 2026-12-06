# Recovering heavy physical translations from separate block measurements

Let a physical word have integer coordinates \(c=(c_0,\ldots,c_{n-1})\) with \(|c_j|\le H_0\). A child measurement is an exact transfer over its own additive path records. This note gives two ways to turn such measurements into a list of possible translations at a parent. The first applies to arbitrary couplings of the two measured marginals. The second uses a known independent-block factorization of several measured inventories and recovers the target marginal itself. Neither operation requires a prior parent label.

## An upper bound shared by every coupling

Choose a prime \(\ell>2H_0\). For each \(t\in\mathbb F_\ell\), use the one-counter additive probe

\[
       L_t(c)=\sum_{j=0}^{n-1}c_jt^j \pmod\ell.
\]

Let \(l_t,r_t\) be the probe histograms of the input laws on \(X,SY\), where \(S\) is a known signed rotation. A weighted measure on physical pairs has marginals dominated by \(d_L\mu_L,d_R\mu_R\). Then for every \(s\)

\[
 \Pr[L_t(X+SY)=s]\le U_t(s)=
    \sum_{a\in\mathbb F_\ell}\min\{d_L l_t(a),d_R r_t(s-a)\}.       \tag{1}
\]

The event's submass above the left probe value \(a\) is bounded by each of the two displayed marginal masses. Summing proves (1). For two exactly specified normalized probe marginals with \(d_L=d_R=1\), a scalar coupling attains (1) at each prescribed \(s\) separately. Match the coordinatewise minimum at complementary probe values, and couple the residual masses arbitrarily. This statement concerns one probe. A physical joint coupling may meet further constraints.

At threshold \(\alpha\) compute \(D_t=\{s:U_t(s)\ge\alpha\}\). Select any set \(T\) of probe positions. If nonnegative integers \(a,e\) satisfy

\[
 (a+1)(e+1)>\sum_{t\in T}|D_t|,\qquad a+(n-1)e<|T|,               \tag{2}
\]

there are at most \(e\) candidate physical centers of mass at least \(\alpha\) for *any* admissible coupling. Find them by interpolation as below. For fixed \(|T|\) the smallest lists give the best test. All choices of the list length can be checked before the parent transfer. A complete failure of the resulting candidates against the original prime and grade certifies there is no eligible center of mass \(\alpha\) for any of these couplings. If (2) fails, (1) remains a valid input-specific upper bound on each probe value.

For the interpolation, solve a homogeneous linear system for a nonzero \(Q(T,Z)\) of bidegree at most \((a,e)\) vanishing at all listed pairs. Each scalar projection of a heavy center \(c\) appears in its list. Thus \(Q(T,C(T))\), for \(C(T)=\sum c_jT^j\), vanishes on \(|T|\) distinct arguments while its degree is less than \(|T|\). It is identically zero, so \(Z-C(T)\) divides \(Q\). Extract the at most \(e\) such factors by bivariate finite-field factorization, convert coefficients to the bounded integers, and check the original candidates. This uses polynomially many operations in the written degrees and \(\ell\), including expected polynomial time for finite-field factoring. If desired, the factors linear in \(Z\) with bounded \(T\)-degree can also be found by the coefficient search below. The interpolation step is the elementary curve test used in [Sudan's list-decoding algorithm](https://people.csail.mit.edu/madhu/papers/1996/reeds-journ.pdf).

For a deterministic extraction with a small written \(\ell\), divide the current polynomial by its largest common power of \(T\). At every prefix of \(C(T)\), try the at most \(\ell\) possible next coefficients \(b\) with \(Q(0,b)=0\), replace the current polynomial by \(Q(T,b+TZ)\), and divide its \(T\)-content again. If \(b\) has multiplicity \(h\) in \(Q(0,Z)\), the new specialization at zero has degree at most \(h\). Indeed the \(T\)-valuation of the coefficient of \(Z^h\) after substitution is exactly \(h\), and every higher \(Z\)-coefficient has strictly larger valuation. Hence the sum of the nonzero specialization degrees cannot increase at a level, giving at most \(e\) nodes with a further extension and at most \(e\) trials that are roots across one level. After \(n\) coefficients test the exact polynomial identity. Intermediate \(T\)-degrees are at most \(a+ne\).

## Canceling overlapping independent block inventories at every exact grade

Suppose latent blocks have additive physical increments, nonnegative integer grades, and nonnegative rational weights. Each has a unique zero-grade zero increment of weight one. The input supplies separate path transfers for inventories indexed by \(i\). Inventory \(i\) is formed by independently combining \(A_{ij}\) copies of latent block \(j\), with \(A\) a known nonnegative integer matrix. Copies within one inventory need to combine with product weights. There is no condition on the relationship between different inventories' samples. Grade and physical sum are added before the terminal grade is selected.

For a desired nonnegative integer multiplicity vector \(b\), suppose \(b^\mathsf T=z^\mathsf TA\) for some rational \(z\), found by elimination. For each grade through \(B\), all physical atoms of relative weight at least \(\alpha\) in the \(b\)-inventory can be found from the separate measured inventories in polynomial time in their transfer size, \(B,n,H_0,1/\alpha\), and the input bit heights. Here polynomial time in transfer size assumes that each measured DAG has additive increments and product weights on edges. More generally charge the stated moment transfers individually. The target's bound \(H_0\) is needed on all records through \(B\). The proof also works with a separate height bound at each target grade.

Choose \(\ell\) larger than \(2H_0\) and \(4(n-1)(\lceil1/\alpha\rceil+1)+2\), of size linear in these bounds by Bertrand's postulate. For each \(t\) lift coefficients of \(L_t\) to centered ordinary integers. Let \(S_t(x)\) be the resulting integer score. Every wanted target record has \(|S_t(x)|\le H=\lceil nH_0\ell/2\rceil\). A smaller bound is valid if a physical \(\ell_1\) bound is available. Work in the finite rational algebra

\[
     \mathcal A=\mathbb Q[v,w]/(v^{B+1},w^{2H+1}).
\]

Compute for each measured input the polynomial

\[
     F_i(v,w)=\sum_{g,x}m_i(g,x)v^g\exp(wS_t(x))\quad\text{in }\mathcal A .
\]

A path transfer multiplies by \(v^{g_e}\exp(wS_t(x_e))\) and by its edge weight. Its table dimensions are \((B+1)(2H+1)\), independent of the ambient prime and of the number of distinct raw scores. Each \(F_i\) has constant coefficient one. The ideal \((v,w)\) is nilpotent of index at most \(B+2H+1\), so formal logarithm and exponential are finite with rational coefficients. Writing \(F_j^0\) for each unknown single-block inventory, independence gives \(F_i=\prod_j (F_j^0)^{A_{ij}}\). Consequently the desired inventory in this algebra is precisely

\[
              F_b=\exp\left(\sum_i z_i\log F_i\right).                \tag{3}
\]

The rational equality uses commutativity. It holds for all retained coefficients, even when independently conditioning each measured input at the final grade would destroy the product identity.

For each \(g\) read the ordinary score moments \(j![v^g w^j]F_b\) for \(0\le j\le2H\). The Vandermonde system at the \(2H+1\) distinct integers between \(-H\) and \(H\) recovers all score weights. Divide by the total at occupied grades and fold modulo \(\ell\). Thus every actual target probe law is available from separate inputs, even if no target record was exhibited. The dimensions of the finite algebra and linear solves are polynomial in the stated parameters. Rational bit heights remain polynomial as well. For a DAG use the product of its edge denominators as a common denominator for all path weights, using separate edge occurrences for unrolled repeated transitions. The factorial \((2H)!\) clears every local exponential coefficient after summing a path. Raising to powers at most \(B+2H\) in log and exp enlarges bit lengths polynomially, including the denominators of \(z\). Vandermonde determinants and numerators have polynomial bit lengths by the integer determinant bound. Charge bit heights of the output bounds and all large individual edge scores.

The lists of probe symbols of weight at least \(\alpha\) have size at most \(s=\lceil1/\alpha\rceil\). Use all \(\ell\) positions in (2) with \(a=\lfloor\ell/2\rfloor\), \(e=2s+1\). This gives a physical list before any native test. For each proposed word \(c\), let \(p_t(c)\) be its measured target probe probability. Its actual mass \(p(c)\) satisfies

\[
     \min_t p_t(c)\ge p(c)\ge
       \ell^{-1}\sum_t p_t(c)-(n-1)/\ell .                          \tag{4}
\]

Distinct bounded words agree at at most \(n-1\) positions because \(\ell>2H_0\). Averaging proves (4), and increasing \(\ell\) gives any desired additive mass tolerance at the stated cost. The prime and energy checks remain exact.

For example, the separate two-block inventories on \(12,23,13\) give the exact single-block inventory on \(1\), since its logarithm is one half the sum of the logarithms on \(12,13\) minus one half that on \(23\). This calculation makes no selection among the records in the overlaps. More generally, a target background and a translated mixture can give the translation law by the same formal quotient. Unknown independent transforms can be incorporated if the incidence of the transformed copies is specified. For a finite group of grade-preserving signed rotations, evaluate each measured inventory after each group transformation. Use columns indexed by a latent block and a group element. A copy rotated by \(h\) in an input read after \(g\) contributes to column \((j,gh)\). Ordinary rational row-space membership in this expanded input matrix proves (3). This uses at most a factor equal to the signed rotation group order in the number of probes. An orbit of mass \(\alpha\) contains an atom of mass at least \(\alpha/(2n)\) for the signed cyclic action.

## A blind physical word at a diffuse target grade

There is a direct readout from (3) even for overlapping physical increments. It requires neither a heavy atom nor a mismatch-count transfer. Fix any occupied target grade, and let \(S\subset[-H_0,H_0]^n\cap\mathbb Z^n\) be its set of physical words. For \(H_0\ge1\) draw independent integer weights \(t_i\) uniformly in \([1,R]\), \(R=4nH_0\). The minimum of \(\langle t,x\rangle\) over \(S\) has a unique physical minimizer with probability at least one half. To see this, fix every weight except \(t_i\). The objective minimum as a function of \(t_i\) is the lower envelope of lines whose distinct slopes are integers in \([-H_0,H_0]\). Its slope decreases, so there are at most \(2H_0\) points where two different slopes attain it. Any tie between distinct words differs in at least one coordinate. The union bound on these integral breakpoint events proves the claimed probability. This is the bounded-integer version of the isolation argument of [Mulmuley, U. Vazirani and V. Vazirani](https://ics.uci.edu/~vazirani/MVV.pdf).

For each draw take \(Q=2H_0+1\), and use (3) and one-dimensional moment inversion to compute the attained minimum \(m\) of \(\langle t,x\rangle\) and the attained extrema for the scores \(Q\langle t,x\rangle\pm x_i\). Their minima give the coordinatewise minimum and maximum of \(x_i\) on the original minimizing face by subtracting \(Qm\) with the appropriate sign. Scores are bounded in absolute value by \(QnRH_0+H_0\), so these are polynomial-size transfers. If the two agree in all coordinates, their values recover the unique actual word, verified as needed in the original lattice. Otherwise repeat. The expected number of trials is at most two, independent of the grade weight or the number of words at that grade. The trivial \(H_0=0\) input has one possible physical point. A grade defined to include nonzero words must use an inventory that actually records this restriction or verifies positivity of the physical energy.

The same construction prepares a coherent state on the trial indices and the uniquely recovered grade words with a checked flag. Starting from uniform \(t\), compute the extrema reversibly and keep a flag for equality. This flag has probability at least one half under the stated inventory hypothesis. Measuring it and reading a word gives a physical sample at the occupied grade. Extremal sampling can weight different words unequally. The success bound and the cost are independent of the target grade's fraction of the ambient records. Reading counts first permits selection of the least occupied positive grade. If the physical output is native and the target inventory covers at least one global minimum, this gives a global minimum without selecting a prior prime window. Coverage is a separate hypothesis.

There is a purely geometric version if the local transfers price extrema only. Suppose a bounded target support \(S\) at the given grade and measured local supports \(S_i\) obey the support-function identity

\[
            h_{\operatorname{conv}S}(t)=\sum_i z_i h_{\operatorname{conv}S_i}(t),
            \qquad h_P(t)=\max_{x\in P}\langle t,x\rangle.             \tag{5}
\]

For example, a Minkowski sum identity \(P+P_2=P_1\) gives \(h_P=h_{P_1}-h_{P_2}\), independent of all record multiplicities. Choose \(R\ge4n\sum_i H_i\), where each \(H_i\) bounds the absolute coordinates in \(S_i\). The same isolation proof ensures that, with probability at least one half, every local optimizer \(c_i\) is a unique physical point. Obtain these points (or test uniqueness) by local optimization as above. They are the support gradients in a neighborhood of \(t\), so the gradient of the left side of (5) is the explicitly constructed \(c=\sum_i z_i c_i\). It is an exposed vertex of \(\operatorname{conv}S\), hence belongs to the actual physical support. Fractional \(z_i\) are allowed. This proves extraction for compatible Minkowski differences when the probability law of the target is unknown. If (5) is known only locally on a specified family of directions, the same proof applies over the directions where it holds in a neighborhood and the local maxima are unique. A physically rejected candidate excludes the entire open chamber having the same local optimizing words from satisfying that local identity with the declared physical target. For a global identity (5) there is an even simpler deterministic choice when local maximization costs only polynomial in the bit length of the score. Take \(t=(1,L,\ldots,L^{n-1})\), \(L>2\max_i H_i+1\). Distinct local words have distinct scores by the leading differing digit. The score bit length is \(O(n\log L)\), so one ordinary maximizing path calculation in each local diagram returns its unique maximizing physical word. Formula (5) then returns an actual target vertex in one pass.

## A normalized physical state on a diffuse target grade

Assume that for every proposed physical prefix \(x_I=v_I\) the target mismatch count

\[
                    W_{I,v}(x)=\#\{i\in I:x_i\ne v_i\}
\]

is a sum of marks on the same latent block copies, and that each measured inventory can transfer those marks on its own copies. This holds, for example, for disjoint physical slots of arbitrary independent blocks, with overlapping collections of those slots as the measured views. A coordinate in a view is visited once and its mismatch contributes one. More generally the mark on a measured view need only equal the sum of the declared local mismatch contributions for that view. The target must see the actual physical mismatch count. This condition can fail when several latent increments contribute to the same final coordinate.

A second sufficient case allows overlapping signed increments. If each target coordinate has a known two-point alphabet \(\{a_i,b_i\}\), \(a_i<b_i\), use \(x_i-a_i\) for a pin at \(a_i\) and \(b_i-x_i\) for a pin at \(b_i\). Their sum is an affine ordinary integer score on the physical output, lies between zero and \(2nH_0\), and vanishes exactly at the requested prefix. Its linear part is additive across every decomposition. Apply (3) to that linear part and restore the known constant afterward. Thus no individual latent block needs to reveal an output digit. Any prefix condition with a polynomial-height known exposing affine score has the same consequence.

In (3) use \(\exp(wW)\) with powers through \(w^{|I|}\). Each target mismatch lies among \(0,\ldots,|I|\), so \(|I|+1\) moments suffice to invert its full histogram at every grade. In particular, the mass at zero is the **exact count or weight of this physical prefix**. A nonzero requested digit at the zero word changes some zero-grade \(w\)-coefficients, but the constant at \((v,w)=(0,0)\) is still one. No postselection or lower bound on the grade weight enters this calculation. The number of local state variables is independent of the prefix length.

For unweighted records with unique physical representations, choose successive digits proportionally to those prefix counts and obtain the physical uniform law at any occupied target grade. If representations have multiplicity, the law weights each physical word by its total representation weight. With reversibly evaluated prefix routines the same ratios give quantum rotations and the resulting amplitude of each word is the square root of its normalized weight. Use a binary encoding of the signed digits, with the last partial digit treated as an interval check in the mismatch mark. There are \(O(n\log(2+H_0))\) binary levels. Exact rational numerators and denominators have the input and transfer bit bounds above. Approximate each controlled two-way rotation in operator norm to \(\varepsilon/O(n\log(2+H_0))\), compute and uncompute its controls, and use the triangle inequality for total state error \(\varepsilon\). This prepares a state even when every individual word has exponentially small mass.

Suppose a measured view before terminal grade conditioning consists entirely of words in the original lattice, every latent factor has the zero baseline, and every combination of its factors is present through the stated cap. Varying just one factor in that view and holding all other copies at baseline shows that every affordable increment of this factor is native. Therefore a target assembled from such factors is also native, subject to the same cap and the stated rotations preserving the lattice. In contrast, conditioning a product of freely varying foreign factors on their total native checksum can destroy the product identity needed in (3). A compatible extra finite counter can be included at its actual price.

The method prices a full grade-conditioned translation law under the written independent-block decomposition. Arbitrary shared prime restrictions, high-dimensional consistency tests or pruning rules may correlate the blocks. They are included only when the displayed product identities continue to hold in the measured inventories or a separate exact transfer pays for them. The marginal upper bound (1) remains valid without this structure. Neither argument proves an inverse-quasipolynomial mass for a minimum on every input.
