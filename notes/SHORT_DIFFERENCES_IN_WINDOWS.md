# Extracting an original lattice word from a residue window

Write \(q(x)=\|x\|^2\). Let \(\pi\) be an additive observation of an ambient lattice such that a zero observation certifies membership in the lattice being searched. For the native input it is evaluation at \(\omega\) modulo \(p\), on integral coefficient vectors. A section of a window returns a physical word at a specified occupied index. The cancellation below takes place in the original congruence. The resulting word may use different coordinates and have a different auxiliary score from the words in the window. The application is homogeneous SVP.

## Either price the whole target fiber or recover a short word

Suppose \(I=\prod_{j=1}^t [0,L_j)_{\mathbb Z}\) has volume \(V\), and an index predicate accepts a set \(S\) of density at least \(\alpha>0\). At each accepted \(u\), a decoder returns a distinct physical word \(x_u\) with

\[
       \pi(x_u)=b+\sum_j g_j u_j\pmod p.
\]

All the \(g_j\) can differ. For example, each input-derived component window can use a different slope, and the physical words can be interleavings of the decoded components. The costs of the predicate, the decoder, and acquiring the representation are separate. Assume \(q\) is integer-valued, and that a uniform valid index satisfies \(2\operatorname{Var}(x_u)\le(1-\delta)(B+1)\) with a known \(\delta>0\). Variance here and below uses the physical metric.

Put \(\theta=\alpha\delta/2\). In the integer kernel of \(d\mapsto\sum_jg_jd_j\bmod p\), search for a nonzero lag satisfying

\[
                   \sum_j |d_j|/L_j\le\theta.
\]

Absolute-value auxiliary variables, a quotient for \(p\), and \(2t\) choices of a nonzero signed coordinate give bounded integer programs of dimension at most \(2t+1\). The products used to clear denominators have bit length linear in the sum of the input bit lengths. Fixed-dimensional integer programming costs \(t^{O(t)}\) times a polynomial in the written size. [Kannan](https://doi.org/10.1287/moor.12.3.415)

* **If there is no such lag**, divide each normalized coordinate interval \([0,1)\) into \(\lceil t/\theta\rceil\) equal half-open intervals. Any two indices in a cell are at normalized \(\ell_1\) distance at most \(\theta\). If they have the same syndrome, their difference would have passed the lag test. For any prescribed target, one bounded integer program per cell therefore recovers its unique index there or certifies that the cell is empty. Test the predicate and the actual physical energy at each recovered index. This prices the entire prescribed fiber of the section exactly, including a target with no affordable word.
* **If a lag exists**, join indices by the directed step \(d\) while they remain in \(I\). This partitions the full box into chains. It has \(\prod_j(L_j-|d_j|)\) edges, so the number of chains is at most \(\theta V\), by \(\prod_j(1-|d_j|/L_j)\ge1-\sum_j |d_j|/L_j\). Draw \(u\) uniformly from \(S\), then draw \(u'\) uniformly among **all valid indices on its chain**, including \(u\). The range of integers \(a\) with \(u+ad\in I\) is an interval found by integer divisions. Uniform proposals in this interval and rejection by the predicate give the required law. The mean number of proposals for the second draw is at most \(1/\alpha\): a chain \(C\) with \(s_C>0\) valid indices is chosen with probability \(s_C/|S|\), and costs \(|C|/s_C\) proposals. The first draw has the same upper bound on cost.

On the chain branch \(W=x_u-x_{u'}\) is in the original lattice. Injectivity gives \(\Pr[W=0]=\#\{\text{occupied chains}\}/|S|\le\theta/\alpha\). Conditional independence given the chain gives \(\mathbb E q(W)\le 2\operatorname{Var}(x_u)\). Consequently

\[
        \Pr[0<q(W)\le B]\ \ge\ \delta-\theta/\alpha=\delta/2 .
\]

Cap the total number of proposals for a trial at \(\lceil 8/(\alpha\delta)\rceil\). This loses at most \(\delta/4\) of the success probability. Repeating \(O(\delta^{-1}\log(1/\varepsilon))\) times gives a verified witness except with probability at most \(\varepsilon\). At \(B=\mu\) any such word is shortest. The chain branch can succeed irrespective of whether the box hits the prescribed target. Its conclusion concerns the homogeneous original problem.

For either branch the total cost, apart from representation acquisition, is bounded by \((2+t/(\alpha\delta))^{O(t)}\operatorname{poly}(S_{\rm bits},A,\log(1/\varepsilon))\), where \(A\) pays a predicate, decoding, and verification call. The bound is independent of the numerical volume and prime. For arbitrary real energy one may instead require \(2\operatorname{Var}(x_u)\le(1-\delta)B\) and extract a word of energy strictly below \(B\).

**A variance certificate from actual endpoints.** In the coefficient metric, suppose the valid words lie coordinatewise between two given vectors \(a,c\) with \(q(a),q(c)\le B\) and \(\langle a,c\rangle\ge0\). The midpoint of their coordinate box gives

\[
          2\operatorname{Var}(x_u)\le \tfrac12 q(a-c)\le B.
\]

Thus \(\delta=1/(B+1)\) works for any holes and any distribution of valid words. For disjoint component boxes the same holds whenever their squared physical widths sum to at most \(2B\). In a homogeneous ball one can choose the sign of the second endpoint before constructing an exchange window to obtain the displayed inner-product condition. The resulting window still needs a proved density and a decoder. An ambient geometric interval with no attained-word information supplies neither.

This gives the requested search-or-witness bound for every window with this explicit index representation and width certificate. A polylogarithmic number of index coordinates, inverse-quasipolynomial density and slack, and quasipolynomial decoding suffice. For a family of windows one must also pay for constructing them and prove that their union retains a minimum or that a chain branch succeeds. These costs are where the uniform tower statement remains open.

There is a deterministic alternative when a common physical ball of squared radius \(B/2\) is known and the *valid* target fiber can be enumerated with polynomial or quasipolynomial delay. Keep the first \(2n+2\) distinct words from the fiber, or all of them if the stream ends earlier, where \(n\) is the real physical dimension. If all nonzero differences cost more than \(B\), the vectors relative to the ball center have pairwise negative inner products. More generally a set of nonzero unit directions with nonpositive pairwise inner products has size at most \(2n\): its Gram matrix \(G\) has \(\operatorname{tr}(G^2)\le2\operatorname{tr}(G)\), since off-diagonal squared entries are at most their negatives and the sum of all Gram entries is nonnegative. The rank bound then follows from Cauchy–Schwarz on the eigenvalues. A word at the center contributes at most one further point. Consequently either the fiber ends within the cutoff or one pair yields \(0<q(x-y)\le B\). Test all pairs and individual energies directly. The endpoint box above fits in such a ball. For a complete index box one gets the required delay by binary-splitting integer coordinate ranges and pruning with exact target feasibility. The same construction accommodates holes given by additional linear constraints of affordable integer dimension. It requires no estimate for the density of these holes or numerical bound on \(B\). A black-box predicate on indices does not supply this delay.

The [exact lag-or-price replay](../code/experiments/window_lag_or_price.py) uses \((n,p,\omega)=(4,17,2)\) with slopes \(1,-2\) on disjoint physical blocks. At the input cap \(B=n+1\), the separated-fiber branch returns \((0,-2,1,0)\), of squared norm five. Exhaustion independently verifies the minimum afterward. At \(B=64\), a box of lengths \(17,17\) gives the lag \((-2,-1)\); after holes, the 182 valid indices occupy 48 chains. The exact zero probability is \(48/182\), and the remaining outputs all satisfy the cap. The replay substitutes direct bounded enumeration for the fixed-dimensional integer programs and checks the conditional laws with independent enumerations.

## Two differences with the same index lag

Let \(I\) be a box of \(H\) integer indices in \(t\) dimensions, and let \(S\subseteq I\) have size \(s\ge\alpha H\). Suppose distinct indices in \(S\) decode to distinct physical words \(y_i\) and

\[
  \pi(y_i)=b+\psi(i)
\]

for an additive map \(\psi\). Different indices may have the same observation. Draw \(i,j\) independently and uniformly from \(S\). Set \(h=i-j\), then draw an independent uniform ordered pair \(k,l\in S\) conditional on \(k-l=h\). Set

\[
  W=y_i-y_j-y_k+y_l.
\]

Every output satisfies \(\pi(W)=0\). Write \(D=y_i-y_j\), and let \(v\) be the mean squared distance of a uniform decoded word from its mean. Conditional independence gives

\[
  \mathbb E q(W)
    =2\mathbb E\bigl[\mathbb E(q(D)\mid h)
                 -\|\mathbb E(D\mid h)\|^2\bigr]
    \le 2\mathbb E q(D)=4v .
\]

For integral energies, fix a search cap \(B\) and a certified margin \(0<\delta<1\) with \(4v\le(1-\delta)(B+1)\). Markov's inequality gives \(\Pr[q(W)\le B]\ge\delta\). For a general real metric, the condition \(4v\le(1-\delta)B\) gives the analogous strict inequality \(q(W)<B\). A containing ball of radius \(R\) certifies \(v\le R^2\) for every section inside that ball. In an orthogonal coefficient box with coordinate widths \(d_i\), the bound \(4v\le\sum_i d_i^2\) follows by taking the box midpoint. Both tests allow a translated window.

## How often can the physical differences coincide?

Assume the physical words lie in a ball of radius \(R\) and their ambient lattice has minimum spacing at least \(\lambda>0\). Put \(m=|S-S|\) for **index** differences, and \(P_0=\Pr[W=0]\). Write \(r_h\) for the number of ordered index pairs at lag \(h\) and \(z_h\) for the number of ordered pairs of those pairs having equal physical differences. The physical additive energy \(E(Y)\) counts all quadruples of decoded words with equal differences. Since \(z_h\le r_h^2\),

\[
  s^4 P_0^2=\left(\sum_{r_h>0}z_h/r_h\right)^2
          \le m\sum_h z_h^2/r_h^2
          \le m E(Y).
\]

If \(P_0\ge\delta/2\), then \(E(Y)\ge s^3/L\), where \(L=4m/(s\delta^2)\). The Balog–Szemerédi–Gowers theorem supplies \(A\subseteq Y\) of size at least \(s/L^{O(1)}\) with \(|A-A|\le L^{O(1)}|A|\). Plünnecke's inequality gives \(|A+A|\le (|A-A|/|A|)^2|A|\), by taking the base set \(-A\) and the summand \(A\). Weak polynomial Freiman–Ruzsa in the torsion-free lattice then supplies an affine flat of dimension \(O(\log(2L))\) containing at least \(s/(2L)^{O(1)}\) physical words. Identify the lattice with \(\mathbb Z^d\) by any basis for this step. The rank bound transfers back to the physical Euclidean space. [Reiher and Schoen, energy form of BSG](https://arxiv.org/abs/2308.10245) · [Gowers, Green, Manners and Tao, Theorem 1.3](https://annals.math.princeton.edu/2025/201-2/p05)

Packing disjoint balls of radius \(\lambda/2\) **inside that flat** bounds the number of points there by \((1+2R/\lambda)^{O(\log(2L))}\). Thus for an absolute constant \(C\),

\[
   P_0\ge\delta/2
   \quad\Longrightarrow\quad
   s\le \exp\!\left[C\log(2L)\log(2+R/\lambda)\right].
\]

The box satisfies \(m\le 2^t H\), so one may use \(L=4\cdot2^t/(\alpha\delta^2)\). A larger window than this bound yields \(0<q(W)\le B\) with probability at least \(\delta/2\). When the size bound holds, scanning the box itself costs at most \(s/\alpha\) membership tests. This lists the section. Additional lifts of a given index require their own pricing, unless the section already preserves the objective in each fiber. For an integral coefficient lattice, numerical \(B,R\le\mathrm{poly}(n)\), polylogarithmic \(t\), and inverse-quasipolynomial \(\alpha,\delta\), both alternatives take quasipolynomial time given quasipolynomial membership and decoding cost. At higher numerical heights the displayed ratio \(R/\lambda\) remains part of the bound.

**Sampling cost.** Obtain \(i,j\) by rejection in \(I\). Given \(h\), sample \(k\) in \(I\cap(I+h)\) and accept when \(k,k-h\in S\). The intersection is another explicit box. If \(r_I(h)\) is its size, the mean number of conditional proposals is

\[
   \sum_{h:r_h>0}\frac{r_h}{s^2}\frac{r_I(h)}{r_h}
   \le H^2/s^2\le\alpha^{-2}.
\]

Capping the *whole trial* at \(O(\alpha^{-2}/\delta)\) proposals loses at most \(\delta/4\) in success probability, by Markov's inequality including the initial two draws. Repeating \(O(\delta^{-1}\log(1/\varepsilon))\) times gives error at most \(\varepsilon\) in the large-window alternative. Every accepted witness is checked exactly. No pair is selected by waiting for two independent observations to agree modulo \(p\).

## A deterministic test with only logarithmically many probes

At a smaller radius the section need only answer along an addition chain. Suppose the words used are in a ball of radius \(R\) with \(16R^2\le B\). In a one-dimensional progression consider indices from zero to \(M\), with \(M>2R/\lambda\) and \(y_1\ne y_0\). Build \(M\) from 1 by doubling and adding 1 according to its binary expansion. At each addition \(u+v=w\), request the indicated words and test

\[
             y_u+y_v-y_0-y_w .
\]

It lies in the kernel with squared norm at most \(16R^2\). If every test is zero, induction gives \(y_M-y_0=M(y_1-y_0)\), of length at least \(M\lambda>2R\), impossible. Thus successful decoding at those \(O(\log M)\) indices guarantees a witness. A failed decoding request leaves this test inconclusive. It does not exclude a shortest word elsewhere. In several index dimensions the same test applies on any known long index line.

## Input acquisition and its limit

The capped arc learner returns actual prefix and suffix paths when its certificate overflows. A pair of completed paths supplies score/energy-preserving slot exchanges. When their scaled positive residue steps form a complete subset-sum interval, the usual greedy backtracking supplies the section, with written cost polynomial in the number of steps and the bit length of the chosen index. The four-word test also works on an interval that misses zero altogether. The energy test is performed in the original coordinates after subtraction. [Exchange and interval decoder](../code/experiments/overflow_word_exchange.py)

### Choosing the position and width of a subwindow

For the complete greedy sections just described, the following acquisition result searches all contiguous subwindows for a short-lag witness with a specified success margin. Give the \(j\)-th residue step positive integer size \(b_j\), physical move \(m_j\), and write \(s_j=\sum_{i\le j} b_i\). The greedy decoder keeps the previous word when the requested index is at most \(s_{j-1}\). Its entire ordered word sequence is consequently the concatenation of the previous sequence and its **last \(b_j\) entries translated by \(m_j\)**. This follows by subtracting \(b_j\) from each index in \([s_{j-1}+1,s_j]\).

Store the sequence in a shared binary tree supporting immutable split, join, and a common physical translation. The \(j\)-th join increases depth by at most one. Extracting a suffix copies only its boundary path, so \(k\) joins require \(O(k^2)\) nodes. Earlier subtrees are shared. At a node store the triple \((N,\sum x,\sum q(x))\). Translation by \(a\) adds \(Na\) to the second entry and \(2\langle a,\sum x\rangle+Nq(a)\) to the third, using the old sum. These summaries give exact variances of prescribed intervals in time polynomial in the description and index bit lengths.

Every interval of length at least two crosses the child boundary of the lowest common ancestor of its endpoints in the expanded sequence. It consists of a suffix of the left child and a prefix of the right child. Different occurrences of that node give the same data up to common translation. For each distinct reachable node try suffix and prefix lengths on a geometric grid rounded downward, including all lengths up to \(\lceil 2/\epsilon\rceil\), so every legal positive length \(a\) retains a trial in \([(1-\epsilon)a,a]\). There are \(O(\epsilon^{-1}\log(2+s_j))\) trial lengths per side. Include singletons. Store one actual occurrence for each node so that every chosen interval has a working decoder.

Every unknown contiguous interval therefore has a tried translated subinterval of relative length at least \(1-\epsilon\) and variance at most \(v/(1-\epsilon)\). For the variance claim, center the smaller interval at the mean of the larger one before discarding the removed terms. Suppose \(t\) disjoint physical sections have unknown complete subwindows of lengths \(\ell_j\) and variances \(v_j\), with a nonzero congruence-preserving lag \(d\) satisfying

\[
    \frac{2\sum_j v_j}{B+1}+\sum_j\frac{|d_j|}{\ell_j}\ \le\ 1-\gamma .
\]

Try all products of grid choices with \(\epsilon\le\gamma/2\). For each, minimize the normalized length of a nonzero congruence-preserving lag by fixed-dimensional integer programming. Both sums in the display increase by a factor of at most \(1/(1-\epsilon)\) on the promised product, even before optimizing the lag. The chain calculation above then gives a physical witness with probability at least \(\gamma/2\) per trial on that product. A translated copy works at any position because the *differences* of decoded words are the same. Translating a window can change whether its individual words meet a prescribed syndrome. The grid result is for the witness branch.

If each section has \(k\) moves and total length at most \(L\), this search costs \(\big(\operatorname{poly}(k,\log(2+L),1/\gamma)\big)^{O(t)} t^{O(t)}\) times polynomial written costs and a confidence factor. It selects the subwindow positions, widths and lag from the given moves. The remaining existence condition concerns the moves an input produces and the margin on at least one product. Choosing a short interval by numerical bisection alone would not prove that condition.

The verifier checks all 2,258 intervals of three finite sequences against direct decoding and evaluates the exact variances of a \(2^{70}\)-word sequence and its upper half without expansion. On its native degree-eight sequence, four substitutions by canonical copies change the absolute syndrome while preserving every physical difference. [Subwindow verification](../code/experiments/greedy_window_variance.py)

The replay saves the cheapest nonzero response when its energy exceeds its source shell, and tests it at each successive output cap. On \((n,p,\omega)=(8,97,8)\) a source shell at energy three produces \((-1,-1,0,1,0,1,0,0)\), accepted at cap four. It tried 600 path pairs, 236 windows and 6,984 quadruples. On \((8,337,191)\) a source shell at energy four produces \((0,-2,1,0,0,1,0,0)\), accepted at cap six, after 144 path pairs, 36 windows and 684 quadruples. The three words in each successful window have nonzero residues. Their middle word doubled minus the two end words gives the output up to sign. The four-word law returns it up to sign with probability \(2/9\) and zero otherwise. A separate original-lattice search verifies both minima afterward. Keeping the output cap distinct from the source energy is necessary for both of these discoveries. [Exact replay](../code/experiments/window_difference_sampling.py)

There are genuine native block states for which an exhaustive cover by dense windows exceeds the budget. For example, take all binary words of weight \(k\) on a fixed block with \(m\) coordinates, where \(8k<\mu\). Their residues are distinct. Three such words at residues in arithmetic progression satisfy \(\pi(a-2b+c)=0\), while \(q(a-2b+c)\le8k\) by expanding the squares and using nonnegativity. This forces \(a+c=2b\), and binary coordinates force \(a=b=c\). More generally, in any subset of this state we can take \(R=\sqrt k\) and \(B=\mu-1\) with constant margin. A dense box in that state has the displayed size bound, because a nonzero native output below \(\mu\) is impossible. On native families with \(\mu=\Omega(n)\), \(m=\Theta(n)\) and a sufficiently small linear \(k\), the state has \(\binom{m}{k}=\exp(\Omega(n))\) words. This argument concerns exhaustive covers of that state by sections taking values in it. Finding only the component of one actual minimum, optimizing on a larger language, or using a different input-derived cut still requires a selection argument. [Native family](ROTATION_WINDOW_SELECTION.md)

For complete exchange runs the coordinatewise change between their two physical endpoints gives a deterministic whole-run bound at every cap. The same proof supplies an input-based group cover, and integer carry constraints can price many separated groups together. [Complete exchange runs](COMPLETE_EXCHANGE_RUNS.md)
