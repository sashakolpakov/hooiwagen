# A deterministic bound for complete runs of exchange moves

Consider the native kernel \(P=\{x\in\mathbb Z^n:\pi(x)=0\}\), where \(\pi(x)=\sum_i x_i\omega^i\bmod p\), and write \(q(x)=\|x\|^2\). Start with two actual endpoints \(x,y\) of energy at most \(B\ge1\). An exchange move \(m_i\) is the physical change made by one block of the signed slot construction. Every subset of the blocks can be exchanged while keeping the resulting word in the ball of squared radius \(B\). Removing a slot present only in \(x\), or inserting one present only in \(y\), moves that coordinate toward \(y\). Thus before any changes of orientation the moves are coordinatewise conformal to \(y-x\). Padding has zero physical step. In particular, on any selected subcollection and after any per-move reversals,

\[
 D=\sum_i |m_i|\ \le\ |y-x|\quad\text{coordinatewise},\qquad \|D\|^2\le4B .
\]

Reversing a move means adding its old value to the common starting point and negating the move. The possible physical words are preserved. These hypotheses can also be checked for other supplied move families. [Endpoint and slot construction](SIGNED_ENDPOINT_EXCHANGE.md)

**Complete-run theorem.** Choose a nonzero scale \(g\bmod p\), orient the nonzero-residue moves, and take positive integer steps \(b_i\equiv g\pi(m_i)\pmod p\). Suppose they are ordered so that \(b_i\le1+\sum_{h<i}b_h\). Let \(L=1+\sum b_i\). In deterministic time \(\exp((\log(2+B))^{O(1)})\) times polynomial written costs, the procedure achieves one of the following outcomes.

* Return an actual \(0\ne f\in P\) with \(q(f)\le B\).
* Bound the entire numerical length \(L\) by \(\exp((\log(2+B))^{O(1)})\).
* Establish the same bound for \(p\), in which case the original residue DP decides the cap within the budget.

This holds for **every** complete run from these endpoints, even when the physical variance of its full decoder exceeds the variance threshold in the earlier window test. At the true first shell every returned witness is shortest. On the native input the relevant caps are polynomial in \(n\). For large-height metrics the numerical dependence on \(B\) must be kept.

## Proof

Assign \(w_i=\langle |m_i|,D\rangle\), so \(\sum_i w_i\le4B\). Isolate each move with \(w_i>B/4\) as a singleton. On each remaining consecutive segment, pack successive moves greedily into groups of total charge at most \(B/4\). There are at most 15 heavy moves. Within each light segment two successive groups have combined charge greater than \(B/4\). Thus the number of groups has an absolute bound. A heavy step grows the previous length by a factor of at most two by completeness.

Consider a light group. Let \(S\) be the sum of the steps preceding it and \(S'\) the sum through its end. Inductively \(S+1\) is already affordable. For any \(1\le H\le\min(p,S'+1)\), greedy subset decoding is available at every full-prefix index \(j\in[0,H)\). The part chosen in the new group has step sum \(k=j-r\), with \(0\le r\le S\). Thus

\[
  0\le k<H,\qquad
  |\{k:j\in[0,H)\}|\ \ge\ H/(S+1).
\]

Build the set \(A\) containing one physical new-group sum \(z_k\) for each distinct \(k\). Its elements are distinct because their residues, multiplied by \(g\), are \(k\bmod p\). Even without scanning all \(j\), an individual key can be tested by trying \(j=k+r<H\) for \(0\le r\le S\) and running the decoder. The density bound is on the index interval of length \(H\).

The physical coordinate widths of \(A\) are bounded by \(D_G=\sum_{i\in G}|m_i|\). Its squared diameter is at most

\[
 \|D_G\|^2\le\langle D_G,D\rangle\le B/4 .
\]

For each ordered pair \(k,l\) store the first physical difference \(z_k-z_l\) at the signed integer lag \(k-l\). If a later pair gives a different difference at the same lag, subtraction gives a nonzero native word. Its length is at most \(2\|D_G\|\), so its energy is at most \(B\). All checks are exact.

If that search misses, \(|A-A|\le2H-1\le2(S+1)|A|\). The sumset form of Plünnecke's inequality applied with base \(-A\) gives \(|A+A|\le[2(S+1)]^2|A|\). The torsion-free weak polynomial Freiman–Ruzsa theorem then gives an affine flat of dimension \(O(\log(S+2))\) containing at least \(|A|/(S+2)^{O(1)}\) of these distinct integral points. In that flat they are unit-separated, and their physical diameter is at most \(\sqrt B/2\). Packing balls of radius \(1/2\) in the flat and using \(H\le(S+1)|A|\) yields

\[
                 \log H\le C\log(S+2)\log(B+2)
\]

for an absolute \(C\). The flat is used only in the proof of the stopping bound. [Gowers, Green, Manners and Tao, Theorem 1.3](https://annals.math.princeton.edu/2025/201-2/p05)

Double \(H\) from one, clipping the last stage at \(\min(p,S'+1)\), and perform the pair test at each stage. The first successful stage costs at most polynomially more than the last unsuccessful one. If the clipped stage is unsuccessful, either \(p\) is affordable or the bound applies to the new \(S'+1\). No constants from the additive theorem have to be computed by the program. Each stage uses at most \(H\) greedy decodes and \(H^2\) pair operations. Starting with \(S=0\), the logarithm of the length can grow by at most \(O(\log(B+2))\) as a multiplicative factor at each light group. The number of groups is absolute. This proves the three outcomes and the deterministic cost. The \(\operatorname{poly}(p,n,B)\) fallback uses the native residue DP and an explicit nonzero flag. [Native residue DP](NATIVE_TARGET_SELECTION.md)

## Finding a hidden grouping with independent scales

Let \(k\) be the number of supplied moves. For each nonzero move residue \(r\) use the pivot scale \(r^{-1}\). At that scale center and orient every nonzero residue to have a positive step at most \(p/2\), sort, and take the maximal complete prefix before the first gap. Charge the run theorem at each pivot. On continuing, all these prefixes have affordable total step sums.

Every subset that is complete under a common *centered* unit scale belongs to one of the acquired prefixes. Its first step has size one and therefore fixes the scale up to sign as the inverse of one of its residues. In the sorted full list, each extra step before the next subset step is small enough to fit the length already reached on the subset. Ties can be included consecutively.

If the nonzero moves admit a cover by \(t\) such groups, greedy set cover on the at most \(k\) acquired prefixes uses at most \(t(1+\log k)\) of them. Every move belongs at least to its own pivot prefix. Assign each covered move to just one chosen group, orient it there, and apply all reversals to the common physical base. A group may now have holes, but its total step sum is still bounded by the length of its acquired prefix. Run an ordinary subset DP on that integer height. For each attained height store the least and greatest partial sum in each physical coordinate and pointers realizing the extrema. Treat zero-residue moves together as one group with a single height and the same extrema calculation.

Enumerate the heights across groups. A tuple fixes the original residue exactly, by multiplying each height by its group's inverse scale and adding the common base residue. For a zero-residue tuple, check each physical coordinate's total extrema, assembling the independently stored stand-ins with their base. Some coordinate has a nonzero extremum precisely when some physical lift of the tuple is nonzero. Every such assembly is a permitted subset of the original conformal moves, so it satisfies the original ball bound. This is a complete bounded-feasibility search on those moves. At \(B=\mu(P)\) it suffices to acquire any nonzero result.

The number of height tuples examined is at most \(\exp\{O(t(1+\log k))(\log(B+2))^{O(1)}\}\). Processing the move list and parent data adds polynomial written costs. Thus a polylogarithmic group-cover number gives quasipolynomial search over **all** subset combinations, with the groups, pivots, holes and physical representatives computed from the input moves.

## Pricing many gaps at one input scale

At a fixed scale even a linear number of separated groups can be affordable. Orient and sort the centered steps \(0<b_1\le\cdots\le b_k<p/2\). Write \(c\) for the desired scaled residue after subtracting the oriented base. All possible exact totals are \(T\equiv c\bmod p\) between zero and \(\sum b_i\). There are at most \(1+k/2\) totals.

For a cut after step \(i\), let \(U_i,V_i\) be the sums of the weights before and after the cut, counting \(b_i\) on the left. Let \(G_i,H_i\) be the corresponding gcds. Every attainable prefix height \(h\) that can finish at \(T\) satisfies

\[
 \max(0,T-V_i)\le h\le\min(U_i,T),\qquad
 G_i\mid h,\qquad H_i\mid T-h .
\]

The Chinese remainder theorem lists these heights at spacing \(\operatorname{lcm}(G_i,H_i)\) if the congruences are consistent. The number at an internal cut is at most

\[
 W_i=1+\left\lfloor{\min(U_i,V_i)\over\operatorname{lcm}(G_i,H_i)}\right\rfloor .
\]

The empty and full cuts each have one candidate. To find a partition with width cap \(W\) and group-length cap \(M\), make a directed edge from cut \(i\) to cut \(j>i\) when the steps between them divided by \(b_{i+1}\) are integral, form a complete run, and have normalized sum at most \(M\). Require \(W_j\le W\). An acyclic reachability calculation on \(k+1\) cuts finds such a partition whenever one exists. It uses only integer weights and gcds. The exact count at each target \(T\) can also replace \(W_j\) in a target-specific partition. The normalized run has scale \(g/b_{i+1}\bmod p\). On conformal input the complete-run theorem can therefore bound any proposed normalized run or return its physical witness.

Compute each group's table of physically attained lifts at its normalized heights. For each exact \(T\), propagate forward only at the listed heights of the retained cuts. A transition looks up the previous height after subtracting the candidate group's actual height. Keeping two distinct physical lifts when available is sufficient throughout. Translating two different partial lifts by a common continuation preserves their distinction. At a final native height, two distinct lifts include a nonzero one. If there is exactly one lift, test it directly. Zero-step moves enter through the base table.

For \(s\) groups the number of transition probes per \(T\) is at most \(\sum_{j=1}^s W_{\mathrm{end}(j)}(1+L_j)\), with \(L_j\) the normalized sum of group \(j\). Group-table construction is polynomial in \(k,n,M\). This gives a quasipolynomial test for the entire family whenever \(M,W\) are quasipolynomial at a tried scale, independently of the number of groups. It explains how an arithmetic restriction on the remaining suffix can make a long run of gaps affordable. Finding such a scale on every minimum-containing family remains open.

## Why the group count is still an assumption at the minimum

Take a native shortest word \(f\), with support \(T\) and magnitudes \(a_i=|f_i|>0\) there. Consider the coordinate sign-flip cube on exactly these magnitudes. Any native sign word \(h\) differing from \(f\) on a proper nonempty set would give the nonzero proper subword \((f-h)/2\) in the odd-index lattice \(P\), of smaller energy. Hence the only native signs are \(f\) and \(-f\). If \(|T|\ge2\), choose opposite foreign endpoints of the cube. Flipping each entire signed coordinate separately is a valid cost-preserving block exchange, and the whole cube lies on the original minimum shell.

For almost all split primes in the native interval \([2^{n/4},2^{1+n/4})\), the residues of these moves have no pair with ratio in \(\{\pm1,\pm2\}\) in either order. Indeed \(\mu(P)\le n\) for sufficiently large \(n\) by a collision of binary coefficient vectors. An exceptional ratio at different support sites forces \(p\) to divide the norm of one of the nonzero binomials

\[
                 a X^d \ \pm c b,\qquad
     1\le a,b\le\sqrt n,\quad 0<d<n,\quad c\in\{1,2\},
\]

evaluated at a primitive \(2n\)-th root over the rationals. These algebraic integers are nonzero because \(X^d\) is nonreal there. There are polynomially many binomials, and each norm has \(O(n\log n)\) bits, hence only \(O(\log n)\) prime divisors as large as \(2^{n/4}\). This excludes only polynomially many primes, uniformly in the chosen residue root and magnitudes. On the same family all minima have support greater than \(n/128\) for almost all such primes. [Native support and prime count](FOURIER_SHELL_SELECTION.md)

At any pivot the first step is one. A second step of a complete chain would have to be one or two. Thus all acquired groups are singletons and the minimum group-cover count in this supplied cube exceeds \(n/128\). This example even grants the correct physical magnitudes. It tests the grouping rule on explicitly permitted individual-coordinate exchanges. The unrestricted proof still requires a construction of suitable endpoints or a joint search across the gaps with a quasipolynomial total cost.

There is an exact count that identifies where target information must enter. If two sign words on these magnitudes have the same residue, half their difference is a native subword of \(f\) in absolute values. Its energy is strictly less than \(\mu(P)\) unless all signs differ. In the latter case the two words are antipodes and their shared residue is zero. Hence the full sign map occupies \(2^{|T|}-1\) residues, and every proper prefix of \(j\) signs occupies exactly \(2^j\), in every order. An exhaustive representation by height tuples that determine the residue must account for this many values. A target-specific carry search can discard prefixes using suffix constraints. The count gives no lower bound on its surviving width.

### What a small carry width would reveal

There is a stronger necessary condition specifically for the sorted CRT procedure above, even when it uses the exact winning total. Put \(R=\lfloor 2^{n/16}\rfloor\). Exclude primes at which the ratio of two distinct move residues can equal \(\pm u/v\) with \(1\le u,v\le R\). The same binomial argument now uses norms of \(v a X^d\pm u b\). There are \(R^2\operatorname{poly}(n)\) choices, and each nonzero norm has \(O(n^2)\) bits. The exceptional count is \(2^{n/8}\operatorname{poly}(n)\), negligible compared with the number of split primes in the native interval. Off the exceptional set the rational ratios of any two centered positive heights, at **every** multiplier, have height greater than \(R\) after reduction. In particular every normalized complete block in the sorted procedure is a singleton.

Let \(I\subseteq\{1,\ldots,k\}\) be the subset giving one winning sign assignment after orientation at some multiplier, \(T_*=\sum_{i\in I} b_i\), and \(S=\sum_{i=1}^k b_i\). Put \(r=\min(\max I,\max I^c)\), with empty maximum zero. Write \(W\) for the largest number of candidate heights in any exact CRT progression at this one total, before checking their attainability. The result is

\[
 r\le 1+2\left\lfloor\frac{\log(p/2)}{\log(R/(W+1))}\right\rfloor\qquad (R>W+1).
\]

Indeed at cut \(2\le i\le r\) the admissible interval has length \(\min(U_i,V_i,T_*,S-T_*)\ge b_i\). It contains a true prefix and has period \(\operatorname{lcm}(G_i,H_i)\). Therefore \(b_i<(W+1)\operatorname{lcm}(G_i,H_i)\). Both \(b_{i-1}\) and \(b_i\) are divisible by \(\operatorname{lcm}(G_i,H_{i-2})\), where \(H_0\) is the gcd of all steps. Their reduced ratio has height greater than \(R\). Dividing the two lcms and using \(H_{i-2}\mid H_i\) gives

\[
 \frac{H_i}{H_{i-2}}>\frac{R}{W+1}.
\]

Multiplying over the even \(i\le r\) bounds \((R/(W+1))^{\lfloor r/2\rfloor}\) by \(p/2\), which gives the claim. For quasipolynomial \(W\) one has \(r\le9\) for all sufficiently large \(n\). Thus if a winning multiplier of that width is acquired, all positions after the nine smallest heights have the same selected/unselected bit. Both choices for that bit and the choices at the first nine positions can be tested directly against the input congruence. For these primes the assertion that some input-chosen centered scale makes this search cheap would therefore require an arithmetic method for predicting nearly the entire winning sign pattern. The argument allows a different result for other orders, extra filters that skip the raw CRT progressions, or a different representation of the constraint.

The success probability of uniform multiplier sampling has an explicit upper bound. Fix one actual sign solution and include the factor two for whole-coordinate flips in \(v_j=2 f_j\omega^j\bmod p\). Delete one support position. On the remaining \(m=k-1\) positions, every nontrivial signed subset sum of the \(v_j\) is nonzero. A zero sum after division by two would be a nonzero native word of energy less than \(\mu(P)\). The same property holds for the \(2v_j\).

For uniform \(g\in\mathbb F_p\), put \(\theta_j=2\pi g v_j/p\). Both \(\sum_j\sin\theta_j\) and \(\sum_j\cos(2\theta_j)\) have moment-generating function at \(\lambda\ge0\) bounded by \((\cosh\lambda)^m\). Indeed convexity gives \(\exp(\lambda u)\le\cosh\lambda+u\sinh\lambda\) on \([-1,1]\). Expand the product of these nonnegative upper bounds. Every nonconstant multilinear term averages to zero by the signed-subset property. The same estimate applies with all \(v_j\) negated.

For each matching sign, \(u=\sin\theta_j\) is nonnegative and \(\sin\theta_j+\tfrac12\cos(2\theta_j)=\tfrac12+u-u^2\ge\tfrac12\). On a mismatch the expression is at least \(-3/2\). Thus with at most \(a<m/4\) exceptions one of the two sums is at least \((m-4a)/3\). The exponential-moment bound, followed by a union over the two sums and the two global signs, gives

\[
 \Pr_{g\in\mathbb F_p^\times}[\text{at most }a\text{ sign exceptions up to reversal}]
 \le \frac{4p}{p-1}\exp\!\left(-\frac{(m-4a)^2}{18m}\right).
\]

For \(a=9\) and linear support this is exponentially small. It bounds the fraction of scales that can have a cheap exact winning frontier in this representation, even when all magnitudes are supplied. A directed search using the input prime can have a different distribution.

## Exact replays

The charge partition, clipped doubling, physical difference test and original residue DP are executable. At \((n,p,\omega)=(4,17,2)\), endpoints \(0,(1,1,1,1)\) and cap \(16\), the equal-lag test returns \((2,-1,0,0)\) at window length four. Independent enumeration gives minimum five. Other controls exercise both outcomes of the residue DP. All 58 distinct complete runs from the degree-eight capped arc replay had affordable full length. [Complete-run replay](../code/experiments/complete_exchange_runs.py)

The group-cover DP was compared to exhaustive subset exchange on 184 families. The carry search was compared to 338 exhaustive residue queries. In a separate synthetic radix example with \(2^{236}\) move subsets, it used 41 groups, a maximum of two candidate heights per cut and 477 height probes to recover a word of exact height \(p+1\) at residue one. This last example tests the carry recurrence at a large modulus. [Endpoint and cover checks](../code/experiments/window_tail_layers.py) and [carry-frontier checks](../code/experiments/window_carry_frontiers.py)

For the binary carry search, one can now generate scales from the original check when the unresolved contributions of an occupied support have low rank. A second search extracts native vectors implied by short mixed-radix windows without constructing the schedule. [Scale acquisition and tensor bounds](ACTIVE_CARRY_SEARCH.md)
