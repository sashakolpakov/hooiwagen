# Cutting the other half after an unsuccessful conditional minimum

Fix an original energy cap \(B\). In a compatible pair of boundary classes, write a physical record as \((x,y)\). The body \(x\) has a finite transfer with a unique parse. Its true cost with the other part held fixed is
\[
 F(x,y)=g(y)+a(x)+\langle b(x),y\rangle .
\]
The last two terms are sums of transition costs on the parse. Costs may depend on the boundary classes. Charge every boundary class, construction of the transfer and price of its transitions. If either part may be zero, separate their zero flags so all admissible pairs satisfy the original nonzero rule. Suppose completing a specified \(x\) over its actual opposite part can produce a verified pair through \(B\) or a certified lower bound \(L(x)>B\). A lower-field affine solve or a previously priced window can supply that operation. An undecided solve has to be charged and reported.

**One failed completion gives cuts on the actual unknown \(y\).** Choose any rational trial price \(\theta\). In each state \(s\) minimize the body cost at \(\theta\), retaining one actual representative. Write \(V_s(y)\) for its affine cost at a variable \(y\). For transition \(e\) out of \(s\), with local cost \(c_e(y)\) and children \(s_j\), form
\[
 r_e(y)=V_s(y)-c_e(y)-\sum_j V_{s_j}(y).
\]
Every \(r_e(\theta)\) is nonpositive. For every complete parse of \(x\), summing the residuals over its transitions gives exactly \(V_{\rm root}(y)-a(x)-\langle b(x),y\rangle\). Price the root representative over the full legal opposite part. If this proves a lower bound \(B+D\) with \(D>0\), then for every affordable pair the sum of residuals on its parse is at least \(D\). This compares the failed completion with the original energy of the same \(y\) throughout the parse.

Choose rational thresholds \(t_e\). A maximum transfer on the same tree computes the maximum over complete parses of \(\sum t_e\). If this maximum is strictly below \(D\), every affordable \(y\) obeys \(r_e(y)>t_e\) for at least one transition. This gives a union of explicit rational halfspaces, including transitions in states the root representative did not use. Using only its own transitions can miss competitors. With a single transition choice per whole word use the stronger non-strict threshold \(r_e(y)\ge D\) directly. No opposite label was used to obtain the cuts.

## A total price from the movement forced by the cuts

Let \(M\) be a rational positive metric on prices. Obtain an ellipsoid \(\|y-\theta_0\|_M^2\le R^2\) for affordable original pairs, for example from the Schur complement under real relaxation. For each transition put \(a_e=\nabla r_e\) and take a rational \(h_e\ge\|a_e\|_{M^{-1}}\), zero for a zero normal. Fix a rational step \(\rho>0\). In the maximum transfer use
\[
                 t_e=r_e(\theta)+\rho h_e .
\]
If the maximum is below \(D\), a surviving \(y\) satisfies \(a_e^t(y-\theta)>\rho h_e\) for some nonzero normal. For each possible such transition replace \(\theta\) by
\[
        \theta'=\theta+\frac{\rho h_e}{a_e^t M^{-1}a_e}M^{-1}a_e.
\]
This is the projection onto the boundary of the corresponding halfspace. There \(\|y-\theta'\|_M^2\le\|y-\theta\|_M^2-\|\theta'-\theta\|_M^2\), and the decrease is at least \(\rho^2\). Store the actual squared movement. Delete a branch when the sum of movements exceeds \(R^2\). Its previous halfspaces and original affine restrictions can delete more branches. The trial price need not be a lattice point.

With at most \(T\) transitions per trial, if this test succeeds at every failed node until resolution, the entire search takes at most \((T+1)^{O(1+R^2/\rho^2)}\) trials. This includes unsuccessful cuts and exact completions. Rational bit sizes are polynomial in the input and charged depth for bounded-bit records and a fixed polynomial-bit metric: use dyadic upper bounds for the norms and add the rational projection increments. A successful pair answers the threshold. If every branch is eliminated, no affordable pair exists. A node failing the maximum-transfer test remains open. Steps may vary; the telescoping squared-movement sum uses the same metric along a path.

For one-sided preparation, cap the depth and choose a transition uniformly at each proved disjunction, allowing failure as an outcome. If a shortest word follows a fully priced path of \(k\) cuts through its own energy, the probability of a shortest completion is at least \(T^{-k}\). Costs on other paths must obey the same resource cutoff. A negative decision on all smaller caps still requires completeness there. The price dimension does not occur in the exponent of this search.

## Eliminating a small price space outright

If all exterior dependence is affine in \(k\) scalar prices, a different guarantee applies. Suppose the body minimum uses \(h\) parallel rounds with at most \(T\) explicit affine comparisons per round after fixing previous outcomes. A balanced bounded-interface minimum transfer is an example. On each existing price cell insert all the next round's hyperplanes at once. There are at most \((T+1)^{O(k)}\) faces per cell, found by rational linear feasibility, including ties and lower-dimensional faces. After \(h\) rounds the price list costs \((T+1)^{O(kh)}\) times polynomial bit work. Complete the retained root word from each cell in the original opposite problem, over the entire legal domain for its keys. At the unknown optimum's price all tied body choices give the same original cost for that exterior. Consequently at least one completed word reaches the global minimum. The exterior may have high dimension if it acts on the body through these \(k\) prices. The parallel comparison construction for a different selection problem is given in [Continuous window endpoints](CONTINUOUS_WINDOW_ENDPOINTS.md). [Hyperplane arrangement complexity](https://epubs.siam.org/doi/10.1137/0215024)

When the exterior is itself a \(k\)-dimensional integer affine lattice and \(g\) is a positive quadratic, the full minimum shell can be prepared. On each disjoint relatively open cell, the minimum value for fixed \(y\) is \(g(y)+V_{\rm root}(y)\), and all minimizing transition ties are constant there. Minimize this rational quadratic over the actual exterior lattice in the cell, clearing strict inequalities on its rational grid. Fixed-dimensional convex integer optimization costs \(2^{O(k^2)}\operatorname{poly}(S)\) per cell. There are at most \(2^k\) minimizing exterior points in each convex cell, since two equal modulo twice the direction lattice would have a strictly improving feasible midpoint. List ties by coordinate bisection. The transfer counts and unranks all compatible body completions for each retained exterior, and the cells partition the exterior. This conclusion assumes all other exterior restrictions are linear or priced convex constraints. For a generally priced exterior, only the preceding witness conclusion is used.

At a native split with a modulus-\(p\) check, the shared residue still enters the interface whenever the two parts can be combined only at that residue. Low real cross rank alone gives no price for this compatibility condition. Working with native seed words or independent coordinates of the original lattice gives an honest product domain. The open all-input question is whether a failed preparation always gives sufficient cumulative movement or leads to an affordable lower-field call.

## A dense interaction with an unknown sign-definite completion

Suppose the body's original energy on a finite native transfer is \(G(z)=a(z)-(Cz)^t A(Cz)\), where \(a\) is additive on the transfer, \(A\) is positive definite and \(C\) has \(k\) rows. A physical optimum with \(s=Cz\) minimizes \(a(z')-2s^t A C z'\). Indeed the difference of these linear-price objectives is
\[
                   G(z')-G(z)+(Cz'-s)^t A(Cz'-s).
\]
At the true minimum all tied responses have precisely the same \(s\) and the same original energy. Thus the parallel price sweep obtains every minimizing summary \(s\). Rerun the counted transfer at \(2As\) for each distinct winning \(s\). The minimizing sets for distinct \(s\) are disjoint, so these counts give a uniform index for every original minimum. This method does not list the energy levels or count the auxiliary ball.

The correction may be unknown. In integer coordinates partitioned into groups of size at most \(b\), look for a positive semidefinite \(H\) of rank at most \(k\) with cross-group entries \(H_{ij}=-G_{ij}\). Then \(a(z)=z^t(G+H)z\) is additive over the groups. Try a pivot set \(I\) of size \(r\le k\), including the zero-rank case. Put \(D=H_{II}\), require \(D\succ0\), and write \(u_j=H_{Ij}\). The entries of \(u_j\) are prescribed except in groups meeting \(I\), which contain at most \(br\) coordinates in total. Introduce these missing entries and the unknown entries in \(D\), enforce symmetry and require \(u_i=D e_i\) for pivot columns. For every cross-group pair impose
\[
                 u_i^t\operatorname{adj}(D)u_j=-G_{ij}\det D .
\]
A solution gives \(H_{ij}=u_i^tD^{-1}u_j\) for all pairs. Conversely every rank-\(r\) solution has a positive definite principal pivot. There are \(O(br^2)\) real unknowns and polynomially many constraints of degree \(O(r+1)\), including the leading minors of \(D\). Real algebraic feasibility and sample-point construction in this number of variables cost \((2+D_{\rm phys}k)^{\operatorname{poly}(bk)}\) times polynomial in the input heights, including the pivot trials. One can use an exact real algebraic sample even when there is no rational completion. All comparisons and linear arrangements then use its ordered number field, whose degree and sign costs are included. This gives quasipolynomial acquisition and state preparation for polylogarithmic \(b,k,h,\log T\) when the actual local options and interfaces of the finite transfer are priced within that bound. Large integer alphabets still need a priced local oracle or a bounded encoding.

The sign matters at a native root. Eliminating a systematic coefficient from the coefficient norm gives a positive square of a scalar residue lift. A positive square can attain its minimum in the interior of the attainable range; the exposed-summary proof uses the displayed inequality with its indicated sign.

## Reusing the complete opposite solves

A failed solve for a best response \(z\) has two uses. First, among all body records with slope \(b(z)\), this best response has smallest intercept \(a\). Every record at that slope therefore fails with it. Keep the list of the \(m\) failed slopes. For any additive priority on paths one can find its best remaining record without a table indexed by all slopes: at each state retain the cheapest representative of each of its first \(m+1\) distinct slope sums. For a discarded child record, appending the same sibling and local option preserves \(m+1\) distinct preceding sums. A fixed lexicographic tie order on full physical coordinates can be chosen to be consistent with such replacement. The same construction works for maximum priority. Its cost per transition is polynomial in \(m+1\) for bounded arity, and in the bit length of the slope vectors, independently of their range. At a later trial price take the best remaining root, retaining ordinary best representatives at proper states. Some root residuals at the trial price may now be positive, but their sum on every remaining parse is still nonpositive. Evaluate the maximum threshold transfer **among the remaining slopes**. The telescope and movement proof apply unchanged there.

Second, every certified lower bound \(L_z\) is a valid inequality
\[
 g(y)\ \ge\ L_z-a(z)-\langle b(z),y\rangle
\]
for every legal exterior \(y\), across all caps on this domain. For another proposed body \(x\), any affordable exterior must simultaneously satisfy
\[
 \langle b(z)-b(x),y\rangle\ \ge\ L_z-B+a(x)-a(z)
\]
for every priced \(z\). In particular, if \(b(x)=\sum\lambda_z b(z)\) for nonnegative weights summing to one, the certified lower bound at \(x\) is \(a(x)+\sum\lambda_z(L_z-a(z))\). This follows by averaging the inequalities at the same exterior. Maximizing this bound is a linear program. A verified convex hull of priced responses can thus exclude unpriced bodies.

For an affine exterior lattice and a true positive quadratic cap, take any \(j\) independent comparison normals as rows of \(A\). Compute the translated integral image \(A Y\) by normal form (or use the full affine lattice as a superset of a restricted \(Y\)). For a cap \(\|y-c\|_M^2\le R^2\), the feasible image is contained in
\[
 \bigl\{u\in A Y:\ \|u-Ac\|^2_{(AM^{-1}A^t)^{-1}}\le R^2\bigr\}.
\]
Intersect with the comparison halfspaces in these coordinates. Exact convex integer feasibility in dimension \(j\) can reject that branch even when its real relaxation is nonempty. If at most \(K\) image points survive, repeated coordinate bisection lists all of them with polynomial bit overhead per point and the fixed-dimensional feasibility cost; stop upon finding \(K+1\). Each listed equality gives an integral affine cut in the original exterior, without assigning its other coordinates. This is an optional step, charged at each actual branch. No general bound on the size of these image lists is known.

When the opposite transfer also has a priced grade and an additive priority, its response to a failed body's halfspace can be recorded as an integral affine lattice. At each permitted grade order the opposite words by minus the incident linear functional. Retain each integer feature row \((1,y)\) that enlarges the HNF span of earlier rows. At the threshold this gives the actual integral span through the halfspace, including the offset via the first coordinate. The transfer needs its actual graded options, or a proved superset for a necessary cut. An exact grade supplied only after observing the winning exterior would leave the acquisition unpaid. A proper affine lattice restricts the next original search; using it as a lower-field module still requires a proper scalar span or an independent price on that lattice. [Minimum-ordered integral feature transfer](WEIGHTED_FEATURE_WINDOWS.md)

For a quadratic exterior one failed completion also gives translated empty balls. Put \(g(y)=\|y\|_M^2\), \(c_x=-M^{-1}b(x)/2\) and \(l_x=a(x)-\|c_x\|_M^2\). If \(L_z\) is a lower bound at \(z\) over the full nonzero exterior lattice, the open ball centered at \(c_z+w\) of squared radius \(L_z-l_z\) contains at most the point \(w\) of that lattice, for every lattice shift \(w\). The sole exception comes from the omitted zero in the priced problem. If the closed budget ball of an unpriced body \(x\) fits strictly inside, test \(w\) as its only candidate. A simple certified test is
\[
 \|c_x-c_z-w\|_M+\sqrt{B-l_x}<\sqrt{L_z-l_z}.
\]
It works for any chosen shift, including componentwise rounding. For a complete affine coset without the zero exclusion the corresponding open ball contains no coset point.

## Native input before choosing a successful cut

At \(n=8,p=3217,\omega=279\) use the input Gram-LLL basis with incumbent 12. Among the 35 balanced coordinate splits choose the split maximizing the smaller truncated pure minimum, then their sum and the lexicographic body tuple. This costs 1,688 nodes of four-dimensional enumeration and gives body indices \(0,2,3,6\). The basis coordinates already enforce native membership. Neither pure arm has a word through 11. The finite transfer here lists the body's actual Schur projection. Its general cost must be charged when using this implementation. [Exact native replay](../code/experiments/native_failed_response.py)

At cap 11 the first price is zero. Completing that response over all nonzero opposite tuples gives 12. Its gap to the cap selects 22 comparison halfspaces among 23 body records. Project the price onto each boundary. Choosing a boundary uniformly before evaluating its response gives a verified minimum with probability \(16/22\). Exhausting the menu took 11 distinct four-dimensional affine completions and 143 enumeration nodes in those completions. At cap 10, the initial and projected trials solve nine of 17 body records. Translates of the empty balls settle four more bodies and four additional affine solves dispose of the remainder. The optional one- and two-row image tests cost 16,327 projected enumeration nodes and reject no further body in this example. A separate full opposite enumeration confirms the two decisions in 57 and 51 projected nodes. This is an input-derived preparation, with a positive finite success probability and an independent lower-shell check. Its general time bound above still requires bounds on the transfer, completion costs and margins.
