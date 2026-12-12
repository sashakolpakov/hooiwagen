# A quotient cut from a known native sublattice

Let \(P\subseteq\mathbb Z^n\) have certified positive squared minimum at least \(\mu_0\). A named fiber is \(u+P\) intersected with a physical ball \(q(y-c)\le R\), where \(u\) is integral and \(c\) may be rational. In a native application \(u\) supplies the original key and the ball may already be tightened by a centered certificate. The cut below uses one or more written low-rank native sublattices. It can remove an entire class of additional lifts or turn it into lower-dimensional affine searches. [Centered named-fiber bounds](CENTERED_NATIVE_FIBER_PRICING.md)

## A projected separation from known short directions

Choose independent known native words \(g_1,\ldots,g_k\). Write \(M=\sum_i\mathbb Zg_i\), \(V=\mathbb RM\), and let \(\pi\) project orthogonally onto \(V^\perp\). Let \(\rho^2\) be a covering-radius bound for \(M\) in \(V\). An explicit rational choice is \(\rho^2=\sum_i q(g_i^*)/4\), using Gram–Schmidt and nearest-plane rounding. Put \(\lambda_*=\mu_0-\rho^2\).

If \(y\in u+P\) and \(y-u\notin M\), round the \(V\) projection of \(y-u\) in \(M\), obtaining \(m\). Then \(y-u-m\) is a nonzero native word and
\[
          \mu_0\le q(y-u-m)\le q(\pi(y-u))+\rho^2 .
\]
Thus \(q(\pi(y-u))\ge\lambda_*\). In particular \(\lambda_*>0\) also certifies \(M=P\cap V\). For one known vector \(g\), the price is \(\rho^2=q(g)/4\). For the Gaussian plane spanned by \(g\) and \(J^{n/2}g\), the two vectors are orthogonal of the same length and \(\rho^2=q(g)/2\).

The intersection \((u+M)\cap B(c,\sqrt R)\) is an ordinary exact lattice problem in the known rank \(k\). For small rank one can enumerate it using its affine integral basis, or retain that low-rank chart for later pricing. Every remaining point satisfies
\[
           q((1-\pi)(y-c)) \le R-L,\qquad
 L=\frac{\lambda_*-(1+1/\gamma)\,q(\pi(c-u))}{1+\gamma}
\]
for any positive rational \(\gamma\). In fact \(\pi(y-u)=\pi(y-c)+\pi(c-u)\), and the weighted two-vector square bound gives \(q(\pi(y-u))\le(1+\gamma)q(\pi(y-c))+(1+1/\gamma)q(\pi(c-u))\). Take the larger of zero and \(L\) as a certified lower bound on the complementary energy. The supremum of that clipped bound over \(\gamma\) is \((\sqrt{\max(0,\lambda_*)}-\|\pi(c-u)\|)_+^2\), also obtained by the reverse triangle inequality. Negative \(R-L\) proves the rank-\(k\) chart contains the complete original fiber. This can certify a list when the anchor itself is far along a known native direction.

## A lower-dimensional affine menu when additional lifts remain

For \(D=R-\max(0,L)\ge0\), the remaining lifts obey the integer reading restrictions
\[
           t_i=\langle g_i,y\rangle\in\mathbb Z,\qquad
           |t_i-\langle g_i,c\rangle|^2\le q(g_i)D .
\]
Enumerate these scalar intervals with integer comparisons. For each tuple form the actual affine lattice with those readings and the original key, using integer normal forms. Keep the original ball and all other guards. The menu has at most \(\prod_i(1+\lfloor 2\sqrt{q(g_i)D}\rfloor)\) cells, each of rational dimension at most \(n-k\). Enumeration of the menu is quasipolynomial at polylogarithmic \(k\) and polynomial numerical bound on the squared lengths and slack. No completeness claim uses the number of points in the initial fiber.

Several known sublattices can be used together. First handle their rank-small charts. For a point outside their union all the corresponding bounds on \(t_i\) hold simultaneously. Select independent rows and enumerate just their intervals. If the selected subspace is invariant under a dyadic subfield action, the direction space of each affine cell is invariant under the same action, since the action is isometric. This retains the module structure for a lower-rank call. A proof that sufficiently many useful rows are supplied on general inputs remains separate.

## A simultaneous cut on whole regions of first halves

In a two-half chart let \(x\) be the first half and let its opposite \(v\) have squared energy at most \(E\) and the same original key. When
\[
                    \|\pi x\|+\sqrt E<\sqrt{\lambda_*},
\]
the difference \(x-v\) belongs to \(M\). This follows from the projected separation applied with \(u=x,\ y=v,\ c=0\), and needs no named fiber call. Consequently, if the rank-\(k\) lattice \(M\) has no nonzero word through the requested trial cap \(B\), reject every anchor in this region simultaneously. A short word in \(M\) can instead be verified directly in the original lattice. An additional physical condition on the two halves requires testing that guard separately.

For example, one input-known native vector of energy \(B+\Delta\) strictly above the trial cap and a certified \(\mu_0\) with \(E+(B+\Delta)/4<\mu_0\) give this entire rejection region around its real line. Its cross-section can have squared radius linear in dimension when the two energies and the gap are linear. Testing its rational quadratic projection per physical candidate costs polynomially many bit operations. The result also applies to a written region of modular keys when every physical anchor proposed for those keys satisfies the projection inequality. It does not infer that geometric coverage from the modular interval alone.

## Exact finite replay

At \(n=8,p=3217,\omega=279\), a known nonminimum \(g=(-2,-1,1,0,0,2,-1,1)\) has squared length twelve. Use the certified minimum lower bound eleven, cap six, and named anchor \(u=(-1,-1,0,0,0,1,-1,1)\). The line lattice \(\mathbb Zg\) gives \(\lambda_*=8\). Its perpendicular anchor projection has squared length \(11/12\). Taking \(\gamma=1/2\) gives \(L=7/2\) and \(D=5/2\). The additional lifts therefore have \(|\langle g,y\rangle|\le5\), and each reading fixes an affine dimension-seven problem with the unchanged prime equation. The replay solves these cells by finite physical enumeration with their reading pivot determined, then compares with the complete original fiber. It recovers a shortest difference outside the known line. The replay verifies the finite lower bound independently. [Replay](../code/experiments/anchor_quotient_fiber_cut.py)

Separate joint transfers can intersect the affine information from many short native move banks without naming the anchor keys. [Whole-family quotient transfers](WHOLE_ANCHOR_QUOTIENT_TRANSFER.md)
