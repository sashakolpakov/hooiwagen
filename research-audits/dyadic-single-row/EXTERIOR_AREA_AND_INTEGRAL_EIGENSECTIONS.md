# Finding a shortest word in an eigenspace by its exterior area

Alexander Kolpakov

Let \(L\) be an ordinary rank-\(n\) lattice with rational positive Gram \(G\), squared length \(q\) and squared minimum \(\mu\). Let \(J\) be its dyadic root isometry, so \(J^n=-1\). Given an integral additive endomorphism \(T:L\to L\), define
\[
  A_T(v)=\frac1n\sum_{j=0}^{n-1}
      \bigl(q(J^jv)q(TJ^jv)-\langle J^jv,TJ^jv\rangle^2\bigr).
\]
Each term is the squared Euclidean area of the parallelogram spanned by the two indicated words. The test
\[
                 A_T(v)<\tfrac34 q(v)^2 \qquad(v\ne0)                 \tag{1}
\]
puts a rotation of **every** shortest word in an integer eigenspace of \(T\). This applies at any ordinary rank of the map. On an integral self-dual input with \(\mu\ge c n\) for fixed \(c>0\), at least one of those eigenspaces has dimension \(\Omega_c(n)\), regardless of the binary height of \(T\) or its nonrational eigenvalues. A different, smaller eigenspace may still contain a minimum.

## The search in the original metric

If \(w\) is a shortest word and \(w,Tw\) are independent, the lattice they generate has squared minimum at least \(\mu\). Its covolume is at least \(\sqrt3\,\mu/2\), by the planar Hermite constant \(2/\sqrt3\). Under (1), one of the rotations of \(w\) therefore gives dependent words. Their proportionality factor is rational since both are lattice vectors, and it is integral since it is an eigenvalue of an integral matrix. This includes a zero image. Factor the characteristic polynomial over \(\mathbb Q\), retain its integer roots and compute \(L\cap\ker(T-aI)\) by integer kernels. If \(T\) commutes with a lower-field action, each section retains that action. A one-dimensional section over that field is a unary instance.

For a passing map, solving the nonempty sections with the restricted physical Gram, keeping the least grade and restoring the signed root rotations recovers every tie if the section solvers list their ties. Exact ordinary search costs \(2^{O(b)}\operatorname{poly}(\beta)\) for largest section dimension \(b\), including listing its shortest words. Here \(\beta\) includes the written map. A scalar map reproduces the original instance. For a supplied bank charge construction and testing of every member, including rejected members. A single certified cover suffices. [Exact ordinary SVP in single-exponential time](https://doi.org/10.1137/100811970) · [Earlier covers by integral projections](../../ARTIFICIAL_SYMMETRY_CUTS.md) · [Earlier two-term parity endomorphisms](PARITY_ENDOMORPHISMS_FOR_THE_ORIGINAL_FIRST_MINIMUM.md)

There is a polynomial-bit sufficient test for (1). In the physical tensor metric form the rational map \(D_T:\mathrm{Sym}^2 V\to\bigwedge^2V\) given on squares by \(D_T(v\otimes v)=v\wedge Tv\), with mixed coordinates given by polarization. Here \(V=L\otimes\mathbb R\) and the symmetric subspace inherits its metric from \(V\otimes V\). Average the pullbacks of the exterior Gram by \(D_T\circ(J^j\otimes J^j)\) on this subspace. Strict domination by three quarters of the symmetric tensor Gram is an exact rational definiteness test in dimension \(n(n+1)/2\). It may reject a passing quartic test. Any separately established global bound (1) works, including a direct estimate on pure squares. An exact decision on the full sphere is a real polynomial feasibility problem in \(n\) variables of degree four and is separately charged if used. These tests use an acquired map. They do not presume a procedure for finding a useful high-rank map on every input.

There is an input-only source at a quadratic cut. If an unknown nonscalar \(E\)-linear \(T\) passes (1), its integer eigenspace gives an \(E\)-rank-one scalar shift \(U=T-aI\). More generally suppose a passing map has such a shift at relative degree \(h>1\). Its ordinary rank is \(e=n/h\), so \(|\operatorname{tr}U|^2\le e\|U\|_{\rm HS}^2\) by singular values. Using (3) after centering yields \(\|U\|_{\rm HS}^2/e<3h^2(1+2/n)/(4(h-1))\). At \(h=2\) the bound is at most six. On an invariant polarized input the identity-coefficient algorithm acquires every such \(U\); scalar shifts retain both the area and all eigenspaces up to relabeling. Testing the rational symmetric tensor condition over this bank decides whether some nonscalar \(T\) passes that sufficient test. Under the pure quartic existence promise the union of the bank's sections already covers all winners, with its full acquisition and leaf costs charged. The companion gives the sharper character-plane acquisition for the standard half-field. [Identity-coefficient acquisition and physical completion](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md)

At any fixed standard relative degree \(h\) over a field containing \(i\), the *full* real quartic test itself has polynomial bit cost for a given map. Keeping \(h\) block correlations and one energy, Carathéodory reduces every counterexample to at most \(h+2\) complex embedding blocks. A standard quartic cut also has a polynomial-size, input-generated bank for all centered passing maps at arbitrary invariant metrics. [Full area decision and affine tap acquisition](QUARTIC_EXTERIOR_MAPS_FROM_AFFINE_TAP_LISTS.md#deciding-the-full-real-area-test-at-fixed-standard-relative-degree)

## A large eigenspace on high-minimum self-dual inputs

Let \(L=L^\#\) in the given metric. For every nonzero integral map \(C:L\to L\) of rank \(r\),
\[
                  \mu\le\|C\|_* =\sum_{i=1}^r s_i(C),                \tag{2}
\]
where \(s_i(C)\) are its nonzero singular values. Indeed \(\prod s_i(C)=j\det U\det V'\), where \(U=L\cap\mathrm{im}\,C\), \(V'=L^\#\cap(\ker C)^\perp\), and \(j=[U:CL]\ge1\). Both sections have squared minimum at least \(\mu\). The Hermite bound gives \(\mu\le\gamma_r(\prod s_i(C)/j)^{1/r}\le \sum s_i(C)\), using \(\gamma_r\le r\). In particular, a map with operator norm at most \(M\) has rank at least \(\mu/M\). [Saturated image and dual-kernel formula](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md#when-a-recovered-map-gives-the-original-shortest-vectors)

Average (1) over a uniformly random real unit vector \(v\). The root rotations preserve this law. For any real operator \(B\) in orthonormal coordinates the average of the unrotated squared area is
\[
  \frac{(n+1)\|B\|_{\rm HS}^2-\operatorname{tr}(B^2)
                    -(\operatorname{tr}B)^2}{n(n+2)} .
                                                                    \tag{3}
\]
This follows from the second and fourth sphere moments. Adding a real scalar multiple of the identity leaves the area unchanged. At \(t=\operatorname{tr}(T)/n\), apply (3) to \(B=T-tI\), using \(\operatorname{tr}(B^2)\le\|B\|_{\rm HS}^2\). We obtain \(\|T-tI\|_{\rm HS}^2<3(n+2)/4\). Choose a nearest integer \(m\) to \(t\), set \(S=T-mI\), and use orthogonality to scalar matrices. Then \(\|S\|_{\rm HS}^2<n+3/2\). The adjoint \(S^*\) is integral on the self-dual lattice, so this squared norm is an integer at most \(n+1\).

Put \(k=\dim\ker S\) and \(M=S^*S\). Its positive eigenvalues \(\lambda_i\) have product at least one, since the first nonzero coefficient of its integral characteristic polynomial has that absolute value. Hence
\[
  \sum_{\lambda_i>0}(\lambda_i-1-\log\lambda_i)\le k+1,
  \qquad \sum_{\lambda_i>0}(\lambda_i+1)\le 2n+1 .
\]
For \(x>0\), \((x-1)^2/(x+1)\le2(x-1-\log x)\). The difference has its minimum at one, as differentiation shows. Cauchy–Schwarz bounds the nuclear norm of \(M-I\), including the \(k\) zero modes of \(M\). If \(M\ne I\), (2) gives
\[
        \boxed{\mu\le k+\sqrt{2(k+1)(2n+1)}.}                       \tag{4}
\]
Thus for \(\mu\ge c n\) either \(k\ge cn/2\), or \(k+1\ge c^2n/24\). In this branch the large eigenspace belongs to the nearest integer \(m\) itself.

It remains to treat \(M=I\). The integral isometry \(S\) has finite order because a positive-definite lattice has finite isometry group. Orient its sign so that \(U=\pm S\) has nonnegative trace. By (3), \((\operatorname{tr}U)^2> n^2/4-3n/2\), so \(\operatorname{tr}U>n/2-3\) for \(n\ge6\). Write \(u=\dim\ker(U-I)\), and \(v\) for the total dimension contributed by cyclotomic factors other than \(\Phi_1,\Phi_6\). The trace per dimension of \(\Phi_j\) is \(\mu_{\rm Mob}(j)/\varphi(j)\), with \(\mu_{\rm Mob}\) the Möbius function. It is one for \(\Phi_1\), one half for \(\Phi_6\), and at most one quarter for all other factors. Thus \(\operatorname{tr}U\le n/2+u/2-v/4\), and \(v<2u+12\). The integral map \(C=U^2-U+I\) has rank \(u+v\) and operator norm at most three. If \(C=0\), then \(U+U^*=I\), so the area is *exactly* \(3q(w)^2/4\) at every \(w\), violating (1). Otherwise (2) gives
\[
                   \boxed{\mu\le3(u+v)<9u+36.}                      \tag{5}
\]
This provides a large integer eigenspace of \(T\) at \(m+1\) or \(m-1\). Degrees below six are bounded. Equations (4) and (5) exclude a reduction *using only small eigenspaces* when the whole search is priced by its largest section on these high-minimum inputs. They leave room for further descent on a large section, or an independent certificate that a smaller one contains an optimum.

## A fixed margin locates rotations of each minimum

Suppose \(A_T(v)\le(3/4-\epsilon)q(v)^2\), with \(0<\epsilon\le3/4\), and set \(\theta=4\epsilon/3\). For **each** shortest \(w\), at least \(\theta n\) indices \(0\le j<n\) put \(J^jw\) in an integer eigenspace. Every other index contributes at least \(3\mu^2/4\). On a unary input its \(n\) rotations are rationally independent by irreducibility of the mark.

At \(t=\operatorname{tr}(T)/n\), (3) gives \(\|T-tI\|_{\rm HS}^2\le(3/4-\epsilon)(n+2)\). Complex Schur triangularization bounds \(\sum_{a\in\mathbb Z}\dim\ker(T-aI)(a-t)^2\) by this same quantity, also for a nonnormal map. For \(n\ge2\), take \(L_0=3/(2\sqrt\epsilon)\). Independence bounds the number of winning rotations with \(|a-t|>L_0\) by \(2\epsilon n/3\). Thus for this \(w\) some integer \(a\) in the central interval has at least
\[
                \frac{2\epsilon n}{3(1+\lfloor3/\sqrt\epsilon\rfloor)}
\]
independent rotations of \(w\) in its section. At fixed margin an actually winning section has linear dimension on **every** unary input. The eigenvalue may depend on the orbit. This statement requires neither self-duality nor a lower bound on \(\mu\).

## Intersecting the rotated sections using input Gram matrices

Suppose \(T\) is linear over a specified subfield \(E\subset K\) of degree \(e\). Write \(m=[K:E]\), and put \(W_{j,a}=J^{-j}\ker(T-aI)\) for the integer eigenvalues \(a\). Choose a public totally positive Hermitian metric on the \(E\)-space \(K\). For each \(j\) compute the orthogonal projector \(P_j\) onto the sum of the spaces \(\bigwedge_E^2 W_{j,a}\) inside \(\bigwedge_E^2 K\). Take the sum *before* projecting: the eigenspaces themselves can be oblique. Test
\[
              \frac1n\sum_{j=0}^{n-1}P_j\preceq\rho I,
                   \qquad 0\le\rho<\theta .                       \tag{6}
\]
Checking (6) at all embeddings suffices. Construct the exterior Gram, image bases and projections by field linear algebra. The associated trace Gram gives an exact rational semidefiniteness test in ordinary dimension \(e\binom m2\). The cost is polynomial in the input and the written rational constants \(\epsilon,\rho\).

At a current \(E\)-subspace \(U\) of rank \(r>1\), try all \(j,a\), compute \(U'=U\cap W_{j,a}\), and keep the nonzero intersections satisfying
\[
                \binom{\dim_E U'}2\le\delta\binom r2,
                         \qquad \rho/\theta<\delta<1 .            \tag{7}
\]
For each shortest \(w\in U\), there are at least \(\theta n\) hits, with a unique eigenvalue at each hit. There \(\bigwedge_E^2 U'\) lies in both \(\bigwedge_E^2 U\) and \(\operatorname{im}P_j\). The trace of the product of the two orthogonal projectors is at least the intersection dimension. By (6) the sum of these traces, even over *all* indices at one embedding, is at most \(\rho n\binom r2\). Hence at least \((\theta-\rho/\delta)n\) indices preserve \(w\) and satisfy (7). The integer potential reaches zero in at most \(s=1+\lceil\log(1+\binom m2)/\log(1/\delta)\rceil\) steps.

At every leaf intersect the resulting \(E\)-line with the **original** lattice and solve it in the restricted physical metric. The deterministic algorithm takes at most \((1+n^2)^{s+1}\) times polynomial bit work and the largest leaf price. This charges the empty and rejected intersections. Compute each cumulative space from its stacked original equations to control intermediate bit height. Every winner survives, including ties. For fixed \(\rho/\theta<1\) one may fix \(\delta\) strictly between that ratio and one. The tree then costs \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) apart from the leaf solves, which fit the same bound by ordinary SVP if \(e=O(\log^2 n)\). For larger \(e\) a separately priced unary solver is needed. Repeated applications at successive fields must charge the product of their tree widths. Failure of (6) gives no certificate. Replacing \(\bigwedge_E^2\) by \(\bigwedge_E^{b+1}\) and the potential by \(\binom r{b+1}\) gives rank at most \(b\) at the corresponding exterior dimension and depth cost.

## A polynomial number of walks at fixed margin and gap

Work at one embedding and write \(d=\dim\mathcal H=\binom m2\) for \(\mathcal H=\bigwedge_E^2 K\) there. Stop if \(m=1\). Use \(N=n\) shift labels in general. At a standard cut \(N=m\) suffices since \(\zeta^m\in E\) makes every \(W_{j,a}\) periodic modulo \(m\). Both the hit density and the average projection are unchanged. Use a regular graph on \(N\) labels, or on \(2N\) vertices with each label appearing twice. One size is a square. The eight-regular Margulis–Gabber–Galil graph on that square has normalized second eigenvalue at most \(5\sqrt2/8\). Lazify and take a fixed power to obtain a reversible positive semidefinite transition \(A\) whose norm on mean-zero functions is \(\lambda<\theta-\rho\). Its number of neighbors depends only on the gap. [Expander construction](https://doi.org/10.1016/0022-0000(81)90040-4) · [Eight-regular version, Theorem 8.2](https://www.terpconnect.umd.edu/~abarg/CQC/expander_survey.pdf#page=65)

For a fixed winner its set \(H_0\) of hit vertices has uniform mass \(p\ge\theta\). A stationary walk of \(s\ge2\) vertices lies wholly in \(H_0\) with probability at least \(p^s\). In normalized vertex measure with \(u=1_{H_0}/\sqrt p\), the probability is \(p\langle u,(1_{H_0}A1_{H_0})^{s-1}u\rangle\), using indicator multiplication within the operator. Its first spectral moment is \(\langle u,Au\rangle\ge p\), since \(A\) fixes constants and is positive semidefinite. Apply Jensen on the nonnegative spectrum.

The probability that \(\bigcap_{i=1}^s\operatorname{im}P_{j_i}\ne0\) is at most
\[
                            d(\rho+\lambda)^{s-1}.                 \tag{8}
\]
Such an intersection forces \(\|P_{j_s}\cdots P_{j_1}\|_{\rm HS}^2\ge1\). Use the Hilbert–Schmidt orthogonal projectors \(Q_j(X)=P_jXP_j\) on operators on \(\mathcal H\). Their mean is at most \(\rho I\), since \(\|P_jXP_j\|_{\rm HS}\le\|P_jX\|_{\rm HS}\) and (6) holds. On vertex functions with these operator values put \(D=\operatorname{diag}(Q_j)\) and let \(\Pi\) project to constants in the vertex coordinate. Then \(\|\Pi D\|^2=\|\Pi D\Pi\|\le\rho\). Splitting off the constant mode gives \(\|D(A\otimes I)D\|\le\rho+\lambda\), using positivity. The product's expected squared Hilbert–Schmidt norm is
\[
       \langle D\mathbf I,[D(A\otimes I)D]^{s-1}D\mathbf I\rangle ,
\]
where \(\mathbf I\) is the constant identity operator of squared norm \(d\). Expand along walks and use \(\operatorname{tr}(Q_{j_s}\cdots Q_{j_1}I)=\|P_{j_s}\cdots P_{j_1}\|_{\rm HS}^2\). This proves (8).

Choose \(s\) so (8) is less than \(\theta^s\). With fixed \(\rho+\lambda<\theta\) and fixed \(\theta>0\), \(s=O(\log(2m))\) suffices. Some walk hits this winner at every vertex and has zero common exterior image, so its intersection for this word is a line. Enumerate **all** walks. For a fixed walk prefix, all nonzero intersections over integer eigenvalue choices form a direct sum: children of one parent belong to different eigenspaces, and distinct parents already formed a direct sum. Thus there are at most \(m\) states per prefix, even with oblique eigenspaces. Keep the resulting lines, charging and discarding leaves of higher rank. This covers all winners deterministically with \(N\,m^{O_{\theta,\rho}(1)}\) walks and polynomial bit cost per walk. The higher exterior variant uses \(\binom m{b+1}\) in (8) and keeps ranks at most \(b\).

At a standard cut there are \(m^{O_{\theta,\rho}(1)}\) candidate lines. Along a full chain of successful standard cuts with uniform constants, the relative degrees multiply to at most \(n\). Thus the entire tree has polynomially many nodes if one qualified map is used per node. Separately charge map acquisition at every visited node and the terminal original-metric solver. To keep binary heights polynomial in the original input, fix an original incumbent cap \(B\). A true reached \(E\)-line contains \(e\) independent root rotations of an original word through \(B\), each of ordinary coordinate length at most \(\sqrt{B/\lambda_{\min}(G)}\) in an initial lattice basis. Reject a saturated integral section of greater covolume than the \(e\)-th power of this bound, using any rational lower bound on the least Gram eigenvalue. Refresh every surviving section by LLL in the original coordinates and restrict the original Gram and mark anew. Independent integer subfamilies have volume at least one, so the covolume guard bounds the bit height of the refreshed bases on false branches too. The overlap test still requires a priced source of maps.

## An example with irrational complementary eigenvalues

Let \(K/E\) be a standard step of relative degree sixteen, \(A\) a canonical unitary ideal in \(E\), and \(L=AO_K\) with its standard coefficient metric. Its sixteen \(E\)-packets are orthogonal, each isometric to \(A\), so \(L\) is self-dual and \(\mu(L)=\mu(A)\). Choosing a base family with linear minimum gives a linear minimum in the upper degree. Let \(T\) permute three packets cyclically and fix the other thirteen. Its only real eigenvalue is one, of multiplicity \(14n/16\); the other eigenvalues are primitive cube roots. This map is explicit in the packet presentation.

Let \(P\) be the orthogonal projection onto the nonfixed modes of those three packets. For every real \(v\), \(\langle v,Tv\rangle=q(v)-3q(Pv)/2\). Under root rotation, the average energy in the three distinguished packets is \(3q(v)/16\), which bounds the average of \(q(PJ^jv)\). Jensen's inequality now gives
\[
  \frac1n\sum_j\langle J^jv,TJ^jv\rangle^2
       \ge (1-9/32)^2q(v)^2>q(v)^2/4.
\]
The isometry therefore passes (1). The sum here and in the definition of \(A_T\) runs over \(0\le j<n\). This example supplies a passing high-rank map with an irrational complementary spectrum; the underlying orthogonal ideal extension already has an exact unary descent. [High-minimum canonical unitary ideals](../../IDEAL_CLASS_MINIMUM.md) · [Conductor descent](../../CONDUCTOR_FOLD.md)

## An oblique example where the intersections reach unary lines

Use the same orthogonal extension with \(m=4096\) packets. Give the indices \(0,\ldots,m-1\) a public binary coloring, and write \(S\) for the set of ones. The following concrete choice uses the least significant bit of the first SHA-256 digest byte of the two-byte big-endian index. Only the finite counts below are used; the hash has no assumed mathematical property.

```python
from hashlib import sha256

m = 4096
bits = [sha256(j.to_bytes(2, "big")).digest()[0] & 1 for j in range(m)]
x = sum(b << j for j, b in enumerate(bits))
mask = (1 << m) - 1
equal = []
for d in range(1, m):
    shift = ((x << d) | (x >> (m-d))) & mask
    equal.append(m - (x ^ shift).bit_count())
assert (sum(bits), max(equal), equal.index(max(equal)) + 1) == (2017, 2148, 1228)
assert bits[:6] == [0, 0, 0, 0, 1, 1]
```

Let \(P_S\) retain the packets in \(S\), and \(D\) copy packet zero isometrically into packet four, with zero output elsewhere. The integral \(E\)-linear map \(T=P_S+D\) is an oblique idempotent. Its sections for one and zero have ranks 2017 and 2079 over \(E\). Its conjugate by one root shift does not commute with it: the commutator entry from zero to four is nonzero since the shifted mask has different bits at indices one and five, while the shifted shear is supported on a different pair.

Both tests are computable from \(T,J,E\) and the input Gram even when the packet decomposition is omitted. In fact \(P_S\) is the physical orthogonal projection onto \(\operatorname{im}T\). For any orthogonal projector the area \(\|v\wedge P_Sv\|\) is at most \(q(v)/2\), by orthogonally decomposing \(v\). Also \(\operatorname{av}_j q(DJ^jv)=q(v)/m\), an exact rational Gram identity. Applying the triangle inequality to the list of exterior vectors over all rotations proves
\[
                   A_T(v)\le(1/2+1/\sqrt m)^2q(v)^2 .
\]
This gives \(\theta\ge5/8\). For (6), the one-section is supported in \(S\), and the zero-section is supported in \(S^c\cup\{4\}\). Thus their joint exterior image is contained in the coordinate pair space whose two indices are both in \(S\) or both in \(S^c\cup\{4\}\). Its orthogonal projector therefore dominates the exterior projector at the zero shift in (6). The containment holds after every rotation. For any two distinct packet indices, the frequency with which they have equal colors is at most \(2148/m\). At most two further shifts put one of them at the exceptional packet four. Averaging the dominating coordinate projectors proves \(\rho\le2150/4096<3/5\), with the twisted seam preserving the packet axes and their norms. In a hidden chart one can instead compute (6) directly.

Thus (7) reaches unary lines even though both initial sections have dimension proportional to \(n\). The map is supplied by the stated packet rule in polynomial bit time; recognizing (6) does not require recovering that rule. For a high-minimum self-dual base this gives a high-minimum self-dual parent and a certified degree drop from its single oblique map. Its orthogonal presentation also has the previously known descent. The example does not give a supplier of passing maps on arbitrary inputs.
