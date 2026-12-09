# Short-tap class counts, winner transport, and the cost of a unit tag

Alexander Kolpakov

The [short-tap class theorem](SHORT_TAP_MINIMUM_LINE_CLASSES.md), including its field-valued moment and actual-largest-packet refinements, passes independent review. Two proposed ways around its class-preservation hypothesis were also examined below. The unrestricted quasipolynomial exact-SVP problem remains open. No new numerical experiments or publication edits were made.

## Audit of the class count

The common integer transition table and summed local-coordinate budget give only \(H^{O(r^2)}\) possible tables and quadratic moment arrays. A representative with the moments of a winner is another winner. Its class is obtained by intersecting its field line with the **entire** table lattice, not the capped list.

For packet degree \(e\), the promoted short dual readings are integral and field-linear. Independent winning packets bound the image-module index by a determinant norm. Submodules of the finite quotient need a bounded number of module generators, locally by DVR structure and globally by CRT, even for nonfree modules. Field-valued Hermitian and cross moments give the sharper \(O_r(e\log(2nL))\) description.

At the actual largest winning packet radius \(R_*\), restrict the edge module to the span of attained edge pairs. A nonsingular coordinate minor bounds its full saturation index. Native root shifts preserve this edge span, so restricting to it preserves the exact saturated field line. This yields the saved description bound
\[
 O_r\!\left(e\log\left(2n\left(1+R_*/\sqrt\lambda\right)\right)\right).
\]
The ensuing \(n^{\Omega_r(n)}\) output bound counts the homogeneous component of origin-centered local enumeration. It does not cover a supplied winning affine offset or joint compatibility filtering before listing.

The quantifier is essential: the class list covers **some** target minimum. To exclude a source class, **every** target minimum must preserve that class, or belong to a separately charged set of its images. Retaining only one source-class tie is insufficient.

## Saturation and the even-unimodular reduction

Suppose \(A\) is injective and \(K\)-linear, \(C\) is an \(R\)-lattice, and a target \(V\) satisfies \(V\cap A(KC)=AC\). Then for every \(0\ne x\in C\),
\[
                    V\cap K(Ax)=A(C\cap Kx).                 \tag{1}
\]
Indeed any left-hand point lies in \(AC\), and injectivity forces its preimage into \(Kx\). Thus its saturated ideal class is preserved regardless of the target's total Steinitz class. The [prime canonical compiler](PRIME_CANONICAL_FIRST_MINIMUM.md#saturation-and-the-determinant-bound) proves exactly this identity and puts every minimum in the embedded source. Heavy inverse-Steinitz stabilization likewise retains the saturated source summand. Rebasing with the marking transported is also equivariant between the indicated actions.

The [four-block lift](../../FOUR_BLOCK_EVEN_UNIMODULAR_ORACLE.md) changes field and combines source and conjugate lanes, so it requires separate analysis. The new [odd-minimum proof](FOUR_BLOCK_ODD_MINIMUM_LINES.md) shows that for canonical unary sources of odd minimum every target minimum is pure. Its saturated line has extended source class or the inverse. The certified degree-32 source of minimum three and class order seventeen therefore gives a free even target of minimum six with **no principal saturated minimum line**. This is a valid reduction with an exact decoder, but it supplies no target optimizer. Its mixed equality cases at even source minimum are not covered by the odd-minimum theorem.

## A genuine principal-tag transfer and its missing guards

Let \(L\subset R^r\) have integral invariant squared norm \(q\), let \(p\equiv1\pmod{2n}\) be prime, and choose \(\omega\) of order \(2n\). Put \(P=(p,X-\omega)\), let \(\phi:L\to\mathbb F_p\) be \(R\)-linear for evaluation at \(\omega\), and choose \(a>0,b\ne0\). Define
\[
 \Lambda_b=\{(x,u)\in L\oplus R:\phi(x)=b u(\omega)\},\qquad
 q_b(x,u)=q(x)+a q_0(u).
\]
Here \(q_0\) is the coefficient norm. Write \(\mu=\mu(L)\), \(S_\mu\) for its first shell, and \(H_0=L\cap\ker\phi\). The three sufficient conditions are
\[
 b\in\phi(S_\mu),\qquad \mu(H_0)>\mu+a,\qquad
                         a\mu_0(P)>\mu+a.                  \tag{2}
\]
Then \(\mu(\Lambda_b)=\mu+a\), and **every** minimum has source-minimal payload and signed-root tag. The first condition supplies \((x,1)\); the others exclude zero tag and zero payload. A nonroot nonzero tag with nonzero payload costs at least \(\mu+2a\). Rotation absorbs any root tag into the payload.

Such a minimum has principal saturation: if \(d(x,u)\in\Lambda_b\) with \(d\in K\) and root \(u\), then \(du\in R\) forces \(d\in R\). Conversely every integral scalar multiple belongs. Hence its full line intersection is \(R(x,u)\). This really changes the class, and projection decodes a source minimum under (2).

The guards cannot be omitted. In the [near-minimum orbit-parity construction](../../NEAR_MINIMUM_ORBIT_PARITY.md), take \(L=R^2\) in the coefficient metric, \(\phi(x)=x_1(\omega)\), \(b=1\), and \(a=1/s\). The nonempty tagged bucket contains \((e_1,1)\) of cost \(1+1/s\), while \((e_2,0)\) has cost one. The extra orthogonal kernel copy cancels a contribution in the parity observable; it does not remove this cheaper word. Equality in a guard can also create a competing tie.

## Certified failure of the tiny-tag uniform-right-side rule

The rule tested is: choose \(0<a<1/4\) to preserve integral source grades; protect the tag-only sector by a long split-prime kernel; choose \(b\in\mathbb F_p^\times\) uniformly; seek a root-tagged source minimum of the resulting target. The prime and reading may depend arbitrarily on the full input. The following argument rejects a uniform quasipolynomial success bound for this rule without experiments.

For dyadic \(n\ge4\), let \(J\) be the signed cyclic shift and take the primitive integral invariant Gram
\[
                         G=n^2 I+J+J^{\mathsf T}\quad\text{on }R.
\]
Its signed axes have energy \(n^2\). Every other nonzero integral vector has coefficient grade at least two and energy at least \(2(n^2-2)>n^2\). Thus \(\mu=n^2\) and \(|S_\mu|=2n\).

Every index-\(p\) coefficient sublattice has
\[
                            \mu_0(P)\le n p^{2/n}.          \tag{3}
\]
To prove this, put \(N=\lfloor p^{1/n}\rfloor\). The \((N+1)^n>p\) vectors in \(\{0,\ldots,N\}^n\) have a collision modulo \(P\). Their nonzero difference has norm squared at most \(nN^2\).

Avoiding a tag-only vector strictly cheaper than \(n^2+a\) therefore requires
\[
                  p\ge\left(\frac{n^2+a}{an}\right)^{n/2}
                         >(4n)^{n/2}.                     \tag{4}
\]
For every chosen \(p,\omega,\phi\), at most \(2n\) nonzero right sides admit a root-tagged source minimum: rotate its tag to one. Conditional on all previous choices, uniform \(b\) consequently satisfies
\[
 \Pr[\text{root-tagged source minimum exists}]
                    \le\frac{2n}{p-1}=n^{-\Omega(n)}       \tag{5}
\]
whenever (4) permits success. If (4) fails, a strictly cheaper zero-payload vector already precludes the desired target minimum. Adaptive choices between trials retain this conditional bound. Quasipolynomially many uniform-right-side attempts have negligible success; amplitude amplification of this same proposal still costs super-quasipolynomially. This is not a quantum lower bound for an arbitrary algorithm using the explicit Gram.

This control is easy by other methods: its axes solve it. Bound (5) does not exclude an input-derived right side, a decoder using nonroot tags, or direct source optimization. It rejects uniform acquisition of the protected principal root-tagged minimum. Constructing a huge prime in polynomial bit time does not pay for selecting its right side.

## Coverage and unsuccessful work

The transition-table, field-valued-moment, and actual-largest-packet proofs were independently checked. The prime compiler, stabilization, four-block lift, and affine tag were then checked for their exact minimum decoders. The two investigated class escapes produced the odd-minimum four-block theorem and the failure probability (5). Failed sampling attempts are included in that bound rather than treating a successful bucket as advice.

No fresh nonprincipal runs were made. The order-seventeen example uses an existing certified fixture, not new experimental evidence. The new conclusions concern specified representations and acquisition rules. Joint compatibility filtering and a full-Gram-dependent minimum-bearing selector remain unpriced.
