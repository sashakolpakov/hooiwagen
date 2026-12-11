# A constant-width residue template for every first and the cost of choosing its chart

For the search over unknown tensor models one can prove an unconditional **existence** statement about the chart. Every marked input of fixed native rank has an integral local chart in which a shortest word has one of at most \(n/2\) specified field residues, each with a constant-width quartic label. The chart is obtained from an input-computable frame by a permutation, scalar row additions, and one unit row scaling at two. Every scalar used in these changes has a representative whose ordinary power coefficients are polynomially bounded in \(n\). The witness construction uses a shortest word. Finding a chart with the stated property is equivalent to finding a shortest word within the proposed time bound, with the same shared preprocessing for the reverse direction.

## Explicit residue templates and allowed moves

Put \(O=\mathbb Z_2[\zeta_{2n}],\ \pi=1-\zeta_{2n}\), with \(n=2^k\ge2\), and use the odd-determinant frame \(W_0:L\to R^r\), the bounded ordinary scores \(S\), and the precision \(m=a+2=O_r(\log n)\) of the [shifted quartic reader](FOUR_BINARY_DIGITS_FOR_QUARTIC_ROTATION_LABELS_AND_SEARCHING_SMALL_RESIDUE_SETS.md). For \(0\le e<n/2\) define, from the binary expansion of \(e\),
\[
                 t_e=\prod_{j\,:\,\mathrm{bit}_j(e)=1}(1-\zeta^{2^j}).
\]
The empty product is one. Since \(v_\pi(1-\zeta^{2^j})=2^j\), \(v_\pi(t_e)=e\). There is no wrap in the ordinary expansion of this product: the support indices are exactly the submasks of \(e\), and the coefficient is the product of a factor \(-1\) for each selected bit. Hence its coefficient table is a product of \(k\) binary vectors, including when its support is large.

The complete shifted label \(F(t_e)\bmod 2^m\) also has constant width, uniformly in \(e\) and the modulus. Indeed each term is a fixed multiple of \(t_e^p(\sigma_{-3}t_e)^q,\ 0\le p\le3,\ 0\le q\le1\). Apply the signed-convolution bit recurrence of the [finite-ring tensor search](SHORTEST_WORDS_FROM_UNKNOWN_TENSOR_MODELS_OF_WHOLE_BINARY_RESIDUES.md). In each summand, a chosen bit is allowed only if the corresponding bit of \(e\) is set, and then its transition carries weight \(-1\) for digit one. This leaves only the bounded carry state, with the final negacyclic sign as before. The model is explicit; enumerating the \(n/2\) possible \(e\)'s is sufficient when the chart is available.

Let \(x\) be any shortest word, and let \(z=W_0x\). Its smallest local coordinate valuation \(e\) is the largest integer for which \(x\in\pi^eL\), since \(W_0\) is locally invertible at \(\pi\) and the quotient \(L/\pi^eL\) is supported at this one prime. We have \(e<n/2\). In fact \((1+i)R=\pi^{n/2}R\), and multiplication by \(1+i\) multiplies every squared length by two for an invariant Gram. If \(x\in(1+i)L\), division would give a shorter nonzero word. This argument applies at every fixed native rank.

Permute a coordinate of valuation \(e\) into the first slot. In the local ring, subtract \((z_j/z_1)\) times this first row from row \(j\), \(2\le j\le r\). Each ratio is integral at two. Scale the first row by \(t_e/z_1\), a local unit. Lifting all multipliers to \(R\) modulo \(2^mO\) gives a matrix \(P\) whose reduction is invertible, and
\[
                         P W_0x\equiv (t_e,0,\ldots,0)\pmod {2^mO^r}.
\]
The coefficient lifts can be centered in the ordinary power basis, with at most \(m+1\) bits per coefficient. If \(x\) is given, this whole construction is classical polynomial bit time: the ratios are elements of \(K\) integral at two, their reduced ordinary coefficient denominators are odd, and their local residues are computed by rational linear algebra and modular inversion. The new frame \(PW_0\) permits the same inverse on the original lattice, with the unchanged score bounds. Only its invertibility modulo powers of two is used.

Conversely, if such a \(P\) is supplied, try the \(n/2\) candidate raw tuples \((t_e,0,\dots,0)\) in that frame, or their shifted quartic labels. The raw congruence can be inverted directly to \(x\bmod2^aL\) and then to bounded integer scores. Each verified original candidate is compared in the original metric. Thus a polynomial-bit reduction goes in each direction between finding a shortest word and finding a matrix \(P\) placing at least one shortest word in these templates, with the previously stated fixed-rank preprocessing. A weaker sufficient condition is that the row multipliers of some successful \(P\) each have a bounded-width binary coefficient tensor modulo \(2^m\). At fixed \(r\) all these moves can also be enumerated within the quasipolynomial clock, including unknown trees and bit coordinates, using the finite-ring tensor theorem. Width of the multipliers themselves is a further hypothesis.

## A bound for preselected chart menus

There is a sharp distinction between the small coefficients per site in a witness move and its number of possible whole tables. Already at native rank one, fix a precision \(m\ge2\), a bank of \(B\) unit multipliers modulo \(2^mO\), and any inventory of at most \(D_0\) complete shifted label residues for each multiplier. Fix these before choosing the field element in the construction below. The banks may incorporate every fixed-width tree, every affine change of index bits, and the allowed errors in that theorem, with their total number of distinct candidate tables included in \(D_0\).

Take a uniformly random local unit \(t\bmod 2^mO\). There are \(2^{mn-1}\) choices. For any chosen multiplier \(g\) and signed rotation, \(g\zeta^j t\) is uniform on the same set. Each offered label residue \(F(g\zeta^j t)\) can occur for at most \((2n)^2\) input residues, even before restricting the inputs to units. To see this identify \(z\bmod2^m\) with \(1+4z\) modulo \(1+2^{m+2}O\). Logarithm identifies that quotient group with \(4O/2^{m+2}O\) and the induced map with \(3+\sigma_{-3}\). The additive Smith calculation gives kernel size \((2n)^2\) at \(m\ge2\). By a union bound the probability of any hit on any rotation and any offered chart is at most
\[
                     \frac{2n\,B\,D_0(2n)^2}{2^{mn-1}} .
\]

These residue inputs can all be realized by marked Grams with a local starting chart chosen by the **same rule**. Lift each \(t\) to a nonzero integral word whose ordinary coefficients have gcd one. Keep an odd coefficient \(c\), and adjust a different coefficient by a multiple of \(2^m\) to make it one modulo \(|c|\). On \(I=tR\) give \(x\) the squared norm \(q_0(x/t)\), and choose an integral basis in which the coefficient-zero functional is the first coordinate; such a basis exists by the gcd condition. Supply the resulting mark and Gram. The first-coordinate orbit reading \(W_0\) is the actual inclusion by coefficient extraction and has odd determinant. The minimizing words in this chart are exactly the signed rotations of \(t\). All lifts, input matrices and their construction have polynomial bit costs in \(n,m\). The lattice is isometric to the coefficient lattice.

Consequently a preselected quasipolynomial inventory and preselected quasipolynomial chart menu miss some inputs, even in this easy isometry class. The bound allows different successful matrices on different inputs and makes no restriction on matrices an algorithm computes from the particular Gram. It does not lower-bound unrestricted shortest-word search. It explains why existence of a compact, minimum-bearing tensor template and a polynomial-bit sequence of local moves still leaves an acquisition problem.

## Uniformly random changes of chart on any fixed input

There is a complementary statement for a fixed original marked Gram of any fixed native rank \(r\). First compute \(W_0\) from that input, and fix an inventory of at most \(D_0\) allowed joint shifted label residues. This inventory may depend on the full input and on \(W_0\). Draw \(P\) independently and uniformly from \(\operatorname{GL}_r(O/2^mO)\). Sampling its entries uniformly and rejecting singular reductions modulo \(\pi\) costs a constant expected number of trials at fixed \(r\).

For any particular first \(x\), \(PW_0x\) is uniform on the vectors of minimum coordinate valuation \(e=v_\pi(x;L)<n/2\). Transitivity follows by taking a unit pivot after dividing out \(\pi^e\), using the row operations above and lifting their coefficients. The stratum has cardinality
\[
                 (1-2^{-r})\,2^{r(mn-e)} .
\]
Every offered joint label has at most \((2n)^{2r}\) preimages in the full finite module by the additive Smith calculation, so this also bounds its number of preimages in each stratum. The number of original shortest words is at most \(3^{rn}\): the open ordinary balls of radius \(\sqrt\mu/2\) about them are disjoint inside the ball of radius \(3\sqrt\mu/2\). The probability of capturing *any* original first in this trial is consequently at most
\[
              \frac{3^{rn}D_0(2n)^{2r}}
                   {(1-2^{-r})\,2^{rn(m-1/2)}} .
\]
In particular one can take the uniform score precision \(m=\Theta_r(\log n)\). Then this bound is \(\exp[-\Omega_r(n\log n)]\) for every \(D_0=2^{O_r(\log^2 n)}\). A quasipolynomial number of fresh uniform trials has the same asymptotic upper bound even if each inventory uses the input and all earlier trials, by conditioning on that history. The inventory for a trial must be fixed independently of its fresh matrix. This is a limitation on a specific random search. It leaves a choice of chart guided by the particular Gram or a jointly constructed chart and inventory as possible routes.
