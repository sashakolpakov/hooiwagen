# Learning an arbitrary affine glue coset from physical arm costs

Alexander Kolpakov

At a fixed orthogonal cut, cheapest arm words determine an unknown affine submodule coset of arbitrarily large index and a bounded number of exceptional labels. The search branches on labels forced by observed conflicts. Its overhead depends exponentially on the number of exceptions at fixed module rank, and polynomially on the bit length of the finite quotient.

## Inputs and certificate

Let \(O=\mathbb Z[\eta]\) be the lower dyadic cyclotomic ring and \(\pi=1-\eta\). The two projections \(T_i\) map onto a common finite \(\pi\)-primary \(O\)-module \(C\) with pure kernels \(S_i\). HNF computes these identifications from a given cut. Assume both arms have positive rank and price both pure cases separately. Let \(a(c),b(c)\) be the cheapest squared energies of physically nonzero representatives of label \(c\). In particular a zero label costs its respective pure minimum. The mixed decision asks for a common label with \(a(c)+b(c)\le B\). [Physical arm costs](ADAPTIVE_GLUE_ORBIT_PRICES.md)

Call \((c,d)\) a conflict when \(c\ne d\) and \(a(c)+b(d)\le B\). A partition consists of a singleton for each label in \(X\), followed by the two remaining cells of an arbitrary affine \(O\)-coset and its complement. A certificate separates every conflict. On an empty cap this means that the two independent arm minima in each nonempty cell sum to more than \(B\). On a positive cap it allows a true match, including ties. Write \(s_*(B)\) for the smallest possible \(|X|\) over all such partitions. The full singleton partition makes the parameter finite. The coset basis, orientation and exceptions are all unknown.

Put \(L=\log_2|C|\) and \(d=\dim_{\mathbb F_2}(C/\pi C)\). The quotient of a rank-\(r\) projected arm has \(d\le r\). Every submodule of \(C\) needs at most \(d\) generators. Its preimage under a surjection from a free rank-\(d\) module over the localized discrete valuation ring is free of rank at most \(d\), and surjects onto the submodule. A trivial group needs one named-label test.

## Priced arm operations

Given an affine residue condition and \(h\) labels to exclude, use a binary \(O\)-composition series on \(C\). Expanding root-to-leaf paths of the \(h\) exclusions leaves at most \(1+hL\) complementary cosets. Intersect these with the condition, rejecting empty intersections by normal form and pricing the others by lower-field affine CVP. If a homogeneous physical search contains the forbidden origin, use nonzero SVP there. These operations retain the arm ranks. The trie uses the dyadic-primary hypothesis on \(C\). For general finite groups there is a separate physical-word exclusion operation at a cheap cap. [Prefix pricing](CONFLICT_DRIVEN_GLUE_PARTITIONS.md) · [Arbitrary-modulus exclusion](ARBITRARY_MODULUS_CHEAP_ARM_EXCLUSION.md)

At a closed threshold, learn the affine \(O\)-hull of the surviving labels. Find an affordable anchor and repeatedly adjoin the cheapest escaped label. In the quotient by the current hull direction, the complement of a point is a union of at most \(L\) cosets by its composition series. Intersect their pullbacks with the exclusion trie. Every enlargement at least doubles the direction order, so at most \(L+1\) stages suffice. With the anchor fixed, differences of the retained actual samples generate the final direction \(U\). Select a vector-space basis of their images in \(U/\pi U\). Those samples together with the anchor generate the whole affine hull by Nakayama's lemma, or by iteration to \(\pi^kU=0\). Hence **at most \(d+1\) actual affordable labels** witness the learned hull even if its index or the number of acquisition stages was large. [Affordable hull acquisition](AFFORDABLE_ARM_HULL_FEEDBACK.md)

## Searching both orientations

At a node with named labels \(X\), test every newly named class by pricing its two true fibers. A feasible pair answers YES. Otherwise obtain the cheapest remaining labels \(u,v\) of the left and right arms, with costs \(a_0,b_0\). Certify NO if an arm is empty or if \(a_0+b_0>B\). Price the opposite arms at \(u,v\) as well, returning any verified match. At this point \(u\ne v\).

A successful extension may name \(u\) or \(v\), so both are candidate branches. If it keeps both endpoints, the two floors stay fixed, even with ties. The active sets outside \(X\) are
\[
 A=\{c\notin X:a(c)\le B-b_0\},\qquad
 D=\{c\notin X:b(c)\le B-a_0\}.
\]
Every surviving element of \(A\) must share the side of \(u\), since it conflicts with \(v\). An element equal to \(v\) would have yielded a true match in the preceding test. Similarly every surviving element of \(D\) shares the side of \(v\). One orientation must place the remaining \(A\) inside the affine coset and the remaining \(D\) outside, or vice versa.

For the first orientation learn \(H=\operatorname{aff}_O(A)\) with an actual generating set \(A_0\) of size at most \(d+1\). Search the right arm inside \(H\), outside \(X\), through \(B-a_0\). If this search is empty, \(H\) separates the two active sets and certifies NO. Every affordable joint pair would have had a label in \(A\cap D\); the named singleton classes have already failed. Otherwise let \(y\in D\cap H\) be the actual returned label. Any successful extension preserving \(u,v\) and using this orientation must name at least one element of \(A_0\cup\{y\}\). Keeping them all would force the coset containing \(A_0\) to contain \(H\) and hence \(y\).

Run the reverse orientation too. Unless the decision has been made, branch by naming one member of the union of the two obstruction sets and \(\{u,v\}\). There are at most \(2d+6\) branches. A physical witness or a certified empty cap holds globally. Exhaustion of the limited budget with neither gives a decline. Induction on the budget proves there is no decline when it is at least \(s_*(B)\): either the search has already decided the input, or one branch names a member of a fixed successful exception set. This applies on YES because the obstructions used only distinct conflicts.

At budget \(s\) the number of lower-field calls and their non-oracle bit overhead are bounded by
\[
             (2d+6)^{O(s+1)}(1+s)(1+L)^3\operatorname{poly}(\mathrm{bits}).
\]
A hull step tests \(O(1+L)\) escape cosets against \(1+sL\) exclusion cosets. Each pullback contains the original pure kernel in its direction, so repeated restrictions have polynomial-bit presentations. At fixed \(r\) and \(s=O(\log^2 n)\) this gives quasipolynomial overhead times the price of the actual affine calls. A deterministic generic backup takes \(2^{O(\operatorname{rank}_{\mathbb Z} T_i)}\operatorname{poly}(\mathrm{bits})\) per call. [Deterministic Euclidean lattice algorithms](https://epubs.siam.org/doi/10.1137/100811970)

For minimization, clear physical grade denominators and start with a written incumbent. Within a bounded-budget trial, bisect integral caps, treating either a witness or a decline as the upper side and advancing the lower side only on a certified NO. Finish only at an attained grade with its preceding grade certified empty. If the last cap declines, increase the budget geometrically. The conflict sets grow with the cap, so \(s_*(B)\) is nondecreasing. Once the budget reaches \(s_*(\mu)\), every query through the true minimum is decisive. Larger caps may still decline. A pure candidate supplies an independent upper bound and witness. This accounts for ties and failed searches without assuming a small number of true minimizers.

## A physical limit to one binary split

There is a fixed-rank family on which any one binary predicate, including an arbitrary subset selected after seeing the Gram, needs exponentially many named exceptions at the last empty grade. Use the rank-six construction in the affordable-hull note with \(b=4\), modulus \(q=16\), lower-field ideal \(I\) and integer squared minimum \(\mu_0\). Its parent minimum is \(32\mu_0\). Set \(B=32\mu_0-1\). In left coordinates the label \(b e_1w\) is paired with \(b e_3w\) on the right: \(b h_1w=b e_1w\) and \(b h_2w=b e_3w\bmod qI^6\). The indicated physical tracks have unit weight on both sides. [Construction and minimum proof](AFFORDABLE_ARM_HULL_FEEDBACK.md#a-last-empty-grade-with-a-large-first-intersection)

Take \(W=\{0\ne w\in I:q_0(w)\le7\mu_0/4\}\). Use high-minimum dyadic ideals with \(|W|\ge\exp(c m)\) at lower degree \(m\), supplied by the periodic-packing estimate. Scaling to an integral ideal preserves the ratio of energies and the count. Use an integral normalization with \(\mu_0\ge1\). [Near-minimum shell count](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#exponentially-many-profiles-pass-the-voronoi-relevance-test-below-twice-the-minimum)

The left cheap labels of \(e_1w\), the right cheap labels represented by \(e_1w\) on the right, and the common labels \(c_w=b e_1w\) each form a set of \(|W|\) distinct labels. Indeed \(\|w-w'\|\le2\sqrt{7\mu_0/4}<4\sqrt{\mu_0}\), whereas a nonzero vector of \(4I\) has norm at least \(4\sqrt{\mu_0}\). Naming fewer than \(|W|\) exceptions leaves \(a_0,b_0\le7\mu_0/4\) and some unnamed \(c_w\). Both arm costs at \(c_w\) are at most \(16(7\mu_0/4)=28\mu_0\). Both are active since \(28\mu_0+7\mu_0/4\le B\). The cap is empty, so neither relevant endpoint can give an actual matched pair. The two endpoint conflicts force \(c_w\) onto opposite sides of any binary split. This proves the exception bound. Two input-derived affordable-hull predicates do certify the same empty cap. The lower bound applies specifically to one split plus singletons and permits the split to depend on the full physical input. [Two acquired predicates](CONFLICT_DRIVEN_GLUE_PARTITIONS.md)

