# Binary distance and two-sided search on balanced cubic graphs

Let \(n\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), and \(k\ge2\) a power of two. Use the coefficient squared norm \(q_0\). Consider the marked rank-two lattice
\[
   L=\{(x,y)\in R^2:y=Hx\pmod {kR}\},
   \qquad q(x,y)=q_0(x)+q_0(y).
\]
Let \(S\) be the binary support of \(H\). Assume its cardinality \(m\) is odd and every nonzero directed difference of two distinct members occurs at most once modulo \(n\). Both properties are checked directly. The odd augmentation makes \(H\) a unit modulo \(k\), since the residue ring modulo two is \(\mathbb F_2[X]/((X+1)^n)\). The metric scale \((\det G)^{1/(2n)}\) equals \(k\), by the index \(k^n\) in the ordinary cubic lattice.

## A joint certificate and complete integer search

Write \(w,v\) for the Hamming weights of a nonzero first component and the corresponding second component in the binary graph. Its \(w\) translates of \(S\) have pairwise overlaps at most one. Multiplicity \(a\) in one position loses \(a-(a\bmod2)\le 2\binom a2\) ones under addition in the binary ring. Hence
\[
       v\ge mw-w(w-1),\qquad w+v\ge w(m+2-w).
\]
For \(w=1\) the total is \(m+1\). For \(2\le w\le m\) the total is at least \(2m\), by concavity. For \(w\ge m+1\), invertibility gives \(v\ge1\), so the total is at least \(m+2\). For \(m>1\) equality at the minimum \(m+1\) therefore forces \(w=1\).

The pure signed \(k\)-axes supply an incumbent \(k^2\). If both coordinates vanish modulo \(k\), these axes and zero exhaust that ball. Otherwise divide by the largest common rational power \(2^j\), with \(j<\log_2 k\). The divided coordinates give a nonzero binary graph word because the seam and its inverse preserve rational divisibility up to the modulus. Thus the original cost is at least \(4^j(m+1)\).

If \(k^2\le m\), the first shell consists of the \(4n\) pure axes. If \(m<k^2=m+C<2m\), then **all** nonpure words through the incumbent have \(j=0\). For \(w=1\) the integer cost in excess of \(w+v=m+1\) is at most \(C-1\). Hence \(q_0(x)\le C\). Otherwise \(w\ge m+1\), giving \(q_0(y)\le m+C-w\le C-1\). Consequently every such word has an arm of squared norm at most \(C\). This coupling applies to arbitrary upper digits of the multiplier.

Enumerate the integer ball of squared radius \(C\) on each possible small arm. There are at most \((2n+1)^C\) words by the integer one-norm bound. Compute the attained residue on the opposite arm with \(H\) or its inverse and choose a coordinatewise centered lift \(b\). For an affordable lift \(y'=b+kz\), minimality of each \(|b_i|\) gives \(|kz_i|\le2|y'_i|\), so \(q_0(z)\le4\). Enumerate this polynomial-size ball, test the original cost and congruence, add the pure axes, and remove duplicates. This computes the entire ball through the incumbent and all nonzero shortest ties, including midpoint ties in the centered lifts. With a supplied graph it takes deterministic classical \(n^{O(C+1)}\operatorname{poly}(\beta)\) time in the original bit length \(\beta\). In particular \(C=O(\log n)\) gives \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\).

For \(k\ge4\) and \(m=k^2-3\), there is also a direct minimum formula. The total squared cost modulo two equals the sum of all coefficients modulo two, which vanishes because the augmentation of \(H\) is odd. The only possible minima are \(k^2-2\) and \(k^2\). The lower one occurs exactly when \(H\bmod k\) itself has a lift supported on \(S\) with every nonzero coefficient \(\pm1\). Indeed equality at \(m+1\) forces \(w=1\) and zero excess above the Hamming weight. Thus \(x\) is a signed monomial, and its partner is the signed, shifted coefficient lift of \(H\). The converse follows from \((1,H)\). The two-sided algorithm also returns every mixed tie at the upper grade when that is the minimum.

## An infinite family identifiable from the marked Gram

Here is an explicit size and valuation control for the support. Take an odd prime \(p\) and \(n\) the least power of two above \(128p^2\). Let \(k\) be the largest power of two with \(k^2\le p\), and take \(m=k^2-3\) for large enough \(p\). For \(0\le i<m\) set
\[
 t_i=2pi+(i^2\bmod p),\qquad s_i=16t_i+d_i ,
\]
where the residues lie in \([0,p-1]\) and two distinct indices have offsets 1 and 2 respectively, all other offsets being zero. Equality between two directed differences of the \(t_i\)'s first gives equal index differences: the discrepancy in the two residue differences has absolute value less than \(2p\). Reducing modulo \(p\) then gives equal index sums modulo \(p\), so the ordered pairs coincide for a nonzero difference. The offsets preserve uniqueness, since their discrepancies have absolute value at most four. The \(s_i\)'s lie in an interval of diameter less than \(n/2\), so directed differences remain unique on the cycle.

For \(\pi=1-X\), the reductions modulo \((2,\pi^8)\) send the binary support polynomial to \(h_0=1+X+X^2\). In characteristic two,
\[
  1+h_0\bar h_0=X^{-2}(X+1)^4 .
\]
Since \(v_\pi(2)=n\), this proves \(v_\pi(1+H\bar H)=4\) for every integer lift. For the literal binary lift the minimum is \(k^2-2\). Adding \(2X^j\) at any unoccupied site produces minimum \(k^2\). This gives both possibilities with exactly the same binary graph. In either case \(\mu/k=\Theta(n^{1/4})\). Both projections of the full lattice are \(R\); the ball in each projected lattice through the true grade contains at least \(2^m\binom nm\) integral vectors. This counts the cost of listing the two separate projected balls. The joint search above uses only polynomial time on this family.

For a graph hidden by a marked isometry and common rational rescaling, apply the following additional procedure on the promise of small \(s=v_\pi(1+H\bar H)<n\). Divide the input Gram by the rational gcd of its entries. The native content divides \(k^2\), and some graph pairing of \((1,H)\) with a signed rotation is odd because \(1+H\bar H\ne0\bmod2R\). Thus the resulting Gram has the native normalization. Recover \(k\) from its determinant and form \(T=L+kL^\#\). In the true cube the two columns modulo \(k\) are \((1,H)^t\) and \((-\bar H,1)^t\). This gives \([R^2:T]=2^s\), so the discriminant group of \(T\) has order \(2^{2s}\). Enumerate its marked integral unimodular extensions and find their norm-one vectors using the integral unit-ball decoder. The marked search and its original-bit and error contracts are given in [the hidden-cube construction](RANDOM_BALANCED_DYADIC_GRAPHS_WITH_A_PURE_FIRST_SHELL.md). For the explicit family \(s=4\), this finite group has order 256.

Keep extensions on which the returned axes generate a cubic lattice. Orthogonality of distinct unsigned unit axes follows from integrality and strict Cauchy–Schwarz. Each orbit of unsigned axes under the mark has length \(n\): a smaller orbit of length \(d<n\) would make \(J^d u=\pm u\), contrary to the irreducible minimal polynomial \(X^n+1\). The two orbits give actual marked coefficient coordinates. Check containment, that each projection of \(L\) is all of \(R\), that each pure intersection is \(kR\), and recover the candidate \(H\) by lifting \(1\) in the first arm. Try both orders of arms. Check the binary conditions in these coordinates; changing either signed representative only rotates the support. On any passing chart the preceding search returns the entire original shell. The true chart passes on the stated family. The result from just the marked Gram costs bounded-error quantum \(2^{O(\log^2 n)}\operatorname{poly}(\beta)\) for \(s=O(\log^2 n)\) and \(C=O(\log n)\), using the deterministic tests on each chart. Its probability qualification belongs to the complete list decoder. No random-seam hypothesis is used here.

## A later binary digit on graphs congruent to the identity

Suppose a graph is explicitly supplied at modulus \(k=DM\), with \(H=1+DA\), \(D\ge4\) a power of two and \(M\ge2\) dyadic. Put \(d=D/2\). The integral change of variables on graph words
\[
 z=(y-x)/D,\quad t=x+dz,\qquad (x,y)=(t-dz,t+dz)
\]
is a bijection to \(z=Pt\bmod M\), where \(P=(1+dA)^{-1}A\). The denominator is a unit since \(d\) is even. The original cost is \(2(q_0(t)+d^2q_0(z))\). Any chosen \(P\) is realized by \(A=P(1-dP)^{-1}\bmod M\). If \(P\) is a unit, try its binary support and that of its inverse. The pure \(t\)-axis gives a cap \(M^2\) in the divided cost. The unweighted cost is bounded by the divided cost. If either support satisfies the difference test and \(M^2=m+C<2m\) with \(C>0\), the preceding two-sided search at modulus \(M\) followed by the exact weighted test lists the full original first shell. The case \(M^2\le m\) also follows directly. The transform and both multiplier inversions use polynomially many original bits, including when the original modulus has large numerical size.

For an instance with a mixed winner in these coordinates take \(D=4\) and the binary signed support to be that of \(P^{-1}\), with \(m=M^2-5\), constructed as above. Use the literal support as the lift of \(P^{-1}\). The admissible pair \((t,z)=(P^{-1}_{\rm lift},1)\) has divided cost \(m+4=M^2-1\), below every nonzero pure word. The lower bound \(m+1\) applies to all mixed words even before charging the extra \(3q_0(z)\). Since \(q_0(z)\ge1\) on a mixed word, \(m+4\) is the exact divided minimum. The original determinant scale is \(k=4M\), giving a growing normalized minimum of order \(n^{1/4}\). The original graph has the monomial 1 as its entire first binary digit. Recovering this shifted chart here assumes the native graph is written. Arbitrary further digits or arbitrary outputs of the [general graph reduction](../../DYADIC_GRAPH_LIFT.md) need not meet the difference and cap tests.

The polynomial construction of the support and the use of translates with small overlap appear in the [earlier discriminant lift](../../RANK_TWO_UNIMODULAR_DISCRIMINANT_LIFT.md). The preceding cap dichotomy and two-sided search on a balanced cube were developed in parallel with the coarse-modulus construction in the accompanying research discussion. The [exact replay](../../../code/research-audits/dyadic-single-row/check_binary_distance_balanced_graphs.py) compares an exhaustive small graph ball to the two-sided search and checks both minimum grades and the delayed-digit construction on a larger support.
