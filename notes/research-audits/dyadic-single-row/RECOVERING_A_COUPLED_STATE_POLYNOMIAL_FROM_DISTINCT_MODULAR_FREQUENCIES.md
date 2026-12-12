# Recovering a coupled state polynomial from distinct modular frequencies

Use centered numerator coordinates of the [written split-prime cyclic model](SHORT_RATIONAL_RECURRENCES_IN_CENTERED_SPLIT_PRIME_TRACKS.md), with \(r\) tracks at dyadic degree \(n\), nonzero label, and prime \(p\equiv1\bmod 2n\). Track \(j\) can be read in its own unknown odd signed stride, with residue progression \(a_j b_j^i\), \(a_j\ne0\bmod p\). Once a stride has been tried, its \(b_j\) is known. On one protected first, suppose these simultaneous physical coordinate readings are linear observations of a rational state of dimension at most \(d<n\). There is a single unknown rational transition matrix that updates the state correctly except at \(k\) starts. The state coordinates, observation matrix and transition matrix may all have arbitrary height. The state model is needed only on a length-\(n\) segment; allow the signed seam as one additional failed transition.

Suppose also that \(d\) specified scalar witnesses are linear observations of this same state. Their unknown values are integers of magnitude at most \(p^t\), for a specified \(t\ge1\), and on the protected word the \(j\)-th witness is congruent to \(a'_j\beta_j^i\bmod p\) with \(a'_j\ne0\). The \(\beta_j\) are known, nonzero and pairwise distinct. Examples include the original coordinates in \(d\) different strides. A monomial of degree \(h\le t\) in the centered coordinates has the required magnitude and its frequency is the product of their frequencies with the indicated exponents. For monomials the substantive extra hypothesis is that their *actual values* are observations of the same linear state; their residue formulas alone do not imply that. Different total degrees can provide distinct frequencies even when the physical tracks have a common stride.

Under these promises there is an exact original shortest-word algorithm at arbitrary prime height. It recovers the physical annihilating polynomial by planar Gauss reduction. For fixed \(r,d,t\) its bit cost is \(n^{O_r(k+1)}2^{O_r(dk+d)}\operatorname{poly}(\beta)\) with constants depending on \(d,t\). The construction permits reducible characteristic polynomials. The proof below shows why the full spectrum is visible on this particular witness portfolio.

## Determining the primitive characteristic polynomial

Write \(F\) for the primitive integer polynomial proportional to the characteristic polynomial of the state transition, taking its leading coefficient positive. By Cayley–Hamilton every actual observed sequence obeys \(F(E)\) on stretches where all the necessary transitions succeed, where \(E\) advances the state index. If \(F\) has a factor \(T^a\), remove it, discarding at most \(d\) initial sites on a successful stretch; call the resulting polynomial \(F_0\). It has nonzero end coefficients. A nonzero state of dimension less than \(d\) is also allowed at this point.

Set \(m_0=4d(1+(t-1)d)\). There is a long successful stretch within the segment if
\[
                   n>(k+1)(m_0+4d+4).
\]
Indeed the at most \(k\) failed interior transitions leave at least \((n-1-k)/(k+1)\) consecutive successful transitions on some interval. Even after discarding the initial sites, each witness has a clean window of bounded integer entries of length \(\ell\) with \(\ell-2d+1\ge m_0\). When the displayed inequality fails, exact SVP on the written lattice in dimension at most \(rn\) costs \(2^{O_r((k+1)(m_0+d))}\operatorname{poly}(\beta)\), which suffices in the fixed-parameter assertion.

On this window extend each witness bilaterally over \(\mathbb Q\) with \(F_0\). Its primitive minimal annihilator \(G_j\) has degree \(1\le d_j\le d\) and divides \(F_0\) by polynomial division and Gauss's lemma. Each sequence is nonzero at every site by its residue amplitude. Reducing an interior recurrence gives \(G_j(\beta_j)=0\bmod p\). The Hankel determinant estimate from the linked centered-track proof applies with the present larger entry bound. For \(m_j=\ell-2d_j+1\),
\[
       M(G_j)^{m_j}\le
          \frac{d_j!(2p^t)^{d_j}}{p^{d_j-1}}
                \le 2^d d!\,p^{\,1+(t-1)d}.
\]
The denominator follows by subtracting \(\beta_j^v\) times the first column from column \(v\) of the two-shift Hankel pencil; its determinant has content divisible by \(p^{d_j-1}\). The primitive polynomial of the \(m_j\)-th powers of the roots has Mahler measure \(M(G_j)^{m_j}\) and divides this determinant up to an integer scalar. No characteristic polynomial of the unknown transition is computed to apply the bound.

The primitive least common multiple \(G_*\) of the \(G_j\) divides \(F_0\) in \(\mathbb Z[T]\). Its reduction is nonzero by primitivity, and all \(d\) distinct residues \(\beta_j\) are roots. Therefore \(\deg G_*\ge d\). All the degree bounds must be equalities: \(G_*=F_0=F\) up to sign. In particular the leading coefficient \(f_d\) is a \(p\)-unit and
\[
       f_d^{-1}F(T)\bmod p=\prod_{j=1}^d(T-\beta_j).
\]
This argument excludes singular, repeated, and invisible characteristic factors in a passing state, without assuming rational irreducibility. It uses the known distinct residues across the witnesses; one residue alone leaves the other factors undetermined.

The integer \(G_*\) divides the product of the \(G_j\), and every complementary nonzero integral factor has Mahler measure at least one. Hence
\[
       \|F\|_\infty\le 2^dM(F)
               \le 2^d(2^d d!)^{1/4}p^{1/4}.
\]
For \(p>4\,2^{4d}(2^d d!)\), each pair \((f_d,f_i)\) has norm strictly less than \(\sqrt p\). Compute the coefficients \(s_i\) of the known monic residue product. In the planar lattice \(v\equiv s_i u\bmod p\), a shortest vector and the primitive reduction of \((f_d,f_i)\) are collinear: an independent pair would have determinant a nonzero multiple of \(p\) of absolute value less than \(p\). Thus planar Gauss reduction gives \(f_i/f_d\) exactly, including zero coefficients. Clearing denominators and integer content recovers \(F\). Reject any missing denominator or wrong degree on false trials. At smaller primes scanning all \(p\) labels and their centered words takes \(2^{O(d\log(2d))}\operatorname{poly}(\beta)\) work. Check the original lattice and compare exact physical grades; the protected word is centered, and the ordinary integer axes also handle a zero-label tie in the full Euclidean cube.

## Original-word search

For the now known \(F\) try all sets of at most \(k\) failed transitions, with the segment seam allowed as a fixed extra start. An \(F\)-equation on a physical coordinate can fail only when its next \(d\) transitions meet that set. The corresponding expanded union has at most \(d(k+1)\) starts in the simultaneous state ordering. On physical track \(j\) use its actual signed forward stride \(E_j\) and impose \(F(E_j)\) at all other starts. Each map \(F(E_j)\) is invertible over \(\mathbb Q\) since \(E_j\) has minimal polynomial \(T^n+1\) and \(\deg F<n\). Thus these exact rational equations have joint kernel dimension at most \(rd(k+1)\). Intersect with the genuine original lattice and any supplied rational section by integer normal forms, solve SVP in its given metric on each nonzero intersection, and compare actual feasible words. On a correct trial the protected first is in the intersection. Auxiliary monomials impose no additional terminal equations and require no nonlinear inverse.

The stride choices cost at most \((2n)^r\) and the failed-set choices at most \((1+n)^{O(k)}\). All successful and unsuccessful planar reconstructions use polynomial binary precision. With more than \(d\) offered witnesses, select \(d\) with distinct frequencies if the entire offered bank obeys the state promise. If only an unspecified subset does, its subset-selection cost must be included. The method does not guarantee such witnesses on arbitrary cyclic inputs or determine the unknown observation matrix; it acquires the full common polynomial and a bounded-dimensional original search.
