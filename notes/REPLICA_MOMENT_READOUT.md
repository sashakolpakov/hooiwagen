# Batched physical readout and certified donor runs

The terminal sampler in [Replica terminal sampling](REPLICA_TERMINAL_SAMPLING.md) prices actual support-disjoint half-tape pairs inside a root window. It uses exact range queries and support inclusion–exclusion. The aggregate can also carry integer moments of a physical mark. This yields two exact batched readouts and a smaller physical rank decoder on the same tapes.

## Carry moments through the root once

Let each half have an additive integer mark \(A(u),A(v)\). A balanced positional code with base greater than twice the coordinate bound packs the full physical parent, because \(A(u+v)=A(u)+A(v)\). A normalized scalar grid index on a known discrepancy AP can also be written as a sum of two half marks. Clip the root with every written guard before taking the moments. For the base operator, augment the independent right subset and range indexes with prefix sums of \(1,A(v),\ldots,A(v)^t\). Each query returns the same vector of exact moments, and the support inclusion–exclusion gives the moments of its actual disjoint completions. On a named exact target a dictionary indexed by raw label and support subset suffices. Apply the binomial translation by \(A(u)\) before summing the left records. These operations price
\[
                          m_j=\sum_{(u,v)\ {
m accepted}} A(u+v)^j\qquad(0\le j\le t).
\]
The result uses only actual marginal tape entries. The prefix vectors cost \(t+1\) times the integer storage of their scalar counts, and the binomial shifts take polynomial work in \(t\) and the mark bit length. On a fully allowed disjoint product of two tapes, directly multiply and sum the two marginal moment sequences. In this case each new order needs one power update per half record and \(O(t)\) new binomial terms.

### Recover a small physical support

An occupied root can represent the same parent many times. Suppose it has \(K\) distinct physical codes, with positive unknown integer multiplicities. For a trial degree \(d\), fit a monic polynomial \(P(X)=X^d+\sum_{j<d}c_jX^j\) by the exact Hankel normal equations for minimizing \(\sum P(A)^2\). Recompute the resulting residual from the same moments through degree \(2d\). A zero residual certifies that the polynomial vanishes on all actual physical codes. The least possible successful degree is exactly \(K\), since the degree-\(K\) product over the actual distinct codes exists. Solve for the roots and recover their exact weights by Vandermonde linear algebra. A trial doubling of the marked degree makes the success price depend on the attained \(K\), with every failed degree charged. When the weights are known to be constant, Newton identities with the divided moments also recover the root polynomial.

Every root of the minimal successful polynomial is an actual code. This follows either from minimality or from the equality of its root count with the Hankel rank. A deterministic extractor uses Sturm counts on half-integer intervals with a bit-polynomial Cauchy root bound. Keep only intervals containing a root, bisect their integer candidates, and test proposed roots by exact substitution. There are at most the degree times the root-bound bit length many retained subdivisions. The signed subresultant implementation gives bit-polynomial arithmetic. Decode the balanced coefficients and verify the original energy and residue. A singleton needs only its population, first and second moments. The method makes one batch of exact root marks and bypasses per-digit prefix descent on a thin physical layer. A large attained support can still exceed the moment budget.

## Recover all runs on an injective donor grid

Suppose the physical records in the chart are unambiguous and inject into an AP. Normalize its finite candidate domain to integer indices \(0\le i<L\). Let \(f_i\in\{0,1\}\) indicate actual occupancy, with zero exterior, and let its \(K\) maximal runs be \([a_j,b_j)\). This injectivity can be supplied by the chart geometry, or by fixed parity and orientation excluding antipodes at the certified first cap. [Injective donor cells](REPLICA_TERMINAL_SAMPLING.md#acquire-occupied-pieces-on-an-injective-chart)

Write the signed jump moments as
\[
 \mu_e=\sum_{j=1}^K(a_j^e-b_j^e)=\sum_{i=0}^{L-1} f_i\bigl(i^e-(i+1)^e\bigr).
\]
They are an exact triangular transform of the root occupancy moments. The signed jumps can cancel at low orders. Their special weights give the sharper formal series
\[
 \exp\left(-\sum_{e\ge1}\frac{\mu_e}{e}z^e\right)
             =\frac{\prod_j(1-a_j z)}{\prod_j(1-b_j z)}.
\]
For a trial upper bound \(k\) on \(K\), compute series coefficients through order \(2k\) by differentiating the exponential identity. Solve the \([k/k]\) Padé equations by rational linear algebra. If \(k\ge K\), every such rational solution, after cancellation, is the actual one. Cross multiplication gives a polynomial of degree at most \(2k\) with a zero through order \(2k\), so it vanishes identically. Reverse the reduced numerator and denominator and apply the same integer-root extractor. A zero start is invisible to the formal series and is recovered from the equality of the number of starts and stops. Check integer endpoints, alternating starts and stops, and the grid bounds. This uses occupancy moments through degree \(2k-1\) for the proposal.

The following positive certificate rejects a faulty proposal even when the signed moments fit. For a proposed binary grid \(\widehat f\), let \(Q(X)\) have one factor \(2X-(2b-1)\) for every interior boundary \(b\). Orient the overall sign so that \(Q\) is positive on the proposed runs and negative on their complement. It has no zero on the grid. Then
\[
              \sum_{i=0}^{L-1} Q(i)(\widehat f_i-f_i)\ge0
\]
with equality exactly when all occupancy bits agree. The proposed sum is computed by Faulhaber sums on the reported intervals. The actual sum is a linear combination of the already priced occupancy moments, with at most one extra degree for the case when all boundaries are interior. This tests the entire support profile with one equality and uses zero additional interval queries. The actual binary-occupancy premise is essential to the pointwise sign argument. An overfull fixed-parity oriented chart can instead provide a shorter native half-difference as in the original exact scalar interval tester.

Double \(k\) on any failure. At \(k\ge K\) the exact shape is recovered and passes the sign certificate. This gives a deterministic exact AP availability cover at a cost governed by the number of occupied runs, the priced moment contraction and the bit length. In particular no factor of the numerical width enters the number of exact interval queries. Without affordable moments or a small number of runs, the method can report the tested degree exhausted. Separate charts retain their paid availability and half-tape requirements.

## Compile a right-rank query into static ordinal lists

For a single sample from a large supported terminal layer, even a thin-code solver may be impractical. Put the physical right ordinal **last** in the orthogonal index, after all its modular coordinates. For a fixed left record, translate the terminal interval to an ordinary right ordinal interval by binary search in score order. The other modular inequalities give the same finite family of orthogonal boxes as in the existing terminal pricer. Their canonical secondary leaves now hold sorted lists of right ordinals. Clipping each leaf to the ordinal interval contributes one signed list slice, with the inclusion–exclusion sign of its support subset. Summing slice lengths gives the exact count used in the left preflight.

After choosing the left row by a single rank in the whole terminal population, compile its list slices once. For the next bit of the right ordinal, intersect each active slice with the lower half of the global ordinal interval. Sum the signed lengths, select the branch containing the rank, subtract the lower mass when appropriate and keep the corresponding clips. Each individual right record has final weight zero or one by support inclusion–exclusion, so every actual prefix count is nonnegative and the last interval yields an original record. With \(J\) compiled lists this takes \(O(J\log^2 N)\) ordinary comparison work for \(N\) right records, with no further modular rectangle queries. A static sparse ordinal prefix tree attached to each canonical list gives \(O(J\log N)\) readout at an additional logarithmic index-space cost. The axis permutation alone uses the same nested range-tree space bound as the earlier count. The measured source preparation must still pay for any large number of support subsets or range clauses.

## Exact controls

Run `python3 experiments/replica_moment_readout.py`. On \(n=16,p=1153,\omega=194\), one root chart at the original grade four has 12 native allocation histories for four distinct physical parents. Nine exact moment coordinates recover the four words and multiplicity three each. This uses 450 existing half records and zero adaptive physical prefix queries. The signed-binary donor chart at \(n=16,p=65537,\omega=2\) has 32,512 occupied keys on its 32,768-element grid, in three maximal runs. Blind guesses of one and two runs are rejected, and the four-run degree budget returns all exact boundaries. It uses nine integer root coordinates, 3,056 half-power updates, 44 binomial terms and zero additional interval queries. The prior binary interval decomposition tested 31 intervals. These counts describe arithmetic operations of different sizes.

For the ambiguity control, occupied points \(\{0,3\}\) and the proposed interval \([1,3)\) have the same population and first power sum. The one-run Padé proposal indeed chooses \([1,3)\). The degree-two sign moment rejects it. All 256 binary occupancy patterns on eight indices are independently recovered and certified.

Run `python3 experiments/replica_rank_lists.py` for the same 5,316-history native wide-carry terminal source. Both factorizations unrank the identical prescribed physical rank and return trajectory \((0,-1,-10)\), with a verified grade-four first word. The prior final readout makes 24 rectangle queries and 590 range-node visits. Compiling the selected row makes four rectangle queries and 88 node visits, giving 12 signed slices. Six right-rank bit decisions then need only 29 signed slice-prefix terms. The permuted static index and preflight cost 55,633 index memberships and 15,767 rectangle-node visits, compared with 56,852 and 20,070 in the prior axis order. The scripts also check 4,403 exact ranks on 300 independent support-overlap and score-tie controls. These are charged improvements on written half tapes. Producing affordable half tapes or small-run covers on arbitrary dense inputs remains open.
