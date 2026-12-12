# A native word from the derivative of a fully covered lane prediction

Let \(n=mb\) be dyadic, \(Y=X^b\), \(F=\mathbb Q(Y)\), \(P=(p,X-\omega)\), with \(\omega\) of order \(2n\) modulo \(p\). Write \(\theta=\omega^b\) and \(f=\sum_{j<b}X^j f_j(Y)\). The squared norm is the ordinary coefficient energy. Given tables \(g_{ij}\in\mathbf F_p\) and exponents \(a_i\bmod 2n\), the predictions of occurrence \(i\) are
\[
                         g_{ij}+c_i\omega^{a_i j}.
\]
Suppose there are \(L\) occurrences and unknown amplitudes such that a strict majority equals \(f_j(\theta)\) at **every** lane of some nonzero native word of energy at most \(B\). Tables may be repeated, with different amplitudes. Use the ordinary affordable scalar-lane decoder in \(F\), for example when \(p^{1/m}\ge3\sqrt B\). Its calls return the unique affordable lift or empty with the stated amplified success probability. [Decoder assumptions and odd-mode pair seeds](TWO_LANE_AMPLITUDE_SEEDS.md)

When every mode is even, a search using just these tables returns a native word of energy at most \(q(f)\). The result also holds for arbitrary mixtures of even and odd modes if \(b>LD\), where \(D\mid b\) is dyadic and \(p^{D/n}\ge3\sqrt B\). In particular a covered global minimum yields a global minimum. These statements require full majority coverage and an acquired supplier family. The rank alternative below also applies with a charged set of erased lanes.

## Leave the root amplitude free

At each good lane the set of correct suppliers has more than half the occurrences. Every two such sets intersect. The union of the correct sets consequently has a connected graph, joining two suppliers if they agree correctly at a good lane. Enumerate subsets of occurrences and labelled spanning trees on them, with one lane named on each edge. For the true subset take the union just defined. Removing inactive occurrences preserves strict majority. All other trials may be used because every final output is explicitly verified.

Use a free scalar \(t\) for the root amplitude. Across an edge from parent \(i\) to child \(k\) at lane \(j\), equate their predictions. This expresses the child's amplitude as a known affine function of \(t\), with leading coefficient a power of \(\omega\). Thus on each lane every active supplier now has a written prediction
\[
             \omega^{\kappa_i+a_i j}t+d_{ij}.
\]
For every pair of predictions at the same lane with distinct leading coefficients, try the unique scalar making them equal. At each tried scalar take the majority, decode every lane, then check the original native equation, energy and nonzero condition. Parallel unequal affine functions never meet. If none of these trials used the true scalar, every equality between correctly agreeing suppliers at that scalar is an identity. On each good lane there is therefore a strict majority of *identical functions*, read directly from their coefficient pairs. For a full-coverage trial retain these laws if present on every lane, writing them as
\[
                      f_j(\theta)=\omega^{l_j}t+d_j.
\]
At any two good lanes \(j,k\), a shared correct occurrence \(i\) forces \(l_j-l_k\equiv a_i(j-k)\pmod{2n}\).

## Use the original prime equation

Construct and physically reduce the known polynomial
\[
                       H(X)=\sum_{j<b}X^{j+l_j}\in\mathbb Z[X]/(X^n+1).
\]
The native equation is \(H(\omega)t+\sum_j\omega^j d_j=0\). When \(H(\omega)\ne0\), it gives a single scalar to decode. When \(H(\omega)=0\), the polynomial \(H\) itself is native. To use this second case one must prove it is nonzero and affordable. If the intercept sum is nonzero this chart cannot describe the asserted target, although any individually verified native output is still valid.

For all-even modes, \(1+a_i\) is odd. For distinct good lanes \(j,k\), the shared occurrence yields
\[
     (j+l_j)-(k+l_k)\equiv (1+a_i)(j-k)\pmod{2n}.
\]
The right side has exactly the dyadic valuation of \(j-k\), which is less than \(\log_2 b\). Thus the exponents are pairwise distinct modulo \(b\). For full coverage, \(H\ne0\) and \(q(H)=b\). Also try \(t=-d_j\omega^{-l_j}\) on every lane. If the true word has a zero lane this list contains its scalar. Otherwise \(q(f)\ge b\), so a vanishing native derivative really supplies a word at least as short. Explore all branches and return the cheapest verified word. Wrong trees need no structural assumptions.

## A mixture of parities

Use the ordinary pair stage for the odd modes. If one odd occurrence matches two lanes in a single physical \(D\)-class, the embedded pair has two disjoint coefficient blocks over \(F\) inside \(\mathbb Q(X^D)\). Its squared energy is at most \(B\), so the named-residue decoder recovers the amplitude. Propagate this scalar along every enumerated tree rooted at that occurrence and verify its full majority. This is the pair method in the linked note.

Suppose the true tree has not been recovered in this way. Each odd occurrence then matches at most \(D\) good lanes. At most \(LD\) good lanes have any correct odd supplier. At a lane outside this set, its exponent \(j+l_j\) is distinct modulo \(b\) from the exponent of **every other good lane**, by the shared even occurrence and the preceding valuation calculation. Within any one physical \(D\)-class every two good lanes also have distinct exponents modulo \(b\), since sharing a correct odd occurrence would have seeded it. Hence any residue modulo \(b\) occurs at most \(D\) times in the derivative. Signed negacyclic reduction gives \(q(H)\le D b\) by Cauchy on each occupied coefficient. If \(b>LD\) and coverage is full, at least one term survives even modulo its own \(b\)-residue without cancellation, so \(H\ne0\).

Try every affordable lane digit of energy at most \(D\) on each named law and solve it for \(t\). Integer coefficient vectors at that energy have \(\ell^1\)-length at most \(D\), and can be generated in \((2m+1)^D\) signed unit-step trials with padding. If the true scalar was not among these trials, every true lane has energy greater than \(D\), so the known native derivative in the zero-sum case has energy below \(q(f)\). A small lane or the native equation thus suffices in the mixed case above, without choosing a physical value in a full-size lane alphabet.

For a written supplier inventory of size \(G\), even trying unknown exponents and lists of occurrences costs at most \((2nG)^L\). The subset, rooted tree and edge labels together cost \((1+bL)^{O(L+1)}\). Per tree the finite crossings and linear native price add \(O(bL^2)\) scalar candidates, plus \(b\) zero-digit trials in the all-even case or at most \(b(2m+1)^D\) light-digit trials in the mixed case. Each candidate costs polynomially many field operations and affordable-lane calls. Odd pair acquisitions add polynomially many decoder calls per trial list, including every failed pair. Standard repetition with a union bound covers the full number of calls. The total is quasipolynomial at polylogarithmic \(L,D,\log(2+G)\) with the named lane decoders. The original scalar-cancellation branch singles out a native *word* and may return a different word of the same or lower energy than the target.

## A rank alternative with erased lanes

On a free tree with at most \(h\) wrong lanes, guess their positions and retain the majority laws on the other lanes. Group these known lanes by \(l_j\bmod D\), choosing \(D\) here with \(p^{D/n}\ge3\sqrt{2B}\). Consider two good members \(j,k\) of one group. Their difference at the native prime gives a named residue for \(f_k-X^{l_k-l_j}f_j\) in \(\mathbb Q(X^D)\). If \(l_k-l_j\not\equiv0\bmod b\), its physical blocks are disjoint and have total cost at most \(B\). Decode, read one original full lane and hence \(t\). Any such seeded scalar supplies all the good lanes; the remaining \(h\) lanes still need completion or enter an affine child.

If no such transverse pair exists among the good lanes, each group has a common exponent modulo \(b\). In each nonempty group choose its first good lane \(j_0\). For every other member \(k\), write \(l_k-l_{j_0}=b t_k\bmod 2n\). Decode the named difference \(f_k-Y^{t_k}f_{j_0}\) over \(F\), using the bound \(q(f_k-Y^{t_k}f_{j_0})\le2B\). This leaves one free \(F\)-coordinate per group and one per erased lane. Keep the original native equation and metric on the resulting affine flat of dimension at most \(D+h\) over \(F\), by integer normal forms. This gives a preserving reduction when \(D+h<b\); exact CVP on that flat has ordinary dimension at most \(m(D+h)\). The cut alone does not imply a quasipolynomial price at large \(m\).

## Checks

The [dependency-free replay](../code/experiments/even_mode_native_closure.py) exhausts the three-supplier slope and phase patterns at \(n=b=4\), normalizing the first constant phase to zero. It verifies the permutation for 496 full-coverage all-even settings and the mixed no-odd-seed bound for 384 full-coverage settings at \(D=1\). A second planted regression uses \(n=16,b=8,p=2113,\omega=2005\) and even modes \(6,14,22\). The field-lane decode is checked by an injective bounded dictionary. The free-tree search tries 26 distinct relative settings. Finite equality crossings, zero-lane trials and nonvanishing native linear rows produce no affordable word. The zero-sum derivative produces one nonzero native word of squared length eight. The prime and modes were selected to exercise this branch. The regression does not claim that grade eight is the first shell or that the planted tables arise on arbitrary inputs.
