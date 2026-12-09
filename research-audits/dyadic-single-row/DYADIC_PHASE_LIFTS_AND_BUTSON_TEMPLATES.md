# Dyadic phase lifts and a Butson formulation of the first minimum

Alexander Kolpakov

There is a polynomial-size reduction of unrestricted fixed-rank marked SVP threshold queries to completion of a **Butson matrix with prescribed entries and signed equality constraints** over dyadic roots of unity. The same phase representation prices the cheapest one-bit lift of a named point. It uses the [all-input dyadic graph reduction](../../DYADIC_GRAPH_LIFT.md). The [odd-modulus power congruence](SAME_RANK_POWER_CONGRUENCE.md) is a separate presentation.

## The tower and its objective

Write the compiled graph as \(e=Hx\bmod Q\) in ordinary coefficient coordinates, where \(Q=2^k,\ x,e\in\mathbb Z^D,\ D=rn,\ H\equiv I\bmod2\). Put \(\omega=\exp(2\pi i/Q)\). Its residues are exactly the phase vectors
\[
              u_j=\omega^{x_j},\qquad v_i=\prod_j u_j^{H_{ij}}.
\]
Every choice of \(u\in\mu_Q^D\) gives one point. Its least squared coefficient cost is the sum of squares of the centered exponents of both arms. At the identity the least nonzero lift costs \(Q^2\). The minimum is therefore the lesser of \(Q^2\) and the least cost among nonidentity phase points.

Squaring phases reduces from \(2M\) to \(M\). At a named parent \((x,e)\bmod M\) choose integer representatives and compute \(c=(Hx-e)/M\bmod 2\). Its children have representatives \(x+Ma,e+Mb\) with \(a,b\in\{0,1\}^D,\ b=a+c\bmod2\). At each coordinate test the two choices for \(a_i\), center both entries modulo \(2M\), and take the smaller squared cost. Summing these independent minima gives the cheapest child in polynomial bit time. At the identity parent one can require a nonidentity child by enforcing one nonzero choice at least extra cost.

For \(H=3\) the squared minimum modulo four is two, attained by \((1,-1)\) and its negative in a single coefficient lane. Modulo eight the first words instead use \((2,-2)\) and its negative. Their projections have squared cost eight modulo four. The graph also admits a separate integral half-sum/half-difference change of variables that rescales all energies and changes the next multiplier. Its proof describes when another such change is available. [Exact integral Hadamard step](../../DYADIC_GRAPH_LIFT.md#an-exact-integral-hadamard-step)

The cost rank of a winning parent can be exponential. For unary degree \(n\), choose dyadic \(M\ge4\sqrt n+4,\ Q=4M^2,\ a=1-M/2,\ H=(a+M)/a\bmod Q\). The denominator is a unit, and \(H\equiv1\bmod M\). The top graph is an orthogonal sum of \(n\) index-\(Q\) planes, each containing the primitive \(w=(a,a+M)\). An independent vector has area with \(w\) at least \(Q\), hence length at least \(Q/\|w\|>\|w\|\), since \(\|w\|^2=M^2/2+2<Q\). Thus the entire top first shell uses one copy of \(\pm w\). Each projection at level \(M\) has cost \(2(M/2-1)^2>2n\). All \(3^n-1\) nonzero ternary parents \((x,x)\) are cheaper and lift algebraically; none carries a top minimum. Negacyclic rotation acts freely on these words, so \((3^n-1)/(2n)\) cheaper rotation orbits remain. This counts the work of explicitly scanning parents by coarse cost. The displayed scalar instance admits direct planar optimization.

## Completing several levels above a specified parent

At any \(M\mid Q\), write \(c=(x_0,e_0)\) for the centered representatives of a specified point, with either consistent convention at the endpoints. Every actual integral lift has the form \(c+My\) with \(y\in\mathbb Z^{2D}\). For \(y_i\ne0\),
\[
      |c_i+My_i|\ge M(|y_i|-1/2)\ge M|y_i|/2 .
\]
Consequently every lift through squared energy \(B\) has \(\|y\|_1\le\|y\|_2^2\le4B/M^2\). Enumerate signed coordinate updates, pad shorter sequences with a zero update, and test the full congruence at \(Q\), nonzeroness, and exact energy. There are at most \((4D+1)^{\lfloor4B/M^2\rfloor}\) sequences. Sorting the distinct correction vectors before output deals with repeated sequences and retains both signs of every tie. At the identity this also tests nonzero lifts in the zero residue class. This is the centered-coordinate case of [search by rounded integral readings](../../PAIRING_SEARCH.md).

There is a useful cap independent of the choice of \(H\). The graph in ordinary dimension \(2D\) has covolume \(Q^D\). Minkowski's convex body theorem on a cube of half-width \((1+\epsilon)\sqrt Q\), followed by \(\epsilon\downarrow0\), gives \(\mu_Q\le2DQ\). Also \(\mu_Q\le Q^2\) by an axis. At any named parent with \(M^2\ge8DQ/\log_2(2D)\), all fine lifts through the global cap \(2DQ\) can therefore be listed in \(2^{O(\log^2(2D))}\operatorname{poly}(\beta)\) time. One can use the smaller compiler cap when available. For \(k=\log_2 Q\gg\log D\), the named address needs only about \(k/2+O(\log D)\) low bits per input coefficient. Once \(M>2\sqrt B\), each residue admits at most one integral lift through \(B\), obtained by testing its centered representative.

Here is why lower-level data alone cannot always specify that address. Choose dyadic \(M_0\ge16\), a visible level \(L\) divisible by \(M_0\) and a power of two, and \(Q=4L^2\). For each odd integer \(a\in[M_0/4,M_0/2)\) set the scalar \(H_a=(a+L)/a\bmod Q\). Every multiplier is the identity modulo \(L\), so the entire tower of graphs, costs and reductions through \(L\) is the same. In one coefficient plane \(w_a=(a,a+L)\) is primitive since \(\gcd(a,L)=1\), and \(\|w_a\|^2\le(1/2)^2 L^2+(3/2)^2 L^2<Q\). Any independent word has area with \(w_a\) at least \(Q\) and hence greater length. The fine shell in \(D\) independent planes consists of the signed single-site copies of \(w_a\). Their reductions at \(M_0\) have a single occupied lane with value \((\pm a,\pm a)\); two different choices of \(a\) have disjoint winning-parent sets even modulo common signed rotation. With \(M_0=2^D\) and \(L=M_0\), a lower-data-only list guaranteed to hit a winning parent for every completion needs at least \(2^{D-3}\) entries, while each multiplier has \(O(D)\) bits. Reading the full scalar permits ordinary planar lattice reduction on this family.

## A row correlation gives the exact minimum

The compiler supplies a squared-energy upper bound \(B_g\ge\mu\) independent of its final choice of modulus. Require \(Q\ge16B_g\) before rounding \(H\), at polynomial bit cost. On the concatenated phase row \(z=(u,v)\), minimize the nonidentity deficit \(L=\sum_i(2-z_i-z_i^{-1})\). This maximizes its real correlation with the all-ones row. Writing \(q\) for the centered squared length and \(E=Q^2L/(4\pi^2)\), elementary sine bounds on \([-\pi/2,\pi/2]\) give
\[
        4q/\pi^2\le E\le q,\qquad 0\le q-E\le\pi^2q^2/(3Q^2).
\]
At a minimizer, \(E\le\mu,\ q\le\pi^2\mu/4\), and hence \(q-E<1/4\). Integrality yields \(q=\mu\). The source minimum lies outside the identity class since \(\mu\le B_g<Q^2\). This uses the earlier [cosine-to-grade comparison](CYCLIC_CAYLEY_SPECTRAL_GAP.md).

## Encoding the energy threshold by exact orthogonality

Fix the primitive phase \(\omega\) as data. Its choice distinguishes small centered exponents from their common odd Galois powers. For \(B<Q^2\), encode both arms by \(k\) bits per coefficient. Interpret the residue in two's complement for the squared cost. A Boolean circuit of polynomial size squares the signed integers, sums them, tests the bound and excludes the identity. For \(B\ge Q^2\) a nonzero axis already passes.

The circuit and the graph above can use the following constraints over \(\mu_Q\).

- Encode a bit \(b\) as \(t=(-1)^b\), enforcing \(t^2=1\). NOT changes its sign. For signs \(u,v,w\), AND with output \(w\) has equation \(1+u+v-uv-w-w=0\).
- To get the phase contribution of bit \(j\), use \(\rho=\omega^{2^j}\) and \(s+s-1-t-\rho+\rho t=0\). This gives \(s=1\) at bit zero and \(s=\rho\) at bit one. The product of the \(k\) contributions is the coefficient phase, including for negative centered representatives.
- Use multiplication gates for all products, with repeated squaring for the entries of \(H\bmod Q\). This leaves multiplication constraints and sums of even length at most six. Each constant has a binary exponent. The total gate count is polynomial in \(D,k\), and the threshold bit length.

Realize each constraint in an order-eight Butson block using fixed entries and signed identifications of entries. A signed sum is a row orthogonality test against the all-ones row. For \(w=uv\), start two rows with \((u,w)\) and \((1,-v)\). Their inner product is \(u-w\bar v\). Pad each prescribed pair to length eight by adding fixed terms in opposite pairs.

Any two such prescribed rows with zero inner product always complete to \(BH(8,Q)\). Dephase the first row by column scalings. The eight entries of the new second row then sum to zero. Their exponent histogram satisfies \(N_j=N_{j+Q/2}\) for \(0\le j<Q/2\), since \(\Phi_Q(T)=T^{Q/2}+1\) divides \(\sum_{j<Q}N_j T^j\). Arrange the entries into four pairs \((v_j,-v_j)\). For each row \(h\) of the order-four real Walsh matrix use one row with pairs \((h_j,h_j)\), and another with pairs \((h_jv_j,-h_jv_j)\). These eight rows are orthogonal and include the desired pair after undoing permutations and scalings.

To obtain one matrix, pad the number of blocks to a power of two \(t\) using unconstrained blocks. With the order-\(t\) Sylvester matrix \(S\), impose the signed entry ties
\[
              A_{(i,a),(j,c)}=S_{ij}(B_i)_{a,c}\qquad(1\le i,j\le t).
\]
For distinct block rows the sum over \(j\) vanishes. Within a block row the inner products are \(t\) times those of \(B_i\). Hence \(A\) belongs to \(BH(8t,Q)\) exactly when every \(B_i\) belongs to \(BH(8,Q)\). Repeated gate variables are identified across blocks and prescribed phases are retained. This gives a polynomial-size necessary-and-sufficient completion query. A completion supplies the bits and the corresponding graph word. A threshold decider can be used with binary search and the [marked value-to-search reduction](../../INVARIANT_SEARCH_TO_VALUE.md). Its running time must meet the bound in the original degree \(n\) and the original input bit length \(\beta\). Quasipolynomial dependence on the expanded matrix order alone can also give quasipolynomial dependence on \(\beta\).

This supplies a concrete algorithm drawn from the short vanishing-sum method. Discard the artificial cancelling terms used for padding. A two-term equation fixes one linear congruence on exponents. For each genuine six-term zero sum try the 15 pairings into three antipodal pairs. Once the pairings are chosen, every paired exponent difference equals \(Q/2\bmod Q\), including the known offsets for signs and fixed phases. Multiplication gates are already linear in exponents. Solve the resulting simultaneous congruences by integer normal form, recovering an assignment or rejecting the branch. For \(g_6\) six-term tests the total work is at most \(15^{g_6}\) times a polynomial in the written input. The degree-\(n\) graph before the energy test consists entirely of monomial equations. The bounded-energy circuit introduces the six-term tests; the construction gives no polylogarithmic bound on their number.

The counterpart in the Hadamard workspace is the [exact root-of-unity orthogonality test](/Users/sasha/hadamard/src/hadamard/order4.py) and its [classification scope](/Users/sasha/hadamard/docs/RESULTS_SCOPE.md). The particular entry ties encode the source problem. Removing them would reduce the question to existence of a matrix at a power-of-two order, where the real Sylvester matrix already works.
