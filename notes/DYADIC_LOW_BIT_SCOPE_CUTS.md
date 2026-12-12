# Project a quotient report onto physical low-bit patterns

Let \(R=\mathbb Z[\zeta]\) at conductor \(2n\) with \(n=2m\ge8\) dyadic. Write \(R_2=R\otimes\mathbb Z_2\), \(\pi=1+\zeta\), and \(\sigma(\zeta)=\zeta^5\). A quotient report gives \(u=\gamma(f)/f\) at a written dyadic precision for some nonzero physical word \(f\), where \(\gamma=\sigma^d\), \(d=2^c\mid m\). Its fixed local field \(E\) has degree \(e=2d\) and relative degree \(L=n/e\). No low bits of \(f\) are supplied. The congruence kernel is computed directly from \(u\).

The full kernel can be very large. Its projection onto low physical bits is smaller, and can certify a forbidden pattern on any short set of bit positions before attempting an original integral lift.

## Exact low digits with a precision margin

Suppose \(u\) is given modulo \(2^kR_2\), and consider the kernel \(\Lambda=\{x:\gamma x=ux\bmod2^kR_2\}\). Let \(\ell\ge1\) specify the number of retained ordinary coefficient bits, and write \(t=v_\pi(f)\). One extra bit, \(k\ge\ell+1\), gives
\[
                 \Lambda\bmod2^\ell R_2
                  = f\,(\pi^{-t}R_2\cap E)\bmod2^\ell R_2 .
\]
Its size is exactly \(2^{e\ell}\).

To prove this, substitute \(x=fz\), so \(z\in\Gamma=\pi^{-t}R_2\), and let \(\Sigma=\gamma-1\) and \(H=\ker\operatorname{Tr}_{K_2/E}\). The fractional torsion calculation below gives \(2(\Gamma\cap H)\subseteq\Sigma\Gamma\). Thus the report condition \(\Sigma z\in2^k(\Gamma\cap H)\) implies \(\Sigma z\in2^\ell\Sigma\Gamma\). Subtract \(2^\ell\) times a preimage in \(\Gamma\), leaving an element of \(\Gamma\cap E\). The reverse inclusion follows from exact fixedness. The submodule \(\Gamma\cap E\) is saturated in \(\Gamma\), giving the exact cardinality.

The projected image is available without knowing \(f\) or \(t\). Find a basis for the literal congruence kernel by integer normal form and adjoin \(2^\ell R\). This gives its low-bit image and exact size. If that size exceeds the proved bound, the supplied quotient has no lift under the stated conditions. A small exact size pays the projected residue list. In the ordinary coefficient metric, take \(2^\ell>2\lfloor\sqrt B\rfloor\) at energy cap \(B\). Each residue has at most one representative with all coefficients in the permitted range. Thus with this precision one report pays a full original membership and energy search in \(2^{e\ell}\operatorname{poly}(n,k,\log B)\) time.

## Fractional relative torsion

Assume \(L>1\), write \(\varpi=1+\zeta^L\), and normalize \(0\le t<L\) by a fixed-field scalar. Let \(C=R_2\cap H\). In the relative monomial basis, the constant coefficient is the trace divided by \(L\). On each other signed cycle the inverse on \(H\) is a sum of powers of \(\gamma\) divided by the terminal twist minus one. Its largest denominator order in \(\varpi\) is \(e\), attained only on the singleton \(\zeta^{L/2}\), where \(\gamma\) acts as \(-1\). In particular \(2\Sigma^{-1}\) is integral on \(C\). Modulo \(\varpi\) it kills every other cycle. [Cycle calculation](DYADIC_QUOTIENT_TOWER.md)

For \(t=0\) this proves the inclusion. For \(0<t<L\), replace \(\Gamma\) by \(J=\varpi\Gamma=\pi^{L-t}R_2\). This contains \(\varpi R_2\). Modulo \(\varpi\) the relative coefficient ring is \(\mathbb F_2[X]/(X^L-1)\). Vectors in the ideal \(((1+X)^{L/2})\) have equal coefficients at positions \(j\) and \(j+L/2\). For \(y\in J\cap H\), the reduction of \(2\Sigma^{-1}y\) is supported at \(L/2\). If \(L-t\le L/2\), add a fixed constant to make it a multiple of \(1+X^{L/2}\), so the adjusted preimage belongs to \(J\). If \(L-t>L/2\), the coefficients of \(y\bmod\varpi\) at 0 and \(L/2\) agree and the constant coefficient is zero. Now the preimage itself is already in \(\varpi R_2\). In both cases \(2y\in\Sigma J\). Scaling back proves the fractional inclusion.

The exact power of \(\varpi\) needed for this inclusion is \(e\), except at \(t=L/2\), where it is \(e-1\). At the halfway order, for \(y\in J\cap H\), the coefficient of \(y\) at \(L/2\) is divisible by \(\varpi\). Thus \(\varpi^{e-1}\Sigma^{-1}y\) is integral at that position. When \(e\ge4\), the other denominators have order at most \(e/2<e-1\), so the other positions vanish modulo \(\varpi\). When \(e=2\), reductions on the other cycles are cycle sums and are periodic under \(j\mapsto j+L/2\). This shift commutes with the cycle permutation and the coefficients of \(y\bmod\varpi\) already have this period. In either case a fixed constant restores periodicity on the pair \(0,L/2\), giving a preimage in \(J\).

For \(0<t<L/2\), take \(y=\varpi\zeta^{L/2}\). At scale \(\varpi^{e-1}\) its preimage has a unit at \(L/2\), and adding a fixed constant cannot reach \(((1+X)^{L-t})\). For \(t=L/2\) the same \(y\) gives a nonintegral preimage at scale \(\varpi^{e-2}\). For \(L/2<t<L\), lift \((1+X)^{L/2-1}+(1+X)^{L/2}\) with zero constant coefficient to \(J\cap H\). Its unit at \(L/2\) gives a nonintegral preimage at scale \(\varpi^{e-1}\). For \(t=0\), use \(\zeta^{L/2}\) in \(C\).

## Trade partial uniformizer precision for a larger bit scope

For a general source and report modulus \(\pi^{n\ell+L\Delta}\), \(\Delta\ge0\), the image modulo \(2^\ell\) is exactly the scaled fixed-field image if and only if \(\Delta\) reaches the fractional torsion bound above. To see sharpness, choose \(y\in\Gamma\cap H\) with \(\varpi^\Delta y\notin\Sigma\Gamma\). Then \(2^\ell\varpi^\Delta y\in\Sigma\Gamma\) by the one-bit inclusion. Any preimage passes the report and gives an extra projected residue, since membership in the scaled fixed image would put \(\varpi^\Delta y\) in \(\Sigma\Gamma\). Thus a full extra coefficient bit is sharp among whole-bit precisions for every nontrivial relative degree.

For a dyadic unit \(f\), one can price the intermediate steps between ordinary coefficient bits. Let the report modulus be \(\pi^A\) with \(A=n\ell+L\Delta\), \(\Delta\ge0\), and project to \(2^\ell R_2\). The result has size
\[
2^{e\ell+\sum_{h=1}^{\log_2 L} C_h\max(0,a_h-\Delta)},\qquad
C_h=2^{\min(h-1,1+c)},\quad a_h=2^{\max(0,2+c-h)}.
\]
Indeed \(A\) is a multiple of \(L\), so the report ideal is the extension of the \((e\ell+\Delta)\)-th power of the fixed-field uniformizer. After dividing by the unit \(f\), the exact \(O_E\)-Smith decomposition has one free coordinate and \(C_h\) torsion pivots of order \(a_h\) for each \(h\). A pivot of order \(a_h\) permits its coefficient to lie in the \((e\ell+\Delta-a_h)\)-th uniformizer ideal. After projection it leaves exactly \(\max(0,a_h-\Delta)\) bits. The free coordinate leaves \(e\ell\) bits. Multiplication back by \(f\) preserves the projected size.

In the Gaussian case \(d=1\) and \(\ell=1\), the report at \(A=n+n/2\) leaves eight parity patterns. At \(A=2n\) it leaves four. The first extra fixed-field digit eliminates every twist except the negative singleton. All calculations use literal uniformizer congruences and keep their different coefficient moduli.

## Turn separate local reports into a binary prefix filter

Suppose that on each selected scope of \(b\) physical low-bit positions there is an independently priced menu of at most \(J\) quotient reports. Each menu must contain a report of one common hidden orientation. It need not use the same relative field as other scopes. Close its reports under signed rotations if coverage is given only up to rotation, charging the extra menu size. Project each literal quotient kernel onto the selected physical bits. The union has size at most \(J\) times the largest applicable projected size. If this is below \(2^b\), extract a binary pattern outside the union. That pattern is impossible for the covered orientation. This costs the measured low-bit image size and small ordinary linear algebra, with no prescribed full residue of the orientation.

One can price a scope without listing the full projected image. In the one-bit-margin case, the image is free of rank \(e\) over \(\mathbb Z/2^\ell\), with independent generators modulo two by saturation. Recover these generators \(g_s\) by normal form and linear algebra over \(\mathbb F_2\). To test a candidate pattern \((\beta_{ij})\), with bit \(j\) of physical coefficient \(i\), use integer variables \(0\le c_s<2^\ell\) for the generators and one wrap \(z_{ij}\) per requested bit. The pattern occurs exactly when
\[
     2^j\beta_{ij}\ \le\ \sum_s(g_s)_i c_s-2^{j+1}z_{ij}
                    \ <\ 2^j(\beta_{ij}+1)
\]
has an integer solution. Reject any report whose literal image fails the required rank and invariant-factor test. Scan the \(2^b\) patterns against the written menu with dimension at most \(e+b\) per feasibility call. These queries are quasipolynomial for polylogarithmic \(e+b\), even if the full projected image is too large to list. In the parity case they are ordinary binary linear systems.

All the scope images contain zero. In particular four Gaussian reports still leave a missing pattern on any four-bit parity scope, since each contributes at most three nonzero patterns. If the four coordinates are two pairs exchanged by multiplication by \(i\), even five reports suffice for an omission. Modulo two, this multiplication fixes exactly four vectors on the scope. Each invariant image of dimension at most two contains at most two nonfixed vectors. Five images therefore miss at least two of the twelve nonfixed vectors. A full scope union certifies diversity among the projected images. It does not assert an exchange between physical words with the same exterior coefficients.

If each \(b\)-subset of the \(D=n\ell\) bits supplies such a forbidden pattern, extend binary prefixes subject to all scopes already decided. At every depth the surviving family shatters no \(b\)-subset, so the Sauer bound is \(\sum_{j<b}\binom{D}{j}\). A bound using the current prefix length also applies. The total number of scopes, certified patterns and retained prefixes is quasipolynomial when \(b\) is polylogarithmic. This argument can combine different local menus with no joint enumeration of their reports. At a native cap below twice the minimum, a complete parity pattern itself covers at most an antipodal pair of original words, since their half-sum and half-difference are both native. Further integral readout still has to be priced. The projection calculation does not acquire useful report menus or guarantee the required set of scopes on every input.

## A single dual strip cannot supply the parity cut

Use the ordinary coefficient metric and an odd split native prime ideal \(P\) of norm \(p\). The image of \(P\) modulo \(2^kR\) is all of \(R/2^kR\), since \(pR\subseteq P\). A local omission needs the energy cap as well as membership.

Suppose an integer row \(a\) gives a nontrivial parity character \(a\cdot x\bmod 2\). A single centered Euclidean strip would exclude odd parity through cap \(B\) if it found \(v\in P^*\) with \(\sqrt B\|v-a/2\|<1/2\). Indeed \(v\cdot x\) is integral and for odd parity \(a\cdot x/2\) is half-integral. But \(2v-a\) is a nonzero member of \(P^*\), since \(P\) surjects modulo two and \(a/2\) is consequently outside \(P^*\). The coefficient pairing is the normalized trace pairing with conjugation and makes \(R\) self-dual. Thus \(P^*=\bar P^{-1}\). Every nonzero element of \(P^*\) has absolute field norm at least \(1/p\), since its principal ideal times \(\bar P\) is integral. The arithmetic-geometric mean inequality gives \(\|2v-a\|\ge p^{-1/n}\). The same inequality on a nonzero word of \(P\) gives \(B\ge p^{2/n}\) whenever the cap contains one. Therefore \(\sqrt B\|v-a/2\|\ge1/2\) for every proposed row \(v\). This obstruction concerns a single strip on the original centered cap. A test coupling several scope bits or conditioning on additional affine information has different bounds.

There is a separate obstruction to testing only a few short linear projections. Fix \(p\ge2^{cn}\) for a constant \(c>0\). Let \(A\) be any integer matrix of rank at most \(r<n\) with entries bounded by \(H\ge1\). Let \(C\) specify low bits of coefficients and any literal pins leaving at least \(r+1\) unpinned sites. Outside at most \((nrH)^{O_c((r+1)^2)}\) exceptional rational primes for \(r\ge1\), simultaneously for all choices of \(A,C,\omega\),
\[
                           A(P\cap C)=A(C).
\]
The matrix and scope can depend on \(p,\omega\). To prove this, choose \(r+1\) unpinned columns of \(A\). A nonzero Cramer dependence \(z\) on these columns has at most \(r+1\) nonzero entries of size at most \(r!H^r\). In rank zero one unpinned coordinate suffices. Enumerate the resulting sparse witness inventory independently of \(p\). Each witness has nonzero field norm bounded by \(((r+1)(r!H^r)^2)^{n/2}\) by the arithmetic-geometric mean inequality. It can belong to an ideal over only \(O_c(1+r\log(rH+1))\) primes of the stated size. For the remaining primes take any \(b\in C\) and choose \(j\) so that \(b+2^\ell jz\) satisfies the native equation, where \(\ell\) covers all specified bits. This is possible since \(z(\omega)\ne0\bmod p\). The repair stays in \(C\) and has the same projection as \(b\). It can raise the physical energy. Thus an exact projected price alone can lose all native information even when its rows are chosen from the input.

## Exact controls

Run with python-flint.

    python3 experiments/dyadic_low_bit_scope_cuts.py

Exact normal forms check the projected size in degrees 8, 16 and 32 for both unit and ramified sources, and check intermediate fixed-field uniformizer precisions. At \(n=8,p=881,\omega=767\), a supplied quotient of an independently audited minimum, at uniformizer precision 12, gives eight parity patterns and an excluded pattern on every quartet. At precision 16 it gives four patterns and an exclusion on every triple. The ramified \(p=337\) control uses its supplied two-bit quotient and also gives four parity patterns. In both fixtures the triple-only prefix test lists 37 possible parity strings. Test a supplied four-bit quotient separately by enumerating 64 three-bit residues and applying the original energy and membership checks. This readout returns four shortest words on each input. The supplied reports in these controls demonstrate the projected cut and integral readout, with report acquisition left open.
