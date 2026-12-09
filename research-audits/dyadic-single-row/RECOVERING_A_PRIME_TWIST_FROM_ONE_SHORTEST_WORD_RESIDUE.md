# A shortest-word residue recovers the hidden prime twist and its whole shell

Alexander Kolpakov

For every sufficiently large dyadic degree (n), there are (2^{\Omega(n^{1/2+\delta})}) distinct ordinary ideal classes, for an absolute (\delta>0), with the following property. Each has single split-prime presentations at binary-large primes in which a deterministic polynomial-time algorithm recovers the hidden ideal, an exact marked isometry, and the entire physical shortest shell. The input consists of the new prime and its residue root. A dyadic phase chosen during generation makes one shortest-word residue common to all the hidden choices. Recognition checks the recovered ideal on every input. Generation has expected classical polynomial bit cost. The normalized squared minimum in these classes grows as (\Theta(n^{1/2+\delta})).

## Decoding one residue at binary precision

Write (R=\mathbf Z[\zeta_{2n}]), (q(x)=\operatorname{Tr}(x\bar x)/n), and use the coefficient basis, in which (q) is ordinary squared length. Given a prime (p\equiv1\pmod{2n}) and an element (r) of order (2n\bmod p), put (P=(p,\zeta_{2n}-r)) and (U=P/\bar P). These input conditions can be checked deterministically. Since (U\bar U=R), every nonzero element of (U) has integral grade at least one. Also (L=pU\subset R) has index (p^n), since (N(U)=1). Its basis matrix is invertible modulo every dyadic integer (Q).

Let (B\ge1) be an integer cap and let (Q) be a power of two satisfying

\[
                             Q>2^{(n+1)/2}\sqrt B.                 \tag{1}
\]

Given (a\in R/QR), one can find the unique (y\in U) with (q(y)\le B) and (y\equiv a\bmod Q) at the dyadic place, or certify that the residue has no such word. Indeed (p y\equiv p a\bmod QR) is the same congruence in integral coordinates. With (M) an integer basis of (pU), solve (M t_0\equiv pa\bmod Q). The entire fiber in (U) is (y_0+QU), with (y_0=Mt_0/p).

Apply nearest-plane rounding to (-y_0) on a (3/4)-LLL basis of (QU). For Gram–Schmidt lengths (g_j), size reduction and the Lovász condition give (g_j\ge2^{-(j-1)/2}g_1), and (g_1\ge\lambda_1(QU)\ge Q). A candidate at distance at most (\sqrt B<\min_j g_j/2) is recovered at every rounding step by orthogonal projection from the last index down. Check the rounded word's exact grade and residue. If either fails, the inequalities prove emptiness. Both the rational LLL computation and rounding have polynomial bit cost in (n,\log p,\log Q,\log B). [Lenstra, Lenstra and Lovász, *Factoring polynomials with rational coefficients*](https://doi.org/10.1007/BF01457454) · [Babai, *On Lovász’ lattice reduction and the nearest lattice point problem*](https://doi.org/10.1007/BF02579403)

## Recovering a mask with a common first word

Use the calibrated two-window construction over a fixed dyadic lower degree (m), with (e=n/m), small model prime (p_0=n^{O_m(1)}), and a chosen order-(2n) element modulo (p_0). The lower ideal (D\subset R_m), its minimum (E), and all of (\mathrm{Min}(D)) are computable in deterministic polynomial time. Fix any one (0\ne w\in\mathrm{Min}(D)\subset R) by a deterministic rule. For every allowed mask (T) of optional pairs of split places, its ideal (I_T=S_T/\bar S_T) has

\[
          \mathrm{Min}(I_T)=\{\zeta_{2n}^{j}z:0\le j<e,\ z\in\mathrm{Min}(D)\},
          \qquad \mu(I_T)=E=\Theta_m(n^{1/2+1/(m+2)}).
\]

The (2^{\lfloor E/2\rfloor}) masks have mutually distinct ordinary classes. All masks in a fixed prime/root trial share this exact set of field elements. The calibration and the guard for the longest optional window are part of the model checks. [Two split-prime windows and the optional masks](SUPER_SQUARE_ROOT_MINIMA_ON_SPLIT_PRIME_WINDOWS.md#an-exponential-family-with-a-common-shortest-shell)

Take (Q=2^{\lceil(n+1)/2\rceil+\lceil(\log_2 n)/2\rceil+1}), so (1) holds for every (B\le n). The bound (E\le n) also follows from Minkowski's cube bound on the covolume-one ideal (I_T). For **each** mask, apply the prescribed-class sampler to (S_T) with (x/\bar x\equiv1\bmod QR) at the dyadic place. It returns (P=xS_T), hence the norm-one multiplier (t=x/\bar x) sends (I_T) to (U). The precision ((1-\zeta_{2n})^{n\log_2 Q}R=QR) costs (O(n^2)) bits of local exponent. On each resulting input (tw\equiv w\bmod Q) and (q(tw)=E). The new prime may be much larger than (Q). The decoding bound uses the minimum of the *fractional* lattice (U), so its validity is independent of the numerical prime. [Split prime with prescribed dyadic phase](DYADIC_PHASE_CONTROL_ON_A_PRESCRIBED_SPLIT_PRIME.md)

On a supplied (p,r) the following is a verified recognition and shortest-word algorithm.

1. Enumerate the calibrated (p_0) and residue roots in the finite model range. In each trial compute (D,E,w) and check the model guards. Decode the single residue (a=w\bmod Q) at cap (E) by (1). Skip a trial with an empty fiber or a zero output.
2. For a decoded (y), form (t=y/w) in (K). Test (t\bar t=1) and (t\equiv1\bmod Q) at the dyadic place for exact phase-one recognition. Compute (J=t^{-1}U).
3. Test (p_0^2 R\subseteq p_0J\subseteq R). At every known split place (V\mid p_0), the two ideal-containment tests (p_0J\subseteq V) and (p_0J\subseteq V^2) now determine (v_V(p_0J)\in\{0,1,2\}). Subtract one to obtain the orders of (J). Read the required core signs, reciprocal signs, and paired optional choices. Rebuild the corresponding (I_T) and verify literal equality (I_T=J) by integer normal form.
4. On success, return the mask and (t), and multiply the displayed common shell by (t). Every output is an actual shortest word of (U), and every tied shortest word occurs. In a source-generated trial the genuine word (tw) is uniquely determined by its residue and cap, so all these checks pass. More generally the test recognizes **every** supplied prime admitting the indicated phase-one marked isometry from a member of the calibrated family. Exhaustion certifies absence of such a presentation in this bank.

The model scan is (n^{O_m(1)}) and every field, ideal, and nearest-plane computation is polynomial in the written heights. There are at most (e\,3^m) returned words since distinct lower shortest words have distinct residues modulo (3D). The verification never enumerates masks. A supplied feasible residue (\rho\in(R/QR)^\times) for the multiplier has the same algorithm, with (a=\rho w) and the check (t\equiv\rho\bmod Q). The latter check is needed when cancellation of (w) in the local ring is unavailable. A known bank of several possible first-word residues costs one decoding call per residue.

The new prime label can be computed from the recovered physical word. The operation (x\mapsto tx) preserves every Hermitian product (x\bar z) and hence the full autocorrelation of each word. Its ordinary coefficient vector can change. The shared absolute dyadic residue is the additional datum that makes these otherwise unrelated ideal classes decodable. For a prime outside the recognized bank the procedure supplies no global shortest-vector conclusion.
