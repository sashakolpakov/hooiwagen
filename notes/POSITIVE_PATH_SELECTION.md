# Selecting a minimum from incomplete shell counts

Let \(\mu\) be the least positive squared coefficient norm on a native split-prime input. A routine pricing a subset of a shell may return its count or report that its work cap was exhausted. The following bound charges only successful paths at the true minimum. [Shell pricing](CYCLIC_TARGET_SELECTION.md)

## Total cost

Supply a polynomial numerical upper bound \(B\ge\mu\). For example \(B=n\) suffices when \(p<2^n\), since two binary words agree modulo \(p\) and their nonzero difference has squared norm at most \(n\).

At each energy \(1\le e\le B\), use a prefix tree partitioning the native words of that energy. Write \(M_v\) for the true count at node \(v\). Try all affordable children with a fixed work budget. Among the certified positive children choose one with probability proportional to its count. End the trial if there are none. At a complete word test integrality, nonzero status, congruence and physical energy. A deterministic completion may also end a trial early if it returns a word satisfying those checks. The root count is unnecessary. Try every energy and retain the least verified energy and its word.

A leaf is reachable if each positive child on its path is priced within budget, through a successful deterministic completion if one is used. Priceable means the routine supplies that count on its correctness event. Let \(\delta\) be the fraction of minimum words at reachable leaves. For early stopping count disjoint subtrees at their first successful stopping nodes. At each priceable edge the conditional transition probability is at least \(M_{\rm child}/M_{\rm parent}\), since the sum of certified positive child counts is at most the parent count. Multiplication telescopes. Summing over reachable leaves or stopping subtrees gives trial success probability at least \(\delta\) at \(\mu\).

With \(T\) independent trials per energy the miss probability is at most \((1-\delta)^T\) under exact pricing outputs. A lower bound on \(\delta\) suffices to schedule \(T=\lceil\log(2/\varepsilon)/\delta\rceil\). There are at most \(BTn(2\lfloor\sqrt B\rfloor+1)\) child queries. Budget total pricing error \(\varepsilon/2\) over these calls, including any randomized acquisition needed for a promised positive price. One can couple the search to its ideal trials at \(\mu\), failing only on a bad pricing event. At other energies, physical verification prevents a false shorter answer. Terminate a trial on an invalid count or failed verification. Quasipolynomial work per query and inverse-quasipolynomial reachable minimum mass then suffice for quasipolynomial total cost.

The bound requires no cheap proof of emptiness at lower energies, no price for all siblings, and no root price. Without a coverage guarantee a verified word gives an upper bound, and an inconclusive report never proves emptiness.

## A partition preserving signed rotation

Give the digits a fixed order. Mark each physical word whose lexicographically least signed rotation starts with \(w\). Every marked histogram is rotation-invariant and bounded in each bin by the unmarked one. Child marks partition their parent. At a complete prefix the canonical word itself supplies the physical witness.

To evaluate a mark of length \(k\), forbid the strings \(w_0\ldots w_{j-1}a\) with \(a<w_j\), together with their negatives. Avoidance on the signed cycle means every rotation prefix is at least \(w\). Subtract the avoidance count obtained by also forbidding \(w,-w\). This leaves exactly the words whose least rotation starts with \(w\). All proper prefix states of both pattern collections are prefixes of \(w\) and \(-w\), giving at most \(2k\) states. The sign-twisted transfer treats the seam and counts each physical word once. This works for integer counts, finite-field moments and Fourier evaluations. [Twisted transfer](CYCLIC_TARGET_SELECTION.md)

Alternatively weight by the number of rotations starting with \(w\). Child weights still partition each parent weight. This increases individual bin caps by at most \(2n\), and one reachable orientation per minimum orbit suffices for \(\delta\ge1/(2n)\). The canonical partition retains the original bin caps. If the minimum is a single orbit, its canonical path carries all first-shell mass.

## Finite verification

Run the [selector and replay](../code/experiments/positive_path_selection.py) with Python, SymPy and python-flint. On \(n=8,p=337,\omega=191\) the fixture uses multiplier 248, cap 18 jump orbits and supplied energy bound \(B=6\). To bound every bin it enumerates just one four-coordinate half and pairs frequency counts from the two halves in descending order. No residue labels are matched in this bound. The native asymptotic regime has a separate [first-shell bin bound](NATIVE_TARGET_SELECTION.md).

The search makes zero unmarked shell queries. At energy five the branch with canonical first digit \(-1\) is inconclusive. A separate post-search check confirms that the unmarked energy-five count requires 19 jump orbits at the same multiplier. The search proceeds to energy six and returns
\[
 f(X)=-2+X+X^4,\qquad \Lambda_{-90}(f)=696688-712799i .
\]
The exact Gaussian fiber price is six. All 20 certified calls matched independent enumeration after selection, which also confirmed that six is the native minimum. The positive path used \(17,7,8,8,0\) jump orbits before the residual energy forced the remaining digits. This example and the conditional bound leave open a uniform estimate of reachable minimum mass.
