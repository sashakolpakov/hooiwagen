# Exact physical search from the binary hull root list

In the [hidden metric graph theorem](../../../SCALAR_GRAPH_CODE_SVP.md), let $N=rn$, let $G$ be the original positive rational Gram, and let $G_0$ be one matrix returned by the graph search. At the true candidate there is a hidden marked power-basis cube $E$ with $2E\subseteq L\subseteq E$, and $G_0$ is its coefficient inner product. The procedure below uses two independently chosen spanning sets. It needs neither an orthogonal frame nor a certificate that a returned root list is complete.

## A certificate in the original metric

1. Check that $G_0$ is integral on $L$, symmetric, positive definite, and preserved by the marked action. Form $D=L\cap2L^\#_0$, where the dual uses $G_0$. Its Gram under $G_0/2$ is integral, since one argument belongs to $L$ and the other to $2L^\#_0$. Use the [marked hull root algorithm](../../../BINARY_HULL_FRAME_RECOVERY.md) on this lattice. Verify each returned $w$ belongs to $D$ and has squared length two under $G_0/2$.
2. Each $w$ belongs to the physical primal lattice. In written primal coordinates let $v=G^{-1}G_0 w/2$. It belongs to the physical dual $L^\#$ because $Gv=G_0w/2$ is an integral covector. Check these memberships directly in the original basis. A primal vector and its associated dual need not both survive selection.
3. In increasing order of original squared energy, greedily select $N$ linearly independent verified primal words. Do the same independently on the dual list. Reject if either list fails to span. Call the largest squared energies in the selections $T$ and $S$, respectively. Use the rational test $ST\le7$ for the full marked binary distortion theorem. The trace-only alternative below uses its own cap. A complete spanning set through any threshold bounds the maximum chosen greedily by that same threshold.
4. Let $V$ be the integer span of the selected physical dual words. Enumerate the closed ball of squared radius $T$ in $V^\#$, then filter for membership in $L$. Because $L\subseteq V^\#$ and there are $N$ independent primal words through $T$, the filtered ball contains every shortest vector and witnesses all successive minima. Sort it by energy, return the entire shortest shell, and greedily retain independent vectors for the successive minima.

The basis of $V^\#$ dual to the selected dual vectors, in reverse order, has Gram–Schmidt lengths at least $1/\sqrt S$. At each Fincke–Pohst node, choosing the integer displaced by $k\ne0$ from the nearest-integer default costs at least $k^2/(4S)$ in squared length. Every feasible prefix has displacement one-norm at most $4ST$. Its depth and a signed-position string of length $\lfloor4ST\rfloor$ specify it. Thus at most $(N+1)(2N+1)^{28}$ feasible prefixes occur after the product test, including on false candidates. Child intervals, Gram–Schmidt calculations, memberships and comparisons use rational arithmetic with polynomial bit length. [Exact node bound and bit cost](../../../DUAL_ORBIT_TRACE_SVP.md#enumeration-with-a-single-known-probe)

## Why the true candidate passes without a frame

At the true $G_0$ every native axis $e$ gives a root $w=2e$ and the dual probe $v=H^{-1}e$, where $H=G_0^{-1}G$. The $N$ such roots are independent, as are their $N$ dual probes. No test has to distinguish these pairs from other hull roots.

Choose a scale $s>0$ attaining the minimum in the distortion parameter

$$
\tau=\min_{s>0}\operatorname{av}_{\sigma}\lambda_{\max}(H_\sigma/s+sH_\sigma^{-1}).
$$

For a native axis $e$ set $x=q_G(e)/s$ and $y=sq_G(H^{-1}e)$. The $n$ rotations of a lane axis have the same diagonal for both $H$ and $H^{-1}$. In the native coordinates each embedding of this axis is a unit-length lane vector. Hence $x+y\le\tau$ by the embeddingwise operator bound and normalized trace. Also $xy=\langle e,He\rangle_0\langle e,H^{-1}e\rangle_0\ge1$ by Cauchy–Schwarz for the unit vector $e$. Both numbers are therefore at most

$$
U=(\tau+\sqrt{\tau^2-4})/2.
$$

All planted primal roots cost at most $4sU$, and all planted dual probes cost at most $U/s$. The two greedy selections consequently satisfy $ST\le4U^2$. For the binary distortion hypothesis $2\sqrt{\tau^2-4}\le1-\eta$ this implies

$$
ST\le4\left((\sqrt{17}+1)/4\right)^2=(9+\sqrt{17})/2<7.
$$

The cutoff is independent of ring rank. The minimizing $s$ and the hidden axes only prove coverage. The algorithm compares the two *measured* energies. In particular an incomplete root list or an incorrect coefficient Gram that passes cannot produce a false answer. The final enumeration is a certificate for the original Gram.

## Trace bound and retries

An alternative uses the rational quantities $A=\operatorname{Tr}H/N$ and $B=\operatorname{Tr}H^{-1}/N$. For every native lane axis the respective diagonal entries are at most $rA$ and $rB$, since they are positive and constant on the $n$ rotations. Thus the true list spans through $T\le4rA$ and $S\le rB$. The weaker but sufficient product test $ST\le4r^2AB$ has cost $N^{O(1+r^2AB)}$ when the candidate is also checked to have $AB\le1+1/16$. The good candidate satisfies this check by $2\sqrt{AB}\le\tau$. One may close verified lists under $J$ and use $r$ independent field orbits on each side instead of ordinary spanning selection. If the marking need only preserve $L$ and an arbitrary orthogonal cube frame is available, counting axes below $r$ times the respective averages and closing them under $J$ gives this weaker trace argument. The sharper constant above uses the marked power-basis cube in the graph theorem's hypothesis.

Use bounded resource budgets on root calls for the constant-size candidate list. The true graph candidate is present in the certified filtration output. On the promised inputs its hull root list is complete with constant probability per fresh round, and every accepted pair of spans gives an exact answer. Restart a round if no certified pair is found. This gives expected zero-error quantum quasipolynomial time for the full physical shortest shell and successive minima on the promise. It supplies no negative recognition certificate off the promise, and the norm-two root coverage here uses modulus two.
