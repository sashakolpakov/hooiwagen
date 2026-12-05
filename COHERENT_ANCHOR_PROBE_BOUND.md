# Coherent enlarged-fiber probes with limited input information

Consider dyadic \(n\) and split primes \(p\equiv1\bmod 2n\) in \([2^{n/4},2^{n/4+1})\). Fix any primitive root of order \(2n\) for each prime. A query specifies an integral anchor \(u\) and an integer cap \(E\le E_*\). Its answer is the complete physical list of \(y\) with \(q(y)\le E\) and \(y(\omega)\equiv u(\omega)\bmod p\). The trivial answer consists only of \(u\) if it is affordable, and is empty otherwise. Use a fixed padded encoding and a reversible answer register. Define a useful query to be one whose answer differs from the trivial answer. Off this event the oracle discloses the same data for every input. The exact fiber may be provided for free. [Classical information bound](NATIVE_ANCHOR_INFORMATION.md)

Grant an algorithm arbitrary operations independent of the prime and root between queries, starting with advice in a common space of dimension at most \(D\). The advice state may depend on the input. An \(a\)-bit classical sketch or \(a\)-qubit state gives \(D=2^a\). Require a polynomial bit bound on the coefficients of every address and on any final physical answer under test. This model leaves the full prime-dependent arithmetic of a lattice algorithm outside the bound unless it is available only through the stated advice and query interfaces.

## A thin set of primes for every address

Let \(V(t)\) count the integer vectors of squared length at most \(t\). If an address differs from its trivial reply, there exists \(y\ne u\) in the ball through \(E_*\) with \(p\mid N(u-y)\), where \(N\) is the cyclotomic field norm. This norm is nonzero, since the degree of the nonzero coefficient polynomial is less than \(n\). If address coefficients are bounded by \(2^H\), Hadamard on the signed rotation rows bounds its absolute value by
\[
        \bigl(2^H\sqrt n+\sqrt{E_*}\bigr)^n .
\]
The logarithm divided by \(n/4\) bounds the number of prime divisors in the interval. Thus each address is marked for a fraction at most
\[
       \Delta_n =
       \min\left(1,\frac{V(E_*)\,O(H+\log(2n+E_*))}
                            {|\mathcal P_n|}\right)
\]
of the primes, where \(\mathcal P_n\) is their set. The same bound covers every primitive-root choice. For any single nonzero proposed physical output of polynomial coefficient bit length, the fraction of primes making it native is \(2^{-n/4+o(n)}\), by its own norm. These bounds only count distinct physical nonzero differences.

For \(E_*\le .033655n+o(n)\), an elementary theta bound at \(z=1/57\) gives
\[
 \begin{split}
  V(E_*)&\le z^{-E_*}\left(1+2z+\frac{2z^4}{1-z^5}\right)^n
      \le 2^{(.2460593+o(1))n},\\
  |\mathcal P_n|&=2^{n/4-o(n)} .
 \end{split}
\]
The tail estimate uses successive square gaps at least five after the digit two. The prime estimate is the prime number theorem for the modulus \(2n=O(\log p)\). In particular \(\Delta_n\le 2^{-(.0039407-o(1))n}\) for polynomial \(H\), including a sublinear enlarged cap beyond the balanced first-shell radius. [Balanced cap and prime incidence](DILUTE_ONE_SIDED_NATIVE.md)

## Hybrid with a trivial answer oracle

Fix first an input-independent initial state, purifying it on an extra register if necessary. Let \(\psi_*\) be the output state when every query gives its trivial reply and \(\psi_p\) the output with the actual oracle. For the \(j\)-th query, let \(m_j(p)\) be the squared amplitude on marked addresses of the state immediately before that query in the trivial computation. Replacing the oracles one at a time, with the unchanged prefix always using trivial replies, gives
\[
        \|\psi_p-\psi_*\|\le 2\sum_{j=1}^Q\sqrt{m_j(p)}
\]
for \(Q\) queries. The two oracle unitaries agree off marked addresses, and each has norm one. The trivial query states are independent of \(p\), so the average of every \(m_j(p)\) over primes is at most \(\Delta_n\). Taking the square and averaging, or using the triangle inequality in the averaged Euclidean norm, gives
\[
                 {\mathbb E}_p\|\psi_p-\psi_*\|^2\le 4Q^2\Delta_n .
\]
Adaptive measurement and stopping rules can be retained coherently with a fixed upper budget. This is the usual quantum query hybrid applied to an oracle that answers with a whole fiber. [Bennett, Bernstein, Brassard and Vazirani](https://arxiv.org/abs/quant-ph/9701001)

Let \(P_p\) project onto the outputs that are useful named queries or verified nonzero native words. The state \(\psi_*\) has a prime-independent output distribution, so \({\mathbb E}_p\|P_p\psi_*\|^2\le \Delta_n\), increasing \(\Delta_n\) to include both types if required. The triangle inequality for success amplitudes in the average over primes gives
\[
                  \Pr[\mathrm{success}]\le(2Q+1)^2\Delta_n .
\]
Now start the reference computation from the maximally mixed state in the advice space. For any prime its actual advice density matrix satisfies \(\rho_p\preceq D(I/D)\). Every fixed-prime success functional is linear and positive in that density matrix. The same analysis therefore gives the overall bound
\[
                \Pr[\mathrm{success}]
                   \le \min\!\left(1,D(2Q+1)^2\Delta_n\right).
\]
A classically adaptive algorithm has the sharper \(D(Q+1)\Delta_n\) bound by union over the addresses on its all-trivial transcript and its last candidate. The bound permits outputting an anchor without first querying it. It charges actual useful replies as well, by recording a classical successful event if such a reply is read.

Consequently quasipolynomially many probes in this model still require advice of at least \((.0039407-o(1))n\) bits or qubits for constant success at the balanced cap. An explicit algorithm given the full prime and root can use their arithmetic directly. The bound isolates why an anchor pool with too little dependence on the input cannot be rescued merely by adapting its exact probes or placing them in superposition.
