# A numerical-height-independent primitive-coset layer reduction

**Review status:** author, root, Socratic peer and results auditor
completed full saved reviews of the working proof and final repository
copy through (8), all PASS. The mathematical body is frozen.
No mathematical program, experiment, verifier, build or replay was run.
Previously frozen repository sources are unchanged.

This strengthens the OUTER reduction in
[the primitive-coset reduction](../../PRIMITIVE_COSET.md):
only the first n/2 ramified layers are needed, even when the numerical
minimum is arbitrarily large. The promised decoder remains unconstructed.
The argument does not reduce its numerical energy cap to six or any
other bounded value.

## 1. Exact supplied interface

Let n>=2 be a power of two, R=Z[zeta_(2n)], pi=1-zeta, and let L be
an integral positive marked R-lattice of fixed ring rank r. Write
D=nr, q for squared energy, mu for its positive minimum, and S for
the original written input size. Freeness is not assumed.

Use exactly the positive promised decoder (4) of the linked note.
Given an integral positive invariant form Q on L, a nonzero class
a in L/pi L, and integer B>=1, its obligation is:

    if Q(y)>B for every nonzero y in pi L,
    and some x in delta_a+pi L satisfies Q(x)<=B,
    return such an x with probability at least 2/3.             (1)

Outside this promise it may return an arbitrary object or fail. Its
stated uniform runtime must hold on those calls too. Every answer is
checked for exact coset membership and energy before use. Calls use
fresh randomness. Charging all unpromised calls is part of the exact
supplied interface; their correctness is not assumed. There is no
required empty-instance output.

## 2. Half a ramification period suffices below 2mu

For i=zeta^(n/2), the unique prime above two satisfies

    pi^(n/2)R=(1-i)R.

Indeed (2)=pi^n as ideals, and (1-i)^2=-2i. Multiplication by
1-i scales every embeddingwise Hermitian norm by exactly two.
Consequently, with s=n/2 and L_j=pi^j L,

    L_s=(1-i)L,  mu(L_s)=2mu(L).                              (2)

Fix an integer threshold 1<=B<2mu. If L has a nonzero word through
B, choose the largest j in {0,...,s-1} for which L_j has such a word.
This j exists by (2), and L_(j+1) has no nonzero word through B.

One can use multiplication by pi^j directly. To retain the existing
balanced normalization, use

    a_j=product_(b: bit_b(j)=1)(1-zeta^(2^b)).

[Binary ramified normalization](../../BINARY_RAMIFIED_NORMALIZATION.md)
gives a_jR=pi^jR and a_j/pi^j a unit congruent to one modulo pi.
Set Q_j(x)=q(a_j x). Then a_jL=L_j and a_j(pi L)=L_(j+1).
The chosen word is a_j x for x in some nonzero residue class
delta_a+pi L, so (Q_j,a,B) satisfies both conditions of (1).

Define Test(B) by trying all j=0,...,s-1 and all 2^r-1 nonzero
classes, with the repetitions specified below. Verify each returned
x and map it to a_j x in the retained source lattice. Thus

    B<mu: no verified answer is possible;
    mu<=B<2mu: at least one tried call is promised and positive. (3)

Outside this threshold range every accepted word is still genuine;
only completeness may fail. Every Q_j remains integral, positive
and invariant under the same marking. The existing bounds
n^(-2 log_2 n)q<=Q_j<=n^2q apply to all these short layers.

## 3. A simple first-success band and exact minimum

Take any known nonzero word of energy U, so U>=mu. Use the increasing
integer list

    B_j=min(U,2^j), j=0,1,..., stopping on the first U.         (4)

Repeated end values are omitted. It has at most 1+ceil(log_2 U)
entries. Let B_* be its first entry at least mu. If B_*=1, then
mu=1. Otherwise its predecessor is strictly below mu, and B_*
is at most twice that predecessor, including a final truncation
to U. Therefore

    mu<=B_*<2mu.                                               (5)

Run Test at these thresholds in order, stopping at its first
verified answer w. Earlier thresholds cannot yield an answer.
Test(B_*) contains a positive promised call. On its success event,
the first accepted word consequently has energy

    mu<=U1=q(w)<=B_*<2mu.                                     (6)

The algorithm does not certify the upper inequality from w alone;
it uses this success event in the bounded-error proof. If no test
succeeds, return FAIL, never an emptiness certificate. If an
unpromised later trial succeeds after the promised trial failed,
the answer is still a genuine word, but optimization correctness
is charged to that failure event.

On event (6), binary search below U1 uses only B<2mu. Maintain
ell=0 and h=U1 with a verified word of energy h. For
B=floor((ell+h)/2), success supplies h=q(w)<=B, and failure sets
ell=B. Stop when h=ell+1. If every positive Test block succeeds,
(3) maintains ell<mu<=h, so the final word has energy exactly mu.
The U1=1 case needs no further query.

## 4. Error and cost, including unpromised inputs

There are at most

    T0=2+2ceil(log_2 U)

Test blocks. Repeat each underlying decoder call R0 times with
3^(-R0)<=epsilon/T0. A positive Test block fails with probability
at most 3^(-R0), since it contains a promised positive call.
Conditional on all prior successful steps, this bound also holds
for each adaptive bisection threshold. A union bound gives total
error at most epsilon. Negative thresholds cannot produce false
positives because every returned word is checked.

The number of decoder calls, charging rejected and unpromised
ones, is at most

    (n/2)(2^r-1) T0 R0.                                      (7)

The arithmetic maps are multiplication by a_j, followed by any
stored preprocessing injection. Recompute the final energy in
the original Gram. All calls use the same field, rank and only
the first n/2 scalar layers.

An optional bracketing refinement starts from an incumbent with
mu<=U<=F^2mu and uses L0=ceil(U/F^2), which satisfies
1<=L0<=mu. Double this integer instead of one, truncating at U.
The same proof of (5) applies, while the initial grid has at most
1+ceil(log_2(F^2)) entries. LLL gives F^2=2^(D-1); the existing
dyadic approximation routine gives a polynomial F. Bisection
still costs O(log U) blocks. No approximation is needed for the
simple version (4).

## 5. Fixed original-bit exponent and precise scope

Prepend the existing
[marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md).
It costs polynomial time in S and produces a positive integral
marked input of O(D^8) bits, rank at most r, with an integral
injection lifting its entire first shell exactly to the original
first shell. Order preservation on its protected ball suffices;
an isometry is not required. All probes above act on the compressed
input. Only the final minimum must belong to that protected ball,
and it does.

Choose U as the energy of a nonzero compressed basis word. Its
bit length is polynomial in D. The matrices a_j for j<n/2,
all Q_j, residue representatives and all thresholds also have
polynomial-in-D written size. Thus if (1) had the proposed QP
bound in its total input size, all calls, amplification and the
final lift would have cost

    exp((log(2D))^{O_r(1)})+poly(S),                           (8)

with a fixed polynomial exponent on original bits. The hypothetical
runtime includes all unpromised calls. Returned verified words
have polynomial coordinate height by their energy bound and the
positive compressed Gram's eigenvalue bound.

The initial primitive reduction used n(1+floor(log_4 U)) layers.
The new observation is the exact half-period scaling (2) plus the
first-success band, giving n/2 layers uniformly. Approximation,
binary ramified normalization, height compression and the decoder
contract are existing ingredients. This strengthens their outer
composition, without supplying the decoder or a new relative-gap
promise. The prior already proves B/2<m_a<=B on promised positives.
The numerical cap here can remain exponential after compression.
In particular this proof does not turn the published fixed
ordinary-six processors into an arbitrary-minimum algorithm.

The working proof and final repository copy through (8) have all four
full saved reviews, PASS. The mathematical body is frozen. Previously
frozen mathematical bodies are unchanged.
