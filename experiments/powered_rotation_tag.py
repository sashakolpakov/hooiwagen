"""Check native membership using one lifted row on a rotation-invariant tag.

The written W_k is tested as an actual integer coefficient vector. The bounded
source word is available in this finite replay, so its original prime row and
the independent p-adic valuations can be compared to the tag row. Recovery of
an unknown feasible tag from the input is a separate selection problem.
"""

from itertools import combinations, product


def hensel_root(n, p, omega, depth):
    if n < 4 or n & (n - 1) or p % 2 != 1 or pow(omega, n, p) != p - 1 or depth < 1:
        raise ValueError(
            "Expected a dyadic degree, split odd prime, primitive root and positive depth"
        )
    derivative_inverse = pow(n * pow(omega, n - 1, p), -1, p)
    root, modulus = omega, p
    for _ in range(1, depth):
        mod_next = modulus * p
        digit = ((pow(root, n, mod_next) + 1) // modulus) * derivative_inverse % p
        root = (root - modulus * digit) % mod_next
        modulus = mod_next
    assert root % p == omega and pow(root, n, modulus) == modulus - 1
    return root, modulus


def exponent(n, p, budget):
    if budget < 1:
        raise ValueError("Expected a positive integral squared energy cap")
    k = 3
    bound = budget ** (n // 2)
    while p**k <= bound:
        k += 8
    return k


def convolution(a, b):
    n = len(a)
    c = [0] * n
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if i + j < n:
                    c[i + j] += x * y
                else:
                    c[i + j - n] -= x * y
    return tuple(c)


def tag(f, k):
    n = len(f)
    twisted = [0] * n
    for i, x in enumerate(f):
        j = (-k * i) % (2 * n)
        twisted[j % n] = x if j < n else -x
    value, base = tuple(twisted), tuple(f)
    while k:
        if k & 1:
            value = convolution(value, base)
        k //= 2
        if k:
            base = convolution(base, base)
    return value


def evaluate(coeffs, root, modulus):
    v = 0
    for x in reversed(coeffs):
        v = (v * root + x) % modulus
    return v


def truncated_valuation(value, p, depth):
    count = 0
    while count < depth and value % p == 0:
        value //= p
        count += 1
    return count


def write_word(n, indices, signs):
    word = [0] * n
    for index, sign in zip(indices, signs, strict=True):
        word[index] = sign
    return tuple(word)


def short_grade_control(n, p, omega, cap):
    """Complete comparison through grade three with a fixed k chosen at cap."""
    k = exponent(n, p, cap)
    root, modulus = hensel_root(n, p, omega, k)
    reflected = pow(root, -k, modulus)
    powers = [pow(root, i, modulus) for i in range(n)]
    twisted = [pow(reflected, i, modulus) for i in range(n)]
    totals, counts = [], []
    first = None
    for grade in range(1, 4):
        hits = total = 0
        for indices in combinations(range(n), grade):
            for signs in product((-1, 1), repeat=grade):
                raw = sum(s * powers[i] for i, s in zip(indices, signs)) % modulus
                companion = (
                    sum(s * twisted[i] for i, s in zip(indices, signs)) % modulus
                )
                lifted = pow(raw, k, modulus) * companion % modulus
                native = raw % p == 0
                assert native == (lifted == 0)
                total += 1
                if native:
                    hits += 1
                    if first is None:
                        first = write_word(n, indices, signs)
        totals.append(total)
        counts.append(hits)
    return first, counts, totals


def physical_tag_control(n, p, omega, word, k):
    root, modulus = hensel_root(n, p, omega, k)
    raw = evaluate(word, root, modulus)
    companion = evaluate(word, pow(root, -k, modulus), modulus)
    value = tag(word, k)
    reading = evaluate(value, root, modulus)
    assert reading == pow(raw, k, modulus) * companion % modulus
    # A coefficient rotation by X multiplies the factors by X^k and X^(-k).
    rotated = word
    for _ in range(2 * n):
        assert tag(rotated, k) == value
        rotated = (-rotated[-1], *rotated[:-1])
    assert rotated == word
    return (
        raw % p,
        truncated_valuation(companion, p, k),
        reading,
        max(map(abs, value)),
        root,
        modulus,
    )


def main():
    n, p, omega = 32, 257, 11
    assert 2 ** (n // 4) <= p < 2 ** (n // 4 + 1) and pow(omega, n, p) == p - 1
    assert all(exponent(n, p, b) == 11 for b in (3, 8, n))
    k = exponent(n, p, 8)
    minimum, hits, totals = short_grade_control(n, p, omega, 8)
    assert minimum is not None and hits == [0, 0, 128]
    native = physical_tag_control(n, p, omega, minimum, k)
    assert native[0] == native[2] == 0

    # This foreign word was found by exact LLL of the row at Omega^(-3)
    # modulo p^3; the following arithmetic independently verifies the fixture.
    witness = write_word(n, (0, 2, 4, 5, 6, 8, 11, 29), (-1, 1, -1, 1, -1, 1, 1, -1))
    assert sum(a * a for a in witness) == 8
    cubic = physical_tag_control(n, p, omega, witness, 3)
    selected = physical_tag_control(n, p, omega, witness, k)
    assert cubic[0] != 0 and cubic[1] == 3 and cubic[2] == 0
    assert selected[0] == cubic[0] and selected[2] != 0
    # Check the precise cubic companion valuation one digit further.
    root4, mod4 = hensel_root(n, p, omega, 4)
    assert truncated_valuation(evaluate(witness, pow(root4, -3, mod4), mod4), p, 4) == 3
    print("Native n,p,omega; selected k at caps 3,8,n", (n, p, omega), k)
    print("Full signed grade totals and native counts through three", totals, hits)
    print(
        "Exact powered tag of a minimum: energy, largest coefficient and row",
        3,
        native[3],
        native[2],
    )
    print(
        "Energy-eight foreign word: original residue, cubic companion valuation, cubic row",
        cubic[0],
        cubic[1],
        cubic[2],
    )
    print(
        "Chosen powered row: companion valuation, row, modulus, largest tag coefficient",
        selected[1],
        selected[2],
        selected[5],
        selected[3],
    )


if __name__ == "__main__":
    main()
