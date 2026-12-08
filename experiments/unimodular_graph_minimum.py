"""Exact minimum of a conductor-four, two-track unimodular graph.

Run `python3 experiments/unimodular_graph_minimum.py` with python-flint and
PARI/GP installed. GP sees an integral Gram in a scrambled basis. A separate
coefficient-ball enumeration checks its entire signed first shell. The degree
two example has fractional source axes and both nonzero-residue branches. The
degree four example uses a nonconstant physical metric and nonmonomial minima.
"""

from ast import literal_eval
from collections import Counter
from itertools import combinations, product
from random import Random
from subprocess import run

from flint import fmpz_mat


def matrix(size, entry):
    return fmpz_mat([[entry(i, j) for j in range(size)] for i in range(size)])


def identity(size):
    return matrix(size, lambda i, j: int(i == j))


def shift(size):
    return matrix(size, lambda i, j: int(i == j + 1) - int(i == 0 and j == size - 1))


def scrambled(size, seed):
    rng = Random(seed)
    change = identity(size)
    for _ in range(3 * size):
        i, j = rng.sample(range(size), 2)
        s = rng.choice((-1, 1))
        for k in range(size):
            change[k, j] += s * change[k, i]
    assert abs(change.det()) == 1
    return change


def binary_product(a, b, size):
    mask = (1 << size) - 1
    result = 0
    while b:
        bit = b & -b
        j = bit.bit_length() - 1
        result ^= ((a << j) | (a >> (size - j))) & mask
        b ^= bit
    return result


def graph_slope(size):
    # f = c g / bar(g) modulo two. With s of order eight,
    # c=1+s-s²+2s³ has c bar(c)=-1 modulo four.
    g = 1 | (1 << 1) | (1 << 3)
    conjugate = 1 | (1 << (size - 1)) | (1 << (size - 3))
    inverse = 1
    for _ in range(size - 1):
        inverse = binary_product(inverse, conjugate, size)
    assert binary_product(inverse, conjugate, size) == 1
    c = 1 | (1 << (size // 4)) | (1 << (size // 2))
    f = binary_product(c, binary_product(g, inverse, size), size)
    fbar = sum(1 << ((-j) % size) for j in range(size) if (f >> j) & 1)
    assert binary_product(f, fbar, size) == 1 and f.bit_count() % 4 == 3
    return f


def gp_first_shell(gram):
    # qfminim flag 2 uses the robust floating-point algorithm. Exact integer
    # word checks and an independent finite ball below certify the output.
    rows = [",".join(map(str, row)) for row in gram.tolist()]
    program = (
        "G=[" + ";".join(rows) + "];B=qflllgram(G);"
        "a=qfminim(B~*G*B,,,2);V=B*a[3];"
        "print(V[,1]~*G*V[,1]);print(a[1]);"
        "for(i=1,matsize(V)[2],print(Vec(V[,i])));quit;\n"
    )
    proc = run(["gp", "-q", "-f"], input=program, text=True, capture_output=True, check=True)
    if proc.stderr:
        raise RuntimeError(proc.stderr)
    lines = proc.stdout.splitlines()
    minimum, count = map(int, lines[:2])
    shell = set()
    for line in lines[2:]:
        word = tuple(literal_eval(line))
        shell.update((word, tuple(-v for v in word)))
    assert len(shell) == count
    return minimum, shell


def image(a, vector):
    return tuple(int(x[0]) for x in (a * fmpz_mat([[v] for v in vector])).tolist())


def block_diag(a):
    n = a.nrows()
    return matrix(2 * n, lambda i, j: a[i % n, j % n] if i // n == j // n else 0)


def independent_cube_shell(size, f):
    # In integer cube coordinates the unscaled squared cap is four. The only
    # possibilities are one 2, or at most four signed ones at distinct sites.
    signed = set()
    for i in range(2 * size):
        for s in (-2, 2):
            w = [0] * (2 * size)
            w[i] = s
            signed.add(tuple(w))
    mask = (1 << size) - 1
    for weight in range(1, 5):
        for indices in combinations(range(2 * size), weight):
            bits = sum(1 << i for i in indices)
            if binary_product(bits & mask, f, size) != bits >> size:
                continue
            assert weight == 4, "a shorter vector exists"
            for signs in product((-1, 1), repeat=weight):
                w = [0] * (2 * size)
                for i, s in zip(indices, signs):
                    w[i] = s
                signed.add(tuple(w))
    return signed


def extract_source(word, n):
    # Coordinates are in the original ideal bases before metric whitening.
    size = 4 * n
    blocks = [
        (lane, tuple(word[lane * size + j + 4 * i] for i in range(n)))
        for lane in (0, 1) for j in range(4)
    ]
    blocks = [(lane, b) for lane, b in blocks if any(b)]
    residues = [(lane, b) for lane, b in blocks if any(v % 2 for v in b)]
    if not residues:
        assert len(blocks) == 1
        lane, b = blocks[0]
        out = tuple(v // 2 for v in b)
        kind = "kernel"
    elif all(all((b[i] - b[i + n // 2]) % 2 == 0 for i in range(n // 2))
             for _, b in residues):
        assert len(blocks) == 2
        lane, b = residues[0]
        ib = tuple([-v for v in b[n // 2:]] + list(b[:n // 2]))
        out = tuple((v - w) // 2 for v, w in zip(b, ib))
        kind = "deep"
    else:
        assert len(blocks) == 4
        lane, out = blocks[0]
        kind = "shallow"
    if lane == 1:
        out = (out[0],) + tuple(-v for v in reversed(out[1:]))
    return kind, out


def trial(n):
    size = 4 * n
    f = graph_slope(size)
    scalar = shift(size)
    eye = identity(size)
    conv = sum((scalar ** j for j in range(size) if f >> j & 1), 0 * eye)
    # At n=2 the first ideal is w R, w=(3+4i)/5, and the second bar(w) R.
    # Both their reductions at 2 are 1, and the coefficient norm is unchanged.
    # At n=4 the physical ideal is R and the scale is (1+sqrt(2))².
    base_shift = shift(n)
    if n == 4:
        base_w = identity(n) + base_shift - base_shift ** 3
        w = eye + scalar ** 4 - scalar ** 12
    else:
        assert n == 2 and 3 * 3 + 4 * 4 == 5 * 5 and 3 % 2 == 5 % 2
        base_w, w = identity(n), eye
    assert abs(base_w.det()) == abs(w.det()) == 1
    graph = matrix(2 * size, lambda i, j:
                   int(i == j) if i < size else
                   conv[i - size, j] if j < size else 2 * int(i == j))
    changed = graph * scrambled(2 * size, n)
    physical = block_diag(w) * changed
    twice_gram = physical.transpose() * physical
    assert all(not int(twice_gram[i, j]) % 2 for i in range(2 * size) for j in range(2 * size))
    gram = matrix(2 * size, lambda i, j: int(twice_gram[i, j]) // 2)
    mark = changed.inv() * block_diag(scalar) * changed
    assert all(v.q == 1 for row in mark.tolist() for v in row)
    assert mark.transpose() * gram * mark == gram and mark ** size == -identity(2 * size)
    assert gram.det() == 1 and all(int(gram[i, i]) % 2 == 0 for i in range(2 * size))
    mu, source = gp_first_shell(base_w.transpose() * base_w)
    target_min, target = gp_first_shell(gram)
    assert target_min == 2 * mu == 2
    full = independent_cube_shell(size, f)
    assert {image(physical, v) for v in target} == full
    branches = Counter()
    recovered = set()
    for v in target:
        typ, projected = extract_source(image(changed, v), n)
        assert projected in source
        branches[typ] += 1
        recovered.add(projected)
    assert recovered == source
    print(f"n={n} conductor={2 * size} ambient={2 * size} f={f:#x} "
          f"source_mu={mu} source_shell={len(source)} target_mu={target_min} target_shell={len(target)}")
    print(f"  every oracle answer checked: " + ", ".join(
        f"{typ}={branches[typ]}" for typ in ("kernel", "deep", "shallow")))
    if n == 2:
        print("  physical source example (3+4i)/5; all 4 minima are fractional")
    else:
        assert all(sum(v * v for v in w) == 3 for w in source)
        print("  all 8 source minima have coefficient energy 3 in the given nonconstant metric")


if __name__ == "__main__":
    for degree in (2, 4):
        trial(degree)
