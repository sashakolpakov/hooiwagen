"""Check a learned cross metric against a fixed cross matrix on diffuse keys."""

from flint import fmpq, fmpq_mat


def diagonal(entries):
    return fmpq_mat(
        [
            [entry if i == j else 0 for j in range(len(entries))]
            for i, entry in enumerate(entries)
        ]
    )


def feature(residue):
    return fmpq_mat([[residue**power] for power in range(5)])


def moment(counts):
    gram = fmpq_mat(5, 5)
    for residue, count in counts.items():
        v = feature(residue)
        gram += count * v * v.transpose()
    return gram


def trace(matrix):
    return sum(matrix[i, i] for i in range(matrix.nrows()))


def main():
    length = 1 << 50
    categories = range(-2, 3)
    counts_l = {-1: length, 0: 1, 1: length}
    counts_r = {-2: length, 0: 1, 2: length}
    gl, gr = moment(counts_l), moment(counts_r)

    # The identity cross matrix has the same cross evaluation 31 on every
    # pair of records in the two indicated classes.
    fixed_cross_lower = length * (feature(1).transpose() * feature(2))[0, 0]
    assert fixed_cross_lower == 31 * length

    vandermonde = fmpq_mat([[r**degree for degree in range(5)] for r in categories])
    transform = vandermonde.transpose().inv()
    cross = transform.transpose() * transform
    scale = fmpq(2 * length)
    raw_l = [scale, 1 / scale, 1, 1 / scale, scale]
    raw_r = [fmpq(1) / weight for weight in raw_l]
    ml = transform.transpose() * diagonal(raw_l) * transform
    mr = transform.transpose() * diagonal(raw_r) * transform
    assert all(w > 0 for w in raw_l)
    # Schur complement zero and ml positive definite certify the full block.
    assert mr == cross.transpose() * ml.inv() * cross

    for r in categories:
        for s in categories:
            value = (feature(r).transpose() * cross * feature(s))[0, 0]
            assert value == (r == s)
    assert trace(ml * gl) == trace(mr * gr) == 2
    print(f"{2 * length} exclusive keys per side and one shared key")
    print(f"fixed cross objective >= {fixed_cross_lower}, learned rational product 4")


if __name__ == "__main__":
    main()
