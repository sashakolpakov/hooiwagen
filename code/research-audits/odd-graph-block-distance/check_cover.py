"""Alternative full 9-column certificate via three perfect matchings."""
import json
from hashlib import sha256
from time import monotonic

from certify import HERE, M, factors, multiplication_matrix, public_graph
from cover import cover


def determinant(rows, field):
    rows = [list(row) for row in rows]
    n = len(rows)
    value = field.one()
    for i in range(n):
        j0 = next((j for j in range(i, n) if not rows[j][i].is_zero()), None)
        if j0 is None:
            return field.zero()
        if i != j0:
            rows[j0], rows[i] = rows[i], rows[j0]
            value = -value
        pivot = rows[i][i]
        value = value * pivot
        for j in range(i+1, n):
            if rows[j][i].is_zero():
                continue
            scale = rows[j][i] / pivot
            for k in range(i+1, n):
                rows[j][k] = rows[j][k] - scale * rows[i][k]
    return value


def main():
    start = monotonic()
    masks, reps = cover()
    assert (HERE/"masks.hex").read_text().splitlines() == [f"{v:08x}" for v in reps]
    slope, _, _ = public_graph()
    result = dict(supersets=len(masks), simultaneous_rotation_representatives=len(reps),
                  matrix_dimensions=[16, 32], factors={})
    for sign in (1, -1):
        low, high, field = factors(sign)
        matrix = multiplication_matrix(slope, low, high, field)
        digest = sha256()
        sizes = {}
        for mask in reps:
            # Full matrix [T | I]: eliminate the selected right unit columns.
            rows = [j for j in range(M) if not mask & (1 << (j+M))]
            cols = [j for j in range(M) if mask & (1 << j)]
            assert len(rows) == len(cols)
            minor = determinant([[matrix[i][j] for j in cols] for i in rows], field)
            assert not minor.is_zero(), (sign, f"{mask:08x}")
            digest.update(bytes(int(x) for x in minor.to_list()))
            sizes[len(rows)] = sizes.get(len(rows), 0) + 1
        result["factors"][f"{sign:+}"] = dict(nonzero=len(reps), sizes=sizes,
                                             determinant_digest=digest.hexdigest())
    print(json.dumps(result, sort_keys=True, indent=2))
    print(f"Seconds {monotonic()-start:.3f}")


if __name__ == "__main__":
    main()
