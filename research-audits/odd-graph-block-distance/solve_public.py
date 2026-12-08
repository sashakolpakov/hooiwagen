"""Acquire and certify a degree-512 shortest frame from just the Gram and marking.

The answer is the positive and negative columns of the returned integer frame.
All inputs use the same two menus and sparse-factor limit. A decline is inconclusive.
"""
import argparse
import gzip
import hashlib
import io
import json
from pathlib import Path
from time import monotonic

import numpy as np
from flint import fmpz_mat
from scipy.linalg import solve_triangular
from scipy.sparse import csr_matrix

from complete_frames import costs, exact_array
from phase_division import recover_axis
from verify_frame import N, read_data, verify

AXIS_ENERGY = 6
MAX_FACTOR_ENERGY = 6


def rounded_columns(gram):
    lower = np.linalg.cholesky(gram)
    trial = solve_triangular(lower.T, np.diag(np.diag(lower)), lower=False)
    scale = 2**36
    assert np.all(np.isfinite(trial)) and np.max(np.abs(trial))*scale < 2**62
    quotient, rem = np.divmod(np.rint(trial*scale).astype(np.int64), scale)
    columns = quotient + ((2*rem > scale) | ((2*rem == scale) & (quotient % 2 == 1)))
    assert np.all(columns.diagonal() == 1) and not np.any(np.tril(columns, -1))
    return columns


def orbit(marking, word, row_bound):
    result = np.empty((len(word), N), dtype=np.int64)
    current = word.copy()
    for j in range(N):
        result[:, j] = current
        assert row_bound * int(np.abs(current).max()) < 2**62
        current = marking @ current
    assert np.array_equal(current, -word)
    return result


def axis_from_word(gram, action, word, energy):
    """Use the same written-norm cap for the first word and the projected lift."""
    if energy == AXIS_ENERGY:
        return word, {"status": "direct candidate"}
    phase = recover_axis(gram, action, word, axis_energy=AXIS_ENERGY,
                         max_factor_energy=MAX_FACTOR_ENERGY)
    axis = phase.pop("axis")
    return (None if axis is None else np.asarray(axis, dtype=np.int64)), phase


def complete_axis(gram, action, exact, first_axis, jmat, row_bound):
    """Try all cheapest positive projected unit columns and signed differences."""
    d = len(gram)
    n = d//2
    target = AXIS_ENERGY*fmpz_mat(np.eye(n, dtype=np.int64).tolist())
    first = orbit(jmat, first_axis, row_bound)
    z = fmpz_mat(first.tolist())
    h = exact*z
    if z.transpose()*h != target:
        return None, {"status": "first orbit is not orthogonal"}
    projected = exact_array(AXIS_ENERGY*exact-h*h.transpose())
    best, ties, hist = costs(projected)
    report = dict(projected_cost=best, cheapest_projected_ties=len(ties),
                  projected_units_priced=d, projected_differences_priced=d*(d-1)//2,
                  least_positive_unit_cost=min(int(k) for k in hist["columns"] if int(k)>0),
                  attempts=[])
    if best > MAX_FACTOR_ENERGY:
        return None, {**report, "status": "projected cost above cap"}
    for a, b in ties:
        item = {"unit_one_based": a+1, "subtract_one_based": None if b is None else b+1}
        w = fmpz_mat(d, 1)
        w[a, 0] = 1
        if b is not None:
            w[b, 0] = -1
        lifted = AXIS_ENERGY*w-z*(h.transpose()*w)
        image = exact*lifted
        assert not z.transpose()*image
        energy = int((lifted.transpose()*image)[0, 0])
        assert energy == AXIS_ENERGY*best
        axis, phase = axis_from_word(gram, action, exact_array(lifted).ravel(), energy)
        item["axis_search"] = phase
        report["attempts"].append(item)
        if axis is None:
            continue
        second = orbit(jmat, axis, row_bound)
        second_matrix = fmpz_mat(second.tolist())
        image = exact*second_matrix
        if second_matrix.transpose()*image != target or z.transpose()*image:
            item["status"] = "rejected second orbit"
            continue
        item["status"] = "orthogonal second orbit"
        return np.column_stack((first, second)), {**report, "status": "full frame"}
    return None, {**report, "status": "all cheapest lifts rejected"}


def acquire(gram, action):
    d = len(gram)
    assert gram.shape == action.shape == (2*N, 2*N)
    assert gram.dtype.kind in "iu" and action.dtype.kind in "iu"
    gram = gram.astype(np.int64, copy=False)
    action = action.astype(np.int64, copy=False)
    jmat = csr_matrix(action)
    row_bound = max(sum(abs(int(v)) for v in row) for row in action)
    column_bound = max(sum(abs(int(v)) for v in row) for row in action.T)
    assert int(abs(gram).max())*column_bound**2 < 2**62
    assert np.array_equal(jmat.T@(gram@jmat), gram)
    exact = fmpz_mat(gram.tolist())
    candidates = rounded_columns(gram)
    scored = exact*fmpz_mat(candidates.tolist())
    energies = [sum(int(candidates[i, j])*int(scored[i, j]) for i in range(j+1))
                for j in range(d)]
    best = min(energies)
    ties = [i for i, energy in enumerate(energies) if energy == best]
    report = dict(candidates_priced=d, cheapest_energy=best, cheapest_ties=len(ties),
                  first_energy_cap=AXIS_ENERGY*MAX_FACTOR_ENERGY, attempts=[])
    if best > AXIS_ENERGY*MAX_FACTOR_ENERGY:
        return None, {**report, "status": "declined: least rounded energy above cap"}
    for i in ties:
        axis, phase = axis_from_word(gram, action, candidates[:, i], best)
        attempt = dict(rounded_column_one_based=i+1, axis_search=phase)
        report["attempts"].append(attempt)
        if axis is None:
            continue
        frame, completion = complete_axis(gram, action, exact, axis, jmat, row_bound)
        attempt["completion"] = completion
        if frame is not None:
            return frame, {**report, "status": "full frame"}
    return None, {**report, "status": "declined: cheapest rounded proposals exhausted"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gram", type=Path)
    parser.add_argument("action", type=Path)
    parser.add_argument("--write-frame", type=Path, help="write a new .npy.gz file if certified")
    args = parser.parse_args()
    started = monotonic()
    gram, action = read_data(args.gram), read_data(args.action)
    frame, result = acquire(gram, action)
    result["acquisition_seconds"] = round(monotonic()-started, 3)
    if frame is not None:
        checked = monotonic()
        result["certificate"] = verify(gram, frame)
        result["verification_seconds"] = round(monotonic()-checked, 3)
        packed = io.BytesIO()
        np.save(packed, frame, allow_pickle=False)
        payload = packed.getvalue()
        result["frame_npy_sha256"] = hashlib.sha256(payload).hexdigest()
        if args.write_frame:
            with args.write_frame.open("xb") as output:
                output.write(gzip.compress(payload, mtime=0))
    result["seconds"] = round(monotonic()-started, 3)
    print(json.dumps(result, indent=2))
    return 0 if frame is not None else 2


if __name__ == "__main__":
    raise SystemExit(main())
