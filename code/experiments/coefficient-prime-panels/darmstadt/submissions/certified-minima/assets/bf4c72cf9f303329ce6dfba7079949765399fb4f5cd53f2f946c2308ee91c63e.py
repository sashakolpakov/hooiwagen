"""Upper-bound triangular subtree visits with exact dyadic energy bins."""
from collections import Counter
import json
from math import isqrt
from time import process_time

import numpy as np


SATURATION = 1 << 60


def center_profiles(weight, bins, quantum, levels):
    # Translation and reflection reduce every center to [0, 1/2].
    denominator = quantum * bins * bins
    bound = isqrt(((levels + 1)*denominator)//weight)//bins + 3
    profiles = set()
    for a in range(bins//2):
        charges = Counter()
        for coefficient in range(-bound, bound+1):
            left = coefficient*bins+a
            right = left+1
            residual = 0 if left <= 0 <= right else min(abs(left), abs(right))
            charge = weight*residual*residual//denominator
            if charge <= levels:
                charges[charge] += 1
        profiles.add(tuple(sorted(charges.items())))
    return profiles


def tables(weights, cap, bins, quantum):
    levels = cap//quantum
    previous = np.ones(levels+1,dtype=np.int64)
    result = [previous]
    root = np.ones_like(previous)
    for weight in weights:
        ceiling = root.copy()
        for profile in center_profiles(weight,bins,quantum,levels):
            candidate = root.copy()
            for charge, multiplicity in profile:
                # Multiply by repeated saturated addition, avoiding integer overflow.
                contribution = previous[:levels+1-charge]
                for _ in range(multiplicity):
                    np.minimum(candidate[charge:]+contribution,SATURATION,out=candidate[charge:])
            np.maximum(ceiling,candidate,out=ceiling)
        assert (ceiling[:-1] <= ceiling[1:]).all()
        result.append(ceiling)
        previous=ceiling
    return result

