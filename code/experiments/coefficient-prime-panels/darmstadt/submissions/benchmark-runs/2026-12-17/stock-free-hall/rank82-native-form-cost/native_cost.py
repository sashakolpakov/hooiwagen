"""Suffix ellipsoid volume of the integer lower form used in the native tree."""
from math import exp,lgamma,log,pi


def expected_visits(weights, cap, fixed):
    """Estimate centered or translated suffix populations, plus the root visit."""
    if not weights or cap <= 0 or fixed < 0 or min(weights) <= 0:
        raise ValueError('invalid native-form volume inputs')
    remaining=cap-weights[-1]*fixed*fixed
    if remaining<0:
        raise ValueError('fixed coefficient exceeds the native cap')
    if remaining==0:
        return 1.0
    log_ball_term=log(pi*remaining)
    gram_log=0.0
    suffix_volume=0.0
    for j,pivot in enumerate(reversed(weights[:-1]),1):
        gram_log+=log(pivot)
        half=j/2
        suffix_volume+=exp(half*log_ball_term-lgamma(half+1)-gram_log/2)
    return 1+suffix_volume*(1 if fixed else .5)
