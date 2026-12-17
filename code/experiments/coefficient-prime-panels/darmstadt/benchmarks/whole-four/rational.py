"""Rational logarithm brackets and integral-power brackets for the endpoint proof."""
from fractions import Fraction as F
from functools import lru_cache
import math
from flint import fmpz

@lru_cache(None)
def log_series(x):
    z=(x-1)/(x+1);assert 0<=z<=F(1,3)
    v=z;a=F(0)
    for j in range(32):a+=2*v/(2*j+1);v*=z*z
    return a,a+2*v/(65*(1-z*z))
@lru_cache(None)
def logarithm(x):
    assert x>=1
    k=x.numerator.bit_length()-x.denominator.bit_length()
    if x<2**k:k-=1
    xm=x/(2**k);assert 1<=xm<2
    y=xm*2**90;lo,hi=F(math.floor(y),2**90),F(math.ceil(y),2**90)
    l,h=log_series(F(2))
    return k*l+log_series(lo)[0],k*h+log_series(hi)[1]
@lru_cache(None)
def root_bounds(value,e,den):
    y=int(fmpz(value*2**(e*80)).root(e))//den
    assert (den*y)**e<=value*2**(80*e)<(den*(y+1))**e
    return F(y,2**80),F(y+1,2**80)
