"""Input-derived mixed acquisition and exact RANSAC certification."""
import time
import mixed_bank,closure,ransac

def max_bits(value):
    from fractions import Fraction
    if isinstance(value,dict):return max([0]+[max_bits(v) for v in value.values()])
    if isinstance(value,list):return max([0]+[max_bits(v) for v in value])
    if isinstance(value,int):return abs(value).bit_length()
    if isinstance(value,str):
        try:q=Fraction(value);return max(abs(q.numerator).bit_length(),q.denominator.bit_length())
        except (ValueError,ZeroDivisionError):return 0
    return 0

def solve(data,index,checkpoint=lambda phase,value:None):
    start=time.monotonic();cap=data['original_input']['cap']
    bank=mixed_bank.acquire(data);checkpoint('bank',bank)
    locked=closure.solve(bank,cap,index,checkpoint);checkpoint('closure',locked)
    readout=ransac.solve(data,bank,locked,index,checkpoint);checkpoint('readout',readout)
    result=dict(id=data['id'],bank=bank,closure=locked,readout=readout,seconds=time.monotonic()-start)
    result['maximum_rational_bits']=max_bits(result)
    return result
