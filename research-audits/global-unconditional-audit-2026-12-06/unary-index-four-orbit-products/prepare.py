"""Fresh original-metric chart and field-only root preparation."""
import time
import exact as e
from orbit import prepare_input
from polynomials import Polynomials

def prepare(panel):
    started=time.monotonic();prepared=prepare_input(panel['original_input'])
    bound=prepared['original_bound'];assert bound==dict(determinant=23725150497409,energy_grid=1,lower=3)
    assert prepared['n']==32 and panel['original_input']['id']=='perturbed_nonprincipal_degree32'
    assert int(panel['original_input']['cap'])==8 and prepared['incumbent']['energy']==9
    assert 2**32<bound['determinant']<=3**32
    root_records={};work={}
    for degree in (4,16):
        p=Polynomials();root_records[str(degree)]=p.isolate(degree)
        work[str(degree)]=dict(polynomial_calls=p.counts,polynomial_max_observed_numeric_bits=p.max_observed_numeric_bits)
    return dict(main=prepared,roots=root_records,root_work=work,inherited_lower=3,
                eligibility=dict(determinant_lower_strict=2,determinant_upper=3,cap=8,strict_cap_less_than_four_delta=True),
                internal_seconds=time.monotonic()-started)
