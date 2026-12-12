"""Exactly one native Gram-input call; interrupted work has no basis claim."""
import time
import flint
import exact as e

def reduce(prepared,publish):
    assert flint.__version__=='0.9.0' and flint.__FLINT_VERSION__=='3.6.0'
    g=e.ints(e.mat(prepared['integer_gram']));started=time.monotonic()
    reduced,u=g.lll(transform=True,delta=127/128,eta=33/64,rep='gram',gram='exact')
    elapsed=time.monotonic()-started
    result=dict(raw_gram=[[int(x) for x in row] for row in reduced.tolist()],transform=[[int(x) for x in row] for row in u.tolist()],
                native_call_seconds=elapsed,native_calls=1,python_flint=flint.__version__,flint=flint.__FLINT_VERSION__,
                delta='127/128',eta='33/64',rep='gram',gram='exact',transform_requested=True)
    publish(result);return result
