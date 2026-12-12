"""Start below the precision needed by merged terms; compare to a high-precision compile."""
import json
from flint import ctx
from sampler import compile_paths


def main():
    depth = 8
    def carrier(path):
        return None if len(path)==depth else 1
    def report(C,path):
        return 0, bool(len(path)%3==2)
    ctx.prec = 8
    low = compile_paths(193,carrier,report)
    raised = ctx.prec
    ctx.prec = 256
    high = compile_paths(193,carrier,report)
    assert len(low)==len(high)==2**depth and raised >= 2*depth+8
    terms = 0
    for (p,a),(p2,b) in zip(low,high):
        assert p==p2 and a.keys()==b.keys()
        for key in a:
            assert a[key].real.is_exact() and a[key].imag.is_exact()
            assert a[key] == b[key]
            terms += 1
    print(json.dumps(dict(initial_bits=8,maximum_bits=raised,high_reference_bits=256,depth=depth,paths=len(low),matched_exact_complex_coefficients=terms),indent=2))

if __name__=='__main__':
    main()
