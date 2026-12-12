"""Compare with the original full records only after the redacted transfer."""
import json
import hashlib
from pathlib import Path
import sys


def compare(original,fixtures,computed):
    data=Path(original).read_bytes()
    assert hashlib.sha256(data).hexdigest()=='e8889d254a12f478dae2def47cb1cb8558b808162594a7fa3469121e102578e8'
    panels={p['N']:p for p in json.loads(data)['panels']}
    out=[]
    for f,result in zip(json.loads(Path(fixtures).read_text()),json.loads(Path(computed).read_text()),strict=True):
        N=f['N'];panel=panels[N]
        assert result['N']==N
        rows={(l['b'],u['v']):u for l in panel['lowers'] for u in l['upper']}
        seed=(f['seed']['lower'][1],f['seed']['v'])
        assert not any(p['hit'] for c in rows[seed]['channels'].values() for p in c['points'])
        covered={(p['lower'][1],p['v']) for p in f['targets']}
        assert covered==set(rows)-{seed}
        original_hits={t for t in covered if any(p['hit'] for c in rows[t]['channels'].values() for p in c['points'])}
        actual={tuple(row) for row in result['informative_rectangles']}
        details=[]
        for r in result['row_and_column_generators']:
            x,y=r['generator'];d=result['donor_d']
            coeff=(2*x+y,y,2*d)
            from math import gcd
            g=gcd(*coeff)
            aa,bb,dd=(v//g for v in coeff)
            points=rows[r['b'],r['v']]['channels'][r['channel']]['points']
            assert any(t['a']==aa and t['b']==bb and t['d']==dd and t['hit']==r['split'] for t in points)
            details.append(dict(center=r['b'],v=r['v'],channel=r['channel'],original_d=dd,
                                computed_root=r['root'],previously_present=True))
        out.append(dict(N=N,donor_rectangle_had_no_earlier_factor=True,target_rectangles=len(covered),
                        previous_hit_rectangles_at_2D=len(original_hits),transport_hit_rectangles=len(actual),
                        previously_hit_rectangles_recaptured=len(actual&original_hits),
                        newly_hit_rectangles=len(actual-original_hits),reconstructed_marks=details))
    return out
if __name__=='__main__':
    print(json.dumps(compare(*sys.argv[1:]),indent=2))
