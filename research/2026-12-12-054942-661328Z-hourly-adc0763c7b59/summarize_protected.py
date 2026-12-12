"""Summarize conditional paired probabilities from the locked replay."""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path


def fraction(x):
    return f'{x.numerator}/{x.denominator}'


def run(rows):
    totals=dict(mean_powers=F(),mean_odd=F(),variance_powers=F(),variance_odd=F(),covariance=F(),mean_difference=F(),variance_difference=F(),variance_union=F(),mean_union=F())
    tab=[]
    metrics = {}
    for arm in ['powers','odd']:
        metrics[arm] = {label:0 for label in ['words','units','basis_dimension','seed_rank','zero_mask_dimension','invariant_inputs','actual_inputs','actual_mixed_vectors','public_gcd_inputs']}
    outcomes = dict(neither=0,powers_only=0,odd_only=0,both=0)
    for row in rows:
        cand=row['paired_counts']
        assert sum(cand.values())==4096
        p,q = [F(*row[arm]['conditional_probability']) for arm in ['powers','odd']]
        pq=F(cand['both'],4096)
        u=p+q-pq
        cov=pq-p*q
        vp=p*(1-p)
        vq=q*(1-q)
        totals['mean_powers']+=p
        totals['mean_odd']+=q
        totals['variance_powers']+=vp
        totals['variance_odd']+=vq
        totals['covariance']+=cov
        totals['mean_difference']+=q-p
        totals['variance_difference']+=vp+vq-2*cov
        totals['mean_union']+=u
        totals['variance_union']+=u*(1-u)
        xp,yp = row['powers']['actual_hit'],row['odd']['actual_hit']
        outcomes[['neither','powers_only','odd_only','both'][int(xp)+2*int(yp)]]+=1
        out=dict(N=row['N'],joint_both=fraction(pq),conditional_covariance=fraction(cov))
        for arm in ['powers','odd']:
            a=row[arm];m=metrics[arm]
            for dest,src in [('units','unit_count'),('basis_dimension','dimension'),('seed_rank','seed_rank'),('zero_mask_dimension','kernel_dimension'),('invariant_inputs','invariant_mixed'),('actual_inputs','actual_hit')]:
                m[dest]+=a[src]
            m['words']+=768;m['public_gcd_inputs']+=bool(a['public_gcds'])
            m['actual_mixed_vectors']+=sum(bool(b['cuts']) for b in a['basis'])
            out[arm]={k:a[k] for k in ['dimension','seed_rank','kernel_dimension','invariant_mixed','actual_hit','public_gcds','actual_mixed_gcds','conditional_probability']}
        tab.append(out)
    return dict(input_count=len(rows),by_arm=metrics,actual_contingency=outcomes,
                conditional_count_moments={k:fraction(v) for k,v in totals.items()},inputs=tab)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records',type=Path)
    args=parser.parse_args()
    print(json.dumps(run(json.loads(args.records.read_bytes())),indent=2))
