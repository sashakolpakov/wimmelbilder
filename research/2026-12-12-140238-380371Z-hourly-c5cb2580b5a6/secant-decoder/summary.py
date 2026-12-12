"""Gather comparable fixed-menu, full-tolerance outcomes; preserve all misses."""
from collections import Counter
from fractions import Fraction as Q
from random import Random
import json
from math import gcd
from check import study


def main():
    primary=json.load(open("results.json"))["fixtures"]
    # These are exactly the same held-out families and seed used by the
    # supplemental checker before exposing its sign oracle.
    more=[study((10000,10000,c),Random(202612121351)) for c in (26000,38000,45000)]
    summary={}
    for kind in ("ungraded_public_triple","graded_stable_triple"):
        stats=Counter()
        rows=[]
        for family in primary+more:
            matches=[r for r in family["runs"] if r["kind"]==kind]
            if not matches:
                stats["no_packet"]+=1
                continue
            triple=matches[0]
            stats["packets"]+=1
            slopes=triple["stable_slopes"]
            stats["all_three_same_line_secants"]+=all(x is not None for x in slopes)
            stats["three_distinct_and_middle_proper"]+=triple["middle_is_certified"]
            record={"n":family["n"],"slopes":slopes,"qualifying":triple["middle_is_certified"]}
            for run in triple["runs"]:
                if run["mode"] in ("exact_six_unknown_negative_gain","six_alternating","six_random"):
                    stats[run["mode"]+"_"+run["status"]]+=1
                    record[run["mode"]]=run["status"]
            rows.append(record)
        summary[kind]={"counts":dict(stats),"rows":rows}
    return summary


if __name__=="__main__":
    print(json.dumps(main(),sort_keys=True,indent=2))
