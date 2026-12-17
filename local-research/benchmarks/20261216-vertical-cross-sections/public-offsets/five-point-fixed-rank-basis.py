"""Verify five published congruent-number points by rational 2-descent."""
from fractions import Fraction
from pathlib import Path
from flint import fmpz
import json


def squareclass(x):
    x=Fraction(x)
    factors={int(p) for p,e in fmpz(abs(x.numerator*x.denominator)).factor() if e%2}
    return factors | ({-1} if x<0 else set())


def basis():
    d=531670544130
    data=[("-317205078080","240309412570889200"),
          ("1110744023070","1027815645288207600"),
          ("-8842721250","49989119984694000"),
          ("2350922039070","3511212519485048400"),
          ("7424745951989070/361","639554031769152257946000/6859")]
    pairs=[(squareclass(-d*d),squareclass(-d)),(squareclass(d),squareclass(2*d*d))]
    for X,Y in data:
        x,y=Fraction(X),Fraction(Y)
        assert y*y==x**3-d*d*x
        pairs.append((squareclass(x),squareclass(x-d)))
    rows=[{(slot,p) for slot,V in enumerate(row) for p in V} for row in pairs]
    B={}
    for row in rows:
        row=set(row)
        while row:
            j=max(row)
            if j not in B:
                B[j]=row
                break
            row^=B[j]
    assert len(B)==7
    return dict(d=d, rank_lower_bound=5, rank_including_torsion=len(B),
                points=[dict(x=x,y=y) for x,y in data],
                squareclasses=[[sorted(v) for v in pair] for pair in pairs],
                source="Dujella, Janfada and Salami, A Search for High Rank Congruent Number Elliptic Curves, §5",
                source_url="https://cs.uwaterloo.ca/journals/JIS/VOL12/Janfada/janfada3.pdf")


if __name__=="__main__":
    obj=basis()
    Path(__file__).with_suffix(".json").write_text(json.dumps(obj,indent=2)+"\n")
    print(obj)
