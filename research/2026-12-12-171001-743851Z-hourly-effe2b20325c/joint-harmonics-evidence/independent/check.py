"""Independent exact progression and shared-residue controls, Python 3 stdlib."""
from bisect import bisect_right
from collections import Counter
from fractions import Fraction as F
from math import lcm
import hashlib
import json

C = 2**61 - 1
SWEEP = (F(-1, 2), F(0), F(1, 2))
EPS = F(1, 2**75)
SECTORS = 64


def row(n, t, k, shift):
    z = (n*k * pow(C, -1, 2*t)) % (2*t) + 2*t*shift
    a, rem = divmod(C*z - n*k, 2*t)
    assert rem == 0
    return a, t, F(n*k, C), z


def actual_phase(a, w, P):
    v = (-2*w*pow(P, -1, C)) % C
    return F((a*v) % C, C)


def gamma(row_record, P):
    a, t, delta, _ = row_record
    b = (-2*a*pow(P, -1, C)) % C
    x = F(t*b, C) - delta/P
    assert x.denominator == 1
    return int(x)


def cuts_for(rows, p):
    lists = []
    for record, w in zip(rows, (1, -2)):
        x = actual_phase(record[0], w, p)
        cuts = sorted({F(0), F(1, 4), F(1, 2), F(3, 4),
                       (x-EPS) % 1, x, (x+EPS) % 1})
        assert min((x-(x-EPS)) % 1, ((x+EPS)-x) % 1) == EPS
        assert bisect_right(cuts, x)-1 == cuts.index(x)
        lists.append(cuts)
    return lists


def tags(phases, cuts):
    return tuple(bisect_right(c, x)-1 for c, x in zip(cuts, phases))


def ceil(x):
    return -((-x.numerator)//x.denominator)


def direct(P, rows, mode_row, cuts):
    s = (P-1)//2
    counts = Counter(i-j for i in range(s-1) for j in range(s))
    den = s*(s-1)
    table = Counter()
    for w, count in counts.items():
        phases = [actual_phase(a, w, P) for a, *_ in rows]
        mode = int(SECTORS*actual_phase(mode_row[0], w, P))
        table[tags(phases, cuts)+(mode,)] += F(count, den)
    assert sum(table.values()) == 1
    return table


def mass_open(P, lo, hi, u, T):
    """Triangular finite AP mass on a strictly open interval, with no zero interior."""
    assert lo >= 0 or hi <= 0
    s = (P-1)//2
    low = max(1-s, int((lo*P)//1)+1)
    high = min(s-2, ceil(hi*P)-1)
    first = low+(u-low) % T
    if first > high:
        return F(0)
    num = (high-first)//T+1
    sum_w = num*(2*first+(num-1)*T)//2
    weight = num*s+sum_w if hi <= 0 else num*(s-1)-sum_w
    return F(weight, s*(s-1))


def mass_site(P, site, u, T):
    s = (P-1)//2
    w = site*P
    if w.denominator != 1 or int(w) % T != u or not 1-s <= w <= s-2:
        return F(0)
    w = int(w)
    return F(s+w if w < 0 else s-1-w, s*(s-1))


def atomized(n, p, R, T, rows, mode_row, cuts):
    """All cut preimages, exact interiors and all singleton seam contributions."""
    phases = [(F(gamma(rec,n)*R,rec[1]), rec[2]/rec[1])
              for rec in rows+[mode_row]]
    allcuts = cuts+[[F(j, SECTORS) for j in range(SECTORS)]]
    points = set(SWEEP)
    for (shift, slope), these in zip(phases, allcuts):
        if not slope:
            continue
        v0, v1 = sorted((shift-slope/2, shift+slope/2))
        for z in these:
            for k in range(ceil(v0-z), int((v1-z)//1)+1):
                points.add((z+k-shift)/slope)
    pts = sorted(points)
    assert pts[0] == -F(1,2) and pts[-1] == F(1,2)
    mats = [Counter(), Counter(), Counter()]
    finite_seams = [0,0]
    max_ap_error = F(0)
    def key_at(w):
        ys = [(shift+slope*w) % 1 for shift, slope in phases]
        return tags(ys[:2], cuts)+(int(SECTORS*ys[-1]),)
    classes = [R*pow(n//P,-1,T) % T for P in (p,n)]
    for lo, hi in zip(pts, pts[1:]):
        key = key_at((lo+hi)/2)
        # f is affine on either side of zero. Dividing by T integrates the uniform R.
        integ=(hi-lo)*(4-4*abs(lo)-4*abs(hi))/(2*T)
        mats[2][key] += integ
        for j,P in enumerate((p,n)):
            m = mass_open(P,lo,hi,classes[j],T)
            mats[j][key] += m
            max_ap_error=max(max_ap_error, P*abs(m-integ))
            for left,right in [(True,False),(False,True),(True,True)]:
                v = m + left*mass_site(P,lo,classes[j],T) + right*mass_site(P,hi,classes[j],T)
                max_ap_error=max(max_ap_error,P*abs(v-integ))
    for x in pts:
        key=key_at(x)
        for j,P in enumerate((p,n)):
            m=mass_site(P,x,classes[j],T)
            if m:
                finite_seams[j]+=1
            mats[j][key]+=m
    return mats, finite_seams, max_ap_error


def distance(a,b):
    return sum(abs(a[k]-b[k]) for k in set(a)|set(b))/2


def coarse(table):
    result=Counter()
    for k,mass in table.items():
        result[k[:2]]+=mass
    return result


def canon_digest(table):
    data=json.dumps([(k,str(v)) for k,v in sorted(table.items()) if v],separators=(',',':'))
    return hashlib.sha256(data.encode()).hexdigest()


def run():
    lucas=4
    for _ in range(59):
        lucas=(lucas*lucas-2)%C
    assert lucas==0
    rows_out=[]
    fixtures=[(11*13,11,(2,3)),(17**2,17,(3,6)),(19*23,19,(4,6)),(13**3,13,(2,3))]
    configurations=0
    for index,(n,p,ts) in enumerate(fixtures):
        ks=[(1,-(7*C//n)),(-1,1),(5*C//n,-(13*C//n)),(0,-(12*C//n))][index]
        signs=(1,-1) if index%2==0 else (-1,1)
        rows=[row(n,t,k,sgn) for t,k,sgn in zip(ts,ks,signs)]
        T=lcm(*ts)
        assert p>T and (n//p)*pow(n//p,-1,T)%T==1
        # Nonconstant complex mark, shared by both coordinates. A 64-sector
        # dyadic quantization gives exact cyclotomic sums and a uniform angular error.
        mode_row=row(n,T,(5*C)//(2*n),1)
        cuts=cuts_for(rows,p)
        expected=[direct(P,rows,mode_row,cuts) for P in (p,n)]
        tables=[Counter(),Counter(),Counter()]
        events=[0,0]
        error=F(0)
        for R in range(T):
            mats,seams,er=atomized(n,p,R,T,rows,mode_row,cuts)
            for dest,src in zip(tables,mats):
                dest.update(src)
            events=[v+w for v,w in zip(events,seams)]
            error=max(error,er)
            for P in (p,n):
                for rec in rows+[mode_row]:
                    assert (gamma(rec,P)-(n//P)*gamma(rec,n))%rec[1]==0
        assert tables[0]==expected[0] and tables[1]==expected[1]
        assert sum(tables[2].values())==1 and error<=42
        # Coefficient tables represent exact first Fourier moments for the step
        # mark zeta_64^floor(64*phase), restricted to each original bin tuple.
        # Compare their representations modulo X^32+1 against direct enumeration.
        def cyclo(tab):
            ans=Counter()
            for (i,j,k),v in tab.items():
                ans[i,j,k%32]+=(1 if k<32 else -1)*v
            return ans
        assert all(cyclo(tables[i])==cyclo(expected[i]) for i in (0,1))
        coarse_tables=list(map(coarse,tables))
        configs=sum(((P-1)//2)*((P-3)//2) for P in (p,n))
        configurations+=configs
        rows_out.append(dict(n=n,p=p,T=T,native_pairs=configs,
            signed_a=[str(z[0]) for z in rows],signed_delta=[str(z[2]) for z in rows],
            finite_seam_sites=events,
            max_P_times_AP_interval_error=str(error),
            true_fake_TV=str(distance(coarse_tables[0],coarse_tables[1])),
            true_integral_TV=str(distance(coarse_tables[0],coarse_tables[2])),
            fake_integral_TV=str(distance(coarse_tables[1],coarse_tables[2])),
            marked_tables_sha256=[canon_digest(t) for t in tables],
            positive_joint_atoms=[sum(v>0 for v in t.values()) for t in coarse_tables]))
    return dict(all_literal_I_J=configurations,fixtures=rows_out,sectors=SECTORS,
                mode_pointwise_error_bound='2*pi/64')

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
