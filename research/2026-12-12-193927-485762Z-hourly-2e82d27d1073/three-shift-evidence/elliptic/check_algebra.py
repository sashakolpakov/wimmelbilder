from itertools import product
from math import prod
from algebra import Algebra,FactorFound


def evaluate(v,roots,p):
    return sum(c*prod(r for j,r in enumerate(roots) if i>>j&1) for i,c in enumerate(v))%p


def survivors(a,roots,p):
    e=a.embed(a.identity);out=[]
    for signs in product((-1,1),repeat=len(roots)):
        rr=[s*r%p for s,r in zip(signs,roots)];value=evaluate(e,rr,p)
        assert value in (0,1)
        if value:out.append(signs)
    assert len(out)==a.d
    return out


def scalar(a,global_element):
    assert a.d==1
    v=a.project_global(global_element)
    return v[0]*pow(a.identity[0],-1,a.n)%a.n


def control():
    n=143;small=Algebra.multiquadratic(n,[3]);factor=None
    try:small.split([-5,1])
    except FactorFound as e:factor=e.factor
    assert factor==11 and n%factor==0
    root=Algebra.multiquadratic(n,[3,14]);T=[0,1,0,0];U=[0,0,1,0]
    h1=[-126,1,0,0];h2=[-105,0,1,0];paths=[]
    for choices in product(('kernel','image'),repeat=2):
        a=root;records=[]
        for h,choice in zip((h1,h2),choices):
            a,record=a.split(a.project_global(h),choice)
            record['p_embeddings']=survivors(a,[5,5],11)
            record['q_embeddings']=survivors(a,[4,1],13)
            records.append(record)
        tv=scalar(a,T);uv=scalar(a,U)
        assert tv==(126 if choices[0]=='kernel' else -126)%n
        assert uv==(105 if choices[1]=='kernel' else -105)%n
        assert tv*tv%n==3 and uv*uv%n==14
        paths.append(dict(choices=choices,descent=records,T_scalar=tv,U_scalar=uv))
    a,record=root.split(root.mul(h1,h2))
    assert a.d==1 and record['component']=='image'
    assert scalar(a,T)==-126%n and scalar(a,U)==-105%n
    zero,zm=root.split([0]*4);one,om=root.split(root.identity)
    assert zero is None and one is None and zm['status']=='zero' and om['status']=='unit'
    return dict(n=n,unequal_rank_verified_factor=factor,equal_rank_paths=paths,
                rank_one_image=record,nonsplitting=[zm,om])
