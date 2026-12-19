#!/usr/bin/env python3
"""Independent query, unranking and fixed-transcript sampling audit.

The finite literal support and all-rank replay are audit-only. No current
producer is imported, and factors never enter mask/query construction.
"""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import random

HERE=Path(__file__).resolve().parent
N=130813
SEPARATOR=(1,2,3)
PRIVATE=((0,4),(5,6))
FIBERS=((0,7),(2,5),(3,4),(1,6))
REPS=(0,2,4,6)


def read_json(path,maximum=8<<20):
    assert path.stat().st_size<=maximum
    raw=path.read_bytes()
    return json.loads(raw),dict(path=str(path.relative_to(HERE)),bytes=len(raw),sha256=sha256(raw).hexdigest())


def pin_key(pins):
    return tuple(sorted((int(i),int(bit)) for i,bit in pins))


def private_words(mask,pins,indices):
    return [word for word in range(4) if mask>>word&1 and all(
        ((word>>indices.index(i))&1)==bit for i,bit in pins if i in indices)]


def independent_query(masks,pins):
    """Set-counting implementation of the exact fiber pushforward."""
    pins=pin_key(pins)
    assert all(0<=i<7 and bit in (0,1) for i,bit in pins)
    if any((i,0) in pins and (i,1) in pins for i in range(7)):
        return dict(count=0,contradictory=True,fiber_contributions=[0]*4)
    contributions=[];pushed=[];right=[];left_states=[]
    for fiber,representative in zip(FIBERS,REPS):
        subtotal=0
        for s in fiber:
            compatible=all(((s>>SEPARATOR.index(i))&1)==bit for i,bit in pins if i in SEPARATOR)
            count=len(private_words(masks[0][s],pins,PRIVATE[0])) if compatible else 0
            left_states.append(dict(separator=s,compatible=compatible,count=count))
            subtotal+=count
        b=len(private_words(masks[1][representative],pins,PRIVATE[1]))
        pushed.append(subtotal);right.append(b);contributions.append(subtotal*b)
    return dict(count=sum(contributions),contradictory=False,fiber_contributions=contributions,
                pushed_left=pushed,right_counts=right,left_states=left_states)


def literal_support(base):
    local=base['contraction']['local_factors']
    assert len(local)==2
    masks=[row['private_validity_masks'] for row in local]
    for side,indices in enumerate(PRIVATE):
        assert local[side]['private']==list(indices) and local[side]['separator']==list(SEPARATOR)
        assert len(masks[side])==8
    for fiber in FIBERS:
        assert masks[1][fiber[0]]==masks[1][fiber[1]]
    words=[];term_tests=0
    for word in range(128):
        checks=[]
        for row in local:
            polynomial=row['polynomial'];term_tests+=len(polynomial)
            checks.append(sum(word&term==term for term in polynomial)%2==0)
        if all(checks):words.append(word)
    assert len(words)==84
    ranked=sorted(words,key=lambda word:tuple((word>>i)&1 for i in range(7)))
    return masks,ranked,dict(full_words=128,local_polynomial_evaluations=256,
        monomial_tests=term_tests,valid_words=84,
        numeric_support_sha256=sha256(bytes(sorted(words))).hexdigest(),
        bit_lex_support_sha256=sha256(bytes(ranked)).hexdigest(),
        scope='Independent post-production literal validation only.')


def independent_unrank(masks,rank):
    assert 0<=rank<84
    remaining=rank;count=84;pins=[];steps=[];word=0
    for variable in range(7):
        query_pins=pins+[(variable,0)]
        query=independent_query(masks,query_pins)
        left=query['count'];right=count-left
        assert 0<=left<=count
        oldrank=remaining
        if remaining<left:bit=0;next_count=left
        else:bit=1;remaining-=left;next_count=right
        assert 0<=remaining<next_count
        steps.append(dict(variable=variable,query_pins=[list(p) for p in query_pins],
            zero_count=left,one_count=right,parent_count=count,rank_before=oldrank,
            chosen_bit=bit,rank_after=remaining,chosen_count=next_count,query=query))
        pins.append((variable,bit));word|=bit<<variable;count=next_count
    assert remaining==0 and count==1
    return word,steps


def query_and_rank_audit(masks,ranked):
    pattern_counts=[];comparisons=0
    for pattern in product((-1,0,1),repeat=7):
        pins=[(i,bit) for i,bit in enumerate(pattern) if bit>=0]
        coupled=independent_query(masks,pins)['count']
        literal=sum(all(((word>>i)&1)==bit for i,bit in pins) for word in ranked)
        assert coupled==literal;comparisons+=1
        pattern_counts.append(coupled)
    assert comparisons==3**7==2187
    ranks=[]
    for rank,expected in enumerate(ranked):
        word,steps=independent_unrank(masks,rank)
        assert word==expected and len(steps)==7
        ranks.append(word)
    assert len(set(ranks))==84
    return dict(ternary_pin_patterns=2187,rank_bijection_cases=84,
        audited_prefix_queries=84*7,all_counts_match_literal=True,
        bit_lex_order='x0 first, then x1,...,x6; zero before one',
        pattern_counts_sha256=sha256(bytes(pattern_counts)).hexdigest(),
        rank_outputs_sha256=sha256(bytes(ranks)).hexdigest())


def divisor_check(word):
    assert 0<=word<128
    candidate=257+2*word
    quotient,remainder=divmod(N,candidate)
    accepted=(1<candidate<N and candidate.bit_length()==9 and remainder==0 and quotient.bit_length()==9)
    return dict(word=word,candidate=candidate,quotient=quotient,remainder=remainder,accepted=accepted)
