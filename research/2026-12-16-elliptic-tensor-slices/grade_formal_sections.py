"""Distinguish acquired high-input outputs from unevaluated high formal coefficients."""
import json
from math import factorial, gcd
from grade_moving_sections import DATA, sources, validate


def make_formal_table(group, inputs):
    tag = 'matched' if group == 'balanced' else group
    moduli = {n for _, n in inputs}
    selector = sources('cm-two-quartics-' + tag + '.jsonl', moduli)
    def combined(stem):
        rows = {}
        for line in (DATA / (stem + '.jsonl')).read_text().splitlines():
            row = json.loads(line)
            if row['panel'] == tag:
                n = int(row['n'])
                assert n not in rows
                rows[n] = row
        assert rows.keys() == moduli
        return rows
    shallow = combined('cm-formal-section-shallow')
    deep = combined('tensor-three-cyclotomic-large')
    with (DATA / 'tensor-three-cyclotomic-size-grade.json').open() as f:
        diagnostic = {int(r['n']):r for r in json.load(f)['rows'] if r['panel']==tag}
    assert diagnostic.keys()==moduli
    table = {}
    for name,n in inputs:
        r = selector[n]
        s = shallow[n]
        d = deep[n]
        assert r['name'] == s['name'] == d['name'] == name
        assert s['zero_series_certified'] and s['factorial_gcd'] == gcd(n, factorial(s['degree'])) == 1
        assert d['requested_top_index'] == str(2*n-1) and d['deep_coefficient_evaluated'] is False
        assert d['gcd_smooth'] == gcd(n, 30)
        if r['status'] == 'guard_factor':
            factors = [r['divisor']]
        elif r['status'] == 'selector_factor':
            factors = [r['selector']['setup_factor']]
        else:
            assert r['status'] in ('constructed','selector_miss')
            factors = []
        native = diagnostic[n]
        assert native['name'] == name and not native['deep_bare_read']
        det_zero = n%5 != 1
        row_zero = n%5 not in (1,2)
        assert native['zero_chart_det_forced_zero'] == det_zero and native['zero_chart_first_row_forced_zero'] == row_zero
        if tag != 'hard':
            values = [int(native['graded_zero_determinant_gcd']),int(native['graded_zero_row_gcd'])]
            assert all(n%v==0 for v in values)
            possible = 'yes' if native['conditional_mixed_rank'] or any(1<v<n for v in values) else 'no'
        else:
            possible = 'unknown'
        table[n] = dict(three_curve_zero_chart_det_support='forces zero' if det_zero else 'permits nonzero',
                        three_curve_zero_chart_row_support='forces zero' if row_zero else 'permits nonzero',
                        factor_key_graded_opportunity=possible,two_quartic_cm_construction=r['status'], two_quartic_cm_setup_factors=validate(n,factors),
                        formal_degree_32='certified zero', formal_degree_N='not evaluated',
                        fixed_quartic_diagonal_determinant='not evaluated',
                        three_elliptic_quintic_diagonal_determinant='not evaluated',
                        three_elliptic_quintic_smoothness_guard=validate(n,[d['gcd_smooth']]))
    return table
