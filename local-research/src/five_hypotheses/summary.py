"""Summarize already saved runs; no selection or statistical recomputation."""
import argparse
import json
from pathlib import Path
from .common import write_json


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data-dir',default='var/local-research/results/five-hypotheses')
    ap.add_argument('--output',default='var/local-research/results/five-hypotheses/summary.json')
    args=ap.parse_args()
    root=Path(args.data_dir)
    def read(name):return json.loads((root/name).read_text())
    segments=read('segments.json');segment_confirm=read('segments-confirmation.json')
    clocks=read('two-clocks.json');clock_confirm=read('two-clocks-confirmation.json')
    echo=read('echo.json');diffusion=read('diffusion.json');powers=read('power-controls.json')
    b=read('bispectrum.json');phase=read('bispectrum-unit-circle.json');order=read('short-order-audit.json')
    result={'scope':'small exploratory controls; no factorization-exponent claim',
            'segments':{'per_interval_max_p':[r['global_max_permutation_p'] for r in segments],
                        'frozen_frequency':segment_confirm['frozen']['frequency'],
                        'fresh_selected_p':[r['all_shuffle_p_selected'] for r in segment_confirm['confirmations']]},
            'two_clocks':{'per_interval_max_p':[r['joint_max_permutation_p'] for r in clocks],
                          'frozen_scale':clock_confirm['frozen_scale'],
                          'fresh_selected_p':[r['one_sided_p'] for r in clock_confirm['confirmations']]},
            'echo':{'pairs':echo['pairs_total'],'selected_feature':echo['selected_feature'],
                    'holdout_p':echo['holdout_p_paired_signflip_two_sided'],
                    'spectral_holdout_p':echo['spectral_holdout_p_paired_signflip_two_sided']},
            'diffusion':{'pairs':diffusion['paired_inputs'],'holdout_pairs':diffusion['holdout_pairs'],
                         'holdout_p':diffusion['holdout_p_paired_signflip_two_sided'],
                         'power_cases':powers['pairs'],'perfect_power_baseline_correct':powers['perfect_power_baseline_correct'],
                         'short_order_probe':[{k:g[k] for k in ('bits','inputs','factored','total_gcd_calls')} for g in order['groups']]},
            'bispectrum':{'residue_24bit_r':b['holdout_correlation'],'residue_24bit_p':b['holdout_permutation_p_two_sided'],
                          'residue_32bit_r':b['transfer_correlation'],'residue_32bit_p':b['transfer_permutation_p_two_sided'],
                          'unit_circle_24bit_r':phase['holdout_correlation'],'unit_circle_24bit_p':phase['holdout_permutation_p_two_sided'],
                          'unit_circle_32bit_r':phase['transfer_correlation'],'unit_circle_32bit_p':phase['transfer_permutation_p_two_sided']}}
    write_json(result,args.output)
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
