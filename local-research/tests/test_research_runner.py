import json
from pathlib import Path
import subprocess
import sys
import unittest


ROOT=Path(__file__).resolve().parents[1]
RUNNER=ROOT/'run.py'
OUTSIDE=ROOT.parent.parent


class ResearchRunnerTests(unittest.TestCase):
    def test_source_script_from_outside_checkout(self):
        output=subprocess.check_output([sys.executable,str(RUNNER),'script','period_certificates',
                                        '--n','11413','--bound','3','--base','2'],
                                       cwd=OUTSIDE,text=True)
        result=json.loads(output)
        self.assertTrue(result['independently_recomputed_valid'])
        self.assertEqual(result['certificate']['classification'],'no_prime_order_divides_M')

    def test_package_module_from_outside_checkout(self):
        output=subprocess.check_output([sys.executable,str(RUNNER),'module','relation_study.large_prime_qs',
                                        '--n','1918109','--candidates','100'],cwd=OUTSIDE,text=True)
        result=json.loads(output)
        self.assertEqual(result['smooth_only']['candidates_tested'],100)
        self.assertEqual(result['one_large_prime']['candidates_tested'],100)


if __name__=='__main__':unittest.main()
