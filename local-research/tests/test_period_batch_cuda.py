import os
import shutil
import subprocess
import unittest
from pathlib import Path


BIN=Path(__file__).resolve().parents[2]/'var/local-research/bin/period_batch_cuda'
def gpu_available():
    smi=shutil.which('nvidia-smi')
    return bool(smi and subprocess.run([smi,'-L'],capture_output=True,check=False).returncode==0)


@unittest.skipUnless(BIN.is_file() and os.access(BIN,os.X_OK) and gpu_available(),
                     'optional CUDA binary or usable NVIDIA GPU unavailable')
class PeriodCudaTests(unittest.TestCase):
    def test_cpu_gpu_same_categories(self):
        for n,b in ((15,3),(11*13,10),(101*113,16)):
            outputs=[]
            for mode in ('cpu','gpu'):
                text=subprocess.check_output([str(BIN),mode,str(n),str(b),'10000','42'],text=True)
                fields=dict(item.split('=',1) for item in text.split())
                self.assertEqual(int(fields['verified']),int(int(fields['found_factor'])>0))
                self.assertEqual(sum(int(fields[k]) for k in ('factor_hits','collisions','misses')),10000)
                outputs.append(tuple(int(fields[k]) for k in ('factor_hits','collisions','misses')))
            self.assertEqual(outputs[0],outputs[1])


if __name__=='__main__':unittest.main()
