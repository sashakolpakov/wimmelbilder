import os
import shutil
import subprocess
import unittest
from pathlib import Path
from correlation_blocks import direct_block

BIN=Path(__file__).resolve().parents[2]/'var/local-research/bin/correlation_cuda'


def gpu_available():
    smi=shutil.which('nvidia-smi')
    return bool(smi and subprocess.run([smi,'-L'],capture_output=True,check=False).returncode==0)


@unittest.skipUnless(BIN.is_file() and os.access(BIN,os.X_OK) and gpu_available(),
                     'optional CUDA binary or usable NVIDIA GPU unavailable')
class CorrelationCudaTests(unittest.TestCase):
    def test_cpu_gpu_exact_against_python(self):
        for n,d in ((15,2),(77,3),(143,4),(101*113,2)):
            expected=direct_block(n,0,n,tuple(range(d)))['count']
            for mode in ('cpu','gpu'):
                output=subprocess.check_output([str(BIN),mode,str(n),str(d)],text=True)
                fields=dict(item.split('=',1) for item in output.split())
                self.assertEqual(int(fields['count']),expected)
                self.assertEqual(int(fields['samples']),n)


if __name__=='__main__':unittest.main()
