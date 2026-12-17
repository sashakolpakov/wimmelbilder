"""Offline sm_86 PTX check using clang CUDA frontend and llvmlite's NVPTX backend."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

import llvmlite.binding as llvm

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    compiler=os.environ.get("CLANGXX","clang++")
    with tempfile.TemporaryDirectory() as temp:
        ir=Path(temp)/"clock.ll"
        subprocess.run([compiler,"-x","cuda","-std=c++11","--cuda-device-only","--cuda-gpu-arch=sm_86",
                        "-nocudainc","-nocudalib","-include",str(HERE/"nvptx-frontend.h"),
                        "-O1","-S","-emit-llvm",str(HERE/"clock.cu"),"-o",str(ir)],check=True)
        llvm.initialize_all_targets()
        llvm.initialize_all_asmprinters()
        mod=llvm.parse_assembly(ir.read_text())
        mod.verify()
        target=llvm.Target.from_triple("nvptx64-nvidia-cuda").create_target_machine(cpu="sm_86",features="+ptx75",opt=2)
        ptx=target.emit_assembly(mod)
        assert ".visible .entry clock_step(" in ptx and ".target sm_86" in ptx and ".extern " not in ptx
        args.output.write_text(ptx)
    print(json.dumps(dict(clang=subprocess.check_output([compiler,"--version"],text=True).splitlines()[0],
                          llvm=llvm.llvm_version_info,target="sm_86",ptx_version="7.5",
                          ptx_bytes=len(ptx.encode()),sha256_ptx=hashlib.sha256(ptx.encode()).hexdigest(),
                          sha256_cuda=hashlib.sha256((HERE/"clock.cu").read_bytes()).hexdigest())))


if __name__=="__main__":
    main()
