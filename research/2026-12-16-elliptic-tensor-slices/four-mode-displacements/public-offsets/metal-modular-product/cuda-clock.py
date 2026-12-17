"""Run one exact CUDA clock batch. The input and output ABI matches clock-host.m."""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
from time import perf_counter

import numpy as np

SOURCE = Path(__file__).with_name("clock.cu")
WIDTH = 58
CONFIG_BYTES = (2*WIDTH+1)*2


def read_input(path):
    raw=path.read_bytes()
    if len(raw)<8+CONFIG_BYTES:
        raise ValueError("truncated header")
    lanes,bits=struct.unpack_from("<II",raw)
    start=8+CONFIG_BYTES
    offset=start+bits*4
    if lanes==0 or len(raw)!=offset+lanes*9*WIDTH*2:
        raise ValueError("mismatched input length or zero lanes")
    config=np.frombuffer(raw[8:start],dtype="<u2").copy()
    ops=np.frombuffer(raw[start:offset],dtype="<u4").copy()
    state=np.frombuffer(raw[offset:],dtype="<u2").copy()
    if np.any(ops>3):
        raise ValueError("instruction exceeds the two-bit encoding")
    modulus=int.from_bytes(raw[8:8+2*WIDTH],"little")
    if (modulus.bit_length()!=16*WIDTH or modulus%2!=1 or
        (-pow(modulus,-1,65536))%65536!=int(config[-1]) or
        pow(2,32*WIDTH,modulus)!=int.from_bytes(config[WIDTH:-1].tobytes(),"little")):
        raise ValueError("incorrect parameters for a 928-bit Montgomery modulus")
    return lanes,bits,config,ops,state,hashlib.sha256(raw).hexdigest()


def cuda_run(args, lanes, bits, config, ops, state):
    started=perf_counter()
    import cupy as cp
    with cp.cuda.Device(args.device):
        device=cp.cuda.runtime.getDeviceProperties(args.device)
        queue=cp.cuda.get_current_stream()
        cp.cuda.runtime.free(0)  # Initialize the context before measuring compilation.
        init=perf_counter()-started
        started=perf_counter()
        if args.ptx is None:
            kernel=cp.RawKernel(SOURCE.read_text(),"clock_step",options=("--std=c++11",),backend="nvrtc")
            kernel.compile()
        else:
            module=cp.RawModule(path=str(args.ptx.resolve()))
            kernel=module.get_function("clock_step")
        compiled=perf_counter()-started
        started=perf_counter()
        gpu_cfg,gpu_ops,gpu_state=cp.asarray(config),cp.asarray(ops),cp.asarray(state)
        queue.synchronize()
        upload=perf_counter()-started
        start_gpu,end_gpu=cp.cuda.Event(),cp.cuda.Event()
        clock=perf_counter()
        start_gpu.record(queue)
        grid=((lanes+args.threads-1)//args.threads,)
        for lo in range(0,bits,args.chunk_bits):
            hi=min(bits,lo+args.chunk_bits)
            kernel(grid,(args.threads,),(gpu_state,gpu_cfg,gpu_ops,np.uint32(lo),np.uint32(hi),np.uint32(lanes)),
                   stream=queue)
        end_gpu.record(queue)
        end_gpu.synchronize()
        elapsed=perf_counter()-clock
        gpu_s=cp.cuda.get_elapsed_time(start_gpu,end_gpu)/1000
        started=perf_counter()
        answer=cp.asnumpy(gpu_state,stream=queue).tobytes()
        download=perf_counter()-started
        name=device["name"]
        metrics=dict(backend="cuda",device_id=args.device,device=name.decode() if isinstance(name,bytes) else name,
                     compute_capability=f"{device['major']}.{device['minor']}",cupy=cp.__version__,
                     driver_version=cp.cuda.runtime.driverGetVersion(),runtime_version=cp.cuda.runtime.runtimeGetVersion(),
                     compiler="NVRTC" if args.ptx is None else "driver PTX JIT",
                     threads_per_block=args.threads,context_import_s=init,compile_or_load_s=compiled,
                     upload_s=upload,dispatch_wait_wall_s=elapsed,gpu_event_s=gpu_s,download_s=download)
        return answer,metrics


def emulate(args, lanes, bits, config, ops, state):
    with tempfile.TemporaryDirectory() as temp:
        library=Path(temp)/"clock.so"
        started=perf_counter()
        subprocess.run([os.environ.get("CXX","c++"),"-x","c++","-DCLOCK_EMULATE","-std=c++11",
                        "-O3","-shared","-fPIC",str(SOURCE),"-o",str(library)],check=True)
        handle=ctypes.CDLL(str(library))
        abi=handle.clock_emulate
        abi.argtypes=[ctypes.c_void_p]*3+[ctypes.c_uint32]*3
        abi.restype=None
        compiled=perf_counter()-started
        started=perf_counter()
        for lo in range(0,bits,args.chunk_bits):
            abi(state.ctypes.data,config.ctypes.data,ops.ctypes.data,lo,min(bits,lo+args.chunk_bits),lanes)
        return state.tobytes(),dict(backend="cpu-emulation",build_load_s=compiled,emulated_execution_s=perf_counter()-started)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--device",type=int,default=0)
    parser.add_argument("--ptx",type=Path,help="load a compiled PTX module instead of compiling CUDA C++ using NVRTC")
    parser.add_argument("--chunk-bits",type=int,default=4)
    parser.add_argument("--threads",type=int,choices=(32,64,128,256),default=64)
    parser.add_argument("--emulate",action="store_true",help="use portable C++ instead of a GPU")
    args=parser.parse_args()
    if args.chunk_bits<=0 or args.device<0 or sys.byteorder!="little":
        parser.error("use positive chunk size, a nonnegative device and a little-endian host")
    if args.input.resolve()==args.output.resolve():
        parser.error("input and output must have different paths")
    if args.emulate and args.ptx:
        parser.error("--ptx selects a CUDA device backend and cannot be combined with --emulate")
    started=perf_counter()
    lanes,bits,config,ops,state,input_hash=read_input(args.input)
    answer,stats=(emulate if args.emulate else cuda_run)(args,lanes,bits,config,ops,state)
    with tempfile.NamedTemporaryFile(dir=args.output.parent,delete=False) as out:
        tmp=Path(out.name)
        try:
            out.write(answer)
            out.close()
            os.replace(tmp,args.output)
        finally:
            tmp.unlink(missing_ok=True)
    stats.update(lanes=lanes,suffix_bits=bits,chunk_bits=args.chunk_bits,
                 launches=(bits+args.chunk_bits-1)//args.chunk_bits,output_bytes=len(answer),
                 sha256_input=input_hash,sha256_final_state=hashlib.sha256(answer).hexdigest(),
                 sha256_kernel=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),total_s=perf_counter()-started)
    if args.ptx is not None:
        stats["sha256_ptx"]=hashlib.sha256(args.ptx.read_bytes()).hexdigest()
    print(json.dumps(stats))


if __name__=="__main__":
    main()
