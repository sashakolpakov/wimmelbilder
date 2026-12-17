"""Run the two initial scalar multiplications of frozen 928-bit task 0 on Metal."""

import hashlib
import json
import struct
import subprocess
import tempfile
from pathlib import Path
from runpy import run_path
from time import monotonic

from flint import fmpz


HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parent / "linked-torsor-ten-hour"
BYTES = 116
RADIX = 1 << (8 * BYTES)


def initial_values(n, a, c, x, y, prefix):
    f = [0, 1, 1, (3*x**4 + 4*a*x**3 + 6*c*x**2 - c*c) % n,
         (2*x**6 + 4*a*x**5 + 10*c*x**4 - 10*c*c*x*x - 4*a*c*c*x - 2*c**3) % n]
    fourth = pow(2*y, 4, n)
    for index in range(5, prefix + 5):
        m, odd = divmod(index, 2)
        if odd:
            left = f[m+2] * pow(f[m], 3, n)
            right = f[m-1] * pow(f[m+1], 3, n)
            value = left - fourth*right if m % 2 else fourth*left - right
        else:
            value = f[m] * (f[m+2] * f[m-1]**2 - f[m-2] * f[m+1]**2)
        f.append(value % n)
    return f[prefix-3:prefix+5] + [fourth]


def projective(n, x, y, clock, f):
    def psi(offset):
        return f[3+offset] * (1 if (clock + offset) % 2 else 2*y) % n
    z = psi(0)
    xx = (x*z*z - psi(1)*psi(-1)) % n
    yy = (f[5]*f[2]**2 - f[1]*f[4]**2) * (y if clock % 2 else (n+1)//2) % n
    return xx, yy, z


def scalar_batch(folder, n, clock, lanes, runner=None):
    prefix_bits, suffix = bin(clock)[2:5], bin(clock)[5:]
    prefix = int(prefix_bits, 2)
    instructions = []
    previous_bit = prefix & 1
    for char in suffix:
        bit = int(char)
        instructions.append(bit | (previous_bit << 1))
        previous_bit = bit
    assert n.bit_length() == 8*BYTES and n % 2
    config = n.to_bytes(BYTES, "little") + (RADIX**2 % n).to_bytes(BYTES, "little")
    config += struct.pack("<H", (-pow(n, -1, 65536)) % 65536)
    data = bytearray(struct.pack("<II", len(lanes), len(suffix)) + config)
    data.extend(struct.pack(f"<{len(suffix)}I", *instructions))
    blocks = [initial_values(n, *lane, prefix) for lane in lanes]
    for block in blocks:
        for value in block:
            data.extend((value * RADIX % n).to_bytes(BYTES, "little"))
    source, answer = folder / "clock.input", folder / "clock.output"
    source.write_bytes(data)
    command = runner or [str(folder / "clock-host"), str(folder / "combined.metal")]
    command = [*command, str(source), str(answer)]
    metrics = json.loads(subprocess.check_output(command))
    raw = answer.read_bytes()
    assert len(raw) == len(lanes) * 9 * BYTES
    inv = pow(RADIX, -1, n)
    words = [int.from_bytes(raw[i:i+BYTES], "little") * inv % n for i in range(0, len(raw), BYTES)]
    points = []
    for i, (_, _, x, y) in enumerate(lanes):
        block = words[i*9:(i+1)*9]
        assert block[8] == blocks[i][8]
        points.append(projective(n, x, y, clock, block))
    return points, dict(metrics, exponent_bits=clock.bit_length(), suffix_bits=len(suffix),
                        sha256_input=hashlib.sha256(data).hexdigest(),
                        sha256_final_state=hashlib.sha256(raw).hexdigest())


def test_worker(folder):
    campaign = run_path(str(CAMPAIGN / "src" / "linked-torsor-ten-hour.py"))
    worker = campaign["worker"]
    manifest = json.loads((CAMPAIGN / "freeze.json").read_bytes())
    n = int(manifest["rows"][0][2])
    clock = campaign["clock_value"](255)
    start = monotonic()
    reference = worker(n, 0)
    cpu_wall = monotonic() - start
    metrics, receipts, used = {}, [], []

    def load(path):
        model = run_path(str(path))
        origins = model["SELF"]["origins"]
        multiply = model["J"]["multiplier"]
        points = {}

        def setup(modulus, seed):
            guards, spec = origins(modulus, seed)
            assert spec is not None
            a, c, p, lam, q, _ = spec
            lanes = [(a, c, *p), (lam*a % n, lam*lam*c % n, *q)]
            output, gpu = scalar_batch(folder, n, clock, lanes)
            metrics.update(gpu)
            for lane, point in zip(lanes, output):
                points[tuple(map(int, lane))] = point
                receipts.append(hashlib.sha256("|".join(map(str, point)).encode()).hexdigest())
            return guards, spec

        def with_gpu(modulus, *args):
            function, size = multiply(modulus, *args)

            def at(index):
                if index == clock:
                    key = tuple(map(int, args))
                    used.append(key)
                    return tuple(map(fmpz, points[key]))
                return function(index)
            return at, size

        model["SELF"]["origins"] = setup
        model["J"]["multiplier"] = with_gpu
        return model

    worker.__globals__["run_path"] = load
    start = monotonic()
    actual = worker(n, 0)
    hybrid_wall = monotonic() - start
    assert len(set(used)) == len(used) == 2
    # Compare the projective triples, a stronger test than coincident gcd counts.
    plain = run_path(str(CAMPAIGN / "src" / "torsor-even-linked.py"))["J"]["multiplier"]
    for key, fingerprint in zip(used, receipts):
        result = plain(fmpz(n), *map(fmpz, key))[0](clock)
        assert hashlib.sha256("|".join(map(str, result)).encode()).hexdigest() == fingerprint
    assert {k:v for k,v in actual.items() if k != "cpu_s"} == {
        k:v for k,v in reference.items() if k != "cpu_s"
    }
    return dict(task=0, input_bits=n.bit_length(), curve_id=actual["curve_id"], B1=255,
                pure_cpu_wall_s=cpu_wall, hybrid_wall_s=hybrid_wall, gpu=metrics,
                method="one GPU lane per actual point, CPU table and gcd finish, single paired replay",
                exact_projective_sha256=receipts, identical_worker_result=True,
                linked_cells=actual["linked_cells"], left_self=actual["left_self_cells"],
                right_self=actual["right_self_cells"], hits=actual["hits"])


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder / "combined.metal").write_bytes((HERE / "mul.metal").read_bytes() + b"\n" +
                                               (HERE / "clock.metal").read_bytes())
        subprocess.run(["xcrun", "clang", "-O2", "-fobjc-arc", str(HERE / "clock-host.m"),
                        "-framework", "Metal", "-framework", "Foundation", "-o", str(folder / "clock-host")],
                       check=True)
        print(json.dumps(test_worker(folder), indent=2))
