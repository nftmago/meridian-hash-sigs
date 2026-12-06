"""FTS decoding versus an independent SHA-256 and direct weighted enumeration."""
import argparse
from bisect import bisect_right
from functools import lru_cache
import hashlib
import itertools
import math
import os
from pathlib import Path
import platform
import shlex
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / "src"
MSG = bytes((17*i+9) % 256 for i in range(32))

def code(weights, budget):
    words = [w for w in itertools.product((0, 1), repeat=len(weights)) if sum(w) == budget]
    counts = [math.prod(weight**n for weight, n in zip(weights, w)) for w in words]
    ends = list(itertools.accumulate(counts))
    return ends[-1], lambda rank: words[bisect_right(ends, rank)]

GUARD, SINGLE, PAIR = code((1,1),1), code((1,2,3),1), code((1,2,3)*2,2)

@lru_cache(maxsize=None)
def profile(r, k, pairs):
    layers = [SINGLE]*r if not pairs else [SINGLE]*(r % 2) + [PAIR]*(r//2)
    codes = [GUARD,GUARD,*layers]*k
    mass = math.prod(size for size, _ in codes)
    e = (mass-1).bit_length()
    fields = [30] + ([2,2]+[2]*r)*k
    n = (32+sum(fields)+e+127)//128
    return n,e,mass,fields,codes

def block(c,b):
    return hashlib.sha256(MSG+c.to_bytes(4,"big")+b.to_bytes(4,"big")).digest()[:16]

def reference(r,k,pairs,delta,c):
    n,e,mass,fields,codes = profile(r,k,pairs)
    first = block(c,0)
    if int.from_bytes(first[:4],"big") >= delta:
        return [n,e,0,c]
    raw = first + b"".join(block(c,b) for b in range(1,n))
    bits = "".join(f"{v:08b}" for v in raw)
    at = 32
    out = []
    for width in fields:
        out.append(int(bits[at:at+width],2))
        at += width
    z = int(bits[at:at+e], 2)
    if z >= mass:
        return [n,e,0,c]
    for radix,unrank in codes:
        z, index = divmod(z,radix)
        out.extend(unrank(index))
    return [n,e,1,c,*out]

def check(require_arm=False):
    # This portable test intentionally uses the scalar backend on every host.
    # The separate ARM runner checks the native register and FTS kernels.
    vectors = [(r,k,pairs,2**32,c,0)
               for r,k in [(1,1),(4,2),(9,4),(16,5),(19,5),(21,6),(25,6),(26,7),(29,7)]
               for pairs in (0,1) for c in range(12)]
    vectors += [(9,4,1,delta,0,t) for delta,t in [(2**32,1),(1<<27,1),(1<<19,2)]]
    stdin = "".join(" ".join(map(str,v))+"\n" for v in vectors)
    results = []
    for r,k,pairs,delta,c,threads in vectors:
        row = reference(r,k,pairs,delta,c)
        while threads and not row[2]:
            c += 1
            row = reference(r,k,pairs,delta,c)
        results.append(row)
    lengths = {r[0] for r in results if r[2]}
    assert set((n-1)%4 for n in lengths if n>=5) == set(range(4)), lengths
    assert any(not r[2] for r in results)
    with tempfile.TemporaryDirectory() as d:
        cc = shlex.split(os.environ.get("CC","cc"))
        flags = ["-DBGS_FORCE_SCALAR"] if not require_arm else ["-march=armv8-a+crypto"]
        if require_arm and platform.machine().lower() not in ("arm64","aarch64"):
            raise RuntimeError("ARM build requires an arm64 machine with SHA-2")
        exe = Path(d)/"encode"
        subprocess.run([*cc,"-std=c99","-O2","-D_POSIX_C_SOURCE=200809L","-DBGS_ENABLE_PTHREADS",
                        "-pthread",*flags,"-I",str(SRC),str(HERE/"encode_probe.c"),
                        *[str(SRC/f) for f in ("code_dp.c","sha256.c","keccak256.c")],"-o",str(exe)],check=True)
        out = subprocess.run([str(exe)],input=stdin,text=True,stdout=subprocess.PIPE,check=True,timeout=60)
        received = [list(map(int,line.split())) for line in out.stdout.splitlines()]
        if len(received) != len(results):
            raise RuntimeError("incomplete encoder output")
        for vector, actual, expected in zip(vectors,received,results):
            if actual != expected:
                raise RuntimeError(f"FTS encoder disagreement for {vector}, output prefix {actual[:10]} vs {expected[:10]}")
    print(f"{len(vectors)} encoder vectors matched acceptance and all decoded fields, "
          f"including {len(lengths)} stream lengths, four continuation-tail sizes and three counter paths.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--arm",action="store_true",help="compile the same full encoder with ARM crypto enabled")
    check(parser.parse_args().arm)
