"""Compile the shipped WOTS streamer itself under traceable hash contracts."""
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SRC = HERE.parents[1] / "src"
source = (SRC / "bgs2p.c").read_text().split("static int xmss_verify_layer(", 1)[1]
begin = source.index("    int ord[32], rem_all[32];")
end = source.index("    uint8_t cur[BGS_N];", begin)
test = (HERE / "scheduler_probe.c").read_text()
with tempfile.TemporaryDirectory() as d:
    probe = Path(d) / "probe.c"
    probe.write_text(test.replace("/* SCHEDULER_FROM_SOURCE */", source[begin:end]))
    cc = shlex.split(os.environ.get("CC", "cc"))
    subprocess.run([*cc, "-std=c99", "-O2", "-I", str(SRC), str(probe), "-o", d + "/probe"], check=True)
    subprocess.run([d + "/probe"], check=True, timeout=30)
