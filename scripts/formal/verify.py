#!/usr/bin/env python3
"""Run the solver proofs, source checks and differential tests on this checkout."""
import argparse
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
from check_stream_arm import available

HERE = Path(__file__).resolve().parent

def run(script, *args):
    subprocess.run([sys.executable, "-B", str(HERE / script), *args], check=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-arm", action="store_true",
                        help="require native ARMv8 SHA-2 for the machine-code differential checks")
    args = parser.parse_args()
    run("check_obligations.py")
    run("check_arm_core.py")
    run("check_scheduler.py")
    run("check_encode.py")
    if available():
        run("check_encode.py", "--arm")
        run("check_stream_arm.py", "--require-arm")
    elif args.require_arm:
        raise SystemExit("Native AArch64 SHA-2 hardware is required for this run.")
    else:
        print("SKIP: native ARM SHA-2 tests require compatible hardware.")
    print("All checks selected for this host passed.")

if __name__ == "__main__":
    main()
