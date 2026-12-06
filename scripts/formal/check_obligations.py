"""Run the cache, lane-step, queue-compaction, and FTS ordering obligations with Z3."""
from pathlib import Path
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
Z3 = shutil.which("z3")
if not Z3:
    raise SystemExit("Set PATH to a Z3 executable (no Python Z3 module required).")

def check(label, text, expected=("unsat",)):
    result = subprocess.run([Z3, "-in", "-smt2"], input=text, text=True,
                            capture_output=True, timeout=45, check=True)
    if "(error" in result.stdout or result.stdout.split() != list(expected):
        raise RuntimeError(f"{label}: unexpected result {result.stdout} {result.stderr}")
    print(label + ": " + ", ".join(expected))

print(subprocess.check_output([Z3, "-version"], text=True).strip())
path = (HERE / "cache/path.smt2").read_text().replace(" :print-certificate true", "")
check("authentic siblings and root, unbounded steps", path)
for name, count in [("heap", 2), ("shape", 1), ("cost", 3)]:
    check("cache " + name, (HERE / "cache" / (name + ".smt2")).read_text(), ["unsat"] * count)
check("arbitrary address-tagged lane steps", (HERE / "stream.smt2").read_text())
for label, old, new in [
    ("reversed children", "(hash parent cached (select cache (+ off s)))", "(hash parent (select cache (+ off s)) cached)"),
    ("wrong sibling", "(appendSibling h (select cache (+ off s)) cachedPath)", "(appendSibling h (select cache (+ off i)) cachedPath)")]:
    if old not in path:
        raise RuntimeError("proof control cannot identify the expected rule")
    check("negative control: " + label, path.replace(old, new, 1), ["sat"])

def slot_obligation(active, participating):
    # id abstracts the bundled (chain id, digest, address and cursor) record.
    # Slot ids [0,a) denote distinct input records. Queue ids [a,a+q) are
    # distinct unread records. Relabelling gives the same result for any ids.
    t = ["(set-logic QF_AUFLIA)", "(declare-const q Int)", "(declare-const target Int)",
         f"(assert (and (>= q 0) (< target (+ {active} q)) (>= target 0)))",
         "(declare-const initial (Array Int Int))"]
    def define(name, term, sort="Int"):
        t.append(f"(define-fun {name} () {sort} {term})")
        return name
    def total(terms):
        return "(+ " + " ".join(terms) + ")" if len(terms) > 1 else terms[0]
    for i in range(active):
        t += [f"(declare-const r{i} Int)", f"(declare-const p{i} Int)",
              f"(assert (> r{i} 0))"]
    step = "r0"
    for i in range(1, participating):
        step = define(f"m{i}", f"(ite (< r{i} {step}) r{i} {step})")
    written, used, slots = "0", "0", "initial"
    bad, done, remain = [f"(<= {step} 0)"], [], []
    for i in range(active):
        after = define(f"after{i}", f"(- r{i} {step})" if i < participating else f"r{i}")
        pos = f"(+ p{i} {step})" if i < participating else f"p{i}"
        bad += [f"(< {after} 0)", f"(distinct (+ {pos} {after}) (+ p{i} r{i}))",
                f"(> {written} {i})"]
        ended = f"(= {after} 0)"
        refill = f"(and {ended} (< {used} q))" if active == 4 else "false"
        keep = f"(or (not {ended}) {refill})"
        idval = f"(ite {refill} (+ {active} {used}) {i})"
        slots = define(f"slots{i}", f"(ite {keep} (store {slots} {written} {idval}) {slots})", "(Array Int Int)")
        written = define(f"w{i}", f"(ite {keep} (+ {written} 1) {written})")
        used = define(f"u{i}", f"(ite {refill} (+ {used} 1) {used})")
        done.append(f"(ite (and {ended} (= target {i})) 1 0)")
        remain.append(after)
    qleft = f"(- q {used})"
    bad += [f"(distinct (- {total([f'r{i}' for i in range(active)])} {total(remain)}) (* {participating} {step}))",
            f"(>= {total(remain)} {total([f'r{i}' for i in range(active)])})",
            f"(not (or {' '.join(f'(= {a} 0)' for a in remain)}))",
            f"(< {qleft} 0)"]
    if active == 4:
        bad.append(f"(and (< {written} 4) (> {qleft} 0))")
    else:
        t.append("(assert (= q 0))")
    occurrences = done + [f"(ite (and (< {i} {written}) (= (select {slots} {i}) target)) 1 0)"
                           for i in range(active)]
    occurrences.append(f"(ite (>= target (+ {active} {used})) 1 0)")
    bad.append(f"(distinct {total(occurrences)} 1)")
    return "\n".join(t + [f"(assert (or {' '.join(bad)}))", "(check-sat)"])

check("stable longest-remaining-first insertion", (HERE / "sort.smt2").read_text())
for a, n in [(4, 4), (3, 2), (2, 2), (1, 1)]:
    check(f"{a} active, {n} worked: progress, in-place compaction and partition", slot_obligation(a,n))

check("ordered FTS continuation coverage and first acceptable counter", (HERE / "encode.smt2").read_text(), ["unsat"] * 3)
