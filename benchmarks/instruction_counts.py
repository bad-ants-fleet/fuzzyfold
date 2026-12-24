#!/usr/bin/env python3
"""Count the instructions of the fixed workloads of the crates (examples
energy_workload and kinetics_workload) with callgrind, and compare them with
the last run on this machine (instruction_counts.txt next to this script,
not in git). The file is then replaced.

Counts are exact and repeatable, but depend on the compiler, the system
libraries and valgrind (the header names them): counts made with another
toolchain are not compared. The results the workloads print (sums of
energies) do not depend on them; a changed result is reported.

To measure a change: run it before and after the change, on one machine.

Needs valgrind and cargo; builds the workloads in release mode first.

    python benchmarks/instruction_counts.py
"""

import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = Path(__file__).resolve().parent / "instruction_counts.txt"
WORKLOADS = [("energy_workload", s, v) for s in ["structures", "pseudoknots"]
             for v in ["one", "four", "circ", "four_circ"]]
WORKLOADS += [("kinetics_workload", m) for m in ["no-shifts", "steps", "shifts"]]


def run(cmd, **kw):
    return subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=True, **kw)


def toolchain():
    """The header line: compiler, target, C library, valgrind."""
    rustc = run(["rustc", "-vV"]).stdout
    field = lambda key: re.search(rf"^{key}: (.+)$", rustc, re.M).group(1)
    glibc = run(["getconf", "GNU_LIBC_VERSION"]).stdout.strip()
    valgrind = run(["valgrind", "--version"]).stdout.strip()
    return (f"# rustc {field('release')} ({field('commit-hash')[:9]}), LLVM {field('LLVM version')}, "
            f"{field('host')}, {glibc}, {valgrind}")


def count(binary, args):
    """The result the workload prints (a sum), and its instructions."""
    p = run(["valgrind", "--tool=callgrind", "--callgrind-out-file=/dev/null", str(binary), *args])
    instructions = int(re.search(r"Collected : (\d+)", p.stderr).group(1))
    return p.stdout.split()[-1], instructions


def recorded():
    """The header of the last run, and its result and instructions by
    workload."""
    if not OUT.exists():
        return None, {}
    lines = OUT.read_text().splitlines()
    rows = [line.split("\t") for line in lines if not line.startswith("#")]
    return lines[0], {row[0]: (row[1], int(row[2])) for row in rows}


def main():
    run(["cargo", "build", "--release", "-p", "ff_energy", "-p", "ff_kinetics", "--examples"])
    target = Path(json.loads(run(["cargo", "metadata", "--format-version", "1", "--no-deps"]).stdout)
                  ["target_directory"]) / "release" / "examples"
    header = toolchain()
    old_header, before = recorded()
    comparable = old_header == header
    if old_header and not comparable:
        print(f"The last run used another toolchain, counts not compared:\n{old_header}")
    out = [header, "# workload\tresult\tinstructions"]
    for name, *args in WORKLOADS:
        result, instructions = count(target / name, args)
        workload = " ".join([name, *args])
        out.append(f"{workload}\t{result}\t{instructions}")
        old_result, old = before.get(workload, (None, None))
        change = f"{100 * (instructions - old) / old:+.2f}%" if old and comparable else ""
        if old_result is not None and old_result != result:
            change += f" RESULT CHANGED: {old_result} -> {result}"
        print(f"{workload:36} {instructions:>16,} {change}")
    OUT.write_text("\n".join(out) + "\n")
    print(f"Wrote {OUT.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
