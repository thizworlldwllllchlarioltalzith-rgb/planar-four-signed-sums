"""Reproduce the integer proof in this directory. See README.md."""

import argparse
from pathlib import Path
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
CASES = [n for n in range(5, 61) if n % 3]


def ensure(condition, reason):
    if not condition:
        raise RuntimeError(reason)


def call(args, echo=None):
    lines = []
    with subprocess.Popen(
        [str(x) for x in args], cwd=HERE, text=True, stdout=subprocess.PIPE
    ) as proc:
        for line in proc.stdout:
            lines.append(line)
            if echo and (echo == "*" or line.startswith(echo)):
                print(line.rstrip(), flush=True)
    ensure(proc.returncode == 0, f"Nonzero exit from {args[0]}")
    return "".join(lines)


def check_cases(output, tag):
    ns = [int(v) for v in re.findall("(?m)^" + tag + r" n=(\d+)", output)]
    ensure(ns == CASES, f"Unexpected coverage for {tag}: {ns}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--both", action="store_true", help="also check by interval Newton and Rust"
    )
    parser.add_argument("--verbose", action="store_true", help="print each grid level")
    parser.add_argument(
        "--rust-only", action="store_true", help="use Rust instead of C++"
    )
    args = parser.parse_args()
    ensure(not (args.rust_only and args.both), "Select --both or --rust-only")
    ensure(sys.version_info >= (3, 10), "Python 3.10+ is required")
    params = HERE / "params.txt"
    with tempfile.TemporaryDirectory(prefix="verify-", dir=HERE) as tmp:
        tmp = Path(tmp)
        suffix = ".exe" if os.name == "nt" else ""
        call([sys.executable, "pencil.py"], "*" if args.verbose else None)
        result = call(
            [sys.executable, "check.py", params], "*" if args.verbose else None
        )
        ensure(result.count("SCALAR ") == len(CASES), "Incomplete scalar verification")
        print("PASS rational checks, scalar parameters and local bounds", flush=True)
        if args.both or args.rust_only:
            other = tmp / "regenerated.txt"
            call(
                [sys.executable, "parameters.py", other], "*" if args.verbose else None
            )
            ensure(
                other.read_text(encoding="ascii").split()
                == params.read_text(encoding="ascii").split(),
                "Different parameter files",
            )
            print("PASS exact match of regenerated parameters", flush=True)
        if not args.rust_only:
            cpp = (
                os.environ.get("CXX") or shutil.which("g++") or shutil.which("clang++")
            )
            ensure(cpp, "Install g++ or clang++ with __int128, or run --rust-only")
            exe = tmp / ("verify" + suffix)
            # Keep compiler and narrow-argv input paths ASCII on Windows.
            call([cpp, "-O3", "-std=c++17", "verify.cpp", "-o", exe.relative_to(HERE)])
            result = call([exe, params.name], "*" if args.verbose else "PASS")
            check_cases(result, "PASS")
        if args.both or args.rust_only:
            rustc = shutil.which("rustc")
            ensure(rustc, "rustc is required for the second implementation")
            exe = tmp / ("recheck" + suffix)
            call(
                [
                    rustc,
                    "-O",
                    "-C",
                    "overflow-checks=yes",
                    "recheck.rs",
                    "-o",
                    exe.relative_to(HERE),
                ]
            )
            result = call([exe, params.name], "SECOND")
            check_cases(result, "SECOND")
    print("VERIFIED 37 finite cases. The analytic reductions are in the paper.")


if __name__ == "__main__":
    main()
