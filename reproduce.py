"""Check the package manifest and replay all proof and audit calculations."""

from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
import os
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "verification"


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def check_manifest():
    listed = (HERE / "SHA256SUMS").read_text(encoding="utf-8").splitlines()
    for row in listed:
        digest, name = row.split("  ", 1)
        file = (HERE / name).resolve()
        require(file.is_relative_to(HERE), f"Bad manifest path {name}")
        require(sha256(file.read_bytes()).hexdigest() == digest, f"Changed file {name}")
    print(f"PASS {len(listed)} SHA-256 entries", flush=True)


def run(script, args, log):
    print("Running", script, flush=True)
    proc = subprocess.run(
        [sys.executable, "-B", script, *args],
        cwd=HERE,
        stdout=subprocess.PIPE,
        check=True,
        text=True,
        env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1"},
    )
    expected = (DATA / log).read_text(encoding="ascii")
    require(
        proc.stdout.splitlines() == expected.splitlines(),
        f"Different log from {script}",
    )
    print(proc.stdout.strip().splitlines()[-1], flush=True)
    if script == "certificate/run.py":
        rows = [
            line
            for line in proc.stdout.splitlines()
            if line.startswith(("level ", "PASS n="))
        ]
        require(
            rows == (DATA / "trap.txt").read_text(encoding="ascii").splitlines(),
            "Different C++ trace",
        )
        print(
            f"PASS {len(rows)} C++ records also match the supplied overflow-trap run",
            flush=True,
        )


def main():
    require(
        sys.version_info >= (3, 10) and __debug__,
        "Use Python 3.10+ with assertions enabled",
    )
    check_manifest()
    if sys.argv[1:] == ["--manifest-only"]:
        return
    require(len(sys.argv) == 1, "Expected no arguments, or --manifest-only")
    run("certificate/run.py", ["--both", "--verbose"], "both.txt")
    with TemporaryDirectory(prefix="tables-", dir=HERE) as tmp:
        for name, log in [
            ("response_check", "direct"),
            ("stability", "stability"),
            ("perturbations", "perturbations"),
        ]:
            run(f"audit/{name}.py", ["--output", tmp], f"{log}.txt")
        regenerated = {p.name for p in Path(tmp).glob("*.csv")}
        require(
            regenerated
            == {
                "scores.csv",
                "angles.csv",
                "responses.csv",
                "vertices.csv",
                "perturbations.csv",
            },
            "Missing or additional tables",
        )
        for name in sorted(regenerated):
            require(
                (DATA / name).read_bytes() == (Path(tmp) / name).read_bytes(),
                f"Different table {name}",
            )
            print(f"PASS identical {name}")
    print("REPLAY PASSED. The mathematical arguments still require human review.")


if __name__ == "__main__":
    main()
