#!/usr/bin/env python3
"""Run one endpoint of a two-party protocol benchmark."""

import argparse
import re
import shlex
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
TEST_INDEX = {"sspmt": 1, "psu": 2, "psi_card": 3, "psi_sum": 4, "psi_threshold": 5}

DEFAULT_SEEDS = {16: 1001, 18: 1001, 20: 2001, 22: 3001}


def endpoint_command(args):
    logn = args.logn
    seed = DEFAULT_SEEDS[logn] if args.seed is None else args.seed
    intersection = (1 << logn) // 2
    variant = "crt32" if logn == 22 else "prime"
    binary = args.build_root.resolve() / variant / "run"
    command = [
        str(binary), "-u", str(TEST_INDEX[args.protocol]), "-nn", str(logn),
        "-nt", "1", "-inter", str(intersection), "-seed", str(seed),
        "-v", "-ip", args.address,
    ]
    if args.protocol == "psi_threshold":
        command.extend(["-t", str(intersection)])
    command.extend(["-role", "sender" if args.role == "sender" else "recver"])
    if args.params_only:
        command.append("-params_only")
    return command


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--protocol", required=True, type=lambda s: s.replace("-", "_"),
                        choices=TEST_INDEX)
    parser.add_argument("--logn", required=True, type=int, choices=DEFAULT_SEEDS)
    parser.add_argument("--profile", choices=("paper",), help=argparse.SUPPRESS)
    parser.add_argument("--role", choices=("sender", "receiver", "recver"), default="sender")
    parser.add_argument("--address", "--ip", default="127.0.0.1:12121",
                        help="sender's listening address and port")
    parser.add_argument("--seed", type=int, help="public benchmark input seed (same at both endpoints)")
    parser.add_argument("--build-root", type=Path, default=ROOT / "build")
    parser.add_argument("--params-only", action="store_true", help="print parameters without connecting")
    parser.add_argument("--dry-run", action="store_true", help="print the executable command")
    args = parser.parse_args()
    if args.seed is not None and not 0 <= args.seed < 2**64:
        parser.error("--seed must fit in an unsigned 64-bit integer")
    command = endpoint_command(args)
    if args.dry_run:
        print(shlex.join(command))
        return 0

    # The native test driver can return zero for a skipped test.
    ansi = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")
    passed = failed = False
    try:
        with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True) as process:
            for line in process.stdout:
                print(line, end="", flush=True)
                clean = ansi.sub("", line).strip()
                passed |= clean == "All Passed (1)"
                failed |= bool(re.search(r"\b(?:Failed|Skipped)\b", clean))
            return 0 if process.wait() == 0 and passed and not failed else 1
    except OSError as error:
        parser.exit(1, f"Could not start {command[0]}: {error}\n")


if __name__ == "__main__":
    sys.exit(main())
