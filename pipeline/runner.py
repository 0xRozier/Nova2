"""Runner: score candidate nanobody sequences against one NOVA epoch.

Usage:
  python runner.py FILE --seed 12345 [--json]
  python runner.py FILE --live-seed 0xabc... [--json]
  cat FILE | python runner.py - --seed 7

FILE is FASTA (multi-entry) or plain text (one sequence per line); "-" reads
stdin. Exit code 1 when any sequence FAILs, 0 otherwise (skips never fail).
"""

from __future__ import annotations

import argparse
import json
import sys

try:
    from . import checks as C
except ImportError:
    import checks as C

DEFAULT_SEED = 12345


def read_sequences(path: str) -> list[str]:
    """FASTA or plain text, from a file path or stdin ('-')."""
    if path == "-":
        text = sys.stdin.read()
    else:
        with open(path, "r", encoding="utf-8") as fh:
            text = fh.read()
    seqs: list[str] = []
    if text.lstrip().startswith(">"):
        cur: list[str] = []
        for line in text.splitlines():
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur))
                    cur = []
            else:
                cur.append(line.strip())
        if cur:
            seqs.append("".join(cur))
    else:
        seqs = [line.strip() for line in text.splitlines() if line.strip()]
    return [C.normalize_seq(s) for s in seqs if C.normalize_seq(s)]


def epoch_from_args(args) -> dict:
    if args.live_seed:
        seed = C.seed_from_block_hash(args.live_seed)
    else:
        seed = args.seed
    params = C.challenge_params_for_seed(seed)
    params["seed"] = seed
    params["source"] = "live-seed" if args.live_seed else "seed"
    return params


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="NOVA offline nanobody checks")
    ap.add_argument("file", help="FASTA or plain-text sequences, '-' for stdin")
    ap.add_argument("--seed", type=int, default=DEFAULT_SEED,
                    help=f"epoch seed (default {DEFAULT_SEED})")
    ap.add_argument("--live-seed", type=str, default=None,
                    help="0x-prefixed block hash; seed = int(hash[2:], 16)")
    ap.add_argument("--json", action="store_true", help="machine-readable output")
    args = ap.parse_args(argv)

    epoch = epoch_from_args(args)
    seqs = read_sequences(args.file)
    if not seqs:
        print("no sequences found", file=sys.stderr)
        return 1

    reports = C.evaluate(
        seqs,
        allowed_v=epoch["allowed_v"],
        allowed_cdr3_length=epoch["allowed_cdr3_length"],
    )

    if args.json:
        payload = {
            "epoch": epoch,
            "sequences": [
                {
                    "sequence": r.normalized,
                    "verdict": r.verdict,
                    "checks": [
                        {"name": c.name, "status": c.status, "detail": c.detail}
                        for c in r.checks
                    ],
                    "failures": r.failures,
                    "skips": r.skips,
                }
                for r in reports
            ],
            "any_fail": any(r.verdict == C.FAIL for r in reports),
        }
        print(json.dumps(payload, indent=2))
    else:
        print(f"epoch seed={epoch['seed']} ({epoch['source']}) "
              f"allowed_v={epoch['allowed_v']} "
              f"cdr3_len={epoch['allowed_cdr3_length']} "
              f"rxns={epoch['allowed_reaction']}")
        for r in reports:
            head = r.normalized[:40] + ("..." if len(r.normalized) > 40 else "")
            print(f"\n{r.verdict:>5}  {head}")
            for c in r.checks:
                print(f"  {c.status:>4}  {c.name:<22} {c.detail}")

    return 1 if any(r.verdict == C.FAIL for r in reports) else 0


if __name__ == "__main__":
    sys.exit(main())
