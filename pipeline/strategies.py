"""Strategy harness: score named strategies side by side under one epoch.

A strategy is a callable (base_sequence, epoch) -> list of candidate
sequences. All strategies run under the SAME seed, so A vs B comparisons are
fair. Passers are ranked: strategies whose candidates pass every check.

Usage:
  python strategies.py FILE --seed 12345 [--json]
"""

from __future__ import annotations

import argparse
import json
import sys

try:
    from . import checks as C
    from . import runner as R
except ImportError:
    import checks as C
    import runner as R

# cAbLys3 published VHH (1JTO chain A framework) with the rescue mutation
# H49 G->Q: hallmark H49 must be E or Q, H50 must stay R.
CABLYS3_WT = ("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADSVKG"
              "RFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQGTQVTVSS")
CDR3_WT = "AADSTIYASYYECGHGLSTGGYGYD"  # placeholder replaced per-strategy below


def h49_to_q(base: str) -> str:
    """Rescue arm: mutate the hallmark residue at IMGT H49 to Q.

    The published cAbLys3 scaffold carries G at the hallmark position; the
    validator needs H49 in {E, Q}. Single substitution, nothing else moves.
    Unbuildable chain or missing position: base returned unchanged.
    """
    chain = C.build_chain(base)
    if chain is None:
        return [base]
    try:
        if chain["H49"] == "Q":
            return [base]
    except Exception:
        return [base]
    seq = list(base)
    try:
        for i, num in enumerate(chain.numbering):
            if isinstance(num, (tuple, list)):
                ctype, pos = num[0], num[1]
            else:
                ctype = getattr(num, "chain_type", "H")
                pos = getattr(num, "pos", None)
            if ctype == "H" and pos == 49:
                seq[i] = "Q"
                break
        else:
            return [base]
    except Exception:
        return [base]
    return ["".join(seq)]


def baseline(base: str, epoch: dict) -> list[str]:
    """Unmodified sequence."""
    return [base]


def rescue_h49q(base: str, epoch: dict) -> list[str]:
    """H49->Q hallmark rescue only."""
    return h49_to_q(base)


def cdr3_panel(base: str, epoch: dict) -> list[str]:
    """CDR3 length panel: pad or trim CDR3 to the epoch's allowed length."""
    chain = C.build_chain(base)
    if chain is None:
        return [base]
    cdr3 = getattr(chain, "cdr3_seq", None) or getattr(chain, "cdr3", None)
    if not cdr3:
        return [base]
    target = epoch["allowed_cdr3_length"]
    out = []
    full = base
    if len(cdr3) < target:
        padded = cdr3 + ("G" * (target - len(cdr3)))
        full = base.replace(cdr3, padded, 1)
    elif len(cdr3) > target:
        trimmed = cdr3[:target]
        full = base.replace(cdr3, trimmed, 1)
    out.append(full)
    return out


def rescue_plus_panel(base: str, epoch: dict) -> list[str]:
    """Both arms: H49->Q rescue, then CDR3 panel on the rescued sequence."""
    cands = []
    for rescued in h49_to_q(base):
        cands.extend(cdr3_panel(rescued, epoch))
    return cands


STRATEGIES = {
    "baseline": baseline,
    "rescue_h49q": rescue_h49q,
    "cdr3_panel": cdr3_panel,
    "rescue_plus_panel": rescue_plus_panel,
}


def run_strategies(seqs: list[str], epoch: dict) -> dict:
    results = {}
    for name, fn in STRATEGIES.items():
        rows = []
        for base in seqs:
            for cand in fn(base, epoch):
                rep = C.check_sequence(
                    cand,
                    allowed_v=epoch["allowed_v"],
                    allowed_cdr3_length=epoch["allowed_cdr3_length"],
                )
                rows.append({
                    "strategy": name,
                    "candidate": cand,
                    "verdict": rep.verdict,
                    "failures": rep.failures,
                    "skips": rep.skips,
                })
        passers = [r for r in rows if r["verdict"] != C.FAIL]
        results[name] = {
            "candidates": len(rows),
            "passers": len(passers),
            "rows": rows,
        }
    ranked = sorted(results.items(), key=lambda kv: (-kv[1]["passers"], kv[0]))
    return {"epoch": epoch, "results": dict(ranked)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="NOVA strategy harness")
    ap.add_argument("file", help="FASTA or plain-text sequences, '-' for stdin")
    ap.add_argument("--seed", type=int, default=R.DEFAULT_SEED)
    ap.add_argument("--live-seed", type=str, default=None)
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args(argv)

    epoch = R.epoch_from_args(args)
    seqs = R.read_sequences(args.file)
    if not seqs:
        print("no sequences found", file=sys.stderr)
        return 1

    out = run_strategies(seqs, epoch)
    if args.json:
        print(json.dumps(out, indent=2))
    else:
        e = out["epoch"]
        print(f"epoch seed={e['seed']} allowed_v={e['allowed_v']} "
              f"cdr3_len={e['allowed_cdr3_length']} rxns={e['allowed_reaction']}")
        for name, res in out["results"].items():
            print(f"\n{name}: {res['passers']}/{res['candidates']} passers")
            for row in res["rows"]:
                head = row["candidate"][:36] + ("..." if len(row["candidate"]) > 36 else "")
                print(f"  {row['verdict']:>5}  {head}  fails={row['failures']}")

    return 0


if __name__ == "__main__":
    sys.exit(main())
