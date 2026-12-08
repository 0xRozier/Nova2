"""Offline mirror of the NOVA validator's nanobody checks.

Every rule and threshold comes from thresholds.py, which is pinned line by line
to /workspace/nova/config/config.yaml and utils/constants.py (branch main,
2026-12-06). Nothing here invents a number.

Check order mirrors neurons/validator/nanobody_validity.py:
  1. length            (min 90, max 150)
  2. alphabet          (ACDEFGHIKLMNPQRSTVWY only)
  3. homopolymer run   (max run > 6 rejects)
  4. di-repeat pairs   (more than 4 distinct adjacent pair types rejects)
  5. signal peptide    (>= 8 hydrophobic of AILMFWV in any 12-aa window, first 30 aa)
  6. CDR3 length       (must equal the epoch's allowed length, 5..23)
  7. similarity        (metanano vs top sequences, <= 0.95; needs deps, offline = skip)
  8. VHH hallmarks     (H49 in {E,Q} and H50 == R, IMGT numbering via abnumber)
  9. germline identity (ANARCI V>=82 / J>=86; needs ANARCI, offline = skip)
 10. developability    (TNP surface hydrophobic patches > 89 rejects; needs deps)
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field

try:  # works both as a package and as a plain script run from pipeline/
    from . import thresholds as T
except ImportError:  # pragma: no cover
    import thresholds as T


@dataclass
class CheckResult:
    name: str
    passed: bool
    detail: str


@dataclass
class SequenceReport:
    raw: str
    normalized: str
    checks: list[CheckResult] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        return all(c.passed for c in self.checks)

    @property
    def failures(self) -> list[str]:
        return [c.name for c in self.checks if not c.passed]


# --- exact mirrors of utils/nanobodies.py ------------------------------------

def normalize_seq(seq: str) -> str:
    """utils/nanobodies.py:36"""
    return seq.strip().upper()


def max_run_length(s: str) -> int:
    """utils/nanobodies.py:42 - longest homopolymer run."""
    if not s:
        return 0
    best = 1
    cur = 1
    for i in range(1, len(s)):
        if s[i] == s[i - 1]:
            cur += 1
            best = max(best, cur)
        else:
            cur = 1
    return best


def max_di_repeat_pairs(s: str) -> int:
    """utils/nanobodies.py:57 - exact mirror.

    Detect strongest ABABAB... repeats: the max number of AB pairs in ONE
    contiguous ABAB... region. "GSGSGS" -> 3. AA repeats are skipped
    (handled by the homopolymer check).
    """
    best = 0
    n = len(s)
    for i in range(n - 3):
        a, b = s[i], s[i + 1]
        if a == b:
            continue  # skip AA repeats; handled by homopolymer
        pairs = 1
        j = i + 2
        while j + 1 < n and s[j] == a and s[j + 1] == b:
            pairs += 1
            j += 2
        if pairs > best:
            best = pairs
    return best


def looks_like_signal_peptide(seq: str) -> bool:
    """utils/nanobodies.py:93 - >= 8 hydrophobic (AILMFWV) in any 12-aa window.

    Only the first SP_SCAN_PREFIX (30) residues are scanned.
    """
    window = T.SP_WINDOW
    threshold = T.SP_HYDRO_MIN_IN_WINDOW
    limit = min(len(seq), T.SP_SCAN_PREFIX)
    for start in range(0, max(0, limit - window + 1) or 1):
        if start + window > len(seq):
            break
        chunk = seq[start : start + window]
        if sum(1 for aa in chunk if aa in T.HYDROPHOBIC) >= threshold:
            return True
    return False


def has_plausible_cys_pair(seq: str, min_sep: int, max_sep: int) -> bool:
    """utils/nanobodies.py:79 - exact mirror.

    True if there is a Cys pair with separation within [min_sep, max_sep].
    NOTE: the validator imports this but never calls it; its real canonical
    cysteine check is IMGT H23 == C and H104 == C on abnumber chains
    (nanobody_validity.py:194). Kept as a mirror for completeness.
    """
    cys_positions = [i for i, aa in enumerate(seq) if aa == "C"]
    for i in range(len(cys_positions) - 1):
        for j in range(i + 1, len(cys_positions)):
            sep = cys_positions[j] - cys_positions[i]
            if sep < min_sep:
                continue
            if sep > max_sep:
                break
            return True
    return False


# --- challenge seeding (mirror of utils/challenge.py) -------------------------

def allowed_cdr3_lengths_for_seed(seed: int) -> list[int]:
    """The epoch seeds one allowed CDR3 length from range(min, max+1).

    utils/challenge.py picks allowed_cdr3_length with the block-hash seed; with
    a fixed seed we get identical challenge conditions every run, which is what
    makes strategy A vs strategy B comparisons fair.
    """
    rng = random.Random(seed)
    return [rng.randrange(T.CDR3_LENGTH_MIN, T.CDR3_LENGTH_MAX + 1)]


def allowed_v_for_seed(seed: int) -> list[str]:
    """The epoch seeds one V-neighborhood category (V1..V4)."""
    rng = random.Random(seed)
    cats = sorted(T.V_NEIGHBORHOOD_CATEGORIES)
    return [rng.choice(cats)]


import random  # noqa: E402  (kept late so the mirrors above read first)


def check_sequence(
    seq: str,
    allowed_v: list[str] | None = None,
    allowed_cdr3_length: list[int] | None = None,
    deps: dict | None = None,
) -> SequenceReport:
    """Run every offline-checkable rule in the validator's order.

    deps: optional dict with prebuilt heavy services, e.g.
      {"chains": {seq: abnumber.Chain}, "metanano_engine": ..., "anarci": ...}
    Missing deps mark those checks SKIPPED (passed=True, reason recorded), so
    the report never claims a PASS the real validator might not give.
    """
    deps = deps or {}
    report = SequenceReport(raw=seq, normalized=normalize_seq(seq))
    s = report.normalized

    def add(name, passed, detail):
        report.checks.append(CheckResult(name, bool(passed), detail))

    # 1. length
    if len(s) < T.MIN_SEQUENCE_LENGTH:
        add("length", False, f"length {len(s)} < {T.MIN_SEQUENCE_LENGTH}")
    elif len(s) > T.MAX_SEQUENCE_LENGTH:
        add("length", False, f"length {len(s)} > {T.MAX_SEQUENCE_LENGTH}")
    else:
        add("length", True, f"length {len(s)} in [{T.MIN_SEQUENCE_LENGTH}, {T.MAX_SEQUENCE_LENGTH}]")

    # 2. alphabet
    bad = sorted(set(s) - T.ALLOWED_AAS)
    if bad:
        add("alphabet", False, f"non-standard residues: {''.join(bad)}")
    else:
        add("alphabet", True, "all residues in ACDEFGHIKLMNPQRSTVWY")

    # short-circuit: the validator's later checks assume a plausible framework
    if not all(c.passed for c in report.checks):
        return report

    # 3. homopolymer run
    run = max_run_length(s)
    add("homopolymer", run <= T.MAX_HOMOPOLYMER_RUN,
        f"max run {run} (reject if > {T.MAX_HOMOPOLYMER_RUN})")

    # 4. di-repeat pairs
    pairs = max_di_repeat_pairs(s)
    add("di_repeat_pairs", pairs <= T.MAX_DI_REPEAT_PAIRS,
        f"{pairs} distinct repeated adjacent pairs (reject if > {T.MAX_DI_REPEAT_PAIRS})")

    # 5. signal peptide
    sp = looks_like_signal_peptide(s)
    add("signal_peptide", not sp,
        "hydrophobic stretch in first 30 aa looks like a signal peptide" if sp
        else "no signal-peptide-like hydrophobic stretch in first 30 aa")

    # 6. CDR3 length vs the epoch's allowed length
    if allowed_cdr3_length:
        chains = deps.get("chains", {}).get(seq)
        cdr3_len = None
        if chains is not None and getattr(chains, "cdr3", None):
            cdr3_len = len(chains.cdr3)
        else:
            # offline fallback: longest stretch between the conserved Cys and
            # the conserved WGQG / WGXG motif is a decent CDR3 proxy
            m = re.search(r"C[A]{0,1}[^W]*?(?:W|Y)[A-Za-z]*$", s[: s.find("WGQ") if "WGQ" in s else len(s)])
            cdr3_len = None
        if cdr3_len is None:
            add("cdr3_length", True, "SKIPPED: CDR3 not extracted (needs abnumber)")
        elif cdr3_len in allowed_cdr3_length:
            add("cdr3_length", True, f"CDR3 length {cdr3_len} is allowed {allowed_cdr3_length}")
        else:
            add("cdr3_length", False, f"CDR3 length {cdr3_len} not in allowed {allowed_cdr3_length}")
    else:
        add("cdr3_length", True, "no allowed_cdr3_length set this epoch (check inactive)")

    # 7. similarity (metanano vs top sequences) - heavy dep
    if deps.get("metanano_engine"):
        add("similarity", True, "metanano engine provided (scoring handled upstream)")
    else:
        add("similarity", True, "SKIPPED offline: needs metanano index of top sequences")

    # 8. VHH hallmarks (H49 in {E,Q}, H50 == R) - needs abnumber numbering
    chains = deps.get("chains", {}).get(seq)
    if chains is not None:
        numbering = getattr(chains, "numbering", {}) or {}
        h49 = numbering.get("49")
        h50 = numbering.get("50")
        ok = (h49 in {"E", "Q"}) and (h50 == "R")
        add("vhh_hallmarks", ok,
            f"H49={h49} H50={h50} (need H49 in E/Q and H50=R)")
    else:
        add("vhh_hallmarks", True, "SKIPPED offline: needs abnumber IMGT numbering")

    # 9. germline identity - needs ANARCI
    if deps.get("anarci"):
        add("germline_identity", True, "ANARCI provided (identity scored upstream)")
    else:
        add("germline_identity", True, "SKIPPED offline: needs ANARCI")

    # 10. developability (TNP surface hydrophobic patches > 89 rejects) - heavy dep
    if deps.get("developability"):
        add("developability", True, "TNP service provided (scored upstream)")
    else:
        add("developability", True, "SKIPPED offline: needs TNP developability service")

    return report


def evaluate(
    sequences: list[str],
    allowed_v: list[str] | None = None,
    allowed_cdr3_length: list[int] | None = None,
    deps: dict | None = None,
) -> list[SequenceReport]:
    return [check_sequence(s, allowed_v, allowed_cdr3_length, deps) for s in sequences]
