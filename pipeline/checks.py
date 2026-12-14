"""Offline mirror of the NOVA validator's nanobody checks.

Every rule and threshold comes from thresholds.py, pinned to the NOVA repo
(metanova-labs/nova @ 888e7e4). Nothing here invents a number; NOVA behavior is
mirrored from its config and observed behavior, never copied.

Check order mirrors neurons/validator/nanobody_validity.py:
  1. length            (min 90, max 150)
  2. alphabet          (ACDEFGHIKLMNPQRSTVWY only)
  3. homopolymer run   (max run > 6 rejects)
  4. di-repeat pairs   (more than 4 distinct adjacent pair types rejects)
  5. signal peptide    (>= 8 hydrophobic of AILMFWV in any 12-aa window, first 30 aa)
  6. chain extraction  (abnumber Chain, use_anarcii=True; failure = FAIL)
  7. VHH hallmarks     (classify_chain mirror: type H, scheme imgt, H49/H50)
  8. canonical cysteines (H23 == C and H104 == C)
  9. CDR3 length       (single int, != the epoch's allowed length rejects)
Then honest skips for what needs deps we do not run offline:
  similarity, germline_identity, developability, psh_strict, aggrescan,
  historical_uniqueness.
A SKIP is never a PASS: SequenceReport.passed is strict.
"""

from __future__ import annotations

import random
import re
from dataclasses import dataclass, field

try:  # works both as a package and as a plain script run from pipeline/
    from . import thresholds as T
except ImportError:  # pragma: no cover
    import thresholds as T

PASS = "PASS"
FAIL = "FAIL"
SKIP = "SKIP"


@dataclass
class CheckResult:
    name: str
    status: str  # PASS / FAIL / SKIP
    detail: str

    @property
    def passed(self) -> bool:
        return self.status == PASS


@dataclass
class SequenceReport:
    raw: str
    normalized: str
    checks: list[CheckResult] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        """Strict: every check must be PASS. A SKIP is not a pass."""
        return all(c.status == PASS for c in self.checks)

    @property
    def failures(self) -> list[str]:
        return [c.name for c in self.checks if c.status == FAIL]

    @property
    def skips(self) -> list[str]:
        return [c.name for c in self.checks if c.status == SKIP]

    @property
    def verdict(self) -> str:
        """FAIL on any failure; PASS* when clean but some checks were skipped."""
        if self.failures:
            return FAIL
        return "PASS*" if self.skips else PASS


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


# --- chain building (abnumber, offline anarcii path) --------------------------

def abnumber_available() -> bool:
    try:
        import abnumber  # noqa: F401
        return True
    except ImportError:
        return False


def build_chain(seq: str):
    """Chain(seq, scheme="imgt", cdr_definition="imgt", use_anarcii=True).

    The repo builds with use_anarcii=False (classic ANARCI + HMMER, unavailable
    offline here); the anarcii path is the documented, verified difference.
    Returns None on any build failure - the validator treats an unbuildable
    chain as a rejection, so the mirror reports FAIL, never a skip.
    """
    try:
        from abnumber import Chain
    except ImportError:
        return None
    try:
        return Chain(seq, scheme="imgt", cdr_definition="imgt", use_anarcii=True)
    except Exception:
        return None


def get_chain(seq: str, deps: dict):
    """Prebuilt chain from deps["chains"] if listed, else auto-build.

    deps["chains"] maps sequence -> Chain or None (None = build failed).
    A sequence absent from the map is built here when abnumber exists;
    returns the sentinel string "no-abnumber" when the env cannot build.
    """
    prebuilt = deps.get("chains")
    if isinstance(prebuilt, dict) and seq in prebuilt:
        return prebuilt[seq]
    if abnumber_available():
        return build_chain(seq)
    return "no-abnumber"


def classify_chain(chain, enforce_hallmarks: bool = True) -> str:
    """Mirror of utils/nanobodies.py classify_chain (via nanobody_validity.py:182).

    chain_type != "H" -> not VHH; scheme != "imgt" -> not VHH; KeyError reading
    H49/H50 -> not VHH; else VHH iff H49 in {E,Q} and H50 == R (when enforced).
    """
    if getattr(chain, "chain_type", None) != "H":
        return "not_VHH"
    if getattr(chain, "scheme", None) != "imgt":
        return "not_VHH"
    try:
        h49 = chain["H49"]
        h50 = chain["H50"]
    except KeyError:
        return "not_VHH"
    if enforce_hallmarks and not (h49 in {"E", "Q"} and h50 == "R"):
        return "not_VHH"
    return "VHH"


# --- challenge seeding (mirror of utils/challenge.py @ 888e7e4) ----------------

def allowed_reactions_for_seed(seed: int) -> list[str]:
    """One rxn per group when random_valid_reaction + rxn_group_filtering.

    utils/challenge.py:76-103: with both flags on, allowed_reaction is a list,
    one "rxn:{group[seed % len(group)]}" per rxn_groups entry. With the flags
    off, a single "rxn:{seed % total_reactions + 1}".
    """
    if T.RANDOM_VALID_REACTION and T.RXN_GROUP_FILTERING:
        return [f"rxn:{group[seed % len(group)]}" for group in T.RXN_GROUPS]
    return [f"rxn:{seed % T.TOTAL_REACTIONS + 1}"]


def allowed_v_category_for_seed(seed: int) -> str:
    """Epoch's V-neighborhood category: rng.choice(list(v_categories.keys()))."""
    rng = random.Random(seed)
    return rng.choice(list(T.V_NEIGHBORHOOD_CATEGORIES.keys()))


def allowed_v_gene_for_seed(seed: int) -> str:
    """Category draw, then gene draw (rng.choice(genes) if len > 1 else genes[0])."""
    rng = random.Random(seed)
    cat = rng.choice(list(T.V_NEIGHBORHOOD_CATEGORIES.keys()))
    genes = T.V_NEIGHBORHOOD_CATEGORIES[cat]
    return rng.choice(genes) if len(genes) > 1 else genes[0]


def allowed_cdr3_length_for_seed(seed: int) -> int:
    """Category draw, gene draw, then rng.choice(list(range(5, 24)))."""
    rng = random.Random(seed)
    cat = rng.choice(list(T.V_NEIGHBORHOOD_CATEGORIES.keys()))
    genes = T.V_NEIGHBORHOOD_CATEGORIES[cat]
    if len(genes) > 1:
        rng.choice(genes)
    return rng.choice(list(range(T.CDR3_LENGTH_MIN, T.CDR3_LENGTH_MAX + 1)))


def seed_from_block_hash(block_hash: str) -> int:
    """utils/challenge.py:40-51 - int(block_hash[2:], 16), 0x prefix required."""
    if not block_hash.startswith("0x"):
        raise ValueError("block hash must start with 0x")
    return int(block_hash[2:], 16)


def challenge_params_for_seed(seed: int) -> dict:
    """One RNG, pinned draw order: category -> gene -> CDR3 length."""
    rng = random.Random(seed)
    cat = rng.choice(list(T.V_NEIGHBORHOOD_CATEGORIES.keys()))
    genes = T.V_NEIGHBORHOOD_CATEGORIES[cat]
    gene = rng.choice(genes) if len(genes) > 1 else genes[0]
    cdr3 = rng.choice(list(range(T.CDR3_LENGTH_MIN, T.CDR3_LENGTH_MAX + 1)))
    return {
        "allowed_reaction": allowed_reactions_for_seed(seed),
        "allowed_v": gene,
        "allowed_cdr3_length": cdr3,
    }


# --- the checks ----------------------------------------------------------------

def check_sequence(
    seq: str,
    allowed_v: str | None = None,
    allowed_cdr3_length: int | None = None,
    deps: dict | None = None,
) -> SequenceReport:
    """Run every offline-checkable rule in the validator's order.

    deps: optional dict with prebuilt chains, e.g. {"chains": {seq: Chain}}.
    Checks that need services we do not run offline come back SKIP with a
    reason; a SKIP never reads as a pass (SequenceReport.passed is strict).
    """
    deps = deps or {}
    report = SequenceReport(raw=seq, normalized=normalize_seq(seq))
    s = report.normalized

    def add(name, status, detail):
        report.checks.append(CheckResult(name, status, detail))

    # 1. length
    if len(s) < T.MIN_SEQUENCE_LENGTH:
        add("length", FAIL, f"length {len(s)} < {T.MIN_SEQUENCE_LENGTH}")
    elif len(s) > T.MAX_SEQUENCE_LENGTH:
        add("length", FAIL, f"length {len(s)} > {T.MAX_SEQUENCE_LENGTH}")
    else:
        add("length", PASS, f"length {len(s)} in [{T.MIN_SEQUENCE_LENGTH}, {T.MAX_SEQUENCE_LENGTH}]")

    # 2. alphabet
    bad = sorted(set(s) - T.ALLOWED_AAS)
    if bad:
        add("alphabet", FAIL, f"non-standard residues: {''.join(bad)}")
    else:
        add("alphabet", PASS, "all residues in ACDEFGHIKLMNPQRSTVWY")

    # short-circuit: the validator's later checks assume a plausible framework
    if any(c.status == FAIL for c in report.checks):
        return report

    # 3. homopolymer run
    run = max_run_length(s)
    add("homopolymer", PASS if run <= T.MAX_HOMOPOLYMER_RUN else FAIL,
        f"max run {run} (reject if > {T.MAX_HOMOPOLYMER_RUN})")

    # 4. di-repeat pairs
    pairs = max_di_repeat_pairs(s)
    add("di_repeat_pairs", PASS if pairs <= T.MAX_DI_REPEAT_PAIRS else FAIL,
        f"{pairs} distinct repeated adjacent pairs (reject if > {T.MAX_DI_REPEAT_PAIRS})")

    # 5. signal peptide
    sp = looks_like_signal_peptide(s)
    add("signal_peptide", FAIL if sp else PASS,
        "hydrophobic stretch in first 30 aa looks like a signal peptide" if sp
        else "no signal-peptide-like hydrophobic stretch in first 30 aa")

    # 6-9. chain-tier checks, one chain build shared by all of them
    chain = get_chain(s, deps)
    if chain == "no-abnumber":
        add("chain_extraction", SKIP, "offline env without abnumber; chain tier not evaluable")
        add("vhh_hallmarks", SKIP, "needs abnumber IMGT numbering")
        add("canonical_cysteines", SKIP, "needs abnumber IMGT numbering")
        add("cdr3_length", SKIP, "needs abnumber CDR3 extraction")
    elif chain is None:
        add("chain_extraction", FAIL, "chain build failed (validator rejects unbuildable chains)")
        add("vhh_hallmarks", SKIP, "not evaluable: chain extraction failed")
        add("canonical_cysteines", SKIP, "not evaluable: chain extraction failed")
        add("cdr3_length", SKIP, "not evaluable: chain extraction failed")
    else:
        add("chain_extraction", PASS, "abnumber Chain built (imgt/imgt, use_anarcii=True)")

        # 7. VHH hallmarks, full classify_chain mirror
        verdict = classify_chain(chain, enforce_hallmarks=T.ENFORCE_VHH_HALLMARKS)
        try:
            h49, h50 = chain["H49"], chain["H50"]
            pos = f"H49={h49} H50={h50} (need H49 in E/Q and H50=R)"
        except KeyError as e:
            pos = f"position missing: {e}"
        add("vhh_hallmarks", PASS if verdict == "VHH" else FAIL, pos)

        # 8. canonical cysteines
        try:
            c23, c104 = chain["H23"], chain["H104"]
            ok = c23 == "C" and c104 == "C"
            add("canonical_cysteines", PASS if ok else FAIL,
                f"H23={c23} H104={c104} (need C/C)")
        except KeyError as e:
            add("canonical_cysteines", FAIL, f"position missing: {e}")

        # 9. CDR3 length: single int, != rejects (nanobody_validity.py:200)
        cdr3 = getattr(chain, "cdr3_seq", None) or getattr(chain, "cdr3", None)
        if allowed_cdr3_length is None:
            add("cdr3_length", SKIP, "no allowed_cdr3_length set this epoch (check inactive)")
        elif not cdr3:
            add("cdr3_length", FAIL, "CDR3 not extractable (validator would reject)")
        elif len(cdr3) != allowed_cdr3_length:
            add("cdr3_length", FAIL,
                f"CDR3 length {len(cdr3)} != allowed {allowed_cdr3_length}")
        else:
            add("cdr3_length", PASS, f"CDR3 length {len(cdr3)} == allowed {allowed_cdr3_length}")

    # allowed_v (gene) is verified by germline identity, which needs classic
    # ANARCI + HMMER: honest skip offline.
    add("similarity", SKIP, "needs metanano index of top sequences")
    add("germline_identity", SKIP,
        f"needs classic ANARCI + HMMER (allowed_v={allowed_v!r} not verifiable offline)"
        if allowed_v else "needs classic ANARCI + HMMER")
    add("developability", SKIP, "needs TNP developability service")
    add("psh_strict", SKIP, f"needs structure model (threshold {T.PSH_STRICT_REJECTION_THRESHOLD})")
    add("aggrescan", SKIP, "needs aggrescan3d service")
    add("historical_uniqueness", SKIP, "needs subnet history")

    return report


def evaluate(
    sequences: list[str],
    allowed_v: str | None = None,
    allowed_cdr3_length: int | None = None,
    deps: dict | None = None,
) -> list[SequenceReport]:
    return [check_sequence(s, allowed_v, allowed_cdr3_length, deps) for s in sequences]
