"""Test suite for the offline NOVA mirror: 31 checks + 15 runner/harness = 46.

Chain-tier tests use stub chains, so the suite runs with or without abnumber.
Seed literals are pinned from the NOVA repo (utils/challenge.py @ 888e7e4).
"""

from __future__ import annotations

import contextlib
import io
import json
import os
import tempfile
import unittest
from unittest import mock

try:
    from . import checks as C
    from . import thresholds as T
    from . import runner as R
    from . import strategies as S
except ImportError:
    import checks as C
    import thresholds as T
    import runner as R
    import strategies as S


class StubChain:
    """Minimal abnumber.Chain stand-in: IMGT positions via __getitem__."""

    chain_type = "H"
    scheme = "imgt"

    def __init__(self, positions=None, cdr3="", numbering=None):
        self._pos = positions or {}
        self.cdr3_seq = cdr3
        self.numbering = numbering or []

    def __getitem__(self, key):
        return self._pos[key]


def vhh_stub(cdr3=""):
    """Hallmark-passing stub: H49=E, H50=R, canonical cysteines."""
    return StubChain({"H49": "E", "H50": "R", "H23": "C", "H104": "C"}, cdr3=cdr3)


def run_check(seq, **kw):
    return C.check_sequence(seq, **kw)


CLEAN_1JTO = ("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINMGGGITYYADSVKG"
              "RFTISQDNAKNTVYLLMNSLEPEDTAIYYCAADSTIYASYYECGHGLSTGGYGYDSWGQGTQVTVSS"
              "GRYPYDVPDYGSGRA")


class TestEpochSeeding(unittest.TestCase):
    # 1-4. pinned seed literals (category -> gene -> cdr3 length)
    def test_seed0_literals(self):
        p = C.challenge_params_for_seed(0)
        self.assertEqual((p["allowed_v"], p["allowed_cdr3_length"]),
                         ("IGHV3-48", 6))

    def test_seed1_literals(self):
        p = C.challenge_params_for_seed(1)
        self.assertEqual((p["allowed_v"], p["allowed_cdr3_length"]),
                         ("IGHV3-66", 23))

    def test_seed42_literals(self):
        p = C.challenge_params_for_seed(42)
        self.assertEqual((p["allowed_v"], p["allowed_cdr3_length"]),
                         ("IGHV3-23", 5))

    def test_seed12345_literals(self):
        p = C.challenge_params_for_seed(12345)
        self.assertEqual((p["allowed_v"], p["allowed_cdr3_length"]),
                         ("IGHV3-64", 5))

    # 5. multi-group reaction list, seed 42 matches ledger 0006-0008
    def test_reactions_multi_group_seed42(self):
        self.assertEqual(C.allowed_reactions_for_seed(42),
                         ["rxn:2", "rxn:19", "rxn:26"])

    # 6. random-off path: single rxn
    def test_reactions_random_off_single(self):
        with mock.patch.object(T, "RANDOM_VALID_REACTION", False):
            self.assertEqual(C.allowed_reactions_for_seed(42), ["rxn:43"])

    # 7. live seed derivation
    def test_seed_from_block_hash(self):
        self.assertEqual(C.seed_from_block_hash("0xff"), 255)
        self.assertEqual(C.seed_from_block_hash("0x10"), 16)

    # 8. hash must start 0x
    def test_seed_from_block_hash_requires_0x(self):
        with self.assertRaises(ValueError):
            C.seed_from_block_hash("ff")


class TestCdr3SingleInt(unittest.TestCase):
    SEQ = CLEAN_1JTO

    def deps(self, cdr3):
        return {"chains": {C.normalize_seq(self.SEQ): vhh_stub(cdr3=cdr3)}}

    # 9. equal length passes
    def test_cdr3_length_pass_when_equal(self):
        rep = run_check(self.SEQ, allowed_cdr3_length=25, deps=self.deps("A" * 25))
        c = [c for c in rep.checks if c.name == "cdr3_length"][0]
        self.assertEqual(c.status, C.PASS)

    # 10. different length fails, != wording
    def test_cdr3_length_fail_when_different(self):
        rep = run_check(self.SEQ, allowed_cdr3_length=9, deps=self.deps("A" * 25))
        c = [c for c in rep.checks if c.name == "cdr3_length"][0]
        self.assertEqual(c.status, C.FAIL)
        self.assertIn("!=", c.detail)

    # 11. no epoch length -> honest skip, not a pass
    def test_cdr3_length_inactive_when_none(self):
        rep = run_check(self.SEQ, allowed_cdr3_length=None, deps=self.deps("A" * 9))
        c = [c for c in rep.checks if c.name == "cdr3_length"][0]
        self.assertEqual(c.status, C.SKIP)


class TestClassifyChain(unittest.TestCase):
    # 12. positive: H49=E, H50=R
    def test_classify_vhh_positive(self):
        self.assertEqual(C.classify_chain(vhh_stub()), "VHH")

    # 13. H49=Q also allowed
    def test_classify_h49Q_ok(self):
        ch = StubChain({"H49": "Q", "H50": "R", "H23": "C", "H104": "C"})
        self.assertEqual(C.classify_chain(ch), "VHH")

    # 14. negative: H49=G with H50=R
    def test_classify_h49G_h50R_fails(self):
        ch = StubChain({"H49": "G", "H50": "R"})
        self.assertEqual(C.classify_chain(ch), "not_VHH")

    # 15. negative: chain type not H
    def test_classify_not_h_chain(self):
        ch = vhh_stub()
        ch.chain_type = "L"
        self.assertEqual(C.classify_chain(ch), "not_VHH")

    # 16. negative: missing IMGT position -> KeyError caught -> not VHH
    def test_classify_missing_position(self):
        ch = StubChain({"H49": "E"})  # H50 absent
        self.assertEqual(C.classify_chain(ch), "not_VHH")


class TestSkipHonesty(unittest.TestCase):
    # 17. a skipped check is not a pass: strict passed stays False
    def test_skip_is_not_pass(self):
        rep = run_check(CLEAN_1JTO)
        self.assertIsInstance(rep.skips, list)
        self.assertNotEqual(rep.skips, [])
        self.assertEqual(rep.failures, [])
        self.assertFalse(rep.passed)

    # 18. skips never appear in failures
    def test_skip_never_in_failures(self):
        rep = run_check("A" * 120)
        for name in rep.skips:
            self.assertNotIn(name, rep.failures)

    # 19. only-skips verdict reads PASS*, never plain PASS
    def test_verdict_pass_star_when_only_skips(self):
        rep = run_check("A" * 120)
        if rep.verdict != C.FAIL:
            self.assertEqual(rep.verdict, "PASS*")


class TestChainExtraction(unittest.TestCase):
    SEQ = CLEAN_1JTO

    # 20. build failure -> FAIL, never a skip
    def test_chain_build_failure_is_fail(self):
        rep = run_check(self.SEQ, allowed_cdr3_length=9,
                        deps={"chains": {C.normalize_seq(self.SEQ): None}})
        c = [c for c in rep.checks if c.name == "chain_extraction"][0]
        self.assertEqual(c.status, C.FAIL)
        self.assertIn("chain_extraction", rep.failures)

    # 21. env without abnumber -> chain tier skips with reasons
    def test_no_abnumber_env_skips_chain_tier(self):
        with mock.patch.object(C, "abnumber_available", return_value=False):
            rep = run_check(self.SEQ)
        names = [c.name for c in rep.checks if c.status == C.SKIP]
        for expected in ("chain_extraction", "vhh_hallmarks", "cdr3_length"):
            self.assertIn(expected, names)


class TestSequenceBasics(unittest.TestCase):
    # 22. alphabet failure short-circuits before the chain tier
    def test_alphabet_fail_short_circuits(self):
        rep = run_check("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREGVAAINXB")
        names = [c.name for c in rep.checks]
        self.assertIn("alphabet", rep.failures)
        self.assertNotIn("vhh_hallmarks", names)

    # 23. length failure
    def test_length_fail(self):
        rep = run_check("A" * 10)
        self.assertIn("length", rep.failures)

    # 24. homopolymer failure
    def test_homopolymer_fail(self):
        seq = ("QAPGKEREGVAAINMGGGITYYADSVKGRFTISQDNAKNTV"
               + "A" * 14
               + "GGGITYYADSVKGRFTISQDNAKNTVYLLMNSLEPEDTAIYYC")
        rep = run_check(seq)
        self.assertIn("homopolymer", rep.failures)

    # 25. clean framework with stub chain: no failures, PASS* verdict
    def test_clean_framework_no_fails_with_stub_chain(self):
        rep = run_check(CLEAN_1JTO, allowed_cdr3_length=25,
                        deps={"chains": {C.normalize_seq(CLEAN_1JTO): vhh_stub("A" * 25)}})
        self.assertEqual(rep.failures, [])
        self.assertEqual(rep.verdict, "PASS*")


class TestPureMirrors(unittest.TestCase):
    # 26. homopolymer run mirror
    def test_max_run_length(self):
        self.assertEqual(C.max_run_length("AABBBAA"), 3)
        self.assertEqual(C.max_run_length(""), 0)
        self.assertEqual(C.max_run_length("CCCCCC"), 6)

    # 27. di-repeat mirror: GSGSGS -> 3 pairs
    def test_max_di_repeat_pairs_gsgsgs(self):
        self.assertEqual(C.max_di_repeat_pairs("GSGSGS"), 3)
        self.assertEqual(C.max_di_repeat_pairs("AAAA"), 0)

    # 28. signal peptide: 8 hydrophobics in a 12-aa window
    def test_signal_peptide_detect(self):
        self.assertTrue(C.looks_like_signal_peptide("AILMFWVAILMFW" + "GG" * 10))
        self.assertFalse(C.looks_like_signal_peptide("GSTSGSGSPEPGS" + "GG" * 10))

    # 29. normalize mirror
    def test_normalize_seq(self):
        self.assertEqual(C.normalize_seq("  acgt "), "ACGT")

    # 30. cys pair separation mirror
    def test_has_plausible_cys_pair(self):
        self.assertTrue(C.has_plausible_cys_pair("C" + "A" * 10 + "C", 5, 30))
        self.assertFalse(C.has_plausible_cys_pair("C" + "A" * 40 + "C", 5, 30))

    # 31. thresholds stay pinned to repo truth
    def test_thresholds_pinned(self):
        self.assertEqual(T.MIN_SEQUENCE_LENGTH, 90)
        self.assertEqual(T.MAX_SEQUENCE_LENGTH, 150)
        self.assertTrue(T.ENFORCE_VHH_HALLMARKS)
        self.assertEqual([len(g) for g in T.RXN_GROUPS], [14, 12, 18])
        self.assertEqual(sum(len(g) for g in T.RXN_GROUPS), T.TOTAL_REACTIONS)
        self.assertEqual((T.CDR3_LENGTH_MIN, T.CDR3_LENGTH_MAX), (5, 23))


def ns(**kw):
    base = {"file": "-", "seed": R.DEFAULT_SEED, "live_seed": None, "json": False}
    base.update(kw)
    import argparse
    return argparse.Namespace(**base)


class TestRunnerAndHarness(unittest.TestCase):
    FASTA = ">s1\nDVQLQASGGGS\n>s2\nDVQLQASGGGSVQAG\n"
    PLAIN = "DVQLQASGGGS\nDVQLQASGGGSVQAG\n"

    def tmp(self, content):
        fd, path = tempfile.mkstemp(suffix=".txt")
        with os.fdopen(fd, "w") as fh:
            fh.write(content)
        self.addCleanup(os.unlink, path)
        return path

    # 1. FASTA multi-entry
    def test_read_fasta_multi(self):
        self.assertEqual(R.read_sequences(self.tmp(self.FASTA)),
                         ["DVQLQASGGGS", "DVQLQASGGGSVQAG"])

    # 2. plain text
    def test_read_plain_text(self):
        self.assertEqual(len(R.read_sequences(self.tmp(self.PLAIN))), 2)

    # 3. normalization on read
    def test_read_normalizes_lowercase(self):
        seqs = R.read_sequences(self.tmp(">s\ndvqlqa\n"))
        self.assertEqual(seqs, ["DVQLQA"])

    # 4. epoch from --seed
    def test_epoch_from_seed(self):
        e = R.epoch_from_args(ns(seed=7))
        self.assertEqual(e["seed"], 7)
        self.assertEqual(e["allowed_v"], C.challenge_params_for_seed(7)["allowed_v"])
        self.assertEqual(e["source"], "seed")

    # 5. epoch from --live-seed 0x...
    def test_epoch_from_live_seed(self):
        e = R.epoch_from_args(ns(live_seed="0xff"))
        self.assertEqual(e["seed"], 255)
        self.assertEqual(e["source"], "live-seed")

    # 6. exit 0 when nothing fails (skips allowed)
    def test_runner_exit0_when_no_fail(self):
        out = io.StringIO()
        with mock.patch.object(C, "abnumber_available", return_value=False):
            with contextlib.redirect_stdout(out):
                rc = R.main([self.tmp(">s\n" + CLEAN_1JTO + "\n"), "--seed", "7"])
        self.assertEqual(rc, 0)

    # 7. exit 1 on any FAIL
    def test_runner_exit1_on_fail(self):
        out = io.StringIO()
        with mock.patch.object(C, "abnumber_available", return_value=False):
            with contextlib.redirect_stdout(out):
                rc = R.main([self.tmp("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREXB\n"),
                             "--seed", "7"])
        self.assertEqual(rc, 1)

    # 8. JSON payload: epoch + verdicts + any_fail
    def test_runner_json_any_fail(self):
        out = io.StringIO()
        with mock.patch.object(C, "abnumber_available", return_value=False):
            with contextlib.redirect_stdout(out):
                R.main([self.tmp("DVQLQASGGGSVQAGGSLRLSCAASGYTIGPYCMGWFRQAPGKEREXB\n"),
                        "--seed", "7", "--json"])
        payload = json.loads(out.getvalue())
        self.assertTrue(payload["any_fail"])
        self.assertIn("epoch", payload)
        self.assertEqual(payload["sequences"][0]["verdict"], C.FAIL)

    # 9. text mode prints the epoch line
    def test_runner_text_epoch_line(self):
        out = io.StringIO()
        with mock.patch.object(C, "abnumber_available", return_value=False):
            with contextlib.redirect_stdout(out):
                R.main([self.tmp(">s\n" + CLEAN_1JTO + "\n"), "--seed", "7"])
        self.assertIn("allowed_v=", out.getvalue())
        self.assertIn("cdr3_len=", out.getvalue())

    # 10. four named strategies registered
    def test_strategies_four_registered(self):
        self.assertEqual(set(S.STRATEGIES),
                         {"baseline", "rescue_h49q", "cdr3_panel", "rescue_plus_panel"})

    # 11. baseline passes the sequence through untouched
    def test_baseline_passthrough(self):
        self.assertEqual(S.baseline("ACGTAC", {"allowed_cdr3_length": 9}), ["ACGTAC"])

    # 12. rescue arm mutates IMGT H49 to Q
    def test_h49q_mutates_at_49(self):
        base = "A" * 40 + "G" + "R" + "S" * 59
        numbering = [("H", i + 1) for i in range(len(base))]
        fake = StubChain({"H49": "G", "H50": "R"}, numbering=numbering)
        with mock.patch.object(C, "build_chain", return_value=fake):
            cand = S.h49_to_q(base)[0]
        self.assertEqual(len(cand), len(base))
        self.assertEqual(cand[48], "Q")

    # 13. unbuildable chain -> base returned unchanged, never a crash
    def test_h49q_no_chain_returns_base(self):
        with mock.patch.object(C, "build_chain", return_value=None):
            self.assertEqual(S.h49_to_q("ACGTAC"), ["ACGTAC"])

    # 14. CDR3 panel pads to the epoch's allowed length
    def test_cdr3_panel_pads_to_target(self):
        base = "A" * 50 + "CAGACGT" + "S" * 50
        fake = StubChain(cdr3="CAGACGT")
        with mock.patch.object(C, "build_chain", return_value=fake):
            cand = S.cdr3_panel(base, {"allowed_cdr3_length": 10})[0]
        self.assertIn("CAGACGTGGG", cand)

    # 15. combined arm: rescue then panel, both edits present
    def test_rescue_plus_panel_combines(self):
        base = "A" * 40 + "G" + "R" + "CAGACGT" + "S" * 43
        numbering = [("H", i + 1) for i in range(len(base))]
        numbering[40], numbering[41] = ("H", 49), ("H", 50)
        fake = StubChain({"H49": "G", "H50": "R"}, cdr3="CAGACGT", numbering=numbering)
        with mock.patch.object(C, "build_chain", return_value=fake):
            cand = S.rescue_plus_panel(base, {"allowed_cdr3_length": 10})[0]
        self.assertEqual(cand[40], "Q")
        self.assertEqual(cand[41], "R")
        self.assertIn("CAGACGTGGG", cand)


if __name__ == "__main__":
    unittest.main()
