from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "drakkar" / "workflow" / "scripts" / "count_read_kos.py"


def load_module():
    spec = importlib.util.spec_from_file_location("count_read_kos", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def tblout_line(ko, fragment, evalue, score):
    # hmmscan --tblout: target (KO model), accession, query (fragment), accession,
    # full-seq E, score, bias, best-domain E, score, bias, exp, reg, clu, ov,
    # env, dom, rep, inc, description
    return (
        f"{ko:<12} - {fragment:<30} - {evalue:>8} {score:>6} 0.0 {evalue:>8} {score:>6} 0.0 "
        "1.0 1 0 0 1 1 1 0 desc\n"
    )


TBLOUT_HEADER = (
    "# --- full sequence ---- --- best 1 domain ---- --- domain number estimation ----\n"
    "# target name accession query name accession E-value score bias E-value score bias exp reg clu ov env dom rep inc description of target\n"
    "#------------------- ---------- -------------------- ---------- --------- ------ ----- --------- ------ ----- --- --- --- --- --- --- --- --- ---------------------\n"
)
TBLOUT_FOOTER = "#\n# Program:         hmmscan\n# Query file:      frags.faa\n# [ok]\n"

KO_LIST = (
    "knum\tthreshold\tscore_type\tprofile_type\tF-measure\tnseq\tnseq_used\talen\tmlen\teff_nseq\tre/pos\tdefinition\n"
    "K00001\t50.0\tfull\tall\t0.9\t10\t10\t300\t300\t5\t0.5\talcohol dehydrogenase\n"
    "K00002\t100.0\tfull\tall\t0.9\t10\t10\t300\t300\t5\t0.5\tother\n"
)


class FragmentIdTests(unittest.TestCase):
    def test_pair_and_mate_from_fragment_name(self) -> None:
        module = load_module()
        self.assertEqual(module.parse_fragment_id("ERR16097945.2.m1_12_110_+"), ("ERR16097945.2", 1))
        self.assertEqual(module.parse_fragment_id("ERR16097945.2.m2_1_90_-"), ("ERR16097945.2", 2))

    def test_underscores_in_read_name_are_kept(self) -> None:
        module = load_module()
        self.assertEqual(module.parse_fragment_id("a_b_c.m2_5_50_+"), ("a_b_c", 2))

    def test_malformed_name_is_rejected(self) -> None:
        module = load_module()
        with self.assertRaises(ValueError):
            module.parse_fragment_id("ERR16097945.2_12_110_+")


class CountingTests(unittest.TestCase):
    def test_both_mates_same_ko_count_the_pair_once(self) -> None:
        module = load_module()
        pair_kos = set()
        module.tally_chunk(
            {"p1.m1_1_90_+": ["K00001"], "p1.m2_1_90_-": ["K00001"]}, pair_kos
        )
        self.assertEqual(module.count_pairs_per_ko(pair_kos), {"K00001": 1})

    def test_one_mate_hit_counts_once(self) -> None:
        module = load_module()
        pair_kos = set()
        module.tally_chunk({"p1.m1_1_90_+": ["K00001"], "p1.m2_1_90_-": []}, pair_kos)
        self.assertEqual(module.count_pairs_per_ko(pair_kos), {"K00001": 1})

    def test_mates_with_different_kos_count_both(self) -> None:
        module = load_module()
        pair_kos = set()
        module.tally_chunk({"p1.m1_1_90_+": ["K00001"], "p1.m2_1_90_-": ["K00002"]}, pair_kos)
        self.assertEqual(module.count_pairs_per_ko(pair_kos), {"K00001": 1, "K00002": 1})

    def test_mates_in_different_chunks_still_count_once(self) -> None:
        module = load_module()
        pair_kos = set()
        module.tally_chunk({"p1.m1_1_90_+": ["K00001"]}, pair_kos)
        module.tally_chunk({"p1.m2_1_90_-": ["K00001"]}, pair_kos)
        self.assertEqual(module.count_pairs_per_ko(pair_kos), {"K00001": 1})

    def test_best_ko_wins_and_ambiguity_is_reported(self) -> None:
        module = load_module()
        pair_kos = set()
        with_ko, ambiguous = module.tally_chunk({"p1.m1_1_90_+": ["K00002", "K00001"]}, pair_kos)
        self.assertEqual((with_ko, ambiguous), (1, 1))
        self.assertEqual(module.count_pairs_per_ko(pair_kos), {"K00002": 1})

    def test_tables_report_cpm_and_fractions(self) -> None:
        module = load_module()
        pair_kos = {("p1", "K00001"), ("p2", "K00001"), ("p2", "K00002")}
        rows, summary = module.build_tables(pair_kos, "S1", 1000, 1500, 3, 0)
        self.assertEqual(rows[0], ("K00001", 2, 2000.0))
        info = dict(summary)
        self.assertEqual(info["pairs_with_ko"], 2)
        self.assertEqual(info["pairs_with_ko_fraction"], 0.002)
        self.assertEqual(info["kos_detected"], 2)


class KofamCutoffTests(unittest.TestCase):
    def test_parse_kegg_cutoffs_are_applied_to_fragments(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmpdir:
            tbl = Path(tmpdir) / "chunk.tsv"
            kolist = Path(tmpdir) / "ko_list.tsv"
            kolist.write_text(KO_LIST)
            tbl.write_text(
                TBLOUT_HEADER
                + tblout_line("K00001", "p1.m1_1_90_+", "1e-20", "80.0")   # passes 50
                + tblout_line("K00002", "p1.m1_1_90_+", "1e-5", "70.0")    # fails 100
                + tblout_line("K00001", "p2.m1_1_90_-", "1e-3", "30.0")    # fails 50
                + TBLOUT_FOOTER
            )
            fragment_kos = module.accepted_kos_per_fragment(str(tbl), str(kolist), 1e-10)
        self.assertEqual(fragment_kos, {"p1.m1_1_90_+": ["K00001"]})


if __name__ == "__main__":
    unittest.main()
