"""Count KEGG orthologs (KOs) per read pair from hmmscan hits on read fragments.

Arm B of the read-vs-assembly annotation comparison. Input is the raw hmmscan
``--tblout`` of protein fragments predicted from reads (one file per chunk).
KOfam cutoffs are applied by ``parse_kegg`` from merge_gene_annotations.py, so
the acceptance rule is the same as for MAGs.

Fragment names must look like ``<pair>.m<mate>_<start>_<end>_<strand>``, i.e.
the reads were written to FASTA as ``<pair>.m1`` / ``<pair>.m2`` and
FragGeneScan appended ``_start_end_strand``.

Counting rules:
  * each fragment is assigned its best accepted KO (highest rank_score);
  * a read pair counts once per KO, however many fragments or mates hit it.
"""

import argparse
import re
import sys
from collections import Counter
from pathlib import Path

FRAGMENT_PATTERN = re.compile(r"^(?P<pair>.+)\.m(?P<mate>[12])_\d+_\d+_[+-]$")


def parse_fragment_id(name):
    """Return (pair, mate) from a fragment name; raise ValueError if malformed."""
    match = FRAGMENT_PATTERN.match(str(name))
    if not match:
        raise ValueError(
            f"Fragment name {name!r} does not match <pair>.m<1|2>_<start>_<end>_<strand>"
        )
    return match.group("pair"), int(match.group("mate"))


def tally_chunk(fragment_kos, pair_kos):
    """Fold one chunk of fragment assignments into the running pair/KO set.

    fragment_kos: dict fragment -> list of accepted KOs, best first.
    pair_kos: set of (pair, ko) updated in place.
    Returns (fragments_with_ko, fragments_ambiguous) for this chunk.
    """
    ambiguous = 0
    for fragment, kos in fragment_kos.items():
        if not kos:
            continue
        pair, _mate = parse_fragment_id(fragment)
        pair_kos.add((pair, kos[0]))
        if len(set(kos)) > 1:
            ambiguous += 1
    return sum(1 for kos in fragment_kos.values() if kos), ambiguous


def count_pairs_per_ko(pair_kos):
    return Counter(ko for _pair, ko in pair_kos)


def build_tables(pair_kos, sample, total_pairs, total_fragments, fragments_with_ko, fragments_ambiguous):
    counts = count_pairs_per_ko(pair_kos)
    rows = [
        (ko, n, (n / total_pairs * 1e6) if total_pairs else float("nan"))
        for ko, n in sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    ]
    pairs_with_ko = len({pair for pair, _ko in pair_kos})
    summary = [
        ("sample", sample),
        ("total_pairs", total_pairs),
        ("total_fragments", total_fragments),
        ("fragments_with_ko", fragments_with_ko),
        ("fragments_with_ko_fraction", fragments_with_ko / total_fragments if total_fragments else float("nan")),
        ("fragments_ambiguous", fragments_ambiguous),
        ("pairs_with_ko", pairs_with_ko),
        ("pairs_with_ko_fraction", pairs_with_ko / total_pairs if total_pairs else float("nan")),
        ("kos_detected", len(counts)),
    ]
    return rows, summary


def accepted_kos_per_fragment(tblout, kolist, evalue_threshold):
    """Run parse_kegg (KOfam cutoffs) on one raw hmmscan table."""
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import merge_gene_annotations as merge

    hits = merge.parse_kegg(tblout, "", kolist, evalue_threshold)
    fragment_kos = {}
    if hits.empty:
        return fragment_kos
    hits = hits.sort_values(["gene", "hit_rank"], kind="stable")
    for gene, ko in zip(hits["gene"].astype(str), hits["annotation_id"].astype(str)):
        fragment_kos.setdefault(gene, []).append(ko)
    return fragment_kos


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tblout", nargs="+", required=True, help="hmmscan --tblout files (one per chunk)")
    parser.add_argument("--ko-list", required=True, help="KOfam ko_list.tsv with per-KO score cutoffs")
    parser.add_argument("--sample", required=True)
    parser.add_argument("--total-pairs", type=int, required=True, help="read pairs in the sample")
    parser.add_argument("--total-fragments", type=int, required=True, help="predicted protein fragments in the sample")
    parser.add_argument("--evalue-threshold", type=float, default=1e-10, help="fallback for KOs without a cutoff")
    parser.add_argument("--out-counts", required=True)
    parser.add_argument("--out-summary", required=True)
    args = parser.parse_args()

    pair_kos = set()
    fragments_with_ko = 0
    fragments_ambiguous = 0
    for tblout in args.tblout:
        fragment_kos = accepted_kos_per_fragment(tblout, args.ko_list, args.evalue_threshold)
        with_ko, ambiguous = tally_chunk(fragment_kos, pair_kos)
        fragments_with_ko += with_ko
        fragments_ambiguous += ambiguous

    rows, summary = build_tables(
        pair_kos, args.sample, args.total_pairs, args.total_fragments,
        fragments_with_ko, fragments_ambiguous,
    )
    with open(args.out_counts, "w") as handle:
        handle.write("ko\tpairs\tpairs_per_million\n")
        for ko, n, cpm in rows:
            handle.write(f"{ko}\t{n}\t{cpm:.4f}\n")
    with open(args.out_summary, "w") as handle:
        handle.write("metric\tvalue\n")
        for key, value in summary:
            handle.write(f"{key}\t{value}\n")


if __name__ == "__main__":
    main()
