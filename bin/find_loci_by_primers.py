#!/usr/bin/env python3

import sys
from argparse import ArgumentParser
from csv import reader, writer

LOCUS_NAME = "locus_name"
FORWARD = "forward"
REVERSE = "reverse"
EXPECTED_SIZE = "expected_size"

FIELDNAMES = [LOCUS_NAME, FORWARD, REVERSE, EXPECTED_SIZE]

COMPLEMENT = str.maketrans("ACGTURYSWKMBDHVN", "TGCAAYRSWMKVHDBN")

IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
}


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


class EmptyFastaRecordError(Exception):
    pass

    def __init__(self, msg: str):
        super().__init__(msg)



def read_first_fasta_record(fasta: str) -> tuple[str, str]:
    """Return (name, sequence) of the first record, warning about any others.

    Only the first record is used because EXTRACT_BAM_INTERVAL derives its
    region from the first @SQ line of the bam header. Coordinates have to be
    relative to that same contig or the extraction slices the wrong place.
    """
    name = None
    chunks: list[str] = []
    extra = 0

    with open(fasta, "r") as inf:
        for line in inf:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    extra += 1
                    continue
                name = line[1:].split()[0]
                continue
            if name is not None and extra == 0:
                chunks.append(line.upper())

    if name is None:
        raise ValueError(f"no FASTA records found in {fasta}")

    if extra:
        print(
            f"WARNING: {fasta} holds {extra + 1} records; only '{name}' is searched",
            file=sys.stderr,
        )

    sequence = "".join(chunks)
    if not sequence:
        raise EmptyFastaRecordError(f"FASTA record '{name}' in {fasta} is empty")

    return name, sequence


def read_primers(primers_csv: str) -> list[dict]:
    loci = []

    with open(primers_csv, "r") as inf:
        for row in reader(inf):
            if not row or row[0].startswith("#"):
                continue
            if len(row) < len(FIELDNAMES):
                raise ValueError(
                    f"expected {len(FIELDNAMES)} columns ({','.join(FIELDNAMES)}) in {primers_csv}, got: {row}"
                )

            locus = dict(zip(FIELDNAMES, row))
            locus[FORWARD] = locus[FORWARD].strip().upper()
            locus[REVERSE] = locus[REVERSE].strip().upper()
            locus[LOCUS_NAME] = locus[LOCUS_NAME].strip()
            locus[EXPECTED_SIZE] = int(locus[EXPECTED_SIZE])
            loci.append(locus)

    if not loci:
        raise ValueError(f"no primer rows found in {primers_csv}")

    return loci


def find_primer(primer: str, sequence: str, max_mismatch: int) -> list[tuple[int, int]]:
    """Return [(0-based offset, mismatch count)] for every acceptable match."""
    hits = []
    plen = len(primer)

    for offset in range(len(sequence) - plen + 1):
        mismatches = 0
        for pbase, sbase in zip(primer, sequence[offset : offset + plen]):
            if pbase not in IUPAC.get(sbase, ""):
                mismatches += 1
                if mismatches > max_mismatch:
                    break
        else:
            hits.append((offset, mismatches))

    return hits


def locate_locus(
    locus: dict, sequence: str, max_mismatch: int, size_tolerance: int
) -> dict:
    """Pair up primer hits into the single best amplicon for this locus."""
    name = locus[LOCUS_NAME]
    expected = locus[EXPECTED_SIZE]

    forward = locus[FORWARD]
    reverse_rc = reverse_complement(locus[REVERSE])

    # the consensus inherits the orientation of the reference it was built
    # from, which is normally the same as the primer design. the flipped
    # assignment is tried too so an inverted consensus still resolves.
    orientations = [
        ("+", forward, reverse_rc),
        ("-", locus[REVERSE], reverse_complement(forward)),
    ]

    candidates = []

    for strand, left_primer, right_primer in orientations:
        left_hits = find_primer(left_primer, sequence, max_mismatch)
        right_hits = find_primer(right_primer, sequence, max_mismatch)

        for left_offset, left_mm in left_hits:
            for right_offset, right_mm in right_hits:
                start = left_offset + 1
                end = right_offset + len(right_primer)

                if end <= start:
                    continue

                size = end - start + 1
                if abs(size - expected) > size_tolerance:
                    continue

                candidates.append(
                    {
                        "strand": strand,
                        "start": start,
                        "end": end,
                        "size": size,
                        "left_mm": left_mm,
                        "right_mm": right_mm,
                        "total_mm": left_mm + right_mm,
                        "size_delta": abs(size - expected),
                    }
                )

    if not candidates:
        return {"locus": name, "status": "not_found", "expected": expected}

    candidates.sort(key=lambda c: (c["total_mm"], c["size_delta"]))
    best = candidates[0]

    # a genuine tie means we cannot tell the sites apart; emitting a coin-flip
    # interval is worse than emitting nothing.
    if len(candidates) > 1:
        runner_up = candidates[1]
        if (best["total_mm"], best["size_delta"]) == (
            runner_up["total_mm"],
            runner_up["size_delta"],
        ):
            return {
                "locus": name,
                "status": "ambiguous",
                "expected": expected,
                "n_candidates": len(candidates),
            }

    best.update({"locus": name, "status": "found", "expected": expected})
    return best


def write_report(path: str, contig: str, results: list[dict]) -> None:
    header = [
        "locus",
        "status",
        "contig",
        "strand",
        "start",
        "end",
        "observed_size",
        "expected_size",
        "fwd_mismatches",
        "rev_mismatches",
    ]

    with open(path, "w") as outf:
        out = writer(outf, delimiter="\t", lineterminator="\n")
        out.writerow(header)
        for res in results:
            out.writerow(
                [
                    res["locus"],
                    res["status"],
                    contig,
                    res.get("strand", "NA"),
                    res.get("start", "NA"),
                    res.get("end", "NA"),
                    res.get("size", "NA"),
                    res.get("expected", "NA"),
                    res.get("left_mm", "NA"),
                    res.get("right_mm", "NA"),
                ]
            )


if __name__ == "__main__":
    parser = ArgumentParser(
        description="locate loci in a consensus by fuzzy-matching their PCR primers"
    )
    parser.add_argument("-c", required=True, help="consensus fasta to search", type=str)
    parser.add_argument(
        "-p",
        required=True,
        help="csv of {LOCUS_NAME},{FORWARD},{REVERSE},{EXPECTED_SIZE}",
        type=str,
    )
    parser.add_argument("--prefix", required=True, help="prefix for output files", type=str)
    parser.add_argument(
        "--max-mismatch",
        default=1,
        help="mismatches tolerated per primer (default: 1)",
        type=int,
    )
    parser.add_argument(
        "--size-tolerance",
        default=30,
        help="allowed deviation from the expected amplicon size (default: 30)",
        type=int,
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="fail if any locus cannot be located, instead of skipping it",
    )

    args = parser.parse_args()

    try:
        contig, sequence = read_first_fasta_record(args.c)
    except EmptyFastaRecordError as e:
        print(e)
        exit(0)

    loci = read_primers(args.p)

    print(f"searching '{contig}' ({len(sequence)} bp) for {len(loci)} loci")

    results = [
        locate_locus(locus, sequence, args.max_mismatch, args.size_tolerance)
        for locus in loci
    ]

    found = [res for res in results if res["status"] == "found"]
    missing = [res for res in results if res["status"] != "found"]

    for res in missing:
        print(
            f"WARNING: could not locate locus {res['locus']} ({res['status']}) in '{contig}'",
            file=sys.stderr,
        )

    for res in found:
        print(
            f"{res['locus']}: {res['start']}-{res['end']} ({res['size']} bp, "
            f"expected {res['expected']}, strand {res['strand']}, "
            f"mismatches {res['left_mm']}/{res['right_mm']})"
        )

    coords_path = f"{args.prefix}_loci.csv"
    with open(coords_path, "w") as outf:
        out = writer(outf, lineterminator="\n")
        for res in found:
            out.writerow([res["locus"], res["start"], res["end"]])

    write_report(f"{args.prefix}_loci_report.tsv", contig, results)

    if missing and args.strict:
        raise SystemExit(
            f"{len(missing)} of {len(loci)} loci could not be located and --strict was set"
        )

    if not found:
        print(
            f"WARNING: no loci located in '{contig}'; {coords_path} is empty",
            file=sys.stderr,
        )
