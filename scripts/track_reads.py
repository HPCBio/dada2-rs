#!/usr/bin/env python3
"""Summarize per-sample read counts across dada2-rs pipeline steps.

Reads a combination of JSON outputs and emits a TSV with one row per sample.

Inputs
------
-f | --filter-and-trim   one or more filter-and-trim JSONs (one per sample)
-r | --derep             one or more derep JSONs (one per sample; forward reads
                         for paired-end runs)
     --derep-rev         reverse-read derep JSONs (paired-end only)
-d | --dada              one (single-end) or two (paired-end: R1, R2) make-sequence-table
                         JSONs built from the per-sample dada / dada-pooled outputs
-m | --merge-pairs       a single merge-pairs JSON (paired-end only)
-s | --seqtab            the final sequence table after remove-bimera-denovo

Output columns are emitted only when the corresponding input was supplied.
For paired-end runs (two --dada files) the denoised columns are split into
`denoisedF` and `denoisedR`; for single-end runs there is one `denoised`
column.  When the --dada tables were built from `dada-pseudo` output,
`denoised_r1` (or `denoisedF_r1`, `denoisedR_r1`) gives round 1's reads,
before priors, beside round 2's.  The derep columns split the same way (`uniquesF`, `uniquesR`, ...)
when --derep-rev is given.  Samples present in some steps but not others get 0
in the missing columns.

Derep columns: `uniques` (unique sequences), `singletons` (uniques seen once),
`unique_frac` (uniques / reads in the derep JSON) and `singleton_frac`
(singletons / uniques).  A high unique fraction makes `dada-pooled` costly; the
singleton fraction is a cheap diversity proxy.  Counting singletons reads each
derep JSON whole, so large derep files are slow to load.
"""

from __future__ import annotations

import argparse
import gzip
import io
import json
import sys
from pathlib import Path
from typing import Any


def _open_json(path: Path) -> Any:
    """Read a JSON file, transparently handling .gz."""
    if path.suffix == ".gz":
        with gzip.open(path, "rb") as raw:
            return json.load(io.TextIOWrapper(raw, encoding="utf-8"))
    with path.open("r", encoding="utf-8") as fh:
        return json.load(fh)


def _unwrap(doc: Any, expected_types: set[str]) -> dict:
    """Check the producing subcommand and return the payload.

    Outputs are flat objects tagged with `dada2_rs_command`; the older
    {type, data} envelope is still accepted.
    """
    if isinstance(doc, dict) and "dada2_rs_command" in doc:
        if doc["dada2_rs_command"] not in expected_types:
            raise ValueError(
                f"unexpected JSON from '{doc['dada2_rs_command']}'; "
                f"expected one of {sorted(expected_types)}"
            )
        return doc
    if isinstance(doc, dict) and "type" in doc and "data" in doc:
        if doc["type"] not in expected_types:
            raise ValueError(
                f"unexpected JSON type '{doc['type']}'; expected one of {sorted(expected_types)}"
            )
        return doc["data"]
    return doc


def _load(path: Path, expected_types: set[str]) -> dict:
    """Read a JSON output and check which subcommand wrote it."""
    try:
        return _unwrap(_open_json(path), expected_types)
    except ValueError as e:
        raise ValueError(f"{path}: {e}") from None


def load_filter_trim(paths: list[Path], counts: dict[str, dict[str, int]]) -> None:
    for p in paths:
        data = _load(p, {"filter-and-trim"})
        sample = data["sample"]
        row = counts.setdefault(sample, {})
        row["input"] = int(data.get("reads_in", 0))
        row["filtered"] = int(data.get("reads_out", 0))


DEREP_COLS = ("uniques", "singletons", "unique_frac", "singleton_frac")


def load_derep(paths: list[Path], counts: dict[str, dict[str, Any]], suffix: str) -> None:
    """Add unique and singleton counts from per-sample derep JSONs."""
    seen: set[str] = set()
    for p in paths:
        # `sample` writes the same per-sample layout as `derep`.
        data = _load(p, {"derep", "sample"})
        sample = data["sample"]
        if sample in seen:
            raise SystemExit(
                f"sample '{sample}' appears twice in one derep list ({p}); "
                "pass reverse-read derep JSONs with --derep-rev"
            )
        seen.add(sample)
        reads = int(data.get("total_reads", 0))
        uniques = int(data.get("unique_sequences", 0))
        singletons = sum(1 for u in data.get("uniques", []) if u.get("count") == 1)
        row = counts.setdefault(sample, {})
        row["uniques" + suffix] = uniques
        row["singletons" + suffix] = singletons
        row["unique_frac" + suffix] = f"{uniques / reads:.4f}" if reads else "NA"
        row["singleton_frac" + suffix] = f"{singletons / uniques:.4f}" if uniques else "NA"


def _load_seqtab(path: Path) -> dict:
    """Read a sequence-table JSON (any table-producing subcommand)."""
    return _load(
        path,
        {
            "make-sequence-table",
            "remove-bimera-denovo",
            "merge-sequence-tables",
            "collapse-no-mismatch",
        },
    )


def _rowsums(data: dict) -> dict[str, int]:
    """{sample: row-sum} for a sequence table."""
    out: dict[str, int] = {}
    for sample, row_counts in zip(data.get("samples", []), data.get("counts", [])):
        out[sample] = int(sum(row_counts))
    return out


def _round1_reads(data: dict) -> dict[str, int]:
    """{sample: round-1 reads} from a table built from `dada-pseudo` output,
    read from each sample's `sample_provenance` entries; empty otherwise."""
    out: dict[str, int] = {}
    for sample, entries in zip(data.get("samples", []), data.get("sample_provenance") or []):
        r1 = [e["round1"]["total_reads"] for e in entries if "round1" in e]
        if r1:
            out[sample] = int(sum(r1))
    return out


def load_dada_seqtabs(
    paths: list[Path], counts: dict[str, dict[str, int]]
) -> tuple[bool, bool]:
    """Populate denoised counts from one or two sequence-table JSONs.

    Returns (paired, round1): paired when two paths were supplied, round1 when
    the tables carry `dada-pseudo` round-1 reads.
    """
    if not paths:
        return False, False
    if len(paths) > 2:
        raise SystemExit("--dada accepts at most 2 sequence-table JSONs (R1, R2)")

    paired = len(paths) == 2
    round1 = False
    for idx, p in enumerate(paths):
        data = _load_seqtab(p)
        col = ("denoisedF", "denoisedR")[idx] if paired else "denoised"
        for sample, n in _rowsums(data).items():
            counts.setdefault(sample, {})[col] = n
        for sample, n in _round1_reads(data).items():
            counts.setdefault(sample, {})[col + "_r1"] = n
            round1 = True
    return paired, round1


def load_merge_pairs(path: Path | None, counts: dict[str, dict[str, int]]) -> None:
    if path is None:
        return
    data = _load(path, {"merge-pairs"})
    for entry in data.get("samples", []):
        sample = entry["sample"]
        row = counts.setdefault(sample, {})
        row["merged"] = int(entry.get("accepted_pairs", 0))


def load_seqtab(
    path: Path | None, counts: dict[str, dict[str, int]], label: None
) -> None:
    if path is None or label is None:
        return
    for sample, n in _rowsums(_load_seqtab(path)).items():
        counts.setdefault(sample, {})[label] = n


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Summarize per-sample read counts across dada2-rs steps.",
    )
    ap.add_argument(
        "-f",
        "--filter-and-trim",
        nargs="+",
        type=Path,
        default=[],
        metavar="JSON",
        help="One or more filter-and-trim output JSONs (one per sample).",
    )
    ap.add_argument(
        "-r",
        "--derep",
        nargs="+",
        type=Path,
        default=[],
        metavar="JSON",
        help="One or more derep JSONs, one per sample (forward reads if paired).",
    )
    ap.add_argument(
        "--derep-rev",
        nargs="+",
        type=Path,
        default=[],
        metavar="JSON",
        help="Reverse-read derep JSONs, one per sample (paired-end only).",
    )
    ap.add_argument(
        "-d",
        "--dada",
        nargs="+",
        type=Path,
        default=[],
        metavar="JSON",
        help="One (single-end) or two (paired-end: R1 R2) make-sequence-table JSONs "
        "built from the dada / dada-pooled per-sample outputs.",
    )
    ap.add_argument(
        "-m",
        "--merge-pairs",
        type=Path,
        default=None,
        metavar="JSON",
        help="merge-pairs output JSON (paired-end only).  Omit for single-end runs.",
    )
    ap.add_argument(
        "-l",
        "--length-filtered",
        type=Path,
        default=None,
        metavar="JSON",
        help="Optional sequence-table JSON filtering input by ASV length.",
    )
    ap.add_argument(
        "-s",
        "--seqtab",
        type=Path,
        default=None,
        metavar="JSON",
        help="Final sequence-table JSON after remove-bimera-denovo.",
    )
    ap.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Write TSV to this file instead of stdout.",
    )
    args = ap.parse_args(argv)

    if args.derep_rev and not args.derep:
        ap.error("--derep-rev needs --derep for the forward reads")

    if not (
        args.filter_and_trim
        or args.derep
        or args.dada
        or args.merge_pairs
        or args.seqtab
        or args.length_filtered
    ):
        ap.error(
            "supply at least one of --filter-and-trim / --derep / --dada / --merge-pairs / --seqtab / --length-filtered"
        )

    if args.merge_pairs is not None and len(args.dada) < 2:
        ap.error(
            "--merge-pairs is only meaningful with paired-end --dada (two seq tables)"
        )

    derep_paired = bool(args.derep_rev)
    counts: dict[str, dict[str, Any]] = {}
    try:
        load_filter_trim(args.filter_and_trim, counts)
        load_derep(args.derep, counts, "F" if derep_paired else "")
        load_derep(args.derep_rev, counts, "R")
        paired, round1 = load_dada_seqtabs(args.dada, counts)
        load_merge_pairs(args.merge_pairs, counts)
        load_seqtab(args.length_filtered, counts, "prefiltered")
        load_seqtab(args.seqtab, counts, "nochim")
    except ValueError as e:
        ap.error(str(e))

    cols: list[str] = []
    if args.filter_and_trim:
        cols += ["input", "filtered"]
    if args.derep:
        if derep_paired:
            cols += [c + "F" for c in DEREP_COLS] + [c + "R" for c in DEREP_COLS]
        else:
            cols += list(DEREP_COLS)
    if args.dada:
        denoised = ["denoisedF", "denoisedR"] if paired else ["denoised"]
        if round1:
            cols += [c + "_r1" for c in denoised]
        cols += denoised
    if args.merge_pairs is not None:
        cols += ["merged"]
    if args.length_filtered is not None:
        cols += ["prefiltered"]
    if args.seqtab is not None:
        cols += ["nochim"]

    out: io.TextIOBase
    if args.output is None:
        out = sys.stdout
    else:
        out = args.output.open("w", encoding="utf-8")

    try:
        out.write("sample\t" + "\t".join(cols) + "\n")
        for sample in sorted(counts):
            row = counts[sample]
            vals = [str(row.get(c, 0)) for c in cols]
            out.write(sample + "\t" + "\t".join(vals) + "\n")
    finally:
        if out is not sys.stdout:
            out.close()

    return 0


if __name__ == "__main__":
    sys.exit(main())
