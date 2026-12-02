#!/usr/bin/env python3
"""
Compare one sample taxpasta profile against one optional NTC taxpasta profile.

Writes one TSV with columns:
taxonomy_id, name, rank, lineage, <sample>
or with NTC: ..., <sample>_vs_<ntc>, <ntc>
"""

import argparse
import re
import pandas as pd

META_COLS = ["taxonomy_id", "name", "rank", "lineage"]
ID_COLS = ["taxonomy_id", "name"]
REQ_COLS = {"taxonomy_id", "name"}


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Flag taxpasta tables against NTC tables.")
    p.add_argument("--sample-taxpasta", required=True, help="Taxpasta TSV containing sample columns.")
    p.add_argument("--sample-name", required=True, help="Sample column name to select.")
    p.add_argument("--ntc-taxpasta", help="Optional NTC taxpasta TSV.")
    p.add_argument("--ntc-name", help="Optional NTC column name to select.")
    p.add_argument("--output", required=True, help="Output TSV file path.")
    args = p.parse_args(argv)

    if bool(args.ntc_taxpasta) != bool(args.ntc_name):
        p.error("--ntc-taxpasta and --ntc-name must be provided together.")

    return args


def load_taxpasta_file(path: str) -> pd.DataFrame:
    """Load a taxpasta TSV and normalize metadata and profile columns.

    Required metadata columns are taxonomy_id and name. Missing rank and
    lineage columns are added as empty strings, and profile columns are
    converted to integer read counts.
    """
    df = pd.read_csv(path, sep="\t")

    if missing := REQ_COLS - set(df.columns):
        raise ValueError(f"'{path}' missing required columns: {', '.join(sorted(missing))}")

    profile_cols = [c for c in df.columns if c not in META_COLS]
    if not profile_cols:
        raise ValueError(f"'{path}' has no profile columns.")

    df = df[META_COLS + profile_cols].copy()
    df[["rank", "lineage"]] = df[["rank", "lineage"]].fillna("")
    df[profile_cols] = df[profile_cols].apply(pd.to_numeric, errors="coerce").fillna(0).astype(int)
    return df


def compare_counts(sample_reads_count: int, ntc_reads_count: int) -> str:
    """Compare sample and NTC read counts and return the matching flag.

    Flags:
    in_sample: reads are present only in the sample.
    in_NTC: reads are present only in the NTC.
    > NTC: sample read count is higher than NTC.
    < NTC: sample read count is lower than NTC.
    equal: sample and NTC read counts are equal.
    """

    if sample_reads_count > 0 and ntc_reads_count == 0:
        return "in_sample"
    if sample_reads_count == 0 and ntc_reads_count > 0:
        return "in_NTC"
    if sample_reads_count > ntc_reads_count:
        return "> NTC"
    if sample_reads_count < ntc_reads_count:
        return "< NTC"
    return "equal"


def find_profile_column(df: pd.DataFrame, name: str, path: str) -> str:
    """Find the sample/NTC profile column.

    Prefer an exact match, otherwise accept a unique shortest match with a
    dot, underscore, or hyphen suffix.
    """
    profile_cols = [c for c in df.columns if c not in META_COLS]
    if name in profile_cols:
        return name

    pattern = re.compile(rf"^{re.escape(name)}(?:[._-].*)?$")
    matches = sorted([c for c in profile_cols if pattern.match(c)], key=len)

    if not matches:
        raise ValueError(
            f"No column matching '{name}' in '{path}'. Available: {', '.join(profile_cols)}"
        )

    # Return the unique shortest match, otherwise raise
    shortest = [c for c in matches if len(c) == len(matches[0])]
    if len(shortest) == 1:
        return shortest[0]

    raise ValueError(f"Ambiguous columns for '{name}' in '{path}': {', '.join(matches)}")


def build_output(
    sample_df: pd.DataFrame,
    sample_col: str,
    sample_label: str,
    ntc_df: pd.DataFrame | None = None,
    ntc_col: str | None = None,
    ntc_label: str | None = None,
) -> pd.DataFrame:
    """Build the flagged taxpasta output table for one sample.

    Without an NTC table, keep sample rows with reads. With an NTC table, merge
    sample and NTC rows, keep rows present in either table, and add the
    sample-vs-NTC comparison flag.
    """
    base = sample_df[META_COLS + [sample_col]].copy()

    if ntc_df is None or ntc_col is None or ntc_label is None:
        out = base.loc[base[sample_col] > 0].rename(columns={sample_col: sample_label})
        return out[META_COLS + [sample_label]]

    ntc_slice = ntc_df[META_COLS + [ntc_col]].rename(columns={ntc_col: ntc_label})
    # Merge on the identifying columns only (taxonomy_id, name). rank/lineage
    # are metadata that can differ slightly between the sample and NTC files
    # for the same taxon (e.g. inconsistent NaN handling or classifier
    # metadata); merging on them too would silently split one taxon into two
    # rows instead of comparing read counts.
    merged = base.merge(ntc_slice, on=ID_COLS, how="outer", suffixes=("", "_ntc"))
    merged[sample_col] = merged[sample_col].fillna(0).astype(int)
    merged[ntc_label] = merged[ntc_label].fillna(0).astype(int)
    # Resolve rank/lineage by coalescing: prefer the sample's value, falling
    # back to the NTC's value when the sample is missing it.
    for col in ("rank", "lineage"):
        merged[col] = merged[col].where(merged[col].fillna("") != "", merged[f"{col}_ntc"])
        merged = merged.drop(columns=[f"{col}_ntc"])
    merged[["rank", "lineage"]] = merged[["rank", "lineage"]].fillna("")

    merged = merged.loc[(merged[sample_col] > 0) | (merged[ntc_label] > 0)].copy()
    cmp_label = f"{sample_label}_vs_NTC"
    merged[cmp_label] = [
        compare_counts(sample_reads_count, ntc_reads_count)
        for sample_reads_count, ntc_reads_count in zip(merged[sample_col], merged[ntc_label])
    ]
    merged = merged.rename(columns={sample_col: sample_label})

    return merged[META_COLS + [sample_label, cmp_label, ntc_label]]


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)

    sample_df = load_taxpasta_file(args.sample_taxpasta)
    sample_col = find_profile_column(sample_df, args.sample_name, args.sample_taxpasta)

    ntc_df, ntc_col = None, None
    if args.ntc_taxpasta and args.ntc_name:
        ntc_df = load_taxpasta_file(args.ntc_taxpasta)
        ntc_col = find_profile_column(ntc_df, args.ntc_name, args.ntc_taxpasta)

    output_df = build_output(sample_df, sample_col, args.sample_name, ntc_df, ntc_col, args.ntc_name)
    output_df.to_csv(args.output, sep="\t", index=False)

if __name__ == "__main__":
    main()
