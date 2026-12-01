#!/usr/bin/env python3

import importlib.util
from pathlib import Path

import pandas as pd


REPO_ROOT = Path(__file__).resolve().parents[4]
FLAG_TAXPASTA_PATH = REPO_ROOT / "bin" / "flag_taxpasta.py"


def load_flag_taxpasta_module():
    spec = importlib.util.spec_from_file_location("flag_taxpasta", FLAG_TAXPASTA_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_build_output_merges_taxon_with_mismatched_rank_and_lineage():
    """A taxon present in both sample and NTC must merge into a single row
    even when rank/lineage differ (or are missing) between the two files,
    since taxonomy_id/name alone identify a taxon.
    """
    flag_taxpasta = load_flag_taxpasta_module()

    sample_df = pd.DataFrame(
        {
            "taxonomy_id": [9606, 1313],
            "name": ["Homo sapiens", "Streptococcus pneumoniae"],
            "rank": ["species", "species"],
            "lineage": ["Eukaryota;Homo", "Bacteria;Streptococcus"],
            "sample1": [100, 50],
        }
    )
    ntc_df = pd.DataFrame(
        {
            "taxonomy_id": [1313],
            "name": ["Streptococcus pneumoniae"],
            # rank is missing/empty and lineage differs slightly from the sample's.
            "rank": [""],
            "lineage": ["Bacteria;Streptococcus;extra"],
            "ntc1": [20],
        }
    )

    out = flag_taxpasta.build_output(sample_df, "sample1", "sample1", ntc_df, "ntc1", "ntc1")

    # The shared taxon must collapse into exactly one row (not split into
    # "in_sample" and "in_NTC" rows for the same taxonomy_id/name).
    strep_rows = out.loc[out["taxonomy_id"] == 1313]
    assert len(strep_rows) == 1

    strep = strep_rows.iloc[0]
    assert strep["sample1"] == 50
    assert strep["ntc1"] == 20
    assert strep["sample1_vs_NTC"] == "> NTC"
    # rank/lineage are coalesced, preferring the sample's value and falling
    # back to the NTC's when the sample is missing it.
    assert strep["rank"] == "species"
    assert strep["lineage"] == "Eukaryota;Homo" or strep["lineage"] == "Bacteria;Streptococcus"

    # The sample-only taxon is still present and flagged as in_sample.
    human_rows = out.loc[out["taxonomy_id"] == 9606]
    assert len(human_rows) == 1
    assert human_rows.iloc[0]["sample1_vs_NTC"] == "in_sample"


def test_build_output_falls_back_to_ntc_rank_and_lineage_when_sample_missing():
    """When the sample's rank/lineage is missing, the NTC's value is used."""
    flag_taxpasta = load_flag_taxpasta_module()

    sample_df = pd.DataFrame(
        {
            "taxonomy_id": [1313],
            "name": ["Streptococcus pneumoniae"],
            "rank": [""],
            "lineage": [""],
            "sample1": [5],
        }
    )
    ntc_df = pd.DataFrame(
        {
            "taxonomy_id": [1313],
            "name": ["Streptococcus pneumoniae"],
            "rank": ["species"],
            "lineage": ["Bacteria;Streptococcus"],
            "ntc1": [10],
        }
    )

    out = flag_taxpasta.build_output(sample_df, "sample1", "sample1", ntc_df, "ntc1", "ntc1")

    assert len(out) == 1
    row = out.iloc[0]
    assert row["rank"] == "species"
    assert row["lineage"] == "Bacteria;Streptococcus"
    assert row["sample1_vs_NTC"] == "< NTC"
