#!/usr/bin/env python
"""Unit tests for bin/extractdiamondreads.py.

Run with: python3 -m unittest bin/tests/test_extractdiamondreads.py -v
(from the repository root), or `python3 -m unittest discover -s bin/tests`.

Only uses the Python standard library so it can run without any extra
dependencies (no pytest/nf-test coverage exists for the bin/ scripts yet).
"""

import os
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import extractdiamondreads  # noqa: E402


class ExtractReadsByTaxidTest(unittest.TestCase):
    def setUp(self):
        self.tmpdir = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmpdir.cleanup)
        self.prefix = os.path.join(self.tmpdir.name, "out")

    def _write_tsv(self, content):
        tsv_path = os.path.join(self.tmpdir.name, "input.tsv")
        with open(tsv_path, "w") as handle:
            handle.write(content)
        return tsv_path

    def _read_ids(self):
        with open(f"{self.prefix}_readID.txt") as handle:
            return handle.read().splitlines()

    @patch("extractdiamondreads.subprocess.run")
    def test_well_formed_lines_are_extracted(self, mock_run):
        tsv_path = self._write_tsv(
            "read1\t9606\t0.001\n"
            "read2\t1234\t0.0001\n"
            "read3\t9606\t0.5\n"
        )

        extractdiamondreads.extract_reads_by_taxid(
            tsv_path=tsv_path,
            taxid="9606",
            evalue=0.01,
            fastq_paths=["dummy.fastq"],
            single_end=True,
            prefix=self.prefix,
        )

        self.assertEqual(self._read_ids(), ["read1"])
        mock_run.assert_called_once()

    @patch("extractdiamondreads.subprocess.run")
    def test_blank_lines_are_skipped(self, mock_run):
        tsv_path = self._write_tsv(
            "read1\t9606\t0.001\n"
            "\n"
            "   \n"
            "read2\t9606\t0.002\n"
        )

        extractdiamondreads.extract_reads_by_taxid(
            tsv_path=tsv_path,
            taxid="9606",
            evalue=0.01,
            fastq_paths=["dummy.fastq"],
            single_end=True,
            prefix=self.prefix,
        )

        self.assertEqual(self._read_ids(), ["read1", "read2"])

    def test_short_line_exits_with_error(self):
        tsv_path = self._write_tsv(
            "read1\t9606\t0.001\n"
            "read2\t9606\n"  # missing evalue field
        )

        with self.assertLogs("extractdiamondreads", level="ERROR") as log_ctx:
            with self.assertRaises(SystemExit) as exit_ctx:
                extractdiamondreads.extract_reads_by_taxid(
                    tsv_path=tsv_path,
                    taxid="9606",
                    evalue=0.01,
                    fastq_paths=["dummy.fastq"],
                    single_end=True,
                    prefix=self.prefix,
                )

        self.assertEqual(exit_ctx.exception.code, 1)
        self.assertTrue(any("line 2" in message for message in log_ctx.output))

    def test_malformed_evalue_exits_with_error(self):
        tsv_path = self._write_tsv(
            "read1\t9606\t0.001\n"
            "read2\t9606\tnot_a_number\n"
        )

        with self.assertLogs("extractdiamondreads", level="ERROR") as log_ctx:
            with self.assertRaises(SystemExit) as exit_ctx:
                extractdiamondreads.extract_reads_by_taxid(
                    tsv_path=tsv_path,
                    taxid="9606",
                    evalue=0.01,
                    fastq_paths=["dummy.fastq"],
                    single_end=True,
                    prefix=self.prefix,
                )

        self.assertEqual(exit_ctx.exception.code, 1)
        self.assertTrue(any("line 2" in message for message in log_ctx.output))


if __name__ == "__main__":
    unittest.main()
