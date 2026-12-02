"""
Unit tests for the Blastp options of the expert configuration: ortholog_blast_mode (one combined Blastp or two
reciprocal ones for an ortholog pair) and blast_mask_low_complexity (SEG filter). Blastp itself is not run: the
calls are recorded.

Run with: python -m pytest unit_tests/test_blast_options.py
"""
import os
import sys
import tempfile
import unittest
from configparser import ConfigParser
from unittest import mock

# Makes the repo root importable, since this file lives one level down in unit_tests/.
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import ksrates.fc_configfile as fcConf
import ksrates.fc_wgd as fc_wgd


def configuration(expert_text=None):
    """A Configuration without reading any file, with only the expert configuration set."""
    config = fcConf.Configuration.__new__(fcConf.Configuration)
    if expert_text is None:
        config.expert_config = None
    else:
        config.expert_config = ConfigParser()
        config.expert_config.read_string(expert_text)
    return config


class ExpertFieldsTest(unittest.TestCase):

    def test_defaults_without_expert_configuration(self):
        config = configuration(None)
        self.assertEqual(config.get_ortholog_blast_mode(), "reciprocal")
        self.assertFalse(config.get_blast_mask_low_complexity())

    def test_defaults_when_the_fields_are_missing(self):
        config = configuration("[EXPERT PARAMETERS]\nmax_gene_family_size = 200\n")
        self.assertEqual(config.get_ortholog_blast_mode(), "reciprocal")
        self.assertFalse(config.get_blast_mask_low_complexity())

    def test_values_are_read(self):
        config = configuration("[EXPERT PARAMETERS]\northolog_blast_mode = Combined\nblast_mask_low_complexity = yes\n")
        self.assertEqual(config.get_ortholog_blast_mode(), "combined")
        self.assertTrue(config.get_blast_mask_low_complexity())

    def test_invalid_values_give_the_default(self):
        config = configuration("[EXPERT PARAMETERS]\northolog_blast_mode = 2ways\nblast_mask_low_complexity = maybe\n")
        with self.assertLogs(level="WARNING"):
            self.assertEqual(config.get_ortholog_blast_mode(), "reciprocal")
        with self.assertLogs(level="WARNING"):
            self.assertFalse(config.get_blast_mask_low_complexity())


class BlastCommandTest(unittest.TestCase):
    """The blastp command line built by all_v_all_blast (makeblastdb and blastp are replaced by a recorder, and the
    removal of the database files they would have written by a no-op)."""

    def blastp_command(self, **kwargs):
        with mock.patch.object(fc_wgd.subprocess, "run") as run, mock.patch.object(fc_wgd.os, "remove"):
            run.return_value = mock.Mock(stdout="", stderr="")
            fc_wgd.all_v_all_blast("query.fasta", "db.fasta", "out", output_file="hits.tsv", **kwargs)
        commands = [call.args[0] for call in run.call_args_list]
        return [command for command in commands if command[0] == "blastp"][0]

    def test_no_masking_by_default(self):
        self.assertNotIn("-seg", self.blastp_command())

    def test_masking_adds_the_seg_filter(self):
        command = self.blastp_command(mask_low_complexity=True)
        self.assertEqual(command[command.index("-seg") + 1], "yes")


class OrthologBlastModeTest(unittest.TestCase):
    """Which searches the two ortholog Blastp modes run (query and database of every all_v_all_blast call)."""

    def searches(self, function):
        sequences1 = {"a1": "MKV", "a2": "MRL"}
        sequences2 = {"b1": "MKI"}
        with tempfile.TemporaryDirectory() as tmp_dir, \
                mock.patch.object(fc_wgd, "all_v_all_blast") as blast, \
                mock.patch.object(fc_wgd, "concat_files"):
            function("spA", "spB", sequences1, sequences2, tmp_dir, tmp_dir, "spA_spB.blast.tsv", 1e-10, 4,
                     mask_low_complexity=True)
            searches = []
            for call in blast.call_args_list:
                query, db = call.args[0], call.args[1]
                with open(query) as handle:
                    query_ids = [line[1:].strip() for line in handle if line.startswith(">")]
                with open(db) as handle:
                    db_ids = [line[1:].strip() for line in handle if line.startswith(">")]
                self.assertTrue(call.kwargs["mask_low_complexity"])
                searches.append((sorted(query_ids), sorted(db_ids)))
        return searches

    def test_combined_searches_both_species_against_both(self):
        both = ["spA|a1", "spA|a2", "spB|b1"]
        self.assertEqual(self.searches(fc_wgd.all_v_all_blast_1way), [(both, both)])

    def test_reciprocal_searches_each_species_against_the_other_only(self):
        self.assertEqual(self.searches(fc_wgd.all_v_all_blast_2ways),
                         [(["spA|a1", "spA|a2"], ["spB|b1"]), (["spB|b1"], ["spA|a1", "spA|a2"])])


if __name__ == "__main__":
    unittest.main()
