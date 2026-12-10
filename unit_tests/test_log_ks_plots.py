"""
Unit tests for the plots on a log Ks axis (expert parameter ks_plots_in_log_scale): the configuration field,
the log-axis helpers of fc_plotting (ticks, bins, curve points and heights, filenames, KDE reflection), the
histogram with its KDE on the log axis, and the anchor Ks cluster plots drawn on both axes.
Nothing is read from disk or from the Ks database: the Ks values are generated in the tests.

Run with: python -m pytest unit_tests/test_log_ks_plots.py
"""
import os
import sys
import tempfile
import unittest
import warnings
from configparser import ConfigParser
from unittest import mock

import numpy as np
from scipy import stats

# Makes the repo root importable, since this file lives one level down in unit_tests/.
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import ksrates.fc_configfile as fcConf
import ksrates.fc_plotting as fcPlot
import ksrates.fc_cluster_anchors as fcCluster
from ksrates.fc_plotting import LOG_MIN_KS


def configuration(expert_text=None):
    """A Configuration without reading any file, with only the expert configuration set."""
    config = fcConf.Configuration.__new__(fcConf.Configuration)
    if expert_text is None:
        config.expert_config = None
    else:
        config.expert_config = ConfigParser()
        config.expert_config.read_string(expert_text)
    return config


class TestConfigurationField(unittest.TestCase):

    def test_yes(self):
        config = configuration("[EXPERT PARAMETERS]\nks_plots_in_log_scale = yes\n")
        self.assertTrue(config.get_ks_plots_in_log_scale())

    def test_no(self):
        config = configuration("[EXPERT PARAMETERS]\nks_plots_in_log_scale = no\n")
        self.assertFalse(config.get_ks_plots_in_log_scale())

    def test_default_is_no(self):
        self.assertFalse(configuration().get_ks_plots_in_log_scale())
        self.assertFalse(configuration("[EXPERT PARAMETERS]\n").get_ks_plots_in_log_scale())

    def test_unrecognized_value_falls_back_to_no(self):
        config = configuration("[EXPERT PARAMETERS]\nks_plots_in_log_scale = maybe\n")
        with self.assertLogs(level="WARNING"):
            self.assertFalse(config.get_ks_plots_in_log_scale())


class TestLogAxisHelpers(unittest.TestCase):

    def test_ticks_default_axis(self):
        # Powers of 10 from LOG_MIN_KS on, 2/3/4 x 1 and the right end; 5 x 1 is the right end itself
        np.testing.assert_allclose(fcPlot.get_log_ks_ticks(5), [0.01, 0.1, 1, 2, 3, 4, 5])

    def test_ticks_short_axis(self):
        # 0.3 x 1.15 > 0.25, so 0.3 is skipped; 0.2 is kept
        np.testing.assert_allclose(fcPlot.get_log_ks_ticks(0.25), [0.01, 0.1, 0.2, 0.25])

    def test_ticks_skip_label_too_close_to_right_end(self):
        # 4 x 1.15 > 4.5, so 4 would overlap with the right-end label
        np.testing.assert_allclose(fcPlot.get_log_ks_ticks(4.5), [0.01, 0.1, 1, 2, 3, 4.5])

    def test_log_bins_have_equal_width_in_ln_ks(self):
        bins = fcPlot.get_bins(5, 0.1, log_scale=True)
        self.assertAlmostEqual(bins[0], LOG_MIN_KS)
        np.testing.assert_allclose(np.diff(np.log(bins)), 0.1)
        # The bins cover the whole range up to max_ks
        self.assertGreaterEqual(bins[-1], 5)
        self.assertLess(bins[-2], 5)

    def test_linear_bins_unchanged(self):
        np.testing.assert_allclose(fcPlot.get_bins(1, 0.1), np.arange(0, 1.1, 0.1))

    def test_curve_x_points(self):
        np.testing.assert_allclose(fcPlot.get_curve_x_points(0, 5, 6, log_scale=False), [0, 1, 2, 3, 4, 5])
        x = fcPlot.get_curve_x_points(0, 5, 50, log_scale=True)
        # On the log axis the points start at LOG_MIN_KS instead of 0 and are evenly spaced in ln Ks
        self.assertAlmostEqual(x[0], LOG_MIN_KS)
        self.assertAlmostEqual(x[-1], 5)
        np.testing.assert_allclose(np.diff(np.log(x)), np.log(x[1]) - np.log(x[0]))
        # A start above LOG_MIN_KS is kept
        self.assertAlmostEqual(fcPlot.get_curve_x_points(0.05, 5, 10, log_scale=True)[0], 0.05)

    def test_density_on_axis(self):
        ks, density = np.array([0.5, 1, 2]), np.array([4, 2, 1])
        np.testing.assert_allclose(fcPlot.density_on_axis(ks, density, log_scale=False), density)
        np.testing.assert_allclose(fcPlot.density_on_axis(ks, density, log_scale=True), [2, 2, 2])

    def test_lognormal_becomes_gaussian_of_ln_ks(self):
        # A lognormal density drawn on the log axis is the Gaussian of ln Ks: its top is at the median exp(mu),
        # while the mode exp(mu - sigma^2) (the peak marker) sits to the left of it
        mu, sigma = np.log(0.8), 0.5
        x = fcPlot.get_curve_x_points(0, 5, 2000, log_scale=True)
        lognormal = stats.lognorm.pdf(x, s=sigma, scale=np.exp(mu))
        on_log_axis = fcPlot.density_on_axis(x, lognormal, log_scale=True)
        np.testing.assert_allclose(on_log_axis, stats.norm.pdf(np.log(x), mu, sigma), rtol=1e-10)
        top = x[np.argmax(on_log_axis)]
        self.assertAlmostEqual(top, np.exp(mu), delta=0.01)
        self.assertLess(np.exp(mu - sigma ** 2), top)

    def test_log_scale_filename(self):
        self.assertEqual(fcPlot.log_scale_filename("mixed_elaeis_elmm.pdf"), "mixed_elaeis_elmm_log.pdf")
        self.assertEqual(fcPlot.log_scale_filename(os.path.join("rate_adjustment", "elaeis", "mixed_elaeis_lmm_paranome.pdf")),
                         os.path.join("rate_adjustment", "elaeis", "mixed_elaeis_lmm_paranome_log.pdf"))


class TestReflectKDE(unittest.TestCase):

    def test_reflection_around_zero(self):
        ks, weights, threshold = fcPlot.reflect_KDE([0.1, 0.3, 2, 4.8], [1, 2, 3, 4], max_ks=5)
        self.assertEqual(threshold, 0.5)
        np.testing.assert_allclose(ks, [-0.1, -0.3, 0.1, 0.3, 2, 4.8, 5.2])
        np.testing.assert_allclose(weights, [1, 2, 1, 2, 3, 4, 4])

    def test_reflection_around_min_ks(self):
        # E.g. anchor pairs starting at min_ks_anchor_pairs = 0.05: mirrored around 0.05, not around 0
        ks, weights, __ = fcPlot.reflect_KDE([0.1, 0.3, 2], None, max_ks=5, min_ks=0.05)
        np.testing.assert_allclose(ks, [0.0, -0.2, 0.1, 0.3, 2])
        self.assertIsNone(weights)


class TestHistogramOnLogAxis(unittest.TestCase):

    def setUp(self):
        rng = np.random.default_rng(1)
        self.ks = np.concatenate([[0, 0.001], rng.lognormal(np.log(0.8), 0.4, 500)])
        self.ks = self.ks[self.ks <= 5]
        self.fig, self.axis = plt.subplots()

    def tearDown(self):
        plt.close(self.fig)

    def test_ks_below_log_min_ks_are_left_out(self):
        # Ks = 0 must not reach the ln Ks of the KDE (no divide-by-zero warning) and is not counted in the histogram
        bins = fcPlot.get_bins(5, 0.1, log_scale=True)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            with self.assertLogs(level="INFO") as logs:
                hist = fcPlot.plot_histogram("Anchor pairs", self.axis, list(self.ks), bins, 0.1, 5, 0.4,
                                             weight_list=list(np.ones(len(self.ks))), log_scale=True)
        self.assertAlmostEqual(hist[0].sum(), len(self.ks) - 2)
        self.assertTrue(any("2 Ks values smaller than" in line for line in logs.output))

    def test_kde_line_starts_at_min_ks(self):
        bins = fcPlot.get_bins(5, 0.1, log_scale=True)
        shown = self.ks[self.ks >= 0.05]
        fcPlot.plot_histogram("Anchor pairs", self.axis, list(shown), bins, 0.1, 5, 0.4,
                              weight_list=list(np.ones(len(shown))), log_scale=True, min_ks=0.05)
        self.assertAlmostEqual(self.axis.lines[0].get_xdata()[0], 0.05)

    def test_kde_line_starts_at_log_min_ks_when_min_ks_is_smaller(self):
        bins = fcPlot.get_bins(5, 0.1, log_scale=True)
        fcPlot.plot_histogram("Anchor pairs", self.axis, list(self.ks), bins, 0.1, 5, 0.4,
                              weight_list=list(np.ones(len(self.ks))), log_scale=True, min_ks=0)
        self.assertAlmostEqual(self.axis.lines[0].get_xdata()[0], LOG_MIN_KS)

    def test_no_bin_width_warning(self):
        # bin_width is in ln Ks units on the log axis and must match the log bins
        bins = fcPlot.get_bins(5, 0.1, log_scale=True)
        shown = self.ks[self.ks >= LOG_MIN_KS]
        with mock.patch.object(fcPlot.logging, "warning") as warning:
            fcPlot.plot_histogram("Whole-paranome", self.axis, list(shown), bins, 0.1, 5, 0.4,
                                  weight_list=list(np.ones(len(shown))), log_scale=True)
        warning.assert_not_called()


class TestAnchorClusterPlots(unittest.TestCase):

    def setUp(self):
        rng = np.random.default_rng(3)
        self.clusters = {0: list(rng.lognormal(np.log(0.12), 0.25, 400)),
                         1: list(rng.lognormal(np.log(0.9), 0.2, 700))}
        anchor_ks = np.concatenate([self.clusters[0], self.clusters[1], rng.uniform(0.05, 5, 300)])
        self.anchor_ks = list(anchor_ks[(anchor_ks >= 0.05) & (anchor_ks <= 5)])
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)
        os.makedirs(os.path.join("rate_adjustment", "sp", "paralogs_analyses"))

    def tearDown(self):
        os.chdir(self.cwd)
        self.tmp.cleanup()
        plt.close("all")

    def draw(self, log_scale):
        return fcCluster.plot_anchor_cluster_figure("sp", {"sp": "Some species"}, 5, None, self.anchor_ks,
                    list(np.ones(len(self.anchor_ks))), self.clusters, 0.1, 5, "mode", None, False,
                    "mean among outgroups", [], False, log_scale=log_scale)

    def test_same_cluster_peaks_on_both_axes(self):
        __, __, linear_clusters = self.draw(log_scale=False)
        __, axis_log, log_clusters = self.draw(log_scale=True)
        self.assertEqual(axis_log.get_xscale(), "log")
        self.assertEqual(linear_clusters[2].keys(), log_clusters[2].keys())
        for letter in linear_clusters[2]:
            self.assertAlmostEqual(linear_clusters[2][letter], log_clusters[2][letter])

    def test_saved_filenames(self):
        for round_number in ("second", "first"):
            for log_scale in (False, True):
                fig, axis, __ = self.draw(log_scale)
                fcCluster.save_anchor_cluster_plot(fig, axis, "sp", False, self.clusters, "paralogs_analyses",
                                                   round_number, log_scale=log_scale)
        self.assertTrue(os.path.isfile(os.path.join("rate_adjustment", "sp", "mixed_sp_anchor_clusters.pdf")))
        self.assertTrue(os.path.isfile(os.path.join("rate_adjustment", "sp", "mixed_sp_anchor_clusters_log.pdf")))
        self.assertTrue(os.path.isfile(os.path.join("rate_adjustment", "sp", "paralogs_analyses",
                                                    "mixed_sp_anchor_clusters_unfiltered.pdf")))
        self.assertTrue(os.path.isfile(os.path.join("rate_adjustment", "sp", "paralogs_analyses",
                                                    "mixed_sp_anchor_clusters_unfiltered_log.pdf")))
        # save_anchor_cluster_plot() closes the figures it saves
        self.assertEqual(plt.get_fignums(), [])


if __name__ == "__main__":
    unittest.main()
