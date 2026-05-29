"""Tests for plot_helpers.py — shared plotting utilities."""

import numpy as np
import matplotlib
matplotlib.use("Agg")  # non-interactive backend for testing

from chemeng_toolkit.utils.plot_helpers import (
    FTIR_PEAKS,
    COLORS,
    SAMPLE_LABELS,
    downsample_data,
    setup_plot_style,
)


class TestConstants:
    def test_colors_count(self):
        assert len(COLORS) == 4

    def test_sample_labels_count(self):
        assert len(SAMPLE_LABELS) == 4

    def test_ftir_peaks_count(self):
        assert len(FTIR_PEAKS) == 10

    def test_ftir_peaks_structure(self):
        for pos, label in FTIR_PEAKS:
            assert isinstance(pos, (int, float))
            assert isinstance(label, str)
            assert 400 <= pos <= 4000


class TestDownsample:
    def test_output_length(self):
        temp = np.linspace(30, 800, 5000)
        data = np.sin(temp / 100)
        t_grid, data_interp = downsample_data(temp, data, target_pts=500)
        assert len(t_grid) == 500
        assert len(data_interp) == 500

    def test_output_range(self):
        temp = np.linspace(30, 800, 5000)
        data = np.sin(temp / 100)
        _, data_interp = downsample_data(temp, data, target_pts=500)
        assert np.all(np.isfinite(data_interp))


class TestSetupPlotStyle:
    def test_rcparams_updated(self):
        setup_plot_style()
        import matplotlib.pyplot as plt
        assert plt.rcParams["figure.dpi"] == 150
        assert plt.rcParams["savefig.dpi"] == 300
        assert plt.rcParams["axes.linewidth"] == 1.2

    def test_default_usetex_false(self):
        # Should not crash with default (usetex=False)
        setup_plot_style()
        import matplotlib.pyplot as plt
        assert plt.rcParams["text.usetex"] is False
