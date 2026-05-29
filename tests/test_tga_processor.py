"""Tests for tga_processor.py — TGA data loading, processing, and analysis."""

import numpy as np
import pytest

from chemeng_toolkit.thermal_analysis.tga_processor import TGAProcessor


@pytest.fixture
def processor():
    return TGAProcessor()


@pytest.fixture
def synthetic_tga_data():
    """Create realistic TGA data arrays (as if loaded from .xls).

    Weight starts at ~100% and decreases sigmoidally to ~30% residue.
    """
    rng = np.random.default_rng(42)
    temp = np.linspace(30, 800, 2000, dtype=np.float64)
    # Sigmoid: 0 at low temp → 1 at high temp (fractional mass loss)
    conversion = 1.0 / (1.0 + np.exp(-(temp - 380) / 35))
    weight = 100 - 67 * conversion + rng.normal(0, 0.3, size=temp.shape)
    # DTG: negative derivative (downward slope during mass loss)
    dtg = np.gradient(weight, temp)
    return temp, weight, dtg


class TestSmooth:
    def test_output_length(self, processor):
        x = np.random.default_rng(0).normal(0, 1, 200)
        smoothed = processor.smooth(x, window=21)
        assert len(smoothed) == len(x)

    def test_smooth_reduces_noise(self, processor):
        x = np.sin(np.linspace(0, 4 * np.pi, 200))
        noisy = x + np.random.default_rng(0).normal(0, 0.5, 200)
        smoothed = processor.smooth(noisy, window=21)
        # Smoothed should be closer to clean signal than noisy is
        assert np.mean((smoothed - x) ** 2) < np.mean((noisy - x) ** 2)


class TestFindPeaks:
    def test_finds_known_peak(self, processor):
        """DTG with a single large peak at ~350°C."""
        temp = np.linspace(30, 800, 2000)
        dtg = -np.exp(-((temp - 350) ** 2) / 100)  # broad negative peak
        peaks = processor.find_peaks(temp, dtg)
        assert len(peaks) >= 1
        # The main peak should be near 350°C
        main_peak = min(peaks, key=lambda p: abs(p["t_peak"] - 350))
        assert abs(main_peak["t_peak"] - 350) < 15

    def test_no_peaks_for_flat_line(self, processor):
        temp = np.linspace(30, 800, 2000)
        dtg = np.zeros_like(temp)
        peaks = processor.find_peaks(temp, dtg)
        assert len(peaks) == 0


class TestFindDecompositionStages:
    def test_returns_stages_and_summary(self, processor, synthetic_tga_data):
        temp, weight, dtg = synthetic_tga_data
        stages, summary = processor.find_decomposition_stages(temp, weight, dtg)
        assert isinstance(stages, list)
        assert isinstance(summary, dict)
        assert len(stages) > 0

    def test_summary_has_expected_keys(self, processor, synthetic_tga_data):
        temp, weight, dtg = synthetic_tga_data
        _, summary = processor.find_decomposition_stages(temp, weight, dtg)
        assert "residue" in summary
        assert "total_loss" in summary
        assert "T_5%" in summary
        assert "T_10%" in summary

    def test_stage_structure(self, processor, synthetic_tga_data):
        temp, weight, dtg = synthetic_tga_data
        stages, _ = processor.find_decomposition_stages(temp, weight, dtg)
        for stage in stages:
            assert "name" in stage
            assert "t_start" in stage
            assert "t_end" in stage
            assert "mass_loss" in stage

    def test_residue_reasonable(self, processor, synthetic_tga_data):
        temp, weight, dtg = synthetic_tga_data
        _, summary = processor.find_decomposition_stages(temp, weight, dtg)
        assert 20 < summary["residue"] < 40
        assert 60 < summary["total_loss"] < 80

    def test_T_5_and_T_10(self, processor, synthetic_tga_data):
        temp, weight, dtg = synthetic_tga_data
        _, summary = processor.find_decomposition_stages(temp, weight, dtg)
        # T_5% should be lower (earlier) than T_10%
        assert summary["T_5%"] < summary["T_10%"]


class TestSummaryTable:
    def test_returns_dict(self, processor, synthetic_tga_data):
        temp, weight, dtg = synthetic_tga_data
        processor.data = {"Sample": {"temp": temp, "weight": weight, "dtg": dtg}}
        results = processor.summary_table(print_table=False)
        assert isinstance(results, dict)
        assert "Sample" in results

    def test_summary_fields(self, processor, synthetic_tga_data):
        temp, weight, dtg = synthetic_tga_data
        processor.data = {"Sample": {"temp": temp, "weight": weight, "dtg": dtg}}
        results = processor.summary_table(print_table=False)
        r = results["Sample"]
        assert "T_5%" in r
        assert "T_10%" in r
        assert "T_max" in r
        assert "residue" in r

    def test_print_table_output(self, processor, synthetic_tga_data, capsys):
        temp, weight, dtg = synthetic_tga_data
        processor.data = {"Sample": {"temp": temp, "weight": weight, "dtg": dtg}}
        processor.summary_table(print_table=True)
        captured = capsys.readouterr()
        assert "Sample" in captured.out
        assert "TGA Feature Parameter" in captured.out


class TestLoadFromXls:
    def test_missing_file_returns_none(self, processor):
        result = processor.load_from_xls("nonexistent_file.xls")
        assert result is None
