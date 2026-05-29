"""Tests for ftir_processor.py — FT-IR spectroscopy data processing."""

import numpy as np
import pytest

from chemeng_toolkit.utils.plot_helpers import FTIR_PEAKS
from chemeng_toolkit.thermal_analysis.ftir_processor import FTIRProcessor


class TestFTIRPeaksDefinition:
    def test_ten_peaks(self):
        assert len(FTIR_PEAKS) == 10

    def test_wavenumber_order_descending(self):
        """FTIR_PEAKS should be ordered from high to low wavenumber."""
        positions = [p for p, _ in FTIR_PEAKS]
        assert all(positions[i] >= positions[i + 1] for i in range(len(positions) - 1))


class TestLoadCSV:
    def test_load_from_stringio(self):
        """Load CSV from an in-memory file using the processor's load_csv method."""
        import tempfile
        import os

        content = "1000,0.5\n2000,0.3\n3000,0.1\n"
        with tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False) as f:
            f.write(content)
            tmp_path = f.name

        try:
            processor = FTIRProcessor()
            wn, ab = processor.load_csv(tmp_path)
            np.testing.assert_allclose(wn, [1000, 2000, 3000])
            np.testing.assert_allclose(ab, [0.5, 0.3, 0.1])
        finally:
            os.unlink(tmp_path)

    def test_load_nonexistent_raises(self):
        processor = FTIRProcessor()
        with pytest.raises(FileNotFoundError):
            processor.load_csv("nonexistent_file.csv")


class TestLoadBatch:
    def test_load_batch_no_files(self):
        processor = FTIRProcessor()
        result = processor.load_batch(file_list=[])
        assert result == []
        assert processor.data == []

    def test_warns_on_missing_file(self, capsys):
        processor = FTIRProcessor()
        processor.load_batch(
            file_list=[("missing.csv", "Test", "#000000")]
        )
        captured = capsys.readouterr()
        assert "missing.csv" in captured.out
