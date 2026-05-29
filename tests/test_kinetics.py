"""Tests for kinetics.py — Coats-Redfern analysis."""

import numpy as np
import pytest

from chemeng_toolkit.thermal_analysis.kinetics import (
    REACTION_MODELS,
    coats_redfern,
    run_coats_redfern_batch,
    segmented_coats_redfern,
)


def _synthetic_tga_data(seed: int = 42) -> tuple[np.ndarray, np.ndarray]:
    """Generate a realistic TGA temperature / weight curve.

    Produces a sigmoidal weight loss typical of pyrolysis, centred ~350°C.
    """
    rng = np.random.default_rng(seed)
    temp = np.linspace(30, 800, 2000, dtype=np.float64)
    # Sigmoid centred at 350°C, width ~80°C
    raw = 1.0 / (1.0 + np.exp((temp - 350) / 30))
    weight = 100 - 70 * raw + rng.normal(0, 0.3, size=temp.shape)
    weight = np.clip(weight, 28, 100)
    return temp, weight


class TestREACTION_MODELS:
    """15 reaction mechanism models should all produce finite outputs."""

    def test_count(self):
        assert len(REACTION_MODELS) == 15

    @pytest.mark.parametrize("idx", range(15))
    def test_all_models_finite(self, idx):
        code, name, g_func = REACTION_MODELS[idx]
        alpha = np.linspace(0.1, 0.9, 50)
        result = g_func(alpha)
        assert np.all(np.isfinite(result)), f"{code} ({name}) produced non-finite values"
        assert np.all(result > 0), f"{code} ({name}) produced non-positive values"

    def test_F1_is_log(self):
        """F1 model: g(alpha) = -ln(1-alpha)"""
        alpha = np.array([0.1, 0.5, 0.9])
        expected = -np.log(1 - alpha)
        code, _, g_func = REACTION_MODELS[0]
        assert code == "F1"
        np.testing.assert_allclose(g_func(alpha), expected)


class TestCoatsRedfern:
    def test_returns_sorted_results(self):
        temp, weight = _synthetic_tga_data()
        results = coats_redfern(temp, weight)
        assert results is not None
        assert isinstance(results, list)
        assert len(results) > 0
        # Verify sorted by R² descending
        r2s = [r["R2"] for r in results]
        assert all(r2s[i] >= r2s[i + 1] for i in range(len(r2s) - 1))

    def test_result_fields_present(self):
        temp, weight = _synthetic_tga_data()
        results = coats_redfern(temp, weight)
        assert results is not None
        for r in results:
            assert "code" in r
            assert "name" in r
            assert "E_kJ" in r
            assert "lnA" in r
            assert "R2" in r
            assert "n_points" in r

    def test_best_model_has_high_r2(self):
        temp, weight = _synthetic_tga_data()
        results = coats_redfern(temp, weight)
        assert results is not None
        assert results[0]["R2"] > 0.9, (
            f"Best model R² too low: {results[0]['R2']:.4f}"
        )

    def test_empty_temperature_range_returns_none(self):
        temp, weight = _synthetic_tga_data()
        # Ask for a range far beyond the data
        result = coats_redfern(temp, weight, t_range=(900, 1000))
        assert result is None

    def test_few_data_points_returns_none(self):
        temp = np.array([100.0, 200.0, 300.0])
        weight = np.array([98.0, 60.0, 30.0])
        result = coats_redfern(temp, weight)
        assert result is None

    def test_activation_energy_positive(self):
        temp, weight = _synthetic_tga_data()
        results = coats_redfern(temp, weight)
        assert results is not None
        for r in results:
            assert r["E_kJ"] > 0, f"Non-positive Ea for {r['code']}: {r['E_kJ']}"


class TestSegmentedCoatsRedfern:
    def test_returns_correct_number_of_results(self):
        temp, weight = _synthetic_tga_data()
        results = segmented_coats_redfern(temp, weight)
        # Default alpha_values: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
        assert len(results) == 8

    def test_result_structure(self):
        temp, weight = _synthetic_tga_data()
        results = segmented_coats_redfern(temp, weight)
        for r in results:
            assert "alpha" in r
            assert "E_kJ" in r
            assert "R2" in r


class TestRunBatch:
    def test_output_and_return_types(self, capsys):
        temp, weight = _synthetic_tga_data()
        data_dict = {"Sample1": {"temp": temp, "weight": weight}}
        best, f1 = run_coats_redfern_batch(data_dict)

        assert isinstance(best, dict)
        assert isinstance(f1, dict)
        assert "Sample1" in best
        assert "Sample1" in f1

        captured = capsys.readouterr()
        assert "Sample1" in captured.out
        assert "Coats-Redfern" in captured.out
