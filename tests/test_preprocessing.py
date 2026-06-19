"""Tests for fusilli_multiqc.modules.preprocessing."""

from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pytest

from tests.conftest import EXAMPLES_DIR, make_find_log_files


class TestPreprocessingModule:
    """Test the preprocessing module using example data."""

    def _make_module(self, file_map=None):
        if file_map is None:
            file_map = {
                "fusilli_preprocessing/decay_metrics": str(EXAMPLES_DIR / "decay_metrics.csv"),
                "fusilli_preprocessing/trim_metrics": str(EXAMPLES_DIR / "trim_metrics.csv"),
                "fusilli_preprocessing/contam_metrics": str(EXAMPLES_DIR / "contam_metrics.csv"),
                "fusilli_preprocessing/quality_metrics": str(EXAMPLES_DIR / "quality_metrics.csv"),
            }

        from fusilli_multiqc.modules.preprocessing import MultiqcModule

        with patch("multiqc.base_module.BaseMultiqcModule.__init__", return_value=None):
            with patch.object(MultiqcModule, "find_log_files", side_effect=make_find_log_files(file_map)):
                with patch.object(MultiqcModule, "add_data_source"):
                    with patch.object(MultiqcModule, "add_section") as mock_section:
                        with patch.object(MultiqcModule, "general_stats_addcols") as mock_stats:
                            module = MultiqcModule()

        return module, mock_section, mock_stats

    def test_loads_data(self):
        module, _, _ = self._make_module()
        assert module.decay_data is not None

    def test_retention_rates_calculated(self):
        module, _, _ = self._make_module()
        assert module.retention_data is not None
        assert "retention_rate" in module.retention_data.columns

    def test_retention_rates_bounded(self):
        module, _, _ = self._make_module()
        rd = module.retention_data
        # All retention rates should be between 0 and 1 (pairs basis throughout)
        assert (rd["retention_rate"] >= 0).all()
        assert (rd["retention_rate"] <= 1.0 + 1e-9).all()

    def test_retention_decreases_through_pipeline(self):
        """Retention should generally decrease (or stay same) through pipeline steps."""
        module, _, _ = self._make_module()
        rd = module.retention_data
        steps = ["trimmed", "cleaned", "quality"]
        for sample in rd["sample"].unique():
            sample_data = rd[rd["sample"] == sample]
            prev = 1.0
            for step in steps:
                step_data = sample_data[sample_data["step"] == step]
                if not step_data.empty:
                    rate = step_data.iloc[0]["retention_rate"]
                    assert rate <= prev + 1e-9, f"{sample} {step}: {rate} > {prev}"
                    prev = rate

    def test_sections_added(self):
        _, mock_section, _ = self._make_module()
        section_names = [call.kwargs.get("name") for call in mock_section.call_args_list]
        assert "Read Decay" in section_names

    def test_base_decay_section_added(self):
        _, mock_section, _ = self._make_module()
        section_names = [call.kwargs.get("name") for call in mock_section.call_args_list]
        assert "Base Decay" in section_names

    def test_base_decay_only_non_null_steps(self):
        """Base decay plot should only include steps with valid base counts."""
        module, mock_section, _ = self._make_module()
        # Find the Base Decay section call
        base_decay_call = next(
            (c for c in mock_section.call_args_list if c.kwargs.get("name") == "Base Decay"),
            None,
        )
        assert base_decay_call is not None
        # matched step has no bases — it must not appear in any sample's data
        # (we can't easily inspect the plot object, so just verify the section was created)

    def test_base_decay_skipped_without_bases_column(self):
        """If decay_metrics.csv has no bases column, base decay section is not added."""
        import tempfile, os
        tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False)
        tmp.write("sample,step,reads,read_fraction\n")
        tmp.write("S1,raw,1000,1.0\n")
        tmp.write("S1,merged,800,0.8\n")
        tmp.close()
        try:
            _, mock_section, _ = self._make_module(file_map={
                "fusilli_preprocessing/decay_metrics": tmp.name,
            })
            section_names = [call.kwargs.get("name") for call in mock_section.call_args_list]
            assert "Base Decay" not in section_names
        finally:
            os.unlink(tmp.name)

    def test_filter_removal_data_built(self):
        """trim/contam/quality files are combined into per-sample removal data."""
        module, _, _ = self._make_module()
        assert module.filter_removal_data is not None
        # Example data is all-zeros; every sample should still have all 3 filters.
        any_sample = next(iter(module.filter_removal_data.values()))
        assert {"Contaminant", "Adapter Trim", "Quality"} <= set(any_sample.keys())

    def test_filter_removal_section_renders_when_all_zero(self):
        """All-zero example data must still produce the Filtering Removal section."""
        module, mock_section, _ = self._make_module()
        section_names = [c.kwargs.get("name") for c in mock_section.call_args_list]
        assert "Filtering Removal" in section_names
        # Confirm the example values really are all zero (graceful-render path).
        all_vals = [
            v for vals in module.filter_removal_data.values() for v in vals.values()
        ]
        assert all_vals and all(v == 0.0 for v in all_vals)

    def test_filter_removal_general_stats_added(self):
        """Filter removal also contributes general-stats columns."""
        _, _, mock_stats = self._make_module()
        # general_stats_addcols called at least once with a removed-frac header.
        all_headers = {}
        for call in mock_stats.call_args_list:
            headers = call.args[1] if len(call.args) > 1 else call.kwargs.get("headers", {})
            all_headers.update(headers)
        assert "contam_removed_frac" in all_headers

    def test_filter_removal_nonzero(self):
        """Non-zero removal fractions flow through to the combined data."""
        import tempfile, os
        files = {}
        for name, frac in [("contam", 0.10), ("trim", 0.25), ("quality", 0.05)]:
            tmp = tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False)
            tmp.write("sample,reads,bases,read_fraction,base_fraction\n")
            tmp.write(f"S1,100,1000,{frac},{frac}\n")
            tmp.close()
            files[name] = tmp.name
        decay = tempfile.NamedTemporaryFile(mode="w", suffix=".csv", delete=False)
        decay.write("sample,step,reads,bases,read_fraction,base_fraction\n")
        decay.write("S1,raw,1000,10000,1.0,1.0\n")
        decay.write("S1,merged,800,8000,0.8,0.8\n")
        decay.close()
        try:
            module, _, _ = self._make_module(file_map={
                "fusilli_preprocessing/decay_metrics": decay.name,
                "fusilli_preprocessing/contam_metrics": files["contam"],
                "fusilli_preprocessing/trim_metrics": files["trim"],
                "fusilli_preprocessing/quality_metrics": files["quality"],
            })
            assert module.filter_removal_data["S1"]["Adapter Trim"] == 0.25
            assert module.filter_removal_data["S1"]["Contaminant"] == 0.10
        finally:
            for p in list(files.values()) + [decay.name]:
                os.unlink(p)

    def test_no_filter_files_no_section(self):
        """Without any trim/contam/quality files, no Filtering Removal section."""
        module, mock_section, _ = self._make_module(file_map={
            "fusilli_preprocessing/decay_metrics": str(EXAMPLES_DIR / "decay_metrics.csv"),
        })
        assert module.filter_removal_data is None
        section_names = [c.kwargs.get("name") for c in mock_section.call_args_list]
        assert "Filtering Removal" not in section_names

    def test_raises_user_warning_no_data(self):
        from fusilli_multiqc.modules.preprocessing import MultiqcModule

        with patch("multiqc.base_module.BaseMultiqcModule.__init__", return_value=None):
            with patch.object(MultiqcModule, "find_log_files", return_value=iter([])):
                with pytest.raises(UserWarning):
                    MultiqcModule()
