"""Tests for the result comparison in corrected/scripts/run_all.py."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import run_all  # noqa: E402


def test_numbers_within_tolerance_count_as_equal():
    assert run_all.same_cell("0.274631", "0.274631")
    assert run_all.same_cell("0.274631", "0.2746315")          # rounding in the last digit
    assert not run_all.same_cell("0.2746", "0.2756")
    assert run_all.same_cell("nan", "nan") and not run_all.same_cell("nan", "0.1")
    assert run_all.same_cell("active", "active") and not run_all.same_cell("active", "blocked")


def test_compare_reports_changed_missing_and_reshaped_files():
    before = {"a.csv": [["x", "y"], ["1", "0.5"]], "b.csv": [["x"], ["1"]], "c.csv": [["x"], ["1"]]}
    after = {"a.csv": [["x", "y"], ["1", "0.6"]], "c.csv": [["x"], ["1"], ["2"]]}
    problems = run_all.compare(before, after)
    assert "a.csv: 1 values differ" in problems
    assert "b.csv: missing after the run" in problems
    assert "c.csv: shape changed" in problems
    assert run_all.compare(before, before) == []
