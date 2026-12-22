import numpy as np
import pytest

import spheroid as sp


def test_core_fraction_solves_its_equation():
    R = np.linspace(201, 2000, 300)
    h = sp.core_fraction(R, 200.0)
    assert np.all((h > 0) & (h < 1)) and np.all(np.diff(h) > 0)
    assert 1 - 3 * h**2 + 2 * h**3 == pytest.approx((200 / R)**2, abs=1e-12)


def test_no_core_below_the_critical_radius():
    assert sp.core_fraction([50.0, 199.9, 200.0], 200.0).tolist() == [0.0, 0.0, 0.0]


def test_growth_is_exponential_before_the_core_forms():
    days = [0.0, 1.0, 2.5]
    R = sp.nutrient_growth(50.0, days, s=0.6, m=1.0, Rc=1000.0)
    assert R == pytest.approx(50 * np.exp(0.6 * np.array(days) / 3), rel=1e-7)


def test_final_core_balances_growth_and_loss():
    R = sp.nutrient_growth(np.array([150.0, 400.0]), [0.0, 400.0], s=0.5, m=1.0, Rc=150.0)[-1]
    assert R[0] == pytest.approx(R[1], rel=1e-6)                       # same final size from below and above
    assert sp.core_fraction(R, 150.0)**3 == pytest.approx(0.5 / 1.5, rel=1e-6)


def test_time_step_is_small_enough():
    kw = dict(s=0.5, m=1.0, Rc=150.0)
    default = sp.nutrient_growth(120.0, [0.0, 5.0, 20.0], **kw)
    fine = sp.nutrient_growth(120.0, [0.0, 5.0, 20.0], dt=0.01, **kw)
    assert default == pytest.approx(fine, rel=1e-5)


def test_logistic_growth_solves_its_equation():
    t = np.linspace(0, 10, 2001)
    R = sp.logistic_growth(100.0, t, r=0.3, K=350.0)
    assert np.gradient(R, t)[1:-1] == pytest.approx((0.3 * R * (1 - R / 350))[1:-1], rel=1e-4)


def test_fit_recovers_known_parameters():
    days = np.arange(4.0, 22.0)
    true = dict(s=0.45, m=0.8, Rc=180.0)
    R = sp.nutrient_growth(np.array([150.0, 190.0, 240.0]), days, **true)
    noisy = R + np.random.default_rng(1).normal(0, 1.0, R.shape)
    clean = sp.fit("nutrient", days, R, starts=4)
    assert clean["params"] == pytest.approx(true, rel=1e-4)
    assert sp.fit("nutrient", days, noisy, starts=4)["params"] == pytest.approx(true, rel=0.15)


def test_fit_predicts_days_without_a_measurement():
    days = np.arange(4.0, 22.0)
    R = sp.nutrient_growth(np.array([150.0, 240.0]), days, s=0.45, m=0.8, Rc=180.0)
    gap = R.copy()
    gap[12] = np.nan
    b = sp.fit("nutrient", days, gap, starts=2)
    assert b["n"] == R.size - 2
    assert b["fitted"] == pytest.approx(R, rel=1e-4)


def test_load_counts_and_skips_missing_values(tmp_path):
    path = tmp_path / "d.csv"
    path.write_text("CellLine,InitialCondition,Day,R\na,10,1,2\na,10,1,4\na,10,1,NaN\nb,10,1,9\na,20,1,5\n")
    mean, sd, n, skipped = sp.load(path, "a", [10, 20], [1.0])
    assert mean.tolist() == [[3.0, 5.0]] and sd.tolist() == [[1.0, 0.0]] and n.tolist() == [[2.0, 1.0]] and skipped == 1


def test_copied_data_files_are_complete():
    import os
    folder = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(sp.__file__))), "corrected", "data", "spheroids")
    for name, rows in (("IncucyteData.csv", 14416), ("AllConfocalData.csv", 994)):
        with open(os.path.join(folder, name), encoding="utf-8") as f:
            assert sum(1 for _ in f) == rows + 1
