"""Numerical regression checks and a headless CLI smoke test."""

import numpy as np
import pytest
from PIL import Image

from main import analyze_journal_bearing, centerline, main


@pytest.fixture(scope="module", params=[0.5, 1.0, 2.0])
def sweep(request):
    return [
        analyze_journal_bearing(epsilon, request.param)
        for epsilon in (0.1, 0.3, 0.5, 0.7, 0.9)
    ]


def test_pressure_is_nonnegative_with_ambient_edges(sweep):
    for pressure, *_ in sweep:
        assert np.isfinite(pressure).all()
        assert pressure.min() == 0.0 < pressure.max()
        assert not pressure[[0, -1], :].any()
        assert not pressure[:, [0, -1]].any()


def test_axial_symmetry(sweep):
    # Forward sweeps leave a small asymmetry at the default update tolerance.
    for pressure, *_ in sweep:
        np.testing.assert_allclose(pressure, pressure[:, ::-1], atol=4e-5, rtol=0)


def test_load_increases_with_eccentricity(sweep):
    loads = [load for _, _, load, _ in sweep]
    assert np.all(np.diff(loads) > 0)


def test_original_reference_case_and_rupture_location():
    p, theta, load, angle = analyze_journal_bearing(0.9, 0.5)
    assert p.shape == (88, 22)
    assert p.max() == pytest.approx(4.0715016841, abs=1e-9)
    assert load == pytest.approx(1.7077003026, abs=1e-9)
    assert angle == pytest.approx(23.457165396, abs=1e-8)
    # A fixed half-film cutoff would erase all pressure beyond pi.
    assert p[theta > np.pi].max() > 0
    assert not p[theta > 1.5 * np.pi].any()


def test_tighter_tolerance_reduces_mirror_error():
    p, *_ = analyze_journal_bearing(0.9, 0.5, tol=1e-8)
    assert np.abs(p - p[:, ::-1]).max() < 4e-8


def test_concentric_bearing_has_no_load():
    pressure, _, load, _ = analyze_journal_bearing(0, 1.0)
    assert not pressure.any()
    assert load == 0


@pytest.mark.parametrize("n", [10, 11])
def test_centerline_interpolates_linear_field(n):
    p = np.tile(np.linspace(0, 1, n), (4, 1))
    np.testing.assert_allclose(centerline(p), 0.5)


def test_unconverged_results_are_rejected():
    with pytest.raises(RuntimeError, match="No convergence"):
        analyze_journal_bearing(0.9, 0.5, max_iter=1)


@pytest.mark.parametrize("args", [["--grid", "3", "9"], ["--tol", "0"], ["--tol", "nan"]])
def test_invalid_arguments(args):
    with pytest.raises(SystemExit) as error:
        main(args)
    assert error.value.code == 2


def test_headless_outputs(tmp_path, capsys):
    destination = tmp_path / "plots"
    main(["--grid", "33", "9", "--tol", "1e-6", "--save-dir", str(destination), "--no-show"])
    table = (destination / "results.md").read_text(encoding="utf-8")
    assert table == capsys.readouterr().out
    assert "33 x 9" in table and "1e-06" in table
    assert table.count("\n| ") == 16  # header plus 15 configurations
    for filename in ("pressure_distribution.png", "load_capacity.png"):
        with Image.open(destination / filename) as image:
            assert min(image.info["dpi"]) >= 150
            image.verify()
