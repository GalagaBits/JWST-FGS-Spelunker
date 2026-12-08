from typing_extensions import assert_type

import pytest
import spelunker
import numpy as np
import pandas as pd

def sorted_widths(df):

    sx = df["x_stddev"].abs()
    sy = df["y_stddev"].abs()

    larger = np.maximum(sx, sy)
    smaller = np.minimum(sx, sy)

    return larger, smaller

@pytest.fixture(scope="module")
def spk():
    print("Loading PID 1534")
    return spelunker.load(pid=1534, visit=1, obs_num=1)


@pytest.mark.network
def test_load_download(spk):

    frames = np.asarray(spk.fg_array)

    assert len(frames) > 0
    assert frames.shape[1:] == (8, 8) # 8 by 8 pixels
    assert len(spk.fg_flux) == len(frames)
    assert len(spk.fg_time) == len(frames)


# Regression test
@pytest.mark.network
def test_gauss2d(spk):
    gauss_ref = pd.read_csv('testing/gaussfit_results_1534_11.csv')

    spk.gauss2d_fit()
    gauss = spk.gaussfit_results.to_pandas()

    assert len(gauss_ref) == len(gauss)

    for col in ["x_mean", "y_mean", "amplitude", "offset"]:
        np.testing.assert_allclose(gauss_ref[col], gauss[col], rtol=1e-4, equal_nan=True, err_msg=col)

    # PSF widths: compare larger and smaller, not x_stddev and y_stddev
    larger, smaller = sorted_widths(gauss)
    ref_larger, ref_smaller = sorted_widths(gauss_ref)

    np.testing.assert_allclose(larger, ref_larger, rtol=1e-4, equal_nan=True, err_msg="larger width")
    np.testing.assert_allclose(smaller, ref_smaller, rtol=1e-4, equal_nan=True, err_msg="smaller width")

@pytest.mark.network
def test_quick2d(spk):
    quick_ref = pd.read_csv('testing/quickfit_results_1534_11.csv')

    spk.quick2d_fit()
    quick = spk.quickfit_results.to_pandas()

    assert len(quick_ref) == len(quick)

    for col in ["x_mean", "y_mean", "x_stddev", "y_stddev" ,"amplitude", "offset"]:
        np.testing.assert_allclose(quick_ref[col], quick[col], rtol=1e-4, equal_nan=True, err_msg=col)

@pytest.mark.network
def test_compare_fitting_shapes(spk):
    quick_table = pd.read_csv('testing/quickfit_results_1534_11.csv')
    gauss_table = pd.read_csv('testing/quickfit_results_1534_11.csv')

    n_frames = len(spk.fg_array)
    assert len(quick_table) == n_frames
    assert len(gauss_table) == n_frames



# ----



def make_star(x0, y0, sx, sy, amp=1000.0, offset=10.0, noise=0.0, n_frames=100, seed=0):
    """Build fake 8x8 guide-star frames with a known answer."""
    yy, xx = np.mgrid[0:8, 0:8]
    star = amp * np.exp(-0.5 * (((xx - x0) / sx) ** 2 + ((yy - y0) / sy) ** 2)) + offset
    rng = np.random.default_rng(seed)
    return np.array([star + rng.normal(0, noise, star.shape) for _ in range(n_frames)])


@pytest.fixture
def blank_spk(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)          # spelunker's output folder goes in a temp dir
    return spelunker.load()              # blank object: no download


@pytest.mark.parametrize(
    "x0, y0, sx, sy, noise, tol",
    [
        (3.5, 3.5, 0.8, 0.8, 0.0, 0.01),   # centred, round
        (2.2, 5.1, 0.8, 0.8, 0.0, 0.01),   # off-centre
        (3.3, 4.1, 1.1, 0.7, 0.0, 0.01),   # elongated
        (3.3, 4.1, 0.9, 0.8, 5.0, 0.05),   # noisy: looser tolerance
    ],
)
def test_gauss2d_recovers_known_star(blank_spk, x0, y0, sx, sy, noise, tol):
    frames = make_star(x0, y0, sx, sy, noise=noise)

    blank_spk.gauss2d_fit(fg_array=frames, ncpus=1)
    fit = blank_spk.gaussfit_results.to_pandas()

    np.testing.assert_allclose(fit["x_mean"], x0, atol=tol)
    np.testing.assert_allclose(fit["y_mean"], y0, atol=tol)

    # widths: compare sorted (larger, smaller), since x/y can swap
    larger = np.maximum(fit["x_stddev"].abs(), fit["y_stddev"].abs())
    smaller = np.minimum(fit["x_stddev"].abs(), fit["y_stddev"].abs())
    np.testing.assert_allclose(larger, max(sx, sy), atol=tol * 2)
    np.testing.assert_allclose(smaller, min(sx, sy), atol=tol * 2)
