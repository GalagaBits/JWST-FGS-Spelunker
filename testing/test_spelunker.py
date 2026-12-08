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