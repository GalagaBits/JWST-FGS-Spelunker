import pytest
import spelunker
import numpy as np
import pandas as pd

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
    df = pd.read_csv('testing/gaussfit_results_1534_11.csv')
    gauss_ref = df.to_numpy()

    spk.gauss2d_fit()

    spk.gaussfit_results()
    gauss = spk.gaussfit_results.to_pandas().to_numpy()

    np.testing.assert_allclose(gauss_ref, gauss, rtol=1e-6, equal_nan=True)