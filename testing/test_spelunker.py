import pytest
import spelunker
import numpy as np

def test_load_download(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    spk = spelunker.load(pid=1534, obs_num='1', visit='1')

    frames = np.asarray(spk.fg_array)
    
    assert len(frames) > 0
    assert frames.shape[1:] == (8, 8) # 8 by 8 pixels
    assert len(spk.fg_flux) == len(frames)
    assert len(spk.fg_time) == len(frames)