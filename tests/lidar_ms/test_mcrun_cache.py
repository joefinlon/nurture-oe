"""Level cache of the campaign runner (M12c session B): a cached level that lacks a requested tally is recomputed
into a separate file, never overwriting the cached one, and the tallies the two share are bit-identical."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import lidar_ms_cases as lc  # noqa: E402
import lidar_ms_mcrun as mr  # noqa: E402


def _case():
    c = lc.build_case("cache_test", [lc.droplet_class(8), lc.ice_synthetic_class(50)],
                      [(0, 0, 3, 0.01), (1, 3, 6, 1e-3)], meta=dict(set="ice"))
    return c


def test_missing_tallies_recomputed_to_new_file_bit_identical(tmp_path, monkeypatch):
    monkeypatch.setattr(mr, "out_dir", lambda sub="": tmp_path)
    c = _case()
    assert not mr.backscatter_tally(c) and not mr.wide_tally(c)
    lv0 = mr.run_level(c, 0.25, 20_000, 7, 1)
    f = mr.level_path(c, 0.25, 20_000, 7, True)
    before = f.read_bytes()
    c["meta"].update(backscatter_class=True, wide_classes=(0,))
    lv1 = mr.run_level(c, 0.25, 20_000, 7, 1)
    assert f.read_bytes() == before                                   # the cached level is untouched
    fx = f.with_name(f.stem + "_xbkt13.npz")
    assert fx.exists()
    assert int(lv1["identical_to_cache"]) == 1
    for k in mr.KEYS:
        assert np.array_equal(lv0[k], lv1[k])
    assert "backscatter_batches" in lv1 and "touched_batches" in lv1
    lv2 = mr.run_level(c, 0.25, 20_000, 7, 1)                         # now served from the new file
    assert np.array_equal(lv2["touched_batches"], lv1["touched_batches"])


def test_backscatter_flag_from_meta_overrides_set():
    c = dict(meta=dict(set="layered"))
    assert mr.backscatter_tally(c)
    c["meta"]["backscatter_class"] = False
    assert not mr.backscatter_tally(c)
    assert mr.backscatter_tally(dict(meta=dict(set="ice", backscatter_class=True)))
