import json

import pytest

from terrain_pipeline.world_map import main
from terrain_pipeline.world_water_layout import LAND_POLICY_ENV, set_land_policy


@pytest.fixture(autouse=True)
def _no_policy(monkeypatch):
    monkeypatch.delenv(LAND_POLICY_ENV, raising=False)
    yield
    set_land_policy()


@pytest.mark.parametrize("flags", [
    ["--seed", "-5"], ["--seed", str(2**64)], ["--spacing-km", "0"], ["--spacing-km", "-3"],
    ["--spacing-km", "1"],                       # 10,000 x 10,000 cells would never finish
    ["--spacing-km", "nan"], ["--frame", "0", "0", "100000"], ["--frame", "0", "0", "-1"],
    ["--land-band", "0.6", "0.4"],
])
def test_bad_arguments_exit_with_a_usage_error_and_write_nothing(tmp_path, capsys, flags):
    out = tmp_path / "w"
    with pytest.raises(SystemExit) as stop:
        main(["--out", str(out), "--level", "quick", *flags])
    assert stop.value.code == 2
    assert "error:" in capsys.readouterr().err
    assert not out.exists()


def test_quick_map_writes_the_policy_arguments(tmp_path):
    out = tmp_path / "wörld 世界"
    main(["--out", str(out), "--seed", "42", "--level", "quick"])
    record = json.loads((out / "world-map.json").read_text(encoding="utf-8"))
    assert record["land_policy_args"][0] == "--land-band" and record["shape"] == [200, 200]
