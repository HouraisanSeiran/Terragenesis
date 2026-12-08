import numpy as np
import pytest

import terrain_pipeline.mountain_region as entry
from terrain_pipeline.world_water_layout import LAND_POLICY_ENV, set_land_policy

OCEAN = ["--seed", "42", "--origin-x-m", "-3099040", "--origin-z-m", "1950960", "--size-km", "62",
         "--land-band", "0.3", "0.4"]  # open sea of seed 42's 30-40% world (checked on the quick map)


@pytest.fixture(autouse=True)
def _no_policy(monkeypatch):
    monkeypatch.delenv(LAND_POLICY_ENV, raising=False)
    yield
    set_land_policy()


@pytest.fixture
def never_generate(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("must not start a run")
    monkeypatch.setattr(entry, "generate_mountain_region", refuse)
    monkeypatch.setattr(entry, "find_mountain_origin", refuse)


@pytest.mark.parametrize("flags", [
    ["--size-km", "10"], ["--size-km", "0"], ["--size-km", "-5"], ["--size-km", "nan"], ["--size-km", "5000"],
    ["--seed", "-1"], ["--seed", str(2**64)],
    ["--land-band", "0.6", "0.4"], ["--land-band", "0", "1"], ["--land-frame", "0", "0", "-5"],
    ["--origin-x-m", "nan", "--origin-z-m", "0"],
    ["--seed", "5", "--size-km", "7000"],        # no explicit origin: the search runs inside the 6,000 km core
])
def test_bad_arguments_are_usage_errors(tmp_path, capsys, never_generate, flags):
    with pytest.raises(SystemExit) as stop:
        entry.main(["--out", str(tmp_path / "o"), *flags])
    assert stop.value.code == 2
    assert "error:" in capsys.readouterr().err
    assert not (tmp_path / "o").exists()


def test_origin_in_the_open_sea_is_a_usage_error(tmp_path, capsys, never_generate):
    with pytest.raises(SystemExit) as stop:
        entry.main(["--out", str(tmp_path / "o"), *OCEAN])
    assert stop.value.code == 2
    assert "no land in this window" in capsys.readouterr().err


def test_out_that_is_a_file_is_a_usage_error(tmp_path, capsys, never_generate):
    target = tmp_path / "file"
    target.write_text("x")
    with pytest.raises(SystemExit):
        entry.main(["--out", str(target)])
    assert "not a folder" in capsys.readouterr().err


def test_window_on_land_passes_the_check(tmp_path, monkeypatch):
    seen = []

    def generate(config, progress=None):
        seen.append(config)
        return dict(bed_m=np.zeros((2, 2), "f4"), land=np.ones((2, 2), bool), lake_id=np.zeros((2, 2), "i4"),
                    origin_m=config.origin, spacing_m=960., stats={})
    monkeypatch.setattr(entry, "generate_mountain_region", generate)
    entry.main(["--out", str(tmp_path / "o"), "--seed", "42", "--origin-x-m", "-1224000",
                "--origin-z-m", "-6873600", "--size-km", "62", "--land-band", "0.3", "0.4"])
    assert seen[0].origin == (-1224000.0, -6873600.0) and seen[0].size_cells == 65


def test_help_is_ascii(capsys):
    with pytest.raises(SystemExit):
        entry.main(["--help"])
    capsys.readouterr().out.encode("ascii")


def test_auto_origin_without_any_land_is_a_usage_error(tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(entry, "find_mountain_origin",
                        lambda *a, **k: ((0.0, 0.0), dict(land_fraction=0.0, target_p90_m=0.0)))
    monkeypatch.setattr(entry, "generate_mountain_region", lambda *a, **k: pytest.fail("must not run"))
    with pytest.raises(SystemExit) as stop:
        entry.main(["--out", str(tmp_path / "o"), "--seed", "7"])
    assert stop.value.code == 2
    assert "no land" in capsys.readouterr().err
