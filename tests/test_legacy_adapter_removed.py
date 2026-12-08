import pytest

from terrain_pipeline.common_infra import load_legacy_source


def test_legacy_source_adapter_says_it_is_unavailable():
    # The adapter needs tools/verify_mountain_rainfall.py, which is not part of this repository.
    with pytest.raises(NotImplementedError):
        load_legacy_source("anything")
