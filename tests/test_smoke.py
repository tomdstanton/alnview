import importlib.metadata

import alnview


def test_package_metadata() -> None:
    assert alnview.__name__ == "alnview"
    assert importlib.metadata.version("alnview")
