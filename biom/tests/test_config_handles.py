from io import StringIO
from unittest.mock import patch

from biom.util import load_biom_config


def test_config_handles():
    stream = StringIO("key value\n")
    with patch.dict(load_biom_config.__globals__, {
        "get_biom_project_dir": lambda: ".",
        "exists": lambda path: True,
        "getenv": lambda key: None,
        "open": lambda path: stream,
    }):
        assert load_biom_config()["key"] == "value"
    assert stream.closed
