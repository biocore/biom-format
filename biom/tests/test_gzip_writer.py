from biom.util import biom_open


def test_gzip_text_roundtrip(tmp_path):
    path = tmp_path / "table.tsv.gz"
    with biom_open(path, "w") as output:
        output.write("sample\tµm\n")
    with biom_open(path, "r") as source:
        assert source.read() == "sample\tµm\n"
