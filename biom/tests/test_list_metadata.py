from biom.parse import biom_meta_to_string


def test_list_metadata():
    assert biom_meta_to_string([]) == ''
    assert biom_meta_to_string([' A ', 'B;C']) == 'A; B:C'
    nested = [[' α;β ', 'C|D'], ['E']]
    assert biom_meta_to_string(nested) == 'α:β; C:D|E'
    assert biom_meta_to_string(nested, '--') == 'α--β; C--D|E'
