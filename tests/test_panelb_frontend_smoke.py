from pathlib import Path


INDEX = Path('/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/static/index.html')


def test_index_contains_required_controls():
    html = INDEX.read_text(encoding='utf-8')
    assert 'figure_rotation' in html
    assert 'sample_label_scale' in html
    assert 'top_title_dx' in html
    assert 'parent_left_dx' in html
    assert 'parent_right_dx' in html
    assert 'quadrilineatus_like' in html
    assert 'Export PNG' in html
    assert 'open-export-dir' in html
