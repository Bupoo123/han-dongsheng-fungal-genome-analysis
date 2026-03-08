from tools.panelb_editor.run_panelb_editor import DEFAULT_HOST, DEFAULT_PORT


def test_launcher_has_default_host_and_port():
    assert DEFAULT_HOST == '127.0.0.1'
    assert isinstance(DEFAULT_PORT, int)
    assert DEFAULT_PORT > 0
