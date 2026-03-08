from pathlib import Path

from tools.panelb_editor.server import create_app


def test_server_returns_default_svg_payload():
    app = create_app()
    client = app.test_client()
    response = client.get('/api/figure/C43')
    assert response.status_code == 200
    payload = response.get_json()
    assert payload['sample'] == 'C43'
    assert '<svg' in payload['svg']
    assert 'figure_rotation' in payload['params']

def test_export_png_creates_output_file(tmp_path):
    app = create_app()
    client = app.test_client()
    svg = "<svg xmlns='http://www.w3.org/2000/svg' width='100' height='100'><rect width='100' height='100' fill='white'/><circle cx='50' cy='50' r='20' fill='red'/></svg>"
    response = client.post('/api/export/png/C43', json={'svg': svg})
    assert response.status_code == 200
    output = response.get_json()['path']
    assert output.endswith('.png')
    assert Path(output).exists()


def test_open_export_directory_endpoint():
    app = create_app()
    client = app.test_client()
    response = client.post('/api/export/open-dir')
    assert response.status_code == 200
    payload = response.get_json()
    assert payload['path'].endswith('/tools/panelb_editor/exports')
