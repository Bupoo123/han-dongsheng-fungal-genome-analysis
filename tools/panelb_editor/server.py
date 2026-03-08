from __future__ import annotations

from dataclasses import asdict
from pathlib import Path
import subprocess

from flask import Flask, jsonify, request, send_from_directory

from tools.panelb_editor.export import EXPORT_DIR, save_png_from_svg, save_svg
from tools.panelb_editor.models import PanelBParams
from tools.panelb_editor.svg_adapter import apply_panelb_params
from tools.panelb_editor.svg_mapping import SAMPLE_FILES, build_panelb_mapping

STATIC_DIR = Path('/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/static')


def create_app() -> Flask:
    app = Flask(__name__, static_folder=str(STATIC_DIR), static_url_path='/static')
    app.config["SEND_FILE_MAX_AGE_DEFAULT"] = 0

    @app.after_request
    def add_no_cache_headers(response):
        response.headers["Cache-Control"] = "no-store, no-cache, must-revalidate, max-age=0"
        response.headers["Pragma"] = "no-cache"
        response.headers["Expires"] = "0"
        return response

    @app.get('/')
    def index():
        return send_from_directory(STATIC_DIR, 'index.html')

    @app.get('/api/figures')
    def list_figures():
        return jsonify(sorted(SAMPLE_FILES))

    @app.get('/api/figure/<sample>')
    def get_figure(sample: str):
        params = asdict(PanelBParams())
        svg = apply_panelb_params(sample, params)
        mapping = build_panelb_mapping(sample)
        return jsonify({'sample': sample, 'params': params, 'svg': svg, 'mapping': mapping})

    @app.post('/api/render/<sample>')
    def render_figure(sample: str):
        body = request.get_json(force=True, silent=False) or {}
        params = body.get('params', {})
        svg = apply_panelb_params(sample, params)
        return jsonify({'sample': sample, 'svg': svg})

    @app.post('/api/export/png/<sample>')
    def export_png(sample: str):
        body = request.get_json(force=True, silent=False) or {}
        path = save_png_from_svg(body['svg'], sample)
        return jsonify({'path': str(path)})

    @app.post('/api/export/svg/<sample>')
    def export_svg(sample: str):
        body = request.get_json(force=True, silent=False) or {}
        path = save_svg(body['svg'], sample)
        return jsonify({'path': str(path)})

    @app.post('/api/export/open-dir')
    def open_export_dir():
        try:
            subprocess.run(["open", str(EXPORT_DIR)], check=True, capture_output=True, text=True)
        except subprocess.CalledProcessError as exc:
            return jsonify({'error': exc.stderr.strip() or exc.stdout.strip() or 'Failed to open export directory'}), 500
        return jsonify({'path': str(EXPORT_DIR)})

    return app
