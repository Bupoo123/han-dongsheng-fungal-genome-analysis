from __future__ import annotations

import copy
import xml.etree.ElementTree as ET
from typing import Dict

SVG_NS = 'http://www.w3.org/2000/svg'
XLINK_NS = 'http://www.w3.org/1999/xlink'
NS = f'{{{SVG_NS}}}'
XLINK = f'{{{XLINK_NS}}}href'


def _with_translate(transform: str, x: str | None, y: str | None) -> str:
    parts = []
    if transform:
        parts.append(transform)
    tx = float(x or 0)
    ty = float(y or 0)
    if tx or ty:
        parts.append(f'translate({tx} {ty})')
    return ' '.join(parts).strip()


def inline_svg_uses(svg_markup: str) -> str:
    root = ET.fromstring(svg_markup)
    defs = root.find(f'{NS}defs')
    glyph_map: Dict[str, ET.Element] = {}
    if defs is not None:
        for elem in defs.iter():
            elem_id = elem.attrib.get('id')
            if elem_id:
                glyph_map[f'#{elem_id}'] = elem

    for parent in list(root.iter()):
        children = list(parent)
        if not children:
            continue
        rebuilt = []
        changed = False
        for child in children:
            if child.tag != f'{NS}use':
                rebuilt.append(child)
                continue
            changed = True
            href = child.attrib.get(XLINK) or child.attrib.get('href')
            source = glyph_map.get(href)
            if source is None:
                continue
            clone = copy.deepcopy(source)
            transform = _with_translate(child.attrib.get('transform', ''), child.attrib.get('x'), child.attrib.get('y'))
            if transform:
                existing = clone.attrib.get('transform', '').strip()
                clone.attrib['transform'] = f'{existing} {transform}'.strip()
            rebuilt.append(clone)
        if changed:
            parent[:] = rebuilt
    return ET.tostring(root, encoding='unicode')
