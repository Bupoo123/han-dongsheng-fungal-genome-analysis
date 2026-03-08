const form = document.getElementById('controls-form');
const previewFrame = document.getElementById('preview-frame');
const statusNode = document.getElementById('preview-status');
const resetButton = document.getElementById('reset-button');
const exportPngButton = document.getElementById('export-png');
const exportSvgButton = document.getElementById('export-svg');
const openExportDirButton = document.getElementById('open-export-dir');
const sampleSelect = document.getElementById('sample');

let defaultParams = {};
let currentParams = {};
let currentSvg = '';
let dragState = null;

const DRAG_PARAM_MAP = {
  'label-top_title': ['top_title_dx', 'top_title_dy'],
  'label-top_subtitle': ['top_subtitle_dx', 'top_subtitle_dy'],
  'label-parent_left': ['parent_left_dx', 'parent_left_dy'],
  'label-parent_right': ['parent_right_dx', 'parent_right_dy'],
  'label-sample_name': ['sample_name_dx', 'sample_name_dy'],
  'label-bottom_line_1': ['notes_dx', 'notes_dy'],
  'label-bottom_line_2': ['notes_dx', 'notes_dy'],
  'label-bottom_line_3': ['notes_dx', 'notes_dy'],
  'label-bottom_line_4': ['notes_dx', 'notes_dy'],
};

function rgbStringToHex(value) {
  if (typeof value !== 'string' || !value.startsWith('rgb(')) {
    return value;
  }
  const parts = value.slice(4, -1).split(',').map((part) => part.trim());
  const toHex = (part) => {
    const num = part.endsWith('%')
      ? Math.round((parseFloat(part) / 100) * 255)
      : parseInt(part, 10);
    return num.toString(16).padStart(2, '0');
  };
  return `#${parts.map(toHex).join('')}`;
}

function updateValueLabels() {
  for (const input of form.querySelectorAll('input[type="range"]')) {
    const label = document.getElementById(`${input.id}_value`);
    if (label) {
      const value = Number(input.value);
      label.textContent = input.step === '1' ? String(value) : value.toFixed(2);
    }
  }
}

function formParams() {
  const data = new FormData(form);
  return {
    figure_rotation: Number(data.get('figure_rotation')),
    global_label_scale: Number(data.get('global_label_scale')),
    parent_label_scale: Number(data.get('parent_label_scale')),
    sample_label_scale: Number(data.get('sample_label_scale')),
    notes_label_scale: Number(data.get('notes_label_scale')),
    top_title_dx: Number(data.get('top_title_dx')),
    top_title_dy: Number(data.get('top_title_dy')),
    top_subtitle_dx: Number(data.get('top_subtitle_dx') || 0),
    top_subtitle_dy: Number(data.get('top_subtitle_dy')),
    parent_left_dx: Number(data.get('parent_left_dx') || 0),
    parent_left_dy: Number(data.get('parent_left_dy')),
    parent_right_dx: Number(data.get('parent_right_dx') || 0),
    parent_right_dy: Number(data.get('parent_right_dy')),
    sample_name_dx: Number(data.get('sample_name_dx')),
    sample_name_dy: Number(data.get('sample_name_dy')),
    notes_dx: Number(data.get('notes_dx')),
    notes_dy: Number(data.get('notes_dy')),
    quadrilineatus_like: data.get('quadrilineatus_like'),
    spinulosporus_like: data.get('spinulosporus_like'),
    sample_name_color: data.get('sample_name_color'),
    stroke_color: data.get('stroke_color'),
    background_color: data.get('background_color'),
    show_top_title: document.getElementById('show_top_title').checked,
    show_top_subtitle: document.getElementById('show_top_subtitle').checked,
    show_notes: document.getElementById('show_notes').checked,
  };
}

function svgCoordinateScale(svg) {
  const viewBox = (svg.getAttribute('viewBox') || '0 0 612 612').split(/\s+/).map(Number);
  const rect = svg.getBoundingClientRect();
  return {
    x: rect.width ? viewBox[2] / rect.width : 1,
    y: rect.height ? viewBox[3] / rect.height : 1,
  };
}

function setFormValue(id, value) {
  const el = document.getElementById(id);
  if (!el) return;
  if (el.type === 'checkbox') {
    el.checked = Boolean(value);
  } else if (el.type === 'color') {
    el.value = rgbStringToHex(value);
  } else {
    el.value = value;
  }
}

function applyParamsToForm(params) {
  Object.entries(params).forEach(([key, value]) => {
    setFormValue(key, value);
  });
  updateValueLabels();
}

function attachDragHandlers() {
  const svg = previewFrame.querySelector('svg');
  if (!svg) return;
  Object.keys(DRAG_PARAM_MAP).forEach((id) => {
    const node = svg.getElementById ? svg.getElementById(id) : svg.querySelector(`#${id}`);
    if (!node) return;
    node.classList.add('draggable-label');
    node.addEventListener('pointerdown', (event) => {
      event.preventDefault();
      const [xKey, yKey] = DRAG_PARAM_MAP[id];
      const scale = svgCoordinateScale(svg);
      dragState = {
        id,
        node,
        xKey,
        yKey,
        startClientX: event.clientX,
        startClientY: event.clientY,
        startX: Number(currentParams[xKey] || 0),
        startY: Number(currentParams[yKey] || 0),
        scale,
        baseTransform: node.getAttribute('transform') || '',
      };
      node.classList.add('is-dragging');
      node.setPointerCapture?.(event.pointerId);
    });
  });
}

function updateDragPreview(event) {
  if (!dragState) return;
  const dx = (event.clientX - dragState.startClientX) * dragState.scale.x;
  const dy = (event.clientY - dragState.startClientY) * dragState.scale.y;
  const nextX = Math.round(dragState.startX + dx);
  const nextY = Math.round(dragState.startY + dy);
  const withoutPreview = dragState.baseTransform.replace(/\s*translate\(__drag__ [^)]+\)/, '').trim();
  dragState.node.setAttribute(
    'transform',
    `${withoutPreview} translate(${nextX - dragState.startX} ${nextY - dragState.startY})`.trim(),
  );
}

async function finishDrag(event) {
  if (!dragState) return;
  const { xKey, yKey, startClientX, startClientY, startX, startY, scale, node } = dragState;
  const dx = (event.clientX - startClientX) * scale.x;
  const dy = (event.clientY - startClientY) * scale.y;
  const nextX = Math.round(startX + dx);
  const nextY = Math.round(startY + dy);
  node.classList.remove('is-dragging');
  setFormValue(xKey, nextX);
  setFormValue(yKey, nextY);
  currentParams[xKey] = nextX;
  currentParams[yKey] = nextY;
  dragState = null;
  updateValueLabels();
  await rerender();
}

async function loadFigure(sample) {
  statusNode.textContent = `载入 ${sample}...`;
  const response = await fetch(`/api/figure/${sample}`);
  const payload = await response.json();
  defaultParams = payload.params;
  currentParams = { ...payload.params };
  currentSvg = payload.svg;
  applyParamsToForm(defaultParams);
  previewFrame.innerHTML = currentSvg;
  attachDragHandlers();
  statusNode.textContent = `已载入 ${sample}`;
}

async function rerender() {
  updateValueLabels();
  const sample = sampleSelect.value;
  currentParams = formParams();
  const response = await fetch(`/api/render/${sample}`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ params: currentParams }),
  });
  const payload = await response.json();
  currentSvg = payload.svg;
  previewFrame.innerHTML = currentSvg;
  attachDragHandlers();
  statusNode.textContent = `预览已更新 ${sample}`;
}

async function exportPng() {
  try {
    statusNode.textContent = '正在导出 PNG...';
    const sample = sampleSelect.value;
    const response = await fetch(`/api/export/png/${sample}`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ svg: currentSvg }),
    });
    const payload = await response.json();
    if (!response.ok) {
      throw new Error(payload.error || 'PNG 导出失败');
    }
    statusNode.textContent = `PNG 已导出到 ${payload.path}。如需查看，请点 Open Export Folder。`;
  } catch (error) {
    console.error(error);
    statusNode.textContent = `PNG 导出失败: ${error.message}`;
  }
}

async function exportSvg() {
  try {
    statusNode.textContent = '正在导出 SVG...';
    const sample = sampleSelect.value;
    const response = await fetch(`/api/export/svg/${sample}`, {
      method: 'POST',
      headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ svg: currentSvg }),
    });
    const payload = await response.json();
    if (!response.ok) {
      throw new Error(payload.error || 'SVG 导出失败');
    }
    statusNode.textContent = `SVG 已导出到 ${payload.path}。如需查看，请点 Open Export Folder。`;
  } catch (error) {
    console.error(error);
    statusNode.textContent = `SVG 导出失败: ${error.message}`;
  }
}

async function openExportDir() {
  try {
    const response = await fetch('/api/export/open-dir', { method: 'POST' });
    const payload = await response.json();
    if (!response.ok) {
      throw new Error(payload.error || '无法打开导出目录');
    }
    statusNode.textContent = `已打开导出目录：${payload.path}`;
  } catch (error) {
    console.error(error);
    statusNode.textContent = `打开导出目录失败: ${error.message}`;
  }
}

form.addEventListener('input', () => { rerender(); });
sampleSelect.addEventListener('change', () => { loadFigure(sampleSelect.value); });
window.addEventListener('pointermove', (event) => { updateDragPreview(event); });
window.addEventListener('pointerup', (event) => { finishDrag(event); });
resetButton.addEventListener('click', () => {
  applyParamsToForm(defaultParams);
  currentParams = { ...defaultParams };
  rerender();
});
exportPngButton.addEventListener('click', () => { exportPng(); });
exportSvgButton.addEventListener('click', () => { exportSvg(); });
openExportDirButton.addEventListener('click', () => { openExportDir(); });

loadFigure(sampleSelect.value).catch((error) => {
  console.error(error);
  statusNode.textContent = `加载失败: ${error.message}`;
});
