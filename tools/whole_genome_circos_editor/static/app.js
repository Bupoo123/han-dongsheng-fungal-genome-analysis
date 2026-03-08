const form = document.getElementById('controls-form');
const preview = document.getElementById('preview');
const statusNode = document.getElementById('status');
const sampleNode = document.getElementById('sample');
const themeNode = document.getElementById('theme_id');
const themeDescription = document.getElementById('theme-description');
const resetButton = document.getElementById('reset');
const exportPngButton = document.getElementById('export-png');
const exportSvgButton = document.getElementById('export-svg');
const openExportDirButton = document.getElementById('open-export-dir');

let defaultParams = {};
let currentParams = {};
let themes = {};
let currentSvg = '';
let dragState = null;
let dragNode = null;

function updateValueLabels() {
  for (const input of form.querySelectorAll('input[type="range"]')) {
    const label = document.getElementById(`${input.id}_value`);
    if (label) {
      const value = Number(input.value);
      label.textContent = input.step === '1' ? String(value) : value.toFixed(2);
    }
  }
}

function paramsFromForm() {
  const data = new FormData(form);
  return {
    theme_id: data.get('theme_id'),
    label_mode: data.get('label_mode'),
    label_density: data.get('label_density'),
    font_scale: Number(data.get('font_scale')),
    outer_ring_width: Number(data.get('outer_ring_width')),
    histogram_width: Number(data.get('histogram_width')),
    gc_track_offset: Number(data.get('gc_track_offset')),
    track_gap: Number(data.get('track_gap')),
    title_dx: currentParams.title_dx || 0,
    title_dy: currentParams.title_dy || 0,
  };
}

function applyParamsToForm(params) {
  Object.entries(params).forEach(([key, value]) => {
    const input = document.getElementById(key);
    if (input) input.value = value;
  });
  updateValueLabels();
}

function updateThemeDescription() {
  const theme = themes[themeNode.value];
  themeDescription.textContent = theme ? theme.description : '';
}

function attachDragHandlers() {
  const svg = preview.querySelector('svg');
  const title = preview.querySelector('#figure-title');
  if (!svg || !title) return;
  title.style.cursor = 'move';
  title.addEventListener('pointerdown', (event) => {
    event.preventDefault();
    const viewBox = (svg.getAttribute('viewBox') || '0 0 1200 1200').split(/\s+/).map(Number);
    const rect = svg.getBoundingClientRect();
    const scaleX = rect.width ? viewBox[2] / rect.width : 1;
    const scaleY = rect.height ? viewBox[3] / rect.height : 1;
    dragState = {
      startClientX: event.clientX,
      startClientY: event.clientY,
      startDx: Number(currentParams.title_dx || 0),
      startDy: Number(currentParams.title_dy || 0),
      scaleX,
      scaleY,
    };
    dragNode = title;
    title.setPointerCapture?.(event.pointerId);
  });
}

function updateDragPreview(event) {
  if (!dragState || !dragNode) return;
  const dx = (event.clientX - dragState.startClientX) * dragState.scaleX;
  const dy = (event.clientY - dragState.startClientY) * dragState.scaleY;
  dragNode.setAttribute('x', Number(dragNode.dataset.baseX || 0) + dragState.startDx + dx);
  dragNode.setAttribute('y', Number(dragNode.dataset.baseY || 0) + dragState.startDy + dy);
}

async function finishDrag(event) {
  if (!dragState) return;
  const dx = (event.clientX - dragState.startClientX) * dragState.scaleX;
  const dy = (event.clientY - dragState.startClientY) * dragState.scaleY;
  currentParams.title_dx = Math.round(dragState.startDx + dx);
  currentParams.title_dy = Math.round(dragState.startDy + dy);
  dragState = null;
  dragNode = null;
  await rerender();
}

async function loadFigure(sample) {
  statusNode.textContent = `Loading ${sample}...`;
  const response = await fetch(`/api/figure/${sample}`);
  const payload = await response.json();
  themes = payload.themes || {};
  defaultParams = payload.params;
  currentParams = { ...payload.params };
  currentSvg = payload.svg;
  applyParamsToForm(defaultParams);
  preview.innerHTML = currentSvg;
  attachDragHandlers();
  updateThemeDescription();
  statusNode.textContent = `${sample} ready`;
}

async function rerender() {
  updateValueLabels();
  currentParams = paramsFromForm();
  updateThemeDescription();
  const response = await fetch(`/api/render/${sampleNode.value}`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ params: currentParams }),
  });
  const payload = await response.json();
  currentSvg = payload.svg;
  currentParams = { ...payload.params };
  preview.innerHTML = currentSvg;
  attachDragHandlers();
  statusNode.textContent = `${sampleNode.value} preview updated`;
}

async function exportFigure(kind) {
  statusNode.textContent = `Exporting ${kind.toUpperCase()}...`;
  const response = await fetch(`/api/export/${kind}/${sampleNode.value}`, {
    method: 'POST',
    headers: { 'Content-Type': 'application/json' },
    body: JSON.stringify({ svg: currentSvg }),
  });
  const payload = await response.json();
  statusNode.textContent = `${kind.toUpperCase()} exported to ${payload.path}`;
}

async function openExportDir() {
  const response = await fetch('/api/export/open-dir', { method: 'POST' });
  const payload = await response.json();
  statusNode.textContent = `Export folder opened: ${payload.path}`;
}

sampleNode.addEventListener('change', () => loadFigure(sampleNode.value));
form.addEventListener('input', () => rerender());
window.addEventListener('pointermove', (event) => updateDragPreview(event));
window.addEventListener('pointerup', (event) => finishDrag(event));
resetButton.addEventListener('click', () => {
  applyParamsToForm(defaultParams);
  currentParams = { ...defaultParams };
  rerender();
});
exportPngButton.addEventListener('click', () => exportFigure('png'));
exportSvgButton.addEventListener('click', () => exportFigure('svg'));
openExportDirButton.addEventListener('click', () => openExportDir());

loadFigure(sampleNode.value);
