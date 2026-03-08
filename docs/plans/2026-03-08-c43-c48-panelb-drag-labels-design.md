# C43/C48 Panel B Label Dragging Design

**Goal**

Add direct mouse dragging for the major labels in the local Panel B editor while keeping plot rotation isolated to the circular plot only.

**Scope**

This increment adds drag support only for these label groups:
- top title
- top subtitle
- left parent label
- right parent label
- sample name
- bottom notes block

Small per-contig labels remain non-draggable.

**Interaction**

- Hovering a draggable label shows a move cursor
- Mouse drag updates that label group's x/y offset in the current parameter state
- Right-side numeric sliders remain available for fine adjustment and reset
- Export uses the current dragged positions

**Technical Approach**

- Keep label movement as parameter updates, not freeform DOM-only edits
- Mark draggable label groups in the rendered SVG after preview insertion
- Use pointer events on the embedded SVG DOM to track drag deltas in screen space
- Convert drag deltas directly into the existing label offset params
- Re-render after drag end, not every pixel, to avoid excessive network calls
- During drag, apply temporary client-side transforms for responsive feedback

**Why This Approach**

This keeps the editor state serializable and export-safe while making the interaction much more usable than pure sliders.
