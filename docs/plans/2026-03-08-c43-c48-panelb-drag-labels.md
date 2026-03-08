# C43/C48 Panel B Label Dragging Implementation Plan

> **For Claude:** REQUIRED SUB-SKILL: Use superpowers:executing-plans to implement this plan task-by-task.

**Goal:** Add mouse dragging for major label groups in the local Panel B editor while preserving export correctness.

**Architecture:** Extend the existing label-offset parameter model and SVG adapter, then add frontend drag wiring on top of the live preview DOM. Exports keep using the same current SVG state, so dragged positions persist naturally.

**Tech Stack:** Python 3, Flask, XML/SVG transforms, plain HTML/CSS/JavaScript, pytest.

---

### Task 1: Add tests for draggable label offsets and frontend drag affordances
### Task 2: Implement frontend drag interaction for major labels
### Task 3: Verify drag state persists through render and export
