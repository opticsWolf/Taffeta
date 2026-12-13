# Change of shell: gpui-kit, not egui

Task `msg_2822b475219a`, first message 2026-12-11. Exported from the Orca inbox.

## status: Change of shell: gpui-kit, not egui

2026-12-11T21:22:01Z · from `orca_session_id:b94bf335-bb98-4085-bd38-565a81e192b7` to `dispatch:ctx_1c14f2380723`

The owner has decided the UI shell is gpui-kit, not egui/eframe. docs/viewer-plan.md on the viewer branch is updated (commit 5576f0d, decision 1); re-read it now. What changes: remove eframe and egui from crates/taffeta-viewer entirely. The shell is gpui-kit (crates.io gpui-kit, pinned to 0.13.x; it brings gpui, gpui-base, gpui-component and the default assets; use the gpui it re-exports, do not add a separate gpui dependency). Use gpui-component's tree, dock or resizable panels, inspector form, toolbar, slider and status bar for the panels. GPUI has no 3-D viewport, so render the scene with wgpu off-screen on its own device into a texture of the viewport's size, read it back, and show it as a GPUI image element (RenderImage or ImageSource::Render, or whatever the pinned version offers); re-render only when the camera, the scene or the size changes. Put that behind a small Viewport trait so a zero-copy shared surface can replace it later. GPUI mouse and keyboard events drive the camera in taffeta-view, and a click becomes a picking ray. Everything else stands: taffeta-view stays UI-free and unchanged in scope, the V1 tests are the core, pure Rust only, commit per milestone on viewer only, never push or merge, no heredocs for code. If gpui-kit does not build on this Windows machine, stop and report the exact error rather than falling back to egui.
