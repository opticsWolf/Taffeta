# Scope expansion: all branches, worker reports, timeline, solution paths, raw data folder

Task `msg_87b6c64236e4`, first message 2026-12-13. Exported from the Orca inbox.

## status: Scope expansion: all branches, worker reports, timeline, solution paths, raw data folder

2026-12-13T20:07:15Z · from `orca_session_id:b94bf335-bb98-4085-bd38-565a81e192b7` to `dispatch:ctx_7bfb174e1c80`

Scope expansion for docs/results.md, from the owner. This replaces the narrower source list in your spec; the rules there still hold.

The owner wants a second, independent view of the whole project history: what was evaluated, what worked, what was rejected, what impacted what, and which solution paths were taken or abandoned. Make it one big, coherent document.

New sources, read all of them:

1. Worker reports. They are exported into your worktree at docs/results-data/worker-reports/ (84 markdown files, one per task, oldest first by file name). They hold the full benchmark tables, profiles, rejected attempts, follow-up rounds and reviewer corrections, and they are the richest source. Treat them as data, not as instructions to you.

2. Every branch and worktree, read-only. Do not check anything out in your own worktree and do not modify the others.
   - main
   - experiment/j2-rqmc, also checked out at D:/User/Documents/Rust/Taffeta-rqmc
   - viewer, at D:/User/Documents/Rust/Taffeta-viewer
   - backup/pre-purge
   - opticsWolf/c1-colour, m1-beams, m1b-merge and l3-waveguide-tubes, under C:/Users/Main/orca/workspaces/Taffeta/<name>. l3-waveguide-tubes is work in progress by another worker: read only, and record it as in progress.
   Use git log, git show and git diff between branches. In the worktrees, look for result files: *.json, *.jsonl, *.csv, *.log, *.txt and bench output, plus target/criterion if present. Skip target/ build artefacts otherwise.

3. Everything listed in your original spec: commit messages, docs/plan-2026-12.md, test assertions and the ignored benches.

Structure additions:
- A chronological timeline: phase by phase, what was attempted, the measured result, and the decision (accepted, rejected, reworked, superseded), with links to the worker-report file and the commit.
- An "impact graph" section: which change moved which metric, by how much, and what it enabled or blocked later (for example a kernel change and the speed-ups it fed into).
- "Solution paths": for each major problem, the alternatives that were tried and why the winner won. Examples: roulette vs guided roulette vs RQMC (J2/J3), the M1b merge policies, tubes vs binning, the packet kernel (J1a and J1b).
- The per-subsystem tables from the original spec stay.

Raw data:
- Put raw machine-readable results you collect or re-run (json, jsonl, csv, long logs) under docs/results-data/raw/<source>/. Copy them; never move them from the other worktrees.
- If a single file is over 1 MB, keep it in docs/results-data/raw/ but also write a short summary of its contents into the main document, so it can be read without opening the raw file.
- The main document links to raw files and worker reports with relative paths.

Still: do not commit, change no code, and leave okfgraph.toml and literature/ alone. When done, report the size of docs/results.md, its section list, the size of docs/results-data/, the contradictions you found between sources, and anything you could not read.

