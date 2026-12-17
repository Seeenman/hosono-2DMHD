# analysis

Analysis, figure, and batch-setup scripts from the runs in `_simulations/`.
That folder is git-ignored because of its size, so the scripts are kept here.
Each subfolder is named after the `_simulations/` folder its scripts came from:

| folder | copied from |
|---|---|
| `fluxCT4_explained/` | `_simulations/fluxCT4_explained/scripts/` |
| `GPCT_2026-10-22/` | `_simulations/GPCT_2026-10-22/scripts/` (GPCT-impl worktree) |
| `GPCT_2026-10-25/` | `_simulations/GPCT_2026-10-25/scripts/` |
| `SSPRK104_2026-10-25/` | `_simulations/SSPRK104_2026-10-25/` |

The `batch_*.json` files are `hosrunner` batch inputs.

Some scripts, mostly in `SSPRK104_2026-10-25/`, hard-code absolute paths to the
run data on the desktop. They record how figures and runs were made. Edit the
paths before rerunning them somewhere else.
