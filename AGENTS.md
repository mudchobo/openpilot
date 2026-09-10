# Palisade HDA II fork

This is a fork of [sunnypilot](https://github.com/sunnypilot/sunnypilot) that adds Hyundai
Palisade / Kia Telluride 2023-24 HDA II (CAN/CAN FD blended) support, which sunnypilot does not
carry. `opendbc_repo` points at [mudchobo/opendbc](https://github.com/mudchobo/opendbc), a fork of
sunnypilot/opendbc kept in the same shape.

| | repo | branch | upstream |
|---|---|---|---|
| openpilot | `mudchobo/openpilot` | `pal23-hda2` | `sunnypilot/sunnypilot` master |
| opendbc | `mudchobo/opendbc` | `pal23-hda2` | `sunnypilot/opendbc` master |

## Branch shape: upstream history, plus exactly one commit

**Both branches are always `upstream/master` plus a single squashed fork commit.**

```
451256b2 Palisade HDA II fork          <- ours, the only commit we own
6135084c modeld_v2: ... (#1993)        <- upstream/master, untouched
047ae41c modeld_v2: ... (#1990)
...
```

Why: `git diff upstream/master` is then the entire fork, upstream commits keep their original
hashes and GitHub signatures, and there are no merge commits of ours cluttering the log.

### Syncing

Do **not** `git merge upstream/master`. That leaves our merge commits in the history and grows
the log every sync. Instead, rebuild the single commit on top of the new upstream:

```bash
# 1. opendbc first, since openpilot's submodule pointer depends on its hash
cd ../opendbc
git fetch upstream master
git rebase upstream/master        # one commit, so conflicts are resolved once
# resolve, then run the checks below

# 2. openpilot
cd ../openpilot
git fetch upstream master
git rebase upstream/master
git -C opendbc_repo fetch ../opendbc pal23-hda2 && git -C opendbc_repo checkout <new opendbc sha>
git add opendbc_repo && git rebase --continue     # if the rebase stopped on the submodule
git submodule update --init                       # upstream often moves tinygrad/panda
```

If a rebase gets messy, the tree-preserving alternative is exact and cannot lose changes:

```bash
NEW=$(git commit-tree HEAD^{tree} -p upstream/master -F msg.txt)
git reset --hard $NEW
# verify: the only diff against the old tip should be opendbc_repo
git diff-tree -r --name-only $NEW <old tip>
```

This means **every sync force-pushes** (`git push --force-with-lease`). A device that already
pulled the branch needs `git fetch && git reset --hard origin/pal23-hda2 && git submodule update
--init --recursive`, or a fresh install.

Keep the squashed commit message as the fork's manifest: one section per feature, updated when a
feature is added or removed. It is the only record of why anything here differs from upstream.

## Gotchas that will bite

- **LFS is read-only.** `.lfsconfig` points at `huggingface.co/sunnypilot/sunnypilot-lfs.git`
  (moved from GitLab upstream in 2026-10), which this fork cannot write to. Pushing anything
  LFS-tracked (`*.otf`, `*.png`, `*.ttf`, `*.wav`, `*.svg`, `*.onnx`) fails in the LFS pre-push hook.
  - For **upstream** LFS files pulled in by a sync: the object already sits in sunnypilot's public
    store, so push with `git push --no-verify` to skip the LFS pre-push hook. Clones fetch it from
    the read-only https endpoint.
  - For **our own** binaries: add a `!filter !diff !merge` exception in `.gitattributes` so they are
    stored as plain git objects. That is what the Kakao fonts do.
  - If a sync crosses an `.lfsconfig` change, the rebase checkout smudges new objects against the
    *old* endpoint and dies half-way (404). Rebase with `GIT_LFS_SKIP_SMUDGE=1`, then `git lfs pull`.
- **Never `git filter-branch` over a range containing upstream commits.** It strips their GitHub
  `gpgsig` and changes their hashes, forking them away from upstream.
- **Commits are authored as `mudchobo`**, set per-repo in `.git/config`
  (`1011214+mudchobo@users.noreply.github.com`). The global gitconfig is a work identity — do not
  let it leak into this repo.
- **Submodules do not follow a merge or rebase.** Run `git submodule update --init` afterwards;
  `openpilot/sunnypilot/models/tests` fails loudly when `tinygrad_repo` is stale.
- Some tests read blobs via `git show HEAD:...`, so they fail while a sync is uncommitted. Commit
  first, then judge test results.
- `opendbc/sunnypilot/car/car_list.json` is generated — run `opendbc/sunnypilot/car/platform_list.py`.
- `docs/CARS.md` in opendbc is stale relative to master; regenerating it adds unrelated noise, so
  leave it to sunnypilot's automation.

## Checks before pushing

```bash
# opendbc
cd ../opendbc
uv run --with ruff ruff check . && uv run --extra testing ty check
uv run --extra testing opendbc/safety/tests/misra/test_misra.sh   # the hyundai.h safety changes trip MISRA easily
uv run --extra testing unittest-parallel -j4

# openpilot
cd ../openpilot
uv run --extra testing ruff check openpilot/
uv run --extra tools scons -k -j8                 # needs the tools extra for ncurses; tinygrad model .pkl targets may fail without LLVM, that's fine
uv run --extra tools --with pyyaml python tools/test_runner.py openpilot/sunnypilot openpilot/selfdrive/ui/tests -j 8
```

Upstream replaced pytest with `tools/test_runner.py` (plain `unittest`), so tests here must not
import pytest. `uv run` rewrites `uv.lock` as a side effect — `git checkout uv.lock` before
committing.

The blended-mode safety code has no test class in `opendbc/safety/tests/test_hyundai.py`, so after
touching `hyundai.h` exercise it by hand through `libsafety_py` (SCC12 on bus 1 engaging, the 0x50
steering rate limits, the SCC11 accel limits). Upstream keeps safety state in `safety` /
`safety_setup` structs (`declarations.h`) and MISRA 14.3 rejects ternaries on constant macro
arguments, so blended variants of rx checks are separate macros rather than extra parameters.

If there is no sibling `../opendbc` clone, do the opendbc half inside `opendbc_repo` (add the
`upstream` remote there); the result is the same commit.

## Deliberate decisions

- **Torque Control Tune Version stays v0.0.** v0 (`LatControlTorqueV0`) keeps a derivative term
  that upstream's v1 dropped, and sunnypilot itself defaults away from v1 ("FIXME-SP: tuning issues").
- **Friction Reduction was removed (2026-10-22).** A setting that scaled the torque controller's
  friction down in 10% steps to damp low-speed weaving made no noticeable difference on the car,
  so it was dropped. Do not re-add it without a new reason.
- **The driver attention warning (DAW) is not ported.** It came from the original bryangerlach
  branch as a test UI. `ALERTS_364`/`DAW_Status` stays in the Palisade DBC as bus documentation,
  but nothing reads it and there is no `CarState.dawStatus`. Do not re-add it.
- **`radarUnavailable` is `True` on this platform by default**, because the Palisade DBC has no
  `Bus.radar` entry. That disables the Hyundai jerk-limited integrator, pins the braking jerk limit
  at 5.0, and leaves lead tracking vision-only. Relevant to any longitudinal-behaviour complaint.
- **Radar tracks are a minimal port, off by default (`HyundaiRadarTracks`, added 2026-12-07).**
  - **Origin:** the front radar sends 32 tracks on A-CAN (0x210–0x21F, 32-byte CAN FD, 20 Hz, two
    tracks per message). The decoder comes from yufeng66's `pal23sp-hda2` branch
    (`hyundai_radar_210_21f.py`).
  - **Detection:** `_get_params_sp` sets `HyundaiFlagsSP.RADAR_210_21F` when all 16 messages appear
    on A-CAN at fingerprinting.
  - **Gating:** `_initialize_hyundai_radar_210` keeps the flag and sets `radarUnavailable = False`
    only with the toggle on. Otherwise it clears the flag, so behaviour is unchanged.
  - **Filter:** only targets with STATE 3/4 and MOTION_STATE 1/2 (stationary, moving) become
    points.
  - **Deliberately not ported:**
    - the "lead only" mode
    - multi-bus/multi-dialect autodetection
    - `motionState` in cereal and radard
    - the radar point UI

  The toggle also switches the jerk-limited longitudinal path on, so judge it on longitudinal feel
  as much as on lead detection.
