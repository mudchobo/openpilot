# Palisade HDA II fork

This is a fork of [sunnypilot](https://github.com/sunnypilot/sunnypilot) that adds Hyundai
Palisade / Kia Telluride 2023-24 HDA II (CAN/CAN FD blended) support, which sunnypilot does not
carry. `opendbc_repo` points at [mudchobo/opendbc](https://github.com/mudchobo/opendbc), a fork of
sunnypilot/opendbc kept in the same shape.

| | repo | install branch | dev branch | upstream |
|---|---|---|---|---|
| openpilot | `mudchobo/openpilot` | `pal23-hda2` | `pal23-hda2-dev` | `sunnypilot/sunnypilot` master |
| opendbc | `mudchobo/opendbc` | `pal23-hda2` | `pal23-hda2-dev` | `sunnypilot/opendbc` master |
| carrot-based port | `mudchobo/openpilot` | `carrot-pal23-hda2` | `carrot-pal23-hda2-dev` | `ajouatom/openpilot` carrot-wip |

The same repo also carries a port of this support onto carrotpilot as `carrot-pal23-hda2` (see
[below](#the-carrot-based-branch-carrot-pal23-hda2)), so a device switches between the two with
Settings > Software > Target Branch.

## Branch shape: a one-commit dev branch, and a forward-only install branch

Since 2026-12-21 every fork has two branches:

| branch | shape | pushed with |
|---|---|---|
| `*-dev` | `upstream/master` plus **exactly one** squashed fork commit | rebase, then `--force-with-lease` |
| install (`pal23-hda2`, `carrot-pal23-hda2`) | one snapshot commit per sync, tree equal to `-dev` | plain fast-forward push only |

```
pal23-hda2-dev                            pal23-hda2
xxxxxxxx Palisade HDA II fork             yyyyyyyy Sync to sunnypilot 6135084c   <- tree = -dev
6135084c modeld_v2: ... (#1993)           59fae5ad Palisade HDA II fork          (last force-pushed tip)
047ae41c modeld_v2: ... (#1990)
...
```

Why two: on `-dev`, `git diff upstream/master` is the entire fork, upstream commits keep their
original hashes and GitHub signatures, and there are no merge commits of ours. But devices must
never see a force-push: carrot's Carrot Web git pull and auto update are `merge --ff-only`, and a
force-pushed opendbc commit that an installed openpilot pins can vanish from the remote.

Rules for the install branch:

- A snapshot's **only parent is the previous install tip**. Never add `-dev` or upstream as a second
  parent: installers clone with `--depth=1`, and a parent whose history the device lacks makes it
  download that whole history (reproduced with shallow clones on 2026-12-21). One parent means the
  device fetches just the changed files.
- openpilot's install snapshot pins `opendbc_repo` to the **opendbc install snapshot**, not to the
  opendbc dev commit, so the pinned commit stays reachable after `-dev` is force-pushed. The trees
  are otherwise identical to `pal23-hda2-dev`.
- Never edit, rebase or force-push an install branch. Its log shows only snapshots; read history
  and the fork manifest on `-dev`.

### Syncing

Do **not** `git merge upstream/master`. Rebuild the single commit on `-dev`, then append a snapshot
to the install branch.

```bash
# 1. opendbc dev
cd ../opendbc
git fetch upstream master && git fetch origin
git checkout pal23-hda2-dev
git rebase upstream/master        # one commit, so conflicts are resolved once
# resolve, then run the checks below
git push --force-with-lease origin pal23-hda2-dev

# 2. opendbc install snapshot (skip if `git diff --quiet origin/pal23-hda2 pal23-hda2-dev` is clean)
OSNAP=$(git commit-tree 'pal23-hda2-dev^{tree}' -p origin/pal23-hda2 \
  -m "Sync to sunnypilot/opendbc $(git rev-parse --short upstream/master)" \
  -m "Snapshot of pal23-hda2-dev $(git rev-parse --short pal23-hda2-dev).")
git push origin ${OSNAP}:refs/heads/pal23-hda2 && git branch -f pal23-hda2 $OSNAP
git fetch origin

# 3. openpilot dev: its submodule pointer is the opendbc *dev* commit
cd ../openpilot
git fetch upstream master && git fetch origin
git checkout pal23-hda2-dev
git rebase upstream/master
git -C opendbc_repo fetch origin pal23-hda2-dev && git -C opendbc_repo checkout FETCH_HEAD
git add opendbc_repo && git rebase --continue     # or `git commit --amend` if the rebase finished
git submodule update --init                       # upstream often moves tinygrad/panda
# run the checks below
git push --no-verify --force-with-lease origin pal23-hda2-dev

# 4. openpilot install snapshot: same tree, opendbc_repo pinned to the opendbc install tip
OSNAP=$(git -C ../opendbc rev-parse origin/pal23-hda2)
IDX=$(mktemp)
GIT_INDEX_FILE=$IDX git read-tree pal23-hda2-dev
GIT_INDEX_FILE=$IDX git update-index --cacheinfo 160000,$OSNAP,opendbc_repo
TREE=$(GIT_INDEX_FILE=$IDX git write-tree); rm -f $IDX
git diff --name-only pal23-hda2-dev $TREE          # empty, or only opendbc_repo
SNAP=$(git commit-tree $TREE -p origin/pal23-hda2 \
  -m "Sync to sunnypilot $(git rev-parse --short upstream/master)" \
  -m "Snapshot of pal23-hda2-dev $(git rev-parse --short pal23-hda2-dev).")
git push --no-verify origin ${SNAP}:refs/heads/pal23-hda2 && git branch -f pal23-hda2 $SNAP
```

If a snapshot push is rejected as non-fast-forward, the install branch moved elsewhere: fetch and
rebuild the snapshot, never force it.

If a rebase gets messy, the tree-preserving alternative is exact and cannot lose changes:

```bash
NEW=$(git commit-tree HEAD^{tree} -p upstream/master -F msg.txt)
git reset --hard $NEW
# verify: the only diff against the old tip should be opendbc_repo
git diff-tree -r --name-only $NEW <old tip>
```

Install branches were force-pushed on every sync until 2026-12-21. A device still on one of those
older commits (anything but `59fae5adda` or a later snapshot) needs one realignment, with
`--depth=1` so a shallow device does not download the whole history:
`git fetch --depth=1 origin pal23-hda2 && git reset --hard FETCH_HEAD && git submodule update
--init --recursive`. Settings > Software > Target Branch also works, since `updated` checks out
`FETCH_HEAD` with `--force`. After that, ordinary updates fast-forward.

Keep the squashed `-dev` commit message as the fork's manifest: one section per feature, updated
when a feature is added or removed. Snapshot messages stay short. It is the only record of why anything here differs from upstream.

## The carrot-based branch: `carrot-pal23-hda2`

A port of the Palisade HDA II support onto [carrotpilot](https://github.com/ajouatom/openpilot)
`carrot-wip`. It lived in `mudchobo/carrotpilot` (`main`) until 2026-12-18 and moved here so devices
can switch forks from the branch picker instead of reinstalling.

- **Same shape, different upstream:** `carrot-pal23-hda2-dev` is `carrot/carrot-wip` plus one
  squashed fork commit, and `carrot-pal23-hda2` is its forward-only install branch. The `upstream`
  remote here is sunnypilot, so add carrot as its own remote and sync `-dev` by rebase:
  ```bash
  git remote add carrot https://github.com/ajouatom/openpilot.git
  git config remote.carrot.tagopt --no-tags    # carrot tags would otherwise pile up here
  git fetch carrot carrot-wip && git fetch origin
  git checkout carrot-pal23-hda2-dev && git rebase carrot/carrot-wip
  git push --no-verify --force-with-lease origin carrot-pal23-hda2-dev
  SNAP=$(git commit-tree 'carrot-pal23-hda2-dev^{tree}' -p origin/carrot-pal23-hda2 \
    -m "Sync to carrot-wip $(git rev-parse --short carrot/carrot-wip)" \
    -m "Snapshot of carrot-pal23-hda2-dev $(git rev-parse --short carrot-pal23-hda2-dev).")
  git push --no-verify origin ${SNAP}:refs/heads/carrot-pal23-hda2
  ```
  No submodule, so no pointer rewriting. The branch's own `README.md` fork section is its manual
  (sync, device updates, pre-push checks); its root `AGENTS.md` is carrot upstream's and is not
  ours to edit.
- **No submodules, no opendbc fork.** carrot keeps `opendbc_repo`, `panda` etc. as plain
  directories, and the panda safety is old-style `safety/safety/safety_hyundai.h`, so changes are
  ported by hand, not cherry-picked from `mudchobo/opendbc`. Keep blended code in its own files;
  carrot moves fast and in-place edits conflict on every sync.
- **Push with `--no-verify`.** The tip stores binaries as plain blobs (no LFS pointers), but carrot's
  history carries old commaai LFS pointers, and the LFS pre-push hook tries to upload them to this
  repo's GitHub LFS, which is over budget.
- **Switching on a device** is `updated`'s `checkout --force` + `clean -xdff` + `submodule update`
  in both directions: going to carrot it deletes former-submodule files (a stale sunnypilot
  `opendbc/safety/can.h` breaks carrot's build), going back it re-populates the submodules. Leftover
  submodule `.git` files on the carrot side are harmless. carrot runs `updated` only with the
  `SoftwareMenu` param on (default 1). Both share `/data/params`; only `LastGPSPosition` and
  `NavDestination` share a name with a different type.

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
- **`jetlink_repo` is pinned to a jetlink release** (zoompilot/jetlink v0.12.1, API 4), and the host
  app must run the same minor version. Move it on purpose and test with a host, never as a side
  effect of a sync. Jetlink lived on its own `pal23-hda2-jetlink` branch until 2026-12-18, when it
  was folded into the fork commit and that branch was deleted.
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

- **Torque Control Tune follows upstream's v1 default (2026-12-16).** The fork used to run v0
  (`LatControlTorqueV0`) because sunnypilot defaulted to it. The reason once given for v0, a derivative
  term v1 dropped, does not hold: v0's `KD` is 0.0, so that term never contributed. v0 differs in
  KP/KI (1.0/0.3 vs 0.8/0.15), its setpoint, and friction fed by error alone (threshold 0.3 vs 0.2).
  sunnypilot made v1 the default in #2169, and the fork follows that instead of pinning v0; tuning
  starts from v1 with the existing torque options. #2169's one-time migration clears a stored `0.0`
  on devices without Enforce Torque Lateral Control. With that toggle on, a stored `0.0` is treated
  as a choice and v0 stays until "Default (v1.0)" or "v1.0" is picked under Torque Settings.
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
- **Slowdown for the stock navigation's speed cameras, off by default (`HyundaiNaviCameraSlowdown`,
  added 2027-01-02, not driven yet).**
  - **Data:** opendbc's `navi_camera.py` publishes `carStateSP.naviCameraLimit/Distance` from E-CAN
    0x544 (warning bit and limit) and 0x40C (previews with distance), whether or not the toggle is on.
  - **Only the warning bit may slow the car.** Previews also arrive for cameras on roads the car does
    not take; they only supply the distance.
  - **Separate from Speed Limit Assist on purpose.** Assist asks for a button press below 80 km/h,
    does not know a camera from a plain limit, and keeps the last limit after the camera.
  - **Control:** `navi_camera_control.py` plans 0.6 m/s², and the cruise law may brake to -1.0 instead
    of -0.5 while the camera is the limiting source. openpilot longitudinal only.
