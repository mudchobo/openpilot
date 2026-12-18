"""Clear the way for submodules when switching to a branch that has them."""
import os
import shutil

from openpilot.system.updated.process import run


def clear_submodule_leftovers(repo: str) -> list[str]:
  """Remove what carrot's build left in directories that are submodules in the checked-out branch.

  carrot keeps panda, opendbc_repo etc. as plain directories. After switching to a branch where they
  are submodules, `git clean -xdff` skips them, so ignored build products stay behind and
  `git submodule update` refuses to clone into them. Submodules that are already cloned have a
  .git entry and are left alone.
  """
  removed = []
  for entry in run(["git", "ls-files", "--stage", "-z"], repo).split("\0"):
    info, _, path = entry.partition("\t")
    if not info.startswith("160000 "):
      continue
    full = os.path.join(repo, path)
    if os.path.isdir(full) and not os.path.islink(full) and os.listdir(full) and not os.path.lexists(os.path.join(full, ".git")):
      shutil.rmtree(full)
      removed.append(path)
  return removed
