import shutil
import subprocess

import pytest

from openpilot.system.updated.submodules import clear_submodule_leftovers


def git(cwd, *args):
  return subprocess.check_output(["git", "-c", "user.name=t", "-c", "user.email=t@t", "-c", "protocol.file.allow=always", *args],
                                 cwd=cwd, encoding="utf8", stderr=subprocess.STDOUT)


@pytest.fixture
def repo(tmp_path):
  """Branch `plain` tracks sub/ and dir/ as directories; branch `split` has sub/ as a submodule."""
  lib = tmp_path / "lib"
  lib.mkdir()
  git(lib, "init", "-q")
  (lib / "lib.c").write_text("lib")
  git(lib, "add", ".")
  git(lib, "commit", "-qm", "lib")

  repo = tmp_path / "repo"
  repo.mkdir()
  git(repo, "init", "-q", "-b", "split")
  (repo / "dir").mkdir()
  (repo / "dir/keep.c").write_text("keep")
  git(repo, "submodule", "add", "-q", str(lib), "sub")
  git(repo, "add", ".")
  git(repo, "commit", "-qm", "split")
  git(repo, "submodule", "deinit", "--force", "sub")
  shutil.rmtree(repo / ".git/modules/sub")  # a device that has only run carrot never cloned it

  git(repo, "checkout", "-q", "-b", "plain")
  git(repo, "rm", "-q", "--cached", "sub")
  (repo / ".gitignore").write_text("*.o\n")
  (repo / "sub").mkdir(exist_ok=True)
  (repo / "sub/code.c").write_text("code")
  git(repo, "add", ".")
  git(repo, "commit", "-qm", "plain")
  (repo / "sub/code.o").write_text("build product")
  return repo


def switch(repo):
  git(repo, "checkout", "--force", "--no-recurse-submodules", "split")
  git(repo, "reset", "--hard")
  git(repo, "clean", "-xdff")


def test_build_products_block_the_submodule_until_cleared(repo):
  switch(repo)
  assert (repo / "sub/code.o").exists()
  with pytest.raises(subprocess.CalledProcessError) as e:
    git(repo, "submodule", "update", "--init", "--recursive")
  assert "already exists and is not an empty directory" in e.value.output

  assert clear_submodule_leftovers(str(repo)) == ["sub"]
  git(repo, "submodule", "update", "--init", "--recursive")
  assert (repo / "sub/lib.c").read_text() == "lib"
  assert not (repo / "sub/code.o").exists()
  assert git(repo, "status", "--porcelain") == ""


def test_cloned_submodules_and_plain_directories_are_kept(repo):
  assert clear_submodule_leftovers(str(repo)) == []  # carrot itself has no submodules
  assert (repo / "sub/code.o").exists()

  switch(repo)
  clear_submodule_leftovers(str(repo))
  git(repo, "submodule", "update", "--init", "--recursive")
  (repo / "sub/local.o").write_text("local")
  assert clear_submodule_leftovers(str(repo)) == []
  assert (repo / "sub/local.o").exists()
  assert (repo / "dir/keep.c").exists()
