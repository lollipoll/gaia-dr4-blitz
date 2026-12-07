"""Exercise only the staging and link checks using a disposable index and object store."""
import json
import os
from pathlib import Path
import posixpath
import re
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.parse import unquote, urlsplit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
KIT = "outreach/WAVE1B_COMPACT_REMNANTS_20261202"


def run():
    script = (ROOT / KIT / "publish_github_wave1b.sh").read_text()
    preparatory = script.split("if git diff --cached", 1)[0]
    match = re.search(r"^git add (.*?)\n\n", preparatory, re.M | re.S)
    add = shlex.split(match[1].replace("\\\n", " "))
    assert all((ROOT / item).exists() for item in add)
    code = preparatory.split("./.venv/bin/python -c '\n", 1)[1].split("\n'\n", 1)[0]
    head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    with TemporaryDirectory(dir=ROOT, prefix=".wave1b-index-") as temp:
        work = Path(temp)
        obj = work / "objects"
        obj.mkdir()
        base_objects = subprocess.check_output(["git", "rev-parse", "--path-format=absolute", "--git-path", "objects"], cwd=ROOT,text=True).strip()
        env = dict(os.environ, GIT_INDEX_FILE=str(work / "index"), GIT_OBJECT_DIRECTORY=str(obj),
                   GIT_ALTERNATE_OBJECT_DIRECTORIES=base_objects)

        def git(*args):
            return subprocess.check_output(["git", *args],cwd=ROOT,env=env,text=True)

        git("read-tree", head)
        git("add", "--", *add)
        embedded = subprocess.run([sys.executable, "-c", code],cwd=ROOT,env=env,capture_output=True,text=True)
        tracked = set(git("ls-files", "-z").rstrip("\0").split("\0"))
        dirs = {str(parent) for path in tracked for parent in Path(path).parents}
        grouped = {s: sum(t.startswith(s) for t in tracked) for s in add if s.startswith("review/")}
        docs = sorted(p for p in tracked if p.endswith(".md") and (p.startswith(KIT + "/")
                      or p.startswith("review/2026-12-02-wave1b-") or p == "WAVE1B_DISCOVERY_DOSSIER.md"))
        broken = []
        host = []
        relative = 0
        for p in docs:
            for target in re.findall(r"\[[^\]]*\]\(([^)]+)\)", git("show", ":" + p)):
                url = urlsplit(target.strip("<>"))
                if url.scheme == "file":
                    host.append(dict(document=p, target=target))
                elif not url.scheme and url.path:
                    key = posixpath.normpath(posixpath.join(posixpath.dirname(p),unquote(url.path)))
                    relative += 1
                    if key not in tracked and key not in dirs:
                        broken.append(dict(document=p,target=target))
        return dict(base_commit=head, staged_review_directories=grouped, markdown_documents=len(docs),
                    embedded_exit=embedded.returncode, embedded_output=(embedded.stdout+embedded.stderr).strip(),
                    relative_links_checked_in_index_blobs=relative, missing_relative_targets=broken,
                    host_file_links=host)


if __name__ == "__main__":
    rec = run()
    (HERE/"staging_checks.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(rec["embedded_output"], "Missing relative:", len(rec["missing_relative_targets"]), "File URLs:", len(rec["host_file_links"]))
