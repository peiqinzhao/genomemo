"""Nothing that would be published may name the person or the machine it was written on.

Looks at every file git would publish (tracked or untracked-but-not-ignored); before `git init`
it walks the tree with the same exclusions as .gitignore. Fails on: the home directory or login
name of whoever runs the test, any other absolute home path, and e-mail addresses.
"""

from __future__ import annotations

import getpass
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SKIP_DIRS = {
    "data", ".venv", "node_modules", "dist", "screenshots", "__pycache__", ".pytest_cache", ".ruff_cache",
    ".git", ".idea", ".vscode", ".claude",
}  # fmt: skip
SKIP_NAMES = {"uv.lock", "package-lock.json", ".DS_Store"}  # generated; hold registry URLs, not our text
SKIP_SUFFIXES = {".log", ".pyc", ".png", ".jpg", ".ico", ".woff2", ".parquet", ".gz"}

HOME_PATH = re.compile(r"(/Users/|/home/|C:\\Users\\)([A-Za-z0-9._-]+)")
# Names that are not a person: placeholders used in the docs, and the stock accounts of cloud images and CI
# (a machine whose login is "ubuntu" must not fail because the README mentions Ubuntu).
PLACEHOLDER_USERS = {"you", "me", "user", "username", "name", "alice", "example", "runner", "shared",
                     "root", "admin", "ubuntu", "debian", "fedora", "centos", "ec2-user", "azureuser", "vagrant",
                     "docker", "codespace", "gitpod", "vscode", "jovyan", "circleci", "node", "nobody"}  # fmt: skip
EMAIL = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}")
ALLOWED_EMAILS = {"noreply@anthropic.com", "git@github.com"}
ALLOWED_EMAIL_DOMAINS = ("example.com", "example.org", "users.noreply.github.com")


def published_files() -> list[Path]:
    if (ROOT / ".git").exists():
        out = subprocess.run(
            ["git", "ls-files", "-z", "--cached", "--others", "--exclude-standard"],
            cwd=ROOT, capture_output=True, check=True,
        ).stdout  # fmt: skip
        files = [ROOT / name for name in out.decode().split("\0") if name]
    else:
        files = [p for p in ROOT.rglob("*") if not SKIP_DIRS & set(p.relative_to(ROOT).parts)]
    return [
        p for p in files
        if p.is_file() and p.name not in SKIP_NAMES and p.suffix not in SKIP_SUFFIXES and not p.name.startswith(".env")
    ]  # fmt: skip


def problems(text: str, login: str) -> list[str]:
    found = []
    for m in HOME_PATH.finditer(text):
        if m.group(2).lower() not in PLACEHOLDER_USERS:
            found.append(f"home path {m.group(1)}<name>")
    if len(login) >= 4 and login.lower() not in PLACEHOLDER_USERS and login.lower() in text.lower():
        found.append("the login name of this machine's user")
    for m in EMAIL.finditer(text):
        address = m.group(0).lower()
        if address not in ALLOWED_EMAILS and not address.endswith(ALLOWED_EMAIL_DOMAINS):
            found.append("an e-mail address")
    return sorted(set(found))


def test_published_files_name_no_person_and_no_machine():
    login = getpass.getuser()
    bad = {}
    files = published_files()
    assert len(files) > 20, "the file walk found almost nothing: check ROOT and the exclusions"
    for path in files:
        try:
            text = path.read_text(encoding="utf-8")
        except UnicodeDecodeError:
            continue
        hits = problems(text, login)
        if hits:
            bad[str(path.relative_to(ROOT))] = hits
    assert not bad, f"personal or machine-specific text in files that would be published: {bad}"


def test_the_check_itself_catches_what_it_should():
    assert problems("see /Users/" + "jane.doe/x", "nobody") == ["home path /Users/<name>"]
    assert problems("mail jane" + "@" + "corp.io now", "nobody") == ["an e-mail address"]
    assert problems("run as someone_real here", "someone_real") == ["the login name of this machine's user"]
    assert problems("cd /Users/you/genomemo; Co-Authored-By: x <noreply@anthropic.com>", "nobody") == []
