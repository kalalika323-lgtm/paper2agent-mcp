"""Download the official Foldseek binary into this package's bin/ folder.

The LoL-align tools shell out to the `foldseek` binary published by the
Foldseek authors at mmseqs.com (same distribution the upstream project
links to). Run once after installing this package:

    python -m paper2agent_lolalign_mcp.install_foldseek

Alternatively set the FOLDSEEK_BIN environment variable, or put any
`foldseek` binary on your PATH.
"""
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

URLS = {
    ("Darwin", None): "https://mmseqs.com/foldseek/foldseek-osx-universal.tar.gz",
    ("Linux", "aarch64"): "https://mmseqs.com/foldseek/foldseek-linux-arm64.tar.gz",
    ("Linux", "arm64"): "https://mmseqs.com/foldseek/foldseek-linux-arm64.tar.gz",
    ("Linux", None): "https://mmseqs.com/foldseek/foldseek-linux-avx2.tar.gz",
}


def main() -> int:
    system = platform.system()
    arch = platform.machine()
    url = URLS.get((system, arch)) or URLS.get((system, None))
    if not url:
        print(f"Unsupported platform: {system} {arch}", file=sys.stderr)
        return 1
    bin_dir = Path(__file__).resolve().parent / "bin"
    bin_dir.mkdir(exist_ok=True)
    target = bin_dir / "foldseek"
    if target.exists():
        print(f"foldseek already present: {target}")
        return 0
    print(f"Downloading official Foldseek binary: {url}")
    with tempfile.TemporaryDirectory() as td:
        archive = Path(td) / "foldseek.tar.gz"
        urllib.request.urlretrieve(url, archive)
        with tarfile.open(archive) as tf:
            member = next(m for m in tf.getmembers() if m.name.endswith("bin/foldseek"))
            member.name = "foldseek"
            tf.extract(member, td)
        shutil.move(str(Path(td) / "foldseek"), target)
    target.chmod(0o755)
    out = subprocess.run([str(target), "version"], capture_output=True, text=True)
    print(f"Installed: {target} ({out.stdout.strip() or out.stderr.strip()})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
