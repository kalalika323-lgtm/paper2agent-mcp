"""Create a Foldseek protein structure database (AA + 3Di + C-alpha coordinates) for LoL-align."""
import os
import re
import shutil
import subprocess
from pathlib import Path

from p2m_runtime import output_dir as _outdir, p2m_tool, package_dir, result


def _find_foldseek() -> str:
    pkg_bin = package_dir() / "bin" / "foldseek"
    if pkg_bin.is_file() and os.access(pkg_bin, os.X_OK):
        return str(pkg_bin)
    env_bin = os.environ.get("FOLDSEEK_BIN")
    if env_bin and Path(env_bin).is_file() and os.access(env_bin, os.X_OK):
        return str(Path(env_bin).resolve())
    which_bin = shutil.which("foldseek")
    if which_bin:
        return which_bin
    raise FileNotFoundError(
        "foldseek binary not found in <package_dir>/bin/foldseek, $FOLDSEEK_BIN, or PATH. Run `bash install.sh` first."
    )


@p2m_tool
def lolalign_createdb(
    structure_path: str,
    db_name: str = "structdb",
    chain_name_mode: int = 0,
    mask_bfactor_threshold: float = 0.0,
    threads: int = 2,
    output_dir: str | None = None,
) -> dict:
    """Index PDB/mmCIF (.pdb, .cif, .gz) protein structures into a Foldseek database with C-alpha coordinates and 3Di states for LoL-align."""
    if not structure_path or not str(structure_path).strip():
        raise ValueError("structure_path must be a non-empty file or directory path.")
    src = Path(structure_path)
    if not src.exists():
        raise FileNotFoundError(f"Input structure_path does not exist: {structure_path}")
    if src.is_dir() and not any(p.is_file() for p in src.rglob("*")):
        raise ValueError(f"Input structure directory contains no files: {structure_path}")
    if not re.match(r"^[A-Za-z0-9_.-]+$", db_name):
        raise ValueError(f"Invalid db_name {db_name!r}; use only alphanumeric, '_', '.', or '-'.")
    if chain_name_mode not in (0, 1):
        raise ValueError("chain_name_mode must be 0 (auto) or 1 (always append chain ID).")
    if not (0.0 <= mask_bfactor_threshold <= 100.0):
        raise ValueError("mask_bfactor_threshold must be between 0.0 and 100.0.")
    if threads < 1:
        raise ValueError("threads must be >= 1.")

    foldseek_bin = _find_foldseek()
    out = _outdir("lolalign_createdb", output_dir)
    db_prefix = out / db_name

    cmd = [
        foldseek_bin,
        "createdb",
        str(src.resolve()),
        str(db_prefix),
        "--chain-name-mode",
        str(chain_name_mode),
        "--mask-bfactor-threshold",
        str(mask_bfactor_threshold),
        "--write-lookup",
        "1",
        "--threads",
        str(threads),
        "-v",
        "2",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"foldseek createdb failed (rc={proc.returncode}): {(proc.stderr or proc.stdout)[-800:]}")

    lookup_file = Path(f"{db_prefix}.lookup")
    index_file = Path(f"{db_prefix}.index")
    ca_file = Path(f"{db_prefix}_ca")
    ss_file = Path(f"{db_prefix}_ss")
    if not lookup_file.is_file() or not ca_file.is_file() or not ss_file.is_file():
        raise RuntimeError("foldseek createdb did not produce expected lookup, _ca, and _ss database files.")

    chain_names = []
    for line in lookup_file.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.strip().split("\t")
        if len(parts) >= 2:
            chain_names.append(parts[1])
    if not chain_names:
        raise ValueError("foldseek createdb indexed 0 valid protein chains from structure_path.")

    total_residues = 0
    if index_file.is_file():
        for line in index_file.read_text(encoding="utf-8", errors="replace").splitlines():
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                # Each sequence record in MMseqs/Foldseek ends with newline + null byte
                total_residues += max(0, int(parts[2]) - 2)

    return result(
        f"Indexed {len(chain_names)} protein chain(s) ({total_residues} total residues) into Foldseek LoL-align database '{db_name}'.",
        outputs={
            "db_path": db_prefix,
            "lookup_tsv": lookup_file,
            "ca_db_path": ca_file,
            "ss_db_path": ss_file,
        },
        metrics={
            "db_name": db_name,
            "num_entries": len(chain_names),
            "total_residues": total_residues,
            "chain_names": chain_names[:25],
        },
    )
