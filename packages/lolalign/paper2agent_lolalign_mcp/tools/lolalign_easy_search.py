"""Probabilistic protein structure search using LoL-align inside Foldseek (--alignment-type 3)."""
import csv
import math
import os
import re
import shutil
import subprocess
import tempfile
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


def _count_aligned_pairs(cigar: str) -> int:
    return sum(int(n) for n, op in re.findall(r"(\d+)([MID])", cigar or "") if op == "M")


@p2m_tool
def lolalign_easy_search(
    query_path: str,
    target_path: str,
    multidomain: int = 1,
    exhaustive_search: bool = False,
    candidate_seeds: int = 10,
    refine_seeds: int = 3,
    min_prob: float = 0.0,
    min_lol_score: float = 0.0,
    sensitivity: float = 9.5,
    max_seqs: int = 1000,
    coverage_threshold: float = 0.0,
    cov_mode: int = 0,
    threads: int = 2,
    output_dir: str | None = None,
) -> dict:
    """Search query protein structure(s) against target structure(s) or Foldseek DB with LoL-align (--alignment-type 3)."""
    if not query_path or not Path(query_path).exists():
        raise FileNotFoundError(f"query_path does not exist: {query_path}")
    if not target_path or not Path(target_path).exists():
        raise FileNotFoundError(f"target_path does not exist: {target_path}")
    if multidomain not in (0, 1):
        raise ValueError("multidomain must be 0 (single-domain length-normalized) or 1 (multidomain).")
    if candidate_seeds < 1:
        raise ValueError("candidate_seeds must be >= 1.")
    if refine_seeds < 1 or refine_seeds > candidate_seeds:
        raise ValueError("refine_seeds must satisfy 1 <= refine_seeds <= candidate_seeds.")
    if not (0.0 <= min_prob <= 1.0):
        raise ValueError("min_prob must be between 0.0 and 1.0.")
    if not (0.0 <= coverage_threshold <= 1.0):
        raise ValueError("coverage_threshold must be between 0.0 and 1.0.")
    if cov_mode not in (0, 1, 2, 3, 4, 5):
        raise ValueError("cov_mode must be an integer in 0..5.")
    if sensitivity <= 0:
        raise ValueError("sensitivity must be > 0.")
    if max_seqs < 1:
        raise ValueError("max_seqs must be >= 1.")
    if threads < 1:
        raise ValueError("threads must be >= 1.")

    foldseek_bin = _find_foldseek()
    out = _outdir("lolalign_easy_search", output_dir)
    raw_tsv = out / "raw_foldseek.tsv"
    hits_tsv = out / "hits.tsv"

    fs_cols = (
        "query,target,fident,alnlen,qlen,tlen,qcov,tcov,"
        "evalue,bits,prob,lddt,qtmscore,ttmscore,alntmscore,rmsd,qstart,qend,tstart,tend,cigar"
    )

    with tempfile.TemporaryDirectory(prefix="p2m_fs_search_") as tmp_work:
        cmd = [
            foldseek_bin,
            "easy-search",
            str(Path(query_path).resolve()),
            str(Path(target_path).resolve()),
            str(raw_tsv),
            str(Path(tmp_work) / "tmp"),
            "--alignment-type",
            "3",
            "--lolalign-multidomain",
            str(multidomain),
            "--candidate-seeds",
            str(candidate_seeds),
            "--refine-seeds",
            str(refine_seeds),
            "-s",
            str(sensitivity),
            "--max-seqs",
            str(max_seqs),
            "-c",
            str(coverage_threshold),
            "--cov-mode",
            str(cov_mode),
            "--exhaustive-search",
            "1" if exhaustive_search else "0",
            "--format-mode",
            "4",
            "--format-output",
            fs_cols,
            "--threads",
            str(threads),
            "-v",
            "2",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0 or not raw_tsv.is_file():
            raise RuntimeError(f"foldseek easy-search failed (rc={proc.returncode}): {(proc.stderr or proc.stdout)[-800:]}")

    out_fields = [
        "query", "target", "lol_score", "lol_prob", "lddt", "lddt_precision", "lddt_gscore",
        "qtmscore", "ttmscore", "alntmscore", "rmsd", "fident", "alnlen", "n_aligned_residues",
        "qlen", "tlen", "qcov", "tcov", "qstart", "qend", "tstart", "tend", "cigar",
    ]

    rows = []
    total_raw = 0
    with raw_tsv.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            total_raw += 1
            lol_score = float(r["evalue"])
            lol_prob = float(r["prob"])
            if lol_prob < min_prob or lol_score < min_lol_score:
                continue
            qlen = int(r["qlen"])
            lddt = float(r["lddt"])
            n_aln = _count_aligned_pairs(r["cigar"])
            lddt_prec = min(1.0, lddt * float(qlen) / float(n_aln)) if (n_aln > 0 and qlen > 0) else 0.0
            lddt_g = math.sqrt(max(0.0, lddt_prec * lddt))
            rows.append({
                "query": r["query"],
                "target": r["target"],
                "lol_score": round(lol_score, 5),
                "lol_prob": round(lol_prob, 5),
                "lddt": round(lddt, 5),
                "lddt_precision": round(lddt_prec, 5),
                "lddt_gscore": round(lddt_g, 5),
                "qtmscore": round(float(r["qtmscore"]), 5),
                "ttmscore": round(float(r["ttmscore"]), 5),
                "alntmscore": round(float(r["alntmscore"]), 5),
                "rmsd": round(float(r["rmsd"]), 4),
                "fident": round(float(r["fident"]), 4),
                "alnlen": int(r["alnlen"]),
                "n_aligned_residues": n_aln,
                "qlen": qlen,
                "tlen": int(r["tlen"]),
                "qcov": round(float(r["qcov"]), 4),
                "tcov": round(float(r["tcov"]), 4),
                "qstart": int(r["qstart"]),
                "qend": int(r["qend"]),
                "tstart": int(r["tstart"]),
                "tend": int(r["tend"]),
                "cigar": r["cigar"],
            })

    rows.sort(key=lambda x: (x["query"], -x["lol_prob"], -x["lol_score"]))

    with hits_tsv.open("w", encoding="utf-8", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=out_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    top_hit = None
    if rows:
        best = max(rows, key=lambda x: (x["lol_prob"], x["lol_score"]))
        top_hit = {
            "query": best["query"],
            "target": best["target"],
            "lol_score": best["lol_score"],
            "lol_prob": best["lol_prob"],
            "lddt": best["lddt"],
            "lddt_gscore": best["lddt_gscore"],
            "qtmscore": best["qtmscore"],
            "rmsd": best["rmsd"],
            "fident": best["fident"],
        }

    n_high_prob = sum(1 for r in rows if r["lol_prob"] >= 0.9)
    return result(
        f"LoL-align search returned {len(rows)} hit(s) ({n_high_prob} with P_hom >= 0.90) from {total_raw} candidate alignment(s).",
        outputs={
            "hits_tsv": hits_tsv,
            "raw_foldseek_tsv": raw_tsv,
        },
        metrics={
            "total_raw_hits": total_raw,
            "filtered_hits": len(rows),
            "hits_prob_ge_0_9": n_high_prob,
            "unique_queries": len({r["query"] for r in rows}),
            "unique_targets": len({r["target"] for r in rows}),
            "multidomain": multidomain,
            "exhaustive_search": exhaustive_search,
            "top_hit": top_hit,
        },
    )
