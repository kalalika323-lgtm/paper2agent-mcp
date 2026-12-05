"""Structure-based clustering powered by LoL-align inside Foldseek (easy-cluster --alignment-type 3)."""
import csv
import os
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


@p2m_tool
def lolalign_easy_cluster(
    structures_path: str,
    coverage_threshold: float = 0.5,
    cov_mode: int = 0,
    min_seq_id: float = 0.0,
    sensitivity: float = 7.5,
    cluster_mode: int = 0,
    threads: int = 2,
    output_dir: str | None = None,
) -> dict:
    """Cluster a protein structure collection or Foldseek DB into homologous structural families/superfamilies using LoL-align (--alignment-type 3)."""
    if not structures_path or not Path(structures_path).exists():
        raise FileNotFoundError(f"structures_path does not exist: {structures_path}")
    src = Path(structures_path)
    if src.is_dir() and not any(p.is_file() for p in src.rglob("*")):
        raise ValueError(f"Input directory contains no structure files: {structures_path}")
    if not (0.0 <= coverage_threshold <= 1.0):
        raise ValueError("coverage_threshold must be between 0.0 and 1.0.")
    if cov_mode not in (0, 1, 2, 3, 4, 5):
        raise ValueError("cov_mode must be an integer in 0..5.")
    if not (0.0 <= min_seq_id <= 1.0):
        raise ValueError("min_seq_id must be between 0.0 and 1.0.")
    if sensitivity <= 0:
        raise ValueError("sensitivity must be > 0.")
    if cluster_mode not in (0, 1, 2, 3):
        raise ValueError("cluster_mode must be 0 (Set-Cover), 1 (Connected-component), 2 (Greedy), or 3 (Greedy-low-mem).")
    if threads < 1:
        raise ValueError("threads must be >= 1.")

    foldseek_bin = _find_foldseek()
    out = _outdir("lolalign_easy_cluster", output_dir)
    cluster_tsv = out / "clusters.tsv"
    summary_tsv = out / "cluster_summary.tsv"
    rep_fasta = out / "rep_seq.fasta"
    all_fasta = out / "all_seqs.fasta"

    with tempfile.TemporaryDirectory(prefix="p2m_fs_clust_") as tmp_dir:
        tmp = Path(tmp_dir)
        clu_prefix = tmp / "clu"
        work_tmp = tmp / "work"
        cmd = [
            foldseek_bin,
            "easy-cluster",
            str(src.resolve()),
            str(clu_prefix),
            str(work_tmp),
            "--alignment-type",
            "3",
            "-c",
            str(coverage_threshold),
            "--cov-mode",
            str(cov_mode),
            "--min-seq-id",
            str(min_seq_id),
            "-s",
            str(sensitivity),
            "--cluster-mode",
            str(cluster_mode),
            "--threads",
            str(threads),
            "-v",
            "2",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        raw_clu = Path(f"{clu_prefix}_cluster.tsv")
        raw_rep = Path(f"{clu_prefix}_rep_seq.fasta")
        raw_all = Path(f"{clu_prefix}_all_seqs.fasta")
        if proc.returncode != 0 or not raw_clu.is_file():
            raise RuntimeError(f"foldseek easy-cluster failed (rc={proc.returncode}): {(proc.stderr or proc.stdout)[-800:]}")

        shutil.copy(raw_clu, cluster_tsv)
        shutil.copy(raw_rep, rep_fasta)
        shutil.copy(raw_all, all_fasta)

    clusters: dict[str, list[str]] = {}
    for line in cluster_tsv.read_text(encoding="utf-8").splitlines():
        if line.strip():
            parts = line.split("\t")
            if len(parts) >= 2:
                clusters.setdefault(parts[0], []).append(parts[1])

    if not clusters:
        raise ValueError("LoL-align clustering produced 0 clusters from input.")

    sorted_clusters = sorted(clusters.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    with summary_tsv.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["representative", "cluster_size", "members"])
        for rep, mems in sorted_clusters:
            writer.writerow([rep, len(mems), ",".join(mems)])

    total_members = sum(len(m) for _, m in sorted_clusters)
    largest = len(sorted_clusters[0][1])
    singletons = sum(1 for _, m in sorted_clusters if len(m) == 1)

    return result(
        f"Clustered {total_members} protein chain(s) into {len(sorted_clusters)} LoL-align structural cluster(s) "
        f"(largest cluster: {largest} members, singletons: {singletons}).",
        outputs={
            "cluster_tsv": cluster_tsv,
            "cluster_summary_tsv": summary_tsv,
            "rep_seq_fasta": rep_fasta,
            "all_seqs_fasta": all_fasta,
        },
        metrics={
            "num_clusters": len(sorted_clusters),
            "total_members": total_members,
            "largest_cluster_size": largest,
            "singleton_clusters": singletons,
            "cluster_sizes": {rep: len(mems) for rep, mems in sorted_clusters},
            "coverage_threshold": coverage_threshold,
            "cluster_mode": cluster_mode,
        },
    )
