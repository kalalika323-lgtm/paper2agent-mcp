"""Direct un-prefiltered pairwise LoL-align structure alignment + 3D C-alpha superposition."""
import csv
import json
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


def _make_all_vs_all_prefilter(qdb_ss: Path, tdb_ss: Path, pref: Path) -> None:
    t_idx = Path(f"{tdb_ss}.index")
    q_idx = Path(f"{qdb_ss}.index")
    os.symlink(t_idx.resolve(), pref)
    idx_size = t_idx.stat().st_size
    lines = []
    for line in q_idx.read_text(encoding="utf-8").splitlines():
        if line.strip():
            key = line.split("\t")[0]
            lines.append(f"{key}\t0\t{idx_size}\n")
    Path(f"{pref}.index").write_text("".join(lines), encoding="utf-8")
    Path(f"{pref}.dbtype").write_bytes(b"\x07\x00\x00\x00")


def _count_aligned_pairs(cigar: str) -> int:
    return sum(int(n) for n, op in re.findall(r"(\d+)([MID])", cigar or "") if op == "M")


def _scope_precision_tier(lol_score: float, multidomain: int) -> str:
    if multidomain == 1:
        return "multidomain_unnormalized (use lol_prob for homology confidence)"
    if lol_score >= 0.65:
        return ">=99% SCOPe superfamily precision"
    if lol_score >= 0.60:
        return ">=95% SCOPe superfamily precision"
    if lol_score >= 0.50:
        return ">=75% SCOPe superfamily precision"
    return "<75% SCOPe superfamily precision"


@p2m_tool
def lolalign_pairwise_align(
    query_pdb: str,
    target_pdb: str,
    multidomain: int = 1,
    candidate_seeds: int = 10,
    refine_seeds: int = 3,
    fwbw_scaled_mode: int = 1,
    blocklen: int = 16,
    export_superposed_pdb: bool = True,
    threads: int = 2,
    output_dir: str | None = None,
) -> dict:
    """Directly align two protein structure files using the Foldseek `lolalign` module without 3Di prefiltering, returning LoL-score, homology probability, LDDT G-score, residue alignment, and optional superposed C-alpha PDB."""
    q_path = Path(query_pdb) if query_pdb else Path("")
    t_path = Path(target_pdb) if target_pdb else Path("")
    if not query_pdb or not q_path.is_file():
        raise FileNotFoundError(f"query_pdb file does not exist: {query_pdb}")
    if not target_pdb or not t_path.is_file():
        raise FileNotFoundError(f"target_pdb file does not exist: {target_pdb}")
    if multidomain not in (0, 1):
        raise ValueError("multidomain must be 0 (single-domain) or 1 (multidomain).")
    if candidate_seeds < 1:
        raise ValueError("candidate_seeds must be >= 1.")
    if refine_seeds < 1 or refine_seeds > candidate_seeds:
        raise ValueError("refine_seeds must satisfy 1 <= refine_seeds <= candidate_seeds.")
    if fwbw_scaled_mode not in (0, 1, 2):
        raise ValueError("fwbw_scaled_mode must be 0 (log space), 1 (scaled with double fallback), or 2 (scaled fast).")
    if blocklen < 4:
        raise ValueError("blocklen must be >= 4.")
    if threads < 1:
        raise ValueError("threads must be >= 1.")

    foldseek_bin = _find_foldseek()
    out = _outdir("lolalign_pairwise_align", output_dir)
    aln_tsv = out / "alignment.tsv"
    aln_json = out / "alignment.json"
    sup_pdb = out / "superposed_ca.pdb"

    cols = (
        "query,target,fident,alnlen,qlen,tlen,qcov,tcov,"
        "evalue,bits,prob,lddt,qtmscore,ttmscore,alntmscore,rmsd,"
        "qstart,qend,tstart,tend,cigar,qaln,taln"
    )

    with tempfile.TemporaryDirectory(prefix="p2m_fs_pair_") as tmp_dir:
        tmp = Path(tmp_dir)
        qdb = tmp / "qdb"
        tdb = tmp / "tdb"
        pref = tmp / "pref"
        alndb = tmp / "alndb"
        raw_tsv = tmp / "raw.tsv"

        for label, src, db in [("query_pdb", q_path, qdb), ("target_pdb", t_path, tdb)]:
            r_db = subprocess.run(
                [foldseek_bin, "createdb", str(src.resolve()), str(db), "--threads", str(threads), "-v", "1"],
                capture_output=True, text=True
            )
            lookup = Path(f"{db}.lookup")
            if r_db.returncode != 0 or not lookup.is_file() or lookup.stat().st_size == 0:
                raise ValueError(f"Failed to extract valid protein C-alpha chains from {label} ({src}).")

        _make_all_vs_all_prefilter(Path(f"{qdb}_ss"), Path(f"{tdb}_ss"), pref)

        r_lol = subprocess.run(
            [
                foldseek_bin, "lolalign", str(qdb), str(tdb), str(pref), str(alndb),
                "-a", "1",
                "--lolalign-multidomain", str(multidomain),
                "--candidate-seeds", str(candidate_seeds),
                "--refine-seeds", str(refine_seeds),
                "--fwbw-scaled-mode", str(fwbw_scaled_mode),
                "--blocklen", str(blocklen),
                "--threads", str(threads),
                "-v", "1",
            ],
            capture_output=True, text=True
        )
        if r_lol.returncode != 0:
            raise RuntimeError(f"foldseek lolalign failed (rc={r_lol.returncode}): {(r_lol.stderr or r_lol.stdout)[-800:]}")

        r_conv = subprocess.run(
            [
                foldseek_bin, "convertalis", str(qdb), str(tdb), str(alndb), str(raw_tsv),
                "--format-mode", "4", "--format-output", cols, "--threads", str(threads), "-v", "1",
            ],
            capture_output=True, text=True
        )
        if r_conv.returncode != 0 or not raw_tsv.is_file():
            raise RuntimeError(f"foldseek convertalis failed (rc={r_conv.returncode}): {(r_conv.stderr or r_conv.stdout)[-800:]}")

        records = []
        with raw_tsv.open("r", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                lol_score = float(r["evalue"])
                lol_prob = float(r["prob"])
                qlen = int(r["qlen"])
                lddt = float(r["lddt"])
                n_aln = _count_aligned_pairs(r["cigar"])
                lddt_prec = min(1.0, lddt * float(qlen) / float(n_aln)) if (n_aln > 0 and qlen > 0) else 0.0
                lddt_g = math.sqrt(max(0.0, lddt_prec * lddt))
                records.append({
                    "query": r["query"],
                    "target": r["target"],
                    "lol_score": round(lol_score, 5),
                    "lol_prob": round(lol_prob, 5),
                    "scope_precision_tier": _scope_precision_tier(lol_score, multidomain),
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
                    "qaln": r["qaln"],
                    "taln": r["taln"],
                })

        if not records:
            raise RuntimeError("LoL-align produced 0 pairwise chain alignments.")

        records.sort(key=lambda x: (-x["lol_prob"], -x["lol_score"]))
        best = records[0]

        has_sup = False
        if export_superposed_pdb:
            sup_prefix = tmp / "sup_"
            r_sup = subprocess.run(
                [foldseek_bin, "convertalis", str(qdb), str(tdb), str(alndb), str(sup_prefix), "--format-mode", "5", "-v", "1"],
                capture_output=True, text=True
            )
            if r_sup.returncode == 0:
                preferred = tmp / f"sup_{best['query']}_{best['target']}.pdb"
                pdb_candidates = [preferred] if preferred.is_file() else sorted(tmp.glob("sup_*.pdb"))
                if pdb_candidates and pdb_candidates[0].stat().st_size > 0:
                    shutil.copy(pdb_candidates[0], sup_pdb)
                    has_sup = True

    tsv_fields = [
        "query", "target", "lol_score", "lol_prob", "lddt", "lddt_precision", "lddt_gscore",
        "qtmscore", "ttmscore", "alntmscore", "rmsd", "fident", "alnlen", "n_aligned_residues",
        "qlen", "tlen", "qcov", "tcov", "qstart", "qend", "tstart", "tend", "cigar", "qaln", "taln",
    ]
    with aln_tsv.open("w", encoding="utf-8", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=tsv_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)

    aln_json.write_text(json.dumps({"best_alignment": best, "all_chain_pairs": records}, indent=2), encoding="utf-8")

    outputs = {"alignment_tsv": aln_tsv, "alignment_json": aln_json}
    if has_sup:
        outputs["superposed_pdb"] = sup_pdb

    return result(
        f"Aligned {best['query']} vs {best['target']} via direct LoL-align: P_hom={best['lol_prob']:.4f}, "
        f"LoL-score={best['lol_score']:.4f}, LDDT G-score={best['lddt_gscore']:.4f}, qTM={best['qtmscore']:.4f}, RMSD={best['rmsd']:.2f} A.",
        outputs=outputs,
        metrics={
            "num_chain_pairs_aligned": len(records),
            "best_query": best["query"],
            "best_target": best["target"],
            "lol_score": best["lol_score"],
            "lol_prob": best["lol_prob"],
            "lddt": best["lddt"],
            "lddt_gscore": best["lddt_gscore"],
            "qtmscore": best["qtmscore"],
            "ttmscore": best["ttmscore"],
            "rmsd": best["rmsd"],
            "fident": best["fident"],
            "n_aligned_residues": best["n_aligned_residues"],
            "multidomain": multidomain,
        },
    )
