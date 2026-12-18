"""Standalone per-run annotation reports.

The report is deliberately a consumer of canonical event, score, and annotation
artifacts.  It does not make annotation decisions.  It labels each candidate
by both decision status and reference status, then writes compact tables,
static figures, and a self-contained HTML index.
"""

from __future__ import annotations

import gzip
import html
import json
import os
import platform
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

import polars as pl

from .io.store import read_events, read_feature_event, read_scores


def _require_file(path: str | Path, label: str) -> Path:
    p = Path(path).expanduser().resolve()
    if not p.is_file():
        raise FileNotFoundError(f"{label} does not exist: {p}")
    return p


class _FastaAccessor:
    """Small FASTA accessor with an ordinary-gzip fallback.

    pyfaidx handles indexed/plain FASTA efficiently.  The local reference files
    are ordinary gzip streams, which cannot be random-accessed without an extra
    Biopython dependency.  For those files we retain only requested contigs.
    """

    def __init__(self, path: Path, required: Iterable[str]):
        self.path = path
        self._records: dict[str, str] | None = None
        if path.suffix != ".gz":
            from pyfaidx import Fasta

            self._fasta = Fasta(str(path), as_raw=True, sequence_always_upper=True)
            self._available = set(self._fasta.keys())
            return
        self._fasta = None
        wanted = set(map(str, required))
        records: dict[str, list[str]] = {}
        current: str | None = None
        with gzip.open(path, "rt", encoding="ascii", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    current = line[1:].strip().split()[0]
                    if current in wanted:
                        records[current] = []
                    continue
                if current in records:
                    records[current].append(line.strip())
        self._records = {name: "".join(parts).upper() for name, parts in records.items()}
        self._available = set(self._records)

    def close(self) -> None:
        if self._fasta is not None:
            self._fasta.close()

    def fetch(self, chrom: str, start: int, end: int) -> str:
        if self._fasta is not None:
            return str(self._fasta[chrom][start:end])
        assert self._records is not None
        return self._records[chrom][start:end]


def _require_fasta_contigs(fasta: Path, required: Iterable[str]) -> None:
    if fasta.suffix == ".gz":
        wanted = set(map(str, required))
        available: set[str] = set()
        with gzip.open(fasta, "rt", encoding="ascii", errors="replace") as handle:
            for line in handle:
                if line.startswith(">"):
                    name = line[1:].strip().split()[0]
                    if name in wanted:
                        available.add(name)
        missing = sorted(wanted - available)
        if missing:
            raise ValueError(f"FASTA is missing event contigs: {', '.join(missing[:12])}")
        return
    accessor = _FastaAccessor(fasta, required)
    try:
        missing = sorted(set(map(str, required)) - accessor._available)
    finally:
        accessor.close()
    if missing:
        raise ValueError(f"FASTA is missing event contigs: {', '.join(missing[:12])}")


def _read_annotation_ids(gtf: Path) -> set[str]:
    ids: set[str] = set()
    opener = gzip.open if gtf.suffix == ".gz" else open
    with opener(gtf, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            match = re.search(r'transcript_id "([^"]+)"', fields[8]) or re.search(
                r"(?:^|;)Parent=([^;]+)", fields[8]
            )
            if match:
                ids.update(value for value in match.group(1).split(",") if value)
    return ids


def _read_cds_blocks_for_ids(gtf: Path, feature_ids: set[str]) -> pl.DataFrame:
    rows: dict[str, dict[str, Any]] = {}
    opener = gzip.open if gtf.suffix == ".gz" else open
    with opener(gtf, "rt", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] != "CDS":
                continue
            attr = fields[8]
            match = re.search(r'transcript_id "([^"]+)"', attr) or re.search(
                r"(?:^|;)Parent=([^;]+)", attr
            )
            if not match:
                continue
            for tid in (value for value in match.group(1).split(",") if value in feature_ids):
                row = rows.setdefault(
                    tid,
                    {
                        "tran_id": tid,
                        "gene_id": tid,
                        "chr": fields[0],
                        "strand": fields[6],
                        "blocks": [],
                    },
                )
                row["blocks"].append((int(fields[3]) - 1, int(fields[4])))
    records = []
    for row in rows.values():
        blocks = sorted(row.pop("blocks"))
        if row["strand"] == "-":
            blocks.reverse()
        records.append(
            {
                **row,
                "start": [a for a, _ in blocks],
                "stop": [b for _, b in blocks],
                "tran_start": [],
            }
        )
    for row in records:
        acc = 0
        starts = []
        for a, b in zip(row["start"], row["stop"]):
            starts.append(acc)
            acc += b - a
        row["tran_start"] = starts
    return (
        pl.from_dicts(records)
        if records
        else pl.DataFrame(
            schema={
                "tran_id": pl.Utf8,
                "gene_id": pl.Utf8,
                "chr": pl.Utf8,
                "strand": pl.Utf8,
                "start": pl.List(pl.Int64),
                "stop": pl.List(pl.Int64),
                "tran_start": pl.List(pl.Int64),
            }
        )
    )


def _load_decisions(annotation_dir: Path) -> pl.DataFrame:
    path = annotation_dir / "candidate_decisions.parquet"
    if not path.is_file():
        raise FileNotFoundError(f"annotation output is missing candidate_decisions.parquet: {path}")
    return pl.read_parquet(path)


def _load_event_tests(annotation_dir: Path) -> pl.DataFrame:
    path = annotation_dir / "event_tests.parquet"
    return pl.read_parquet(path) if path.is_file() else pl.DataFrame()


def _load_codon_map(
    gtf: Path, fasta: Path, feature_ids: set[str] | None = None
) -> dict[str, tuple[str | None, str | None]]:
    """Return transcript -> (start_codon, stop_codon), respecting strand and splicing."""
    cds = _read_cds_blocks_for_ids(gtf, feature_ids or set())
    if fasta.suffix == ".gz":
        return _load_codon_map_gzip(cds, fasta)
    genome = _FastaAccessor(fasta, cds["chr"].unique().to_list())
    out: dict[str, tuple[str | None, str | None]] = {}
    try:
        for row in cds.iter_rows(named=True):
            seq_parts: list[str] = []
            for start, stop in zip(row["start"], row["stop"]):
                seq_parts.append(genome.fetch(str(row["chr"]), int(start), int(stop)))
            seq = "".join(seq_parts).upper()
            if str(row["strand"]) == "-":
                complement = str.maketrans("ACGTN", "TGCAN")
                seq = seq.translate(complement)[::-1]
            start = seq[:3] if len(seq) >= 3 else None
            stop = seq[-3:] if len(seq) >= 3 else None
            out[str(row["tran_id"])] = (start, stop)
    finally:
        genome.close()
    return out


def _load_codon_map_gzip(
    cds: pl.DataFrame, fasta: Path
) -> dict[str, tuple[str | None, str | None]]:
    """Extract only the six bases needed per transcript from a gzip FASTA.

    Ordinary gzip has no random-access index.  Streaming the file while
    retaining only start/stop intervals avoids expanding a multi-gigabase
    reference into memory just to classify codons.
    """
    intervals: dict[str, list[tuple[int, int, str, int]]] = {}
    for row in cds.iter_rows(named=True):
        tid, chrom, strand = str(row["tran_id"]), str(row["chr"]), str(row["strand"])
        blocks = [(int(a), int(b)) for a, b in zip(row["start"], row["stop"])]
        if strand == "+":
            start_positions = [p for a, b in blocks for p in range(a, b)][:3]
            stop_positions = [p for a, b in reversed(blocks) for p in range(b - 1, a - 1, -1)][:3][
                ::-1
            ]
        else:
            start_positions = [p for a, b in blocks for p in range(b - 1, a - 1, -1)][:3]
            stop_positions = [p for a, b in reversed(blocks) for p in range(a, b)][:3][::-1]
        for order, position in enumerate(start_positions + stop_positions):
            intervals.setdefault(chrom, []).append((position, position + 1, tid, order))
    captures: dict[tuple[str, int], str] = {}
    expected = {
        (tid, order) for chrom_rows in intervals.values() for _, _, tid, order in chrom_rows
    }
    wanted_by_chrom: dict[str, list[tuple[int, str, int]]] = {
        chrom: sorted((a, tid, order) for a, _b, tid, order in rows)
        for chrom, rows in intervals.items()
    }
    pointers = {chrom: 0 for chrom in wanted_by_chrom}
    current: str | None = None
    completed_chroms: set[str] = set()
    pos = 0
    proc = subprocess.Popen(["gzip", "-cd", str(fasta)], stdout=subprocess.PIPE, text=True)
    assert proc.stdout is not None
    with proc.stdout as handle:
        for line in handle:
            if line.startswith(">"):
                if current in wanted_by_chrom:
                    completed_chroms.add(current)
                    if completed_chroms == set(wanted_by_chrom):
                        break
                current = line[1:].strip().split()[0]
                pos = 0
                continue
            if current not in wanted_by_chrom:
                continue
            seq = line.strip().upper()
            line_start = pos
            pos += len(seq)
            targets = wanted_by_chrom[current]
            pointer = pointers[current]
            while pointer < len(targets) and targets[pointer][0] < line_start:
                pointer += 1
            while pointer < len(targets) and targets[pointer][0] < pos:
                target_pos, tid, order = targets[pointer]
                captures[(tid, order)] = seq[target_pos - line_start]
                pointer += 1
            pointers[current] = pointer
            if expected and len(captures) >= len(expected):
                break
    proc.wait()
    complement = str.maketrans("ACGTN", "TGCAN")
    out: dict[str, tuple[str | None, str | None]] = {}
    for tid in cds["tran_id"].cast(pl.Utf8).unique().to_list():
        row = cds.filter(pl.col("tran_id") == tid).row(0, named=True)
        strand = str(row["strand"])
        start = "".join(captures.get((str(tid), i), "") for i in range(3))
        stop = "".join(captures.get((str(tid), i), "") for i in range(3, 6))
        if strand == "-":
            # Target positions were emitted in transcript order already;
            # complementing is sufficient (a second reversal would invert
            # the codon).
            start, stop = start.translate(complement), stop.translate(complement)
        out[str(tid)] = (start[:3] or None, stop[:3] or None)
    return out


def _event_tables(
    events: pl.DataFrame,
    links: pl.DataFrame,
    scores: pl.DataFrame,
    decisions: pl.DataFrame,
    reference_ids: set[str],
    event_tests: pl.DataFrame | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    decision_cols = [
        c
        for c in ("candidate_id", "selected", "score", "decision_reason")
        if c in decisions.columns
    ]
    d = decisions.select(decision_cols).rename({"candidate_id": "feature_id"})
    d = d.with_columns(
        pl.col("feature_id").cast(pl.Utf8),
        pl.col("feature_id").is_in(list(reference_ids)).alias("reference_annotated"),
        pl.when(pl.col("selected") == True)
        .then(pl.lit("selected"))
        .otherwise(pl.lit("rejected"))
        .alias("decision_status"),
    )
    d = d.with_columns(
        pl.when(pl.col("selected") & pl.col("reference_annotated"))
        .then(pl.lit("selected_reference"))
        .when(pl.col("selected") & ~pl.col("reference_annotated"))
        .then(pl.lit("selected_novel"))
        .when(~pl.col("selected") & pl.col("reference_annotated"))
        .then(pl.lit("rejected_reference"))
        .otherwise(pl.lit("rejected_novel"))
        .alias("comparison_class")
    )
    event_cols = [
        c
        for c in ("event_id", "type", "chrom", "strand", "start", "end", "phase")
        if c in events.columns
    ]
    out = (
        links.select(
            [c for c in ("feature_id", "event_id", "role", "rank", "phase") if c in links.columns]
        )
        .join(events.select(event_cols), on="event_id", how="left")
        .join(d, on="feature_id", how="left")
    )
    if not scores.is_empty():
        score_cols = [
            c
            for c in (
                "event_id",
                "aspect",
                "call",
                "eligibility",
                "metric",
                "n_reads",
                "unavailable_reason",
                "group",
                "tier",
            )
            if c in scores.columns
        ]
        score_rows = scores.select(score_cols)
        if "group" in score_rows.columns:
            score_rows = (
                score_rows.filter(pl.col("group") == "aggregate")
                if score_rows.filter(pl.col("group") == "aggregate").height
                else score_rows
            )
        out = out.join(score_rows, on="event_id", how="left", suffix="_score")
    if event_tests is not None and not event_tests.is_empty() and "event_id" in event_tests.columns:
        test_cols = [
            c
            for c in (
                "event_id",
                "density_effect",
                "periodicity_effect",
                "density_p_value",
                "periodicity_p_value",
            )
            if c in event_tests.columns
        ]
        out = out.join(event_tests.select(test_cols), on="event_id", how="left", suffix="_test")
    return out, d


def _feature_metrics(event_rows: pl.DataFrame) -> pl.DataFrame:
    """Candidate architecture and evidence completeness table."""
    if event_rows.is_empty():
        return pl.DataFrame()
    return (
        event_rows.group_by(
            ["feature_id", "comparison_class", "reference_annotated", "decision_status"],
            maintain_order=True,
        )
        .agg(
            pl.col("event_id").n_unique().alias("unique_events"),
            pl.len().alias("event_links"),
            (pl.col("type") == "init").sum().alias("n_init"),
            (pl.col("type") == "elongation").sum().alias("n_elongation"),
            (pl.col("type") == "junction").sum().alias("n_junction"),
            (pl.col("type") == "term").sum().alias("n_term"),
            pl.when(pl.col("type") == "elongation")
            .then((pl.col("end") - pl.col("start")).cast(pl.Int64))
            .otherwise(0)
            .sum()
            .alias("feature_length_nt"),
            pl.col("rank").max().alias("max_block_rank"),
            pl.col("metric").is_not_null().sum().alias("scored_event_links"),
            pl.col("unavailable_reason").is_not_null().sum().alias("unavailable_event_links"),
            pl.col("n_reads").sum().alias("total_reads"),
        )
        .with_columns(
            pl.when(pl.col("max_block_rank") > 0)
            .then(pl.col("max_block_rank") / pl.col("max_block_rank").max())
            .otherwise(None)
            .alias("relative_position_proxy")
        )
    )


def _summary_tables(
    event_rows: pl.DataFrame,
    decisions: pl.DataFrame,
    codons: dict[str, tuple[str | None, str | None]],
) -> dict[str, pl.DataFrame]:
    if event_rows.is_empty():
        empty = pl.DataFrame()
        return {
            "events": empty,
            "features": decisions,
            "feature_metrics": empty,
            "codons": empty,
            "scores": empty,
            "qc": empty,
        }
    features = decisions.with_columns(
        pl.col("feature_id")
        .map_elements(lambda x: codons.get(str(x), (None, None))[0], return_dtype=pl.Utf8)
        .alias("start_codon"),
        pl.col("feature_id")
        .map_elements(lambda x: codons.get(str(x), (None, None))[1], return_dtype=pl.Utf8)
        .alias("stop_codon"),
    )
    event_rows = event_rows.with_columns(
        pl.col("feature_id").cast(pl.Utf8),
        pl.col("comparison_class").fill_null("unclassified"),
        pl.when(pl.col("rank").is_not_null())
        .then(pl.col("rank") / pl.col("rank").max().over("feature_id"))
        .otherwise(None)
        .alias("relative_cds_position_proxy"),
    )
    for name, dtype in (
        ("metric", pl.Float64),
        ("unavailable_reason", pl.Utf8),
        ("n_reads", pl.Float64),
    ):
        if name not in event_rows.columns:
            event_rows = event_rows.with_columns(pl.lit(None, dtype=dtype).alias(name))
    feature_metrics = _feature_metrics(event_rows)
    codon_rows = (
        features.select(
            ["feature_id", "reference_annotated", "decision_status", "start_codon", "stop_codon"]
        )
        .unpivot(
            index=["feature_id", "reference_annotated", "decision_status"],
            variable_name="codon_role",
            value_name="codon",
        )
        .filter(pl.col("codon").is_not_null())
    )
    scores = (
        event_rows.filter(pl.col("metric").is_not_null())
        if "metric" in event_rows.columns
        else pl.DataFrame()
    )
    qc = pl.DataFrame(
        {
            "metric": [
                "event_feature_links",
                "unique_events",
                "features",
                "scored_event_links",
                "unavailable_event_links",
            ],
            "value": [
                event_rows.height,
                event_rows["event_id"].n_unique(),
                features.height,
                int(event_rows["metric"].is_not_null().sum()),
                int(event_rows["unavailable_reason"].is_not_null().sum()),
            ],
        }
    )
    return {
        "events": event_rows,
        "features": features,
        "feature_metrics": feature_metrics,
        "codons": codon_rows,
        "scores": scores,
        "qc": qc,
    }


def _plot_reports(
    tables: dict[str, pl.DataFrame],
    out: Path,
    forward: Path | None,
    reverse: Path | None,
    window: int,
) -> list[str]:
    os.environ.setdefault("MPLCONFIGDIR", str(out / ".matplotlib"))
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover
        raise RuntimeError("report plots require matplotlib; install TranslonScorer[viz]") from exc

    plots = out / "plots"
    plots.mkdir(parents=True, exist_ok=True)
    written: list[str] = []
    ev = tables["events"]
    feat = tables["features"]

    def save(fig, name: str) -> None:
        path = plots / name
        fig.tight_layout()
        fig.savefig(path, dpi=180)
        plt.close(fig)
        written.append(str(path.relative_to(out)))

    if not feat.is_empty() and "comparison_class" in feat.columns:
        classes = feat.group_by("comparison_class").len().sort("len", descending=True)
        fig, ax = plt.subplots(figsize=(8, 4))
        ax.bar(classes["comparison_class"].to_list(), classes["len"].to_list())
        ax.tick_params(axis="x", rotation=35)
        ax.set_ylabel("Features")
        ax.set_title("Annotation decision × reference status")
        save(fig, "decision_reference_four_way.png")

    if not ev.is_empty():
        qc = (
            ev.group_by("type")
            .agg(
                pl.len().alias("event_links"),
                pl.col("event_id").n_unique().alias("unique_events"),
                pl.col("metric").is_not_null().sum().alias("scored"),
                pl.col("unavailable_reason").is_not_null().sum().alias("unavailable"),
            )
            .sort("type")
        )
        fig, ax = plt.subplots(figsize=(8, 4))
        x = list(range(qc.height))
        ax.bar(x, qc["event_links"].to_list(), label="feature-event links")
        ax.bar(x, qc["scored"].to_list(), label="scored")
        ax.bar(x, qc["unavailable"].to_list(), label="unavailable")
        ax.set_xticks(x, qc["type"].to_list())
        ax.set_ylabel("Count")
        ax.set_title("Evidence completeness by event type")
        ax.legend()
        save(fig, "qc_evidence_funnel.png")

        if "metric" in ev.columns:
            scored = ev.filter(pl.col("metric").is_not_null())
            if scored.height:
                fig, ax = plt.subplots(figsize=(8, 4))
                for label, sub in scored.partition_by("comparison_class", as_dict=True).items():
                    values = sub["metric"].drop_nulls().to_list()
                    if values:
                        ax.hist(values, bins=40, alpha=0.55, label=str(label))
                ax.set_xlabel("Score metric")
                ax.set_ylabel("Event-feature links")
                ax.legend(fontsize=8)
                ax.set_title("Score distributions by four-way class")
                save(fig, "score_distribution_four_way.png")
        if {"density_effect", "periodicity_effect"}.issubset(ev.columns):
            scatter = ev.filter(
                pl.col("density_effect").is_not_null() & pl.col("periodicity_effect").is_not_null()
            )
            if scatter.height:
                fig, ax = plt.subplots(figsize=(7, 6))
                for label, sub in scatter.partition_by("comparison_class", as_dict=True).items():
                    ax.scatter(
                        sub["density_effect"].to_list(),
                        sub["periodicity_effect"].to_list(),
                        s=5,
                        alpha=0.35,
                        label=str(label),
                    )
                ax.set_xlabel("Density effect")
                ax.set_ylabel("Periodicity effect")
                ax.legend(fontsize=7)
                ax.set_title("Density versus periodicity")
                save(fig, "density_vs_periodicity.png")
        if "relative_cds_position_proxy" in ev.columns:
            pos = ev.filter(pl.col("relative_cds_position_proxy").is_not_null())
            if pos.height:
                fig, ax = plt.subplots(figsize=(8, 4))
                for label, sub in pos.partition_by("comparison_class", as_dict=True).items():
                    ax.hist(
                        sub["relative_cds_position_proxy"].to_list(),
                        bins=20,
                        alpha=0.45,
                        label=str(label),
                    )
                ax.set_xlabel("Relative CDS position proxy")
                ax.set_ylabel("Event-feature links")
                ax.legend(fontsize=8)
                ax.set_title("Event position within candidate")
                save(fig, "event_position_distribution.png")

    if not tables["feature_metrics"].is_empty():
        fm = tables["feature_metrics"]
        if "feature_length_nt" in fm.columns:
            fig, ax = plt.subplots(figsize=(8, 4))
            for label, sub in fm.partition_by("comparison_class", as_dict=True).items():
                vals = sub.filter(pl.col("feature_length_nt") > 0)["feature_length_nt"].to_list()
                if vals:
                    ax.hist(vals, bins=30, alpha=0.45, label=str(label))
            ax.set_xlabel("Feature length (nt)")
            ax.set_ylabel("Features")
            ax.legend(fontsize=8)
            ax.set_title("Feature architecture by four-way class")
            save(fig, "feature_length_distribution.png")
    if not ev.is_empty():
        counts = ev.group_by("type").len().sort("type")
        fig, ax = plt.subplots(figsize=(7, 4))
        ax.bar(counts["type"].to_list(), counts["len"].to_list())
        ax.set_ylabel("Events")
        ax.set_title("Events by feature type")
        fig.tight_layout()
        p = plots / "events_by_type.png"
        fig.savefig(p, dpi=180)
        plt.close(fig)
        written.append(str(p.relative_to(out)))
        if "metric" in ev.columns:
            scored = ev.filter(pl.col("metric").is_not_null())
            if scored.height:
                fig, ax = plt.subplots(figsize=(8, 4))
                for label, sub in scored.partition_by("decision_status", as_dict=True).items():
                    values = sub["metric"].drop_nulls().to_list()
                    if values:
                        ax.hist(values, bins=40, alpha=0.55, label=str(label))
                ax.set_xlabel("Score metric")
                ax.set_ylabel("Events")
                ax.legend()
                ax.set_title("Score distributions by decision")
                fig.tight_layout()
                p = plots / "score_distribution_by_decision.png"
                fig.savefig(p, dpi=180)
                plt.close(fig)
                written.append(str(p.relative_to(out)))
    if not feat.is_empty():
        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        for ax, col, title in (
            (axes[0], "score", "Candidate scores"),
            (axes[1], "start_codon", "Start codons"),
        ):
            if col in feat.columns:
                col_counts = (
                    feat.filter(pl.col(col).is_not_null())
                    .group_by(col)
                    .len()
                    .sort("len", descending=True)
                    .head(20)
                )
                ax.bar(col_counts[col].cast(pl.Utf8).to_list(), col_counts["len"].to_list())
                ax.tick_params(axis="x", rotation=70)
                ax.set_title(title)
        fig.tight_layout()
        p = plots / "candidate_and_codon_summary.png"
        fig.savefig(p, dpi=180)
        plt.close(fig)
        written.append(str(p.relative_to(out)))

    if forward and reverse and not ev.is_empty():
        try:
            import pyBigWig

            f_bw, r_bw = pyBigWig.open(str(forward)), pyBigWig.open(str(reverse))
            profiles: list[dict[str, Any]] = []
            for row in ev.filter(
                pl.col("type").is_in(["init", "elongation", "junction", "term"])
            ).iter_rows(named=True):
                chrom, strand = str(row["chrom"]), int(row["strand"])
                bw = f_bw if strand > 0 else r_bw
                if chrom not in bw.chroms():
                    continue
                center = int(row["start"] if strand > 0 else row["end"] - 1)
                lo, hi = max(0, center - window), min(int(bw.chroms()[chrom]), center + window + 1)
                values = list(bw.values(chrom, lo, hi, numpy=False) or [])
                if strand < 0:
                    values.reverse()
                left = window - (center - lo)
                profile: list[float | None] = [None] * (2 * window + 1)
                for i, value in enumerate(values):
                    j = left + i
                    if 0 <= j < len(profile):
                        profile[j] = float(value or 0.0)
                finite = [x for x in profile if x is not None]
                scale = max(finite) if finite else 0.0
                for pos_idx, value in enumerate(profile):
                    if value is not None:
                        profiles.append(
                            {
                                "type": row["type"],
                                "feature_id": row.get("feature_id"),
                                "comparison_class": row.get("comparison_class") or "unclassified",
                                "position": pos_idx - window,
                                "raw": value,
                                "per_event": value / scale if scale else 0.0,
                            }
                        )
            f_bw.close()
            r_bw.close()
            prof = pl.DataFrame(profiles)
            if not prof.is_empty():
                prof.write_parquet(out / "metagene_profiles.parquet")
                for norm, y in (
                    ("per_event", "Per-event normalized coverage"),
                    ("raw", "Coverage in track units"),
                ):
                    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
                    for ax, typ in zip(axes.flat, ["init", "elongation", "junction", "term"]):
                        for label, sub in (
                            prof.filter(pl.col("type") == typ)
                            .partition_by("comparison_class", as_dict=True)
                            .items()
                        ):
                            curve = (
                                sub.group_by("position")
                                .agg(pl.col(norm).median().alias("y"))
                                .sort("position")
                            )
                            if curve.height:
                                n = (
                                    sub["feature_id"].n_unique()
                                    if "feature_id" in sub.columns
                                    else 0
                                )
                                ax.plot(curve["position"], curve["y"], label=f"{label} (n={n})")
                        ax.set_title(typ)
                        ax.axvline(0, color="black", lw=0.6)
                        ax.legend(fontsize=8)
                    fig.supxlabel("Position relative to event (nt)")
                    fig.supylabel(y)
                    fig.tight_layout()
                    p = plots / f"metagenes_{norm}.png"
                    fig.savefig(p, dpi=180)
                    plt.close(fig)
                    written.append(str(p.relative_to(out)))
        except Exception as exc:
            (out / "metagene_warning.txt").write_text(f"Metagene generation failed: {exc}\n")
    return written


def generate_annotation_report(
    *,
    events_dir: str,
    store_dir: str,
    annotation_dir: str,
    data_version: str,
    gtf: str,
    fasta: str,
    out_dir: str,
    tier: str | None = None,
    forward_bigwig: str | None = None,
    reverse_bigwig: str | None = None,
    metagene_window: int = 60,
) -> dict[str, Any]:
    """Generate one standalone report and return its manifest summary."""
    events_path, store_path, ann_path, gtf_path, fasta_path, out = (
        Path(p).expanduser().resolve()
        for p in (events_dir, store_dir, annotation_dir, gtf, fasta, out_dir)
    )
    if not events_path.is_dir():
        raise FileNotFoundError(f"events directory does not exist: {events_path}")
    if not store_path.is_dir():
        raise FileNotFoundError(f"score store does not exist: {store_path}")
    if not ann_path.is_dir():
        raise FileNotFoundError(f"annotation directory does not exist: {ann_path}")
    _require_file(gtf_path, "GTF")
    _require_file(fasta_path, "FASTA")
    events, links = read_events(str(events_path)), read_feature_event(str(events_path))
    _require_fasta_contigs(fasta_path, events["chrom"].unique().to_list())
    reference_ids = _read_annotation_ids(gtf_path)
    decisions, tests = _load_decisions(ann_path), _load_event_tests(ann_path)
    scores = read_scores(str(store_path), data_version=data_version, tier=tier)
    event_rows, decision_rows = _event_tables(
        events, links, scores, decisions, reference_ids, tests
    )
    codons = _load_codon_map(
        gtf_path,
        fasta_path,
        feature_ids=set(str(v) for v in links["feature_id"].unique().to_list()),
    )
    tables = _summary_tables(event_rows, decision_rows, codons)
    out.mkdir(parents=True, exist_ok=True)
    tables["events"].write_parquet(out / "events.parquet")
    tables["features"].write_parquet(out / "features.parquet")
    tables["feature_metrics"].write_parquet(out / "feature_metrics.parquet")
    tables["codons"].write_parquet(out / "codons.parquet")
    tables["scores"].write_parquet(out / "scores.parquet")
    tables["qc"].write_parquet(out / "qc_metrics.parquet")
    if not tests.is_empty():
        tests.write_parquet(out / "event_tests.parquet")
    plots = _plot_reports(
        tables,
        out,
        Path(forward_bigwig) if forward_bigwig else None,
        Path(reverse_bigwig) if reverse_bigwig else None,
        metagene_window,
    )
    summary = {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "python": sys.version,
        "platform": platform.platform(),
        "inputs": {
            "events_dir": str(events_path),
            "store_dir": str(store_path),
            "annotation_dir": str(ann_path),
            "data_version": data_version,
            "gtf": str(gtf_path),
            "fasta": str(fasta_path),
            "forward_bigwig": forward_bigwig,
            "reverse_bigwig": reverse_bigwig,
        },
        "counts": {
            "event_feature_links": event_rows.height,
            "unique_events": int(events["event_id"].n_unique()),
            "features": decision_rows.height,
            "scores": tables["scores"].height,
            "codon_rows": tables["codons"].height,
        },
        "event_types": (
            {str(k): int(v) for k, v in event_rows.group_by("type").len().iter_rows()}
            if not event_rows.is_empty()
            else {}
        ),
        "decision_status": (
            {str(k): int(v) for k, v in decision_rows.group_by("decision_status").len().iter_rows()}
            if not decision_rows.is_empty()
            else {}
        ),
        "comparison_class": (
            {
                str(k): int(v)
                for k, v in decision_rows.group_by("comparison_class").len().iter_rows()
            }
            if not decision_rows.is_empty()
            else {}
        ),
        "reference_status": (
            {
                str(k): int(v)
                for k, v in decision_rows.group_by("reference_annotated").len().iter_rows()
            }
            if not decision_rows.is_empty()
            else {}
        ),
        "plots": plots,
    }
    (out / "report_summary.json").write_text(json.dumps(summary, indent=2, default=str) + "\n")
    rows = [
        "<h1>TranslonScorer annotation report</h1>",
        f"<p>Data version: <code>{html.escape(data_version)}</code></p>",
        "<h2>Counts</h2><pre>",
        html.escape(json.dumps(summary["counts"], indent=2)),
        "</pre>",
        "<h2>Decision status</h2><pre>",
        html.escape(json.dumps(summary["decision_status"], indent=2)),
        "</pre>",
        "<h2>Decision × reference class</h2><pre>",
        html.escape(json.dumps(summary["comparison_class"], indent=2)),
        "</pre>",
        "<h2>Reference status</h2><pre>",
        html.escape(json.dumps(summary["reference_status"], indent=2)),
        "</pre>",
        "<h2>Plots</h2><ul>",
    ]
    rows.extend(
        f'<li><figure><img src="{html.escape(p)}" alt="{html.escape(p)}" '
        f'style="max-width:100%;height:auto"><figcaption>'
        f'<a href="{html.escape(p)}">{html.escape(p)}</a></figcaption></figure></li>'
        for p in plots
    )
    rows.extend(
        [
            "</ul><h2>Tables</h2><ul>",
            *[
                f'<li><a href="{name}">{name}</a></li>'
                for name in (
                    "events.parquet",
                    "features.parquet",
                    "feature_metrics.parquet",
                    "codons.parquet",
                    "scores.parquet",
                    "qc_metrics.parquet",
                    "event_tests.parquet",
                    "report_summary.json",
                )
                if (out / name).exists()
            ],
            "</ul>",
        ]
    )
    (out / "report.html").write_text(
        "<!doctype html><html><body>" + "\n".join(rows) + "</body></html>\n"
    )
    return summary
