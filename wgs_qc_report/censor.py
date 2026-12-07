"""Remove selected contigs (e.g. chrY) from pipeline output files before the report reads them.

``ContigCensor.stage(key, path)`` writes a filtered copy of a pipeline output file into a work
directory and returns the copy's path. ReportGenerator resolves every output path through it, so
tables, IGV tracks, and the files copied into ``data/`` never contain the removed contigs.
Index files (.tbi/.csi) are rebuilt for the filtered copy.
"""

import gzip
import hashlib
import logging
import os
import re
import shlex
import shutil
import subprocess
from pathlib import Path
from typing import Callable, Iterable, Iterator, Optional

_P = "humanwgs_family."
_CACHE_VERSION = 3  # bump when filtering logic changes so cached copies are rebuilt
_BGZIP_THREADS = min(16, os.cpu_count() or 1)

# bgzipped, tabix-indexed
_VCF_KEYS = [
    "parent_subtracted_small_variant_vcf",
    "parent_subtracted_sv_vcf",
    "high_quality_small_variant_vcf",
    "high_quality_sv_vcf",
    "phased_sv_vcf",
    "annotated_sv_vcf",
]
_BED_KEYS = ["cpg_combined_bed", "mosdepth_region_bed"]

# headerless, contig in column 1
_COL0_KEYS = ["sv_copynum_bedgraph", "loh_chrom_bedgraph", "offtarget_bed"]

# header line names the contig column; first match wins
_HEADER_TABLES = {
    "small_variant_annotated_ranked_tsv": (["CHROM", "#CHROM", "chrom", "chr", "Chromosome"], "\t"),
    "small_variant_high_impact_rare_tsv": (["CHROM", "#CHROM", "chrom", "chr", "Chromosome"], "\t"),
    "sv_acmg_class_4_5_tsv": (["SV_chrom", "CHROM", "chrom"], "\t"),
    "sv_annotated_ccg_ranked_tsv": (["SV_chrom", "CHROM", "chrom"], "\t"),
    "sv_annotated_tsv": (["SV_chrom", "CHROM", "chrom"], "\t"),
    "offtarget_csv": (["chromosome", "chrom", "chr", "Chromosome", "contig"], ","),
}

# column 2 is "chrN:start-end"
_REGION_KEYS = ["cnvpytor_calls_tsv"]

# Only queried over one window on the edit chromosome (never copied or listed whole), so a filtered
# copy of this very large file is not needed; ContigCensor.allows_region() guards the query instead.
_REGION_QUERY_ONLY_KEYS = ["joint_small_variants_vcf"]

# per-read tables whose rows are not dropped (dropping would change edit outcome counts);
# a warning is logged if they mention a removed contig
_WARN_ONLY_KEYS = ["edit_qc_wide_faithful_tsv", "edit_qc_categories_tsv", "parent_edit_qc_categories_tsv"]


def _norm(name: str) -> str:
    n = name.strip().lower()
    return n[3:] if n.startswith("chr") else n


class ContigCensor:
    def __init__(self, contigs: Iterable[str], work_dir: Path, logger: Optional[logging.Logger] = None):
        self.contigs = {c.strip() for c in contigs if c.strip()}
        self._norm_contigs = {_norm(c) for c in self.contigs}
        self.work_dir = Path(work_dir)
        self.logger = logger or logging.getLogger(__name__)
        self._staged: dict[str, str] = {}
        self.work_dir.mkdir(parents=True, exist_ok=True)

    def matches(self, name: str) -> bool:
        """Contig named in the censor list, or a decoy/random contig derived from it (chrY_KI270740v1_random)."""
        n = _norm(name)
        return n in self._norm_contigs or any(n.startswith(c + "_") for c in self._norm_contigs)

    def _field_matches(self, field: str) -> bool:
        """Exact contig name, or ``name:...`` region string."""
        return self.matches(field.split(":", 1)[0]) if field.lower().startswith("chr") else False

    def _names_alt(self) -> str:
        return "|".join(re.escape(re.sub(r"^chr", "", c, flags=re.I)) for c in self.contigs)

    def _mate_regex(self) -> "re.Pattern[str]":
        """BND mate breakend on a censored contig, e.g. ALT ``A[chrY:2781479[``."""
        return re.compile(rf"[\[\]](chr)?({self._names_alt()})(_[^:\s]*)?:")

    def _mate_grep(self) -> str:
        return rf"[][](chr)?({self._names_alt()})(_[^:[:space:]]*)?:"

    def allows_region(self, contig: str) -> bool:
        return not self.matches(contig)

    def apply_to_module_lists(self) -> None:
        """Drop the contigs from the chromosome lists other modules iterate over."""
        from . import cnv_analysis, config, cnvpytor_plot

        config.CHROMOSOMES_TO_PLOT[:] = [c for c in config.CHROMOSOMES_TO_PLOT if not self.matches(c)]
        for c in [c for c in config.GRCH38_CHROM_SIZES if self.matches(c)]:
            del config.GRCH38_CHROM_SIZES[c]
        cnvpytor_plot.MAIN_CHROMS[:] = [c for c in cnvpytor_plot.MAIN_CHROMS if not self.matches(c)]
        cnv_analysis._MAIN_CHROMS.difference_update({c for c in cnv_analysis._MAIN_CHROMS if self.matches(c)})

    def stage(self, key: str, path: str, base_path_lookup: Optional[Callable[[str], Optional[str]]] = None) -> str:
        """Return the path to use in place of ``path`` for output ``key``.

        Index keys (``<key>_index``) resolve to the index of the staged base file;
        ``base_path_lookup(base_key)`` supplies the base file's original path.
        """
        short = key[len(_P):] if key.startswith(_P) else key
        if short.endswith("_index"):
            base_short = short[: -len("_index")]
            if base_short in _VCF_KEYS + _BED_KEYS and base_path_lookup:
                base = base_path_lookup(_P + base_short)
                if base:
                    staged = self.stage(_P + base_short, base)
                    suffix = os.path.splitext(path)[1] or ".tbi"
                    cand = staged + suffix
                    return cand if os.path.exists(cand) else path
            return path

        if not path or not os.path.isfile(path):
            return path
        if short in _WARN_ONLY_KEYS:
            self._warn_if_mentions(short, path)
            return path
        kind = self._kind(short)
        if kind is None:
            return path

        st = os.stat(path)
        sig = hashlib.sha1(f"{path}|{st.st_size}|{st.st_mtime_ns}|{sorted(self.contigs)}|v{_CACHE_VERSION}".encode()).hexdigest()[:12]
        (self.work_dir / sig).mkdir(exist_ok=True)
        dest = self.work_dir / sig / os.path.basename(path)
        cache_key = str(dest)
        if cache_key in self._staged:
            return self._staged[cache_key]
        if not dest.exists() or self._needs_index(kind, dest) and not self._index_of(dest):
            self.logger.info(f"Removing {sorted(self.contigs)} from {short}: {path}")
            tmp = dest.with_name("tmp_" + dest.name)
            for stale in tmp.parent.glob(tmp.name + "*"):
                stale.unlink()
            try:
                index_path = None
                if kind in ("vcf", "bed") and base_path_lookup:
                    cand = base_path_lookup(key + "_index")
                    index_path = cand if cand and os.path.isfile(cand) else None
                if not index_path:
                    index_path = next((path + e for e in (".tbi", ".csi") if os.path.exists(path + e)), None)
                self._filter(kind, short, path, tmp, index_path)
                if self._needs_index(kind, dest):
                    self._build_index(kind, tmp, index_path or path)
                    idx = self._index_of(tmp)
                    if idx:
                        os.replace(idx, str(dest) + idx[len(str(tmp)):])
                os.replace(tmp, dest)
            except Exception:
                for stale in tmp.parent.glob(tmp.name + "*"):
                    stale.unlink()
                raise
        self._staged[cache_key] = str(dest)
        return str(dest)

    @staticmethod
    def _kind(short: str) -> Optional[str]:
        if short in _VCF_KEYS:
            return "vcf"
        if short in _BED_KEYS:
            return "bed"
        if short in _COL0_KEYS:
            return "col0"
        if short in _HEADER_TABLES:
            return "header"
        if short in _REGION_KEYS:
            return "region"
        return None

    @staticmethod
    def _needs_index(kind: str, dest: Path) -> bool:
        return kind in ("vcf", "bed") and dest.name.endswith(".gz")

    @staticmethod
    def _index_of(p) -> Optional[str]:
        for ext in (".tbi", ".csi"):
            if os.path.exists(str(p) + ext):
                return str(p) + ext
        return None

    def _build_index(self, kind: str, gz: Path, original: str) -> None:
        preset = "vcf" if kind == "vcf" else "bed"
        csi = original.endswith(".csi")
        cmd = ["tabix", "-f"] + (["-C"] if csi else []) + ["-p", preset, str(gz)]
        subprocess.run(cmd, check=True, capture_output=True, text=True)

    # --- filtering -------------------------------------------------------

    def _filter(self, kind: str, short: str, src: str, dest: Path, index_path: Optional[str]) -> None:
        if kind in ("vcf", "bed") and src.endswith(".gz") and index_path:
            self._filter_indexed(kind, f"{src}##idx##{index_path}", dest)
        elif kind in ("vcf", "bed", "col0"):
            self._filter_grep(src, dest)
        else:
            self._filter_stream(kind, short, src, dest)

    def _filter_grep(self, src: str, dest: Path) -> None:
        """Contig in column 1: drop matching rows and ##contig header lines with grep."""
        names = "|".join(re.escape(re.sub(r"^chr", "", c, flags=re.I)) for c in self.contigs)
        tab = "\t"
        pat = f"^((chr)?({names})(_[^{tab}]*)?{tab}|##contig=<ID=(chr)?({names})[,>_])|{self._mate_grep()}"
        reader = "bgzip -dc" if src.endswith(".gz") else "cat"
        writer = f"bgzip -c -l 1 -@ {_BGZIP_THREADS}" if dest.name.endswith(".gz") else "cat"
        cmd = f"{reader} {shlex.quote(src)} | {{ grep -aEv -- {shlex.quote(pat)} || [ $? -eq 1 ]; }} | {writer} > {shlex.quote(str(dest))}"
        r = subprocess.run(cmd, shell=True, executable="/bin/bash", capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"filtering {src} failed: {r.stderr[:300]}")

    def _filter_indexed(self, kind: str, src: str, dest: Path) -> None:
        listed = subprocess.run(["tabix", "-l", src], check=True, capture_output=True, text=True).stdout.split()
        keep = [c for c in listed if not self.matches(c)]
        header = subprocess.run(["tabix", "-H", src], check=True, capture_output=True, text=True).stdout
        header_lines = [ln for ln in header.splitlines(keepends=True) if not self._drop_header_line(ln)]
        # Contiguous chunks of contigs of roughly equal size are read and recompressed in parallel;
        # concatenated bgzip streams are a valid bgzip file.
        parts = [dest.with_name(dest.name + ".part0")]
        with open(parts[0], "wb") as out:
            bg = subprocess.run(
                ["bgzip", "-c", "-l", "1"], input="".join(header_lines).encode(), stdout=out, check=True
            )
        chunks = self._chunk_contigs(keep, _BGZIP_THREADS)
        procs = []
        try:
            for n, chunk in enumerate(chunks, 1):
                part = dest.with_name(f"{dest.name}.part{n}")
                parts.append(part)
                procs.append(subprocess.Popen(
                    f"tabix {shlex.quote(src)} {' '.join(shlex.quote(c) for c in chunk)}"
                    f" | {{ grep -aEv -- {shlex.quote(self._mate_grep())} || [ $? -eq 1 ]; }}"
                    f" | bgzip -c -l 1 > {shlex.quote(str(part))}",
                    shell=True, executable="/bin/bash", stderr=subprocess.PIPE,
                ))
            for pr in procs:
                err = pr.communicate()[1]
                if pr.returncode != 0:
                    raise RuntimeError(f"parallel tabix|bgzip failed for {src}: {err.decode()[:300]}")
            with open(dest, "wb") as out:
                for part in parts:
                    with open(part, "rb") as fh:
                        shutil.copyfileobj(fh, out)
        finally:
            for pr in procs:
                if pr.poll() is None:
                    pr.kill()
            for part in parts:
                if part.exists():
                    part.unlink()

    @staticmethod
    def _chunk_contigs(contigs: list[str], n: int) -> list[list[str]]:
        """Split an ordered contig list into at most n contiguous chunks of similar total length."""
        from .config import GRCH38_CHROM_SIZES

        if not contigs:
            return []
        weights = [GRCH38_CHROM_SIZES.get(c, 1_000_000) for c in contigs]
        target = sum(weights) / n
        chunks, cur, acc = [], [], 0
        for c, w in zip(contigs, weights):
            cur.append(c)
            acc += w
            if acc >= target and len(chunks) < n - 1:
                chunks.append(cur)
                cur, acc = [], 0
        if cur:
            chunks.append(cur)
        return chunks

    def _drop_header_line(self, line: str) -> bool:
        m = re.match(r"##contig=<.*?ID=([^,>]+)", line)
        return bool(m and self.matches(m.group(1)))

    @staticmethod
    def _open_text(path: str) -> Iterator[str]:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt") as fh:
            yield from fh

    def _filter_stream(self, kind: str, short: str, src: str, dest: Path) -> None:
        lines = self._open_text(src)
        if kind in ("vcf", "bed"):
            kept = self._stream_col0(lines, comment_prefix=("#", "track", "browser"))
        elif kind == "col0":
            kept = self._stream_col0(lines, comment_prefix=("#", "track", "browser"))
        elif kind == "region":
            kept = (ln for ln in lines if not self._field_matches(ln.split("\t", 2)[1] if "\t" in ln else ""))
        else:
            kept = self._stream_header_table(lines, short)

        if dest.name.endswith(".gz"):
            with open(dest, "wb") as out:
                bg = subprocess.Popen(["bgzip", "-c", "-l", "1", "-@", str(_BGZIP_THREADS)], stdin=subprocess.PIPE, stdout=out)
                for ln in kept:
                    bg.stdin.write(ln.encode())
                bg.stdin.close()
                if bg.wait() != 0:
                    raise RuntimeError(f"bgzip failed writing {dest}")
        else:
            with open(dest, "w") as out:
                out.writelines(kept)

    def _stream_col0(self, lines: Iterator[str], comment_prefix: tuple) -> Iterator[str]:
        for ln in lines:
            if ln.startswith("##contig="):
                if not self._drop_header_line(ln):
                    yield ln
            elif ln.startswith(comment_prefix) or not self.matches(ln.split("\t", 1)[0]):
                yield ln

    def _stream_header_table(self, lines: Iterator[str], short: str) -> Iterator[str]:
        names, sep = _HEADER_TABLES[short]
        mate = self._mate_regex()
        idx = None
        for n, ln in enumerate(lines):
            if n == 0:
                cols = ln.rstrip("\r\n").split(sep)
                for cand in names:
                    if cand in cols:
                        idx = cols.index(cand)
                        break
                if idx is None:
                    self.logger.warning(
                        f"{short}: no contig column among {names}; dropping rows with any field naming {sorted(self.contigs)}"
                    )
                yield ln
            elif idx is not None:
                f = ln.split(sep, idx + 1)
                if (len(f) > idx and self.matches(f[idx])) or mate.search(ln):
                    continue
                yield ln
            elif not any(self._field_matches(f) for f in ln.rstrip("\r\n").split(sep)):
                yield ln

    def _warn_if_mentions(self, short: str, path: str) -> None:
        try:
            pat = re.compile(r"(?:^|[\t,;:\s])(?:" + "|".join(re.escape(c) for c in self.contigs) + r")(?:[:\t,;\s]|$)")
            for ln in self._open_text(path):
                if pat.search(ln):
                    self.logger.warning(f"{short} mentions censored contig(s); rows left in place: {path}")
                    return
        except Exception as e:
            self.logger.warning(f"Could not scan {short} for censored contigs: {e}")
