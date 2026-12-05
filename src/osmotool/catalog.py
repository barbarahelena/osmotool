"""
catalog.py — catalog-based read assignment for `profile` (Cayman-style)

The hard step, deciding which family a sequence belongs to, is done once,
at full length, on a gene catalog (e.g. a prevalence-filtered GMGC subset,
or UHGG genes): every catalog gene is translated and searched with the
release's HMMs under their calibrated gathering cutoffs, exactly the
decision `annotate --method hmm` makes on Prodigal ORFs. Reads are then
assigned by near-exact nucleotide matching (bwa-mem3 mem by default) to those genes.

  build_catalog       genes.fna (+ optional proteins) -> catalog directory:
                      an aligner index of the whole catalog (default, as
                      Cayman: reads map competitively against every gene),
                      of the HMM-hit genes only (index="hits", small), or of
                      those plus the genes close to them (index="neighbours",
                      small and competitive where it matters),
                      catalog.annotation.tsv (the hit genes), catalog.json
  map_reads           reads -> per-read catalog decisions:
                        call      primary alignment >= min_identity over
                                  >= min_aligned bp, anywhere on an annotated
                                  gene (on a fused gene, the family whose
                                  envelope holds the read)
                        drop      same alignment quality, but on a gene the
                                  full-length HMMs did NOT assign (background
                                  gene without a hit, homolog below GA, HMM
                                  decoy): confidently not that family
                        ambiguous several placements pass the thresholds
                                  (XA tag) and disagree on the label: goes to
                                  fallback when translated search runs; with
                                  --catalog_only settled but counted
                                  separately, split over its families
                        fallback  unmapped or below the thresholds: the read
                                  goes on to the translated search (DIAMOND
                                  + cascade + report levels), unless
                                  profile runs catalog-only

Every catalog gene is indexed by default, so a read from any gene maps to
its own gene (competitive mapping, as Cayman does). With index="hits" only
genes with an HMM hit are indexed, sub-GA homologs included on purpose: a
read from a hard negative (same domain, different gene) still maps to its
own gene and is dropped, instead of being forced onto the nearest annotated
family or passed to translated search, where those reads are the main
source of false positives. A read from a gene with no hit at all can then
only fall back, or, from a gene close to a hit gene, settle on it.

index="neighbours" adds those close genes: every gene without a hit is cut
into read-sized windows, mapped to the hit genes, and kept when a window
aligns near the identity profile settles reads at (NEIGHBOUR_MIN_IDENTITY,
looser than 0.97 to allow for strain divergence and sequencing errors). A
read from such a gene then maps to its own gene and is dropped. On a 1 M-gene
slice of the GMGC human-gut catalog this removed every false catalog call of
the hits index at 1.3x its size, where the whole-catalog index is 19x
(osmo_refdb studies/catalog_index).

Catalog-bound by construction: above ~97% nucleotide identity only strains
whose genes are in the catalog are seen. Everything else falls back.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
import re
import shutil
import subprocess
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterator

from osmotool.functions import count_hmm_models

log = logging.getLogger("osmotool")

CATALOG_FNA = "catalog.fna"
CATALOG_ANNOTATION = "catalog.annotation.tsv"
CATALOG_META = "catalog.json"
INDEX_META = "catalog_index.json"      # a separately built full index (index_catalog)

# Aligners with bwa's CLI ("<bin> index ref", "<bin> mem -t N ref r1 [r2]")
# and SAM output carrying NM. Index file suffixes differ, so the catalog
# records which one built it and profile maps with the same one.
# bwa-mem3 (Fulcrum Genomics; the engine behind the bwa-mem3-rs Rust crate)
# is the default: a drop-in for bwa mem / bwa-mem2, on bioconda, reading
# bwa-mem2 indexes. It needs AVX2 on x86-64 (or NEON / Apple M1+); on older
# CPUs use aligner="bwa-mem2". aligner_bin swaps in any executable with the same
# CLI and index format (e.g. a bwa-mem2 reimplementation).
DEFAULT_ALIGNER = "bwa-mem3"
ALIGNERS = {
    "bwa-mem3": {"bin": "bwa-mem3",
                 "index_suffixes": (".amb", ".ann", ".bwt.2bit.64", ".pac")},
    "bwa-mem2": {"bin": "bwa-mem2",
                 "index_suffixes": (".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac")},
}

INDEX_KINDS = ("all", "hits", "neighbours", "none")
# index="neighbours": a gene without a hit is a neighbour when a WINDOW-bp
# window of it (every STEP bp) aligns at >= MIN_IDENTITY over >= MIN_ALIGNED bp
# to a hit gene (any placement, XA included)
NEIGHBOUR_WINDOW, NEIGHBOUR_STEP = 150, 50
NEIGHBOUR_MIN_IDENTITY, NEIGHBOUR_MIN_ALIGNED = 0.90, 45

# Partial genes: a catalog gene cut at a contig end covers only part of a model
# and can only reach part of a full-length score, however close it is (GMGC
# holds many). Its gathering cutoff is scaled by the share of the model it
# covers, down to MIN_MODEL_COVER; below that the full cutoff applies. Only a
# gene that is cut where the model is missing counts: each end of the model
# its domains leave out must fall within GENE_END_SLACK residues of an end of
# the gene. A complete protein that shares one domain with a multi-domain
# model (another ABC ATPase against opuBA) leaves the model out where it goes
# on, and is judged at the full cutoff. min_model_cover=1.0 turns it off.
MIN_MODEL_COVER = 1.0     # off by default: not yet calibrated per family
MODEL_END_SLACK = 10    # model positions short of an end that still count as reaching it
GENE_END_SLACK = 10     # gene residues short of an end that still count as the gene's end

ANNOTATED, HOMOLOG, DECOY = "annotated", "homolog", "decoy"
BACKGROUND = "background"   # indexed gene without any HMM hit

# Bacterial/archaeal code (NCBI table 11); only the amino acids matter here.
_BASES = "TCAG"
_AA11 = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: _AA11[16 * i + 4 * j + k]
               for i, a in enumerate(_BASES) for j, b in enumerate(_BASES)
               for k, c in enumerate(_BASES)}


def translate(nt: str) -> str:
    """Translate a CDS in frame 1 (table 11). Codons with ambiguous bases
    become X; a trailing partial codon and a final stop are dropped, an
    internal stop stays '*' (HMMER accepts it)."""
    nt = nt.upper().replace("U", "T")
    aa = "".join(CODON_TABLE.get(nt[i:i + 3], "X") for i in range(0, len(nt) - 2, 3))
    return aa[:-1] if aa.endswith("*") else aa


def iter_fasta(path: str | Path) -> Iterator[tuple[str, str]]:
    """(id, sequence) per record; id is the header up to the first whitespace,
    as bwa and HMMER read it. Gzip is detected from the suffix."""
    path = Path(path)
    opener = gzip.open if path.suffix == ".gz" else open
    name, chunks = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                parts = line[1:].split()
                name, chunks = (parts[0] if parts else ""), []
            else:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def read_ga_cutoffs(hmm_db: str | Path) -> dict[str, tuple[float, float]]:
    """{model name: (GA sequence score, GA domain score)} from an HMMER3 file;
    models without a GA line are absent (they can never annotate a gene)."""
    cutoffs: dict[str, tuple[float, float]] = {}
    name = None
    with open(hmm_db) as fh:
        for line in fh:
            if line.startswith("NAME "):
                name = line.split()[1]
            elif line.startswith("GA ") and name is not None:
                vals = line.split()[1:3]
                cutoffs[name] = (float(vals[0]), float(vals[1].rstrip(";")))
    return cutoffs


def sha256_of(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Full-length annotation
# ---------------------------------------------------------------------------

def parse_domtblout(path: str | Path) -> dict[str, dict[str, dict]]:
    """{gene: {model: {"score", "evalue", "qlen", "domains": [(env_from, env_to, score)],
    "hmm_spans": [(hmm_from, hmm_to)]}}} from hmmsearch --domtblout (target = gene
    protein, query = model; qlen is the model's length, tlen the protein's)."""
    hits: dict[str, dict[str, dict]] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.split()
            gene, model = f[0], f[3]
            h = hits.setdefault(gene, {}).setdefault(
                model, {"score": float(f[7]), "evalue": float(f[6]), "qlen": int(f[5]),
                        "tlen": int(f[2]), "domains": [], "hmm_spans": []})
            h["domains"].append((int(f[19]), int(f[20]), float(f[13])))
            h["hmm_spans"].append((int(f[15]), int(f[16])))
    return hits


def model_cover(hit: dict) -> float:
    """Share of the model's positions a gene's domains cover (their union over
    hmm_from-hmm_to, divided by the model length), 0-1."""
    spans = sorted(hit.get("hmm_spans") or [])
    qlen = hit.get("qlen") or 0
    if not spans or qlen <= 0:
        return 1.0
    covered, (cur_a, cur_b) = 0, spans[0]
    for a, b in spans[1:]:
        if a > cur_b + 1:
            covered += cur_b - cur_a + 1
            cur_a, cur_b = a, b
        else:
            cur_b = max(cur_b, b)
    covered += cur_b - cur_a + 1
    return min(1.0, covered / qlen)


def cut_where_model_is_missing(hit: dict) -> bool:
    """True when the gene ends where its domains leave the model out: a missing
    model start (hmm_from past MODEL_END_SLACK) needs the alignment to start at
    the gene's start, a missing model end at the gene's end (within
    GENE_END_SLACK). A gene covering the whole model is trivially True; one
    without model or gene coordinates False."""
    spans, doms, qlen, tlen = hit.get("hmm_spans"), hit.get("domains"), hit.get("qlen"), hit.get("tlen")
    if not spans or not doms or not qlen or not tlen:
        return False
    hmm_from, hmm_to = min(a for a, _ in spans), max(b for _, b in spans)
    env_from, env_to = min(d[0] for d in doms), max(d[1] for d in doms)
    if hmm_from > 1 + MODEL_END_SLACK and env_from > 1 + GENE_END_SLACK:
        return False
    if hmm_to < qlen - MODEL_END_SLACK and env_to < tlen - GENE_END_SLACK:
        return False
    return True


def gene_cutoff(ga1: float, cover: float, min_cover: float) -> float:
    """The sequence-score cutoff for a gene covering `cover` of the model: GA1
    scaled by the cover, for a cover of at least min_cover (MIN_MODEL_COVER);
    GA1 itself at min_cover >= 1, at full cover, or below min_cover."""
    if min_cover >= 1.0 or cover >= 1.0 or cover < min_cover:
        return ga1
    return ga1 * cover


def assign_gene(hits: dict[str, dict], ga: dict[str, tuple[float, float]],
                decoys: set[str], *, min_cover: float = 1.0) -> dict:
    """The full-length decision for one gene, as annotate --method hmm makes
    it: keep the models whose *sequence* score reaches GA1, then the best one
    by score (ties: lower E-value, then name, as quantifier.select_best_hits).
    That is what annotate gets from hmmsearch --cut_ga's per-sequence table:
    a sequence at or above GA1 is reported there even when no single domain
    reaches GA2 (a hit split into two domains, each below the cutoff), and
    osmo_refdb calibrates GA on the full-sequence score. A decoy model
    winning marks the gene a decoy; no model passing marks it a homolog
    (below GA). Envelopes are the span of a model's domains (amino acids;
    nucleotide coordinates are derived later): env_aa for the winner,
    others for every other non-decoy model that also passes, which on a
    fused gene (e.g. mrpA-mrpB) mark the other family's region.

    min_cover < 1 (build_catalog's min_model_cover): a gene cut where it
    leaves the model out (cut_where_model_is_missing) passes at GA1 scaled by
    the share of the model it covers (gene_cutoff), so a partial gene is
    judged by its score per model position, as a complete one is; below
    min_cover, or for a gene that goes on past the model's missing part, the
    full GA1 applies. The winner is still the
    best raw score: every model is scored on the same gene."""
    passing = []
    for model, h in hits.items():
        cover = model_cover(h) if cut_where_model_is_missing(h) else 1.0
        if model in ga and h["domains"] and \
                h["score"] >= gene_cutoff(ga[model][0], cover, min_cover):
            passing.append((-h["score"], h["evalue"], model))
    best_any = min(hits.items(), key=lambda kv: (-kv[1]["score"], kv[1]["evalue"], kv[0]))
    if not passing:
        return {"label": "", "status": HOMOLOG, "score": "",
                "best_model": best_any[0], "best_score": best_any[1]["score"],
                "model_cover": model_cover(best_any[1]),
                "cut": cut_where_model_is_missing(best_any[1]), "env_aa": None, "others": []}

    def span(model):
        doms = hits[model]["domains"]
        return (min(d[0] for d in doms), max(d[1] for d in doms))
    _, _, model = min(passing)
    others = [(m, span(m)) for _, _, m in sorted(passing) if m != model and m not in decoys]
    return {"label": model, "status": DECOY if model in decoys else ANNOTATED,
            "score": hits[model]["score"], "best_model": best_any[0],
            "best_score": best_any[1]["score"], "model_cover": model_cover(hits[model]),
            "cut": cut_where_model_is_missing(hits[model]),
            "env_aa": span(model), "others": others}


def build_catalog(
    hmm_db: str | Path,
    genes: str | Path,
    out_dir: str | Path,
    *,
    proteins: str | Path | None = None,
    decoy_models: set[str] | None = None,
    release: str | Path | None = None,
    threads: int = 4,
    min_protein_length: int = 30,
    evalue: float = 1e-5,
    aligner: str = DEFAULT_ALIGNER,
    aligner_bin: str | None = None,
    index: str = "all",
    min_model_cover: float = MIN_MODEL_COVER,
) -> Path:
    """
    Annotate a nucleotide gene catalog once with the release's HMMs and write
    a catalog directory `profile --catalog_dir` maps reads to.

    genes:    nucleotide CDS FASTA (gz ok), one gene per record, in frame.
    proteins: optional protein FASTA with the same IDs (e.g. GMGC's .faa);
              otherwise genes are translated (table 11).
    decoy_models: HMM decoy names (osmo_refdb hmm_decoys, e.g. pepABC_decoy):
              a gene they win is kept as a decoy, never counted.
    evalue:   hmmsearch reporting threshold (per-sequence and per-domain, with
              -Z/--domZ fixed to the number of models as in run_hmmsearch).
              Genes reported but below GA are kept as homologs: see the
              module docstring for why.
    aligner, aligner_bin: which bwa-style aligner indexes the catalog
              (ALIGNERS); aligner_bin overrides the executable.
    index:    "all" (default) indexes the input genes as they are, every gene
              competing for reads, without copying the FASTA; "hits" indexes
              only the genes with an HMM hit (much smaller, so it can ship with
              a release, but reads from other genes can only fall back);
              "neighbours" indexes the hit genes plus the genes without a hit
              that are close to one (find_neighbours), small enough to ship;
              "none" writes the annotation only, to be used with a full index
              built separately by index_catalog (profile --catalog_index).
    min_model_cover: a gene covering this share of a model or more passes at
              the gathering cutoff scaled by its cover (assign_gene), so genes
              cut at contig ends are judged like complete ones; 1.0 applies
              the full cutoff to every gene.
    """
    if not 0.0 < min_model_cover <= 1.0:
        raise ValueError(f"min_model_cover must be in (0, 1], not {min_model_cover}")
    if index not in INDEX_KINDS:
        raise ValueError(f"index must be one of {', '.join(INDEX_KINDS)}, not {index!r}")
    if aligner not in ALIGNERS:
        raise ValueError(f"Unknown aligner {aligner!r}: expected one of {', '.join(ALIGNERS)}")
    aligner_bin = aligner_bin or ALIGNERS[aligner]["bin"]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    decoy_models = decoy_models or set()
    ga = read_ga_cutoffs(hmm_db)
    if not ga:
        raise ValueError(f"No GA cutoffs in {hmm_db}: cannot annotate a catalog without them")

    # --- proteins for hmmsearch ---
    faa = out_dir / "catalog.search.faa"
    n_genes = n_short = 0
    gene_len: dict[str, int] = {}
    seen: set[str] = set()
    source = proteins if proteins is not None else genes
    with open(faa, "w") as out:
        for gid, seq in iter_fasta(source):
            if gid in seen:
                raise ValueError(f"{source}: duplicate sequence ID {gid}")
            seen.add(gid)
            n_genes += 1
            aa = seq.rstrip("*") if proteins is not None else translate(seq)
            if len(aa) < min_protein_length:
                n_short += 1
                continue
            out.write(f">{gid}\n{aa}\n")
    seen.clear()
    log.info("Catalog: %d genes read, %d shorter than %d aa skipped", n_genes, n_short,
             min_protein_length)

    # --- full-length HMM search (no --cut_ga: sub-GA homologs are kept) ---
    domtbl = out_dir / "catalog.hmmsearch.domtblout"
    n_models = str(count_hmm_models(hmm_db))
    cmd = ["hmmsearch", "-Z", n_models, "--domZ", n_models, "-E", str(evalue),
           "--domE", str(evalue), "--domtblout", str(domtbl), "--noali",
           "--cpu", str(threads), str(hmm_db), str(faa)]
    log.info("Running hmmsearch on the catalog → %s", domtbl)
    if subprocess.run(cmd, stdout=subprocess.DEVNULL).returncode != 0:
        raise RuntimeError("hmmsearch failed on the catalog")
    hits = parse_domtblout(domtbl)
    decisions = {g: assign_gene(h, ga, decoy_models, min_cover=min_model_cover)
                 for g, h in hits.items()}

    # --- lengths of the hit genes (and, for index="hits"/"neighbours", their sequences) ---
    fna = out_dir / CATALOG_FNA          # index prefix; a FASTA only for "hits"/"neighbours"
    out = open(fna, "w") if index in ("hits", "neighbours") else None
    try:
        for gid, seq in iter_fasta(genes):
            if gid in decisions:
                gene_len[gid] = len(seq)
                if out is not None:
                    out.write(f">{gid}\n{seq}\n")
    finally:
        if out is not None:
            out.close()
    missing = set(decisions) - set(gene_len)
    if missing:
        raise ValueError(f"{len(missing)} protein IDs have no gene in {genes}, e.g. "
                         f"{sorted(missing)[:3]}")

    # --- annotation table ---
    by_label: dict[str, int] = {}
    with open(out_dir / CATALOG_ANNOTATION, "w") as out:
        out.write("gene\tlabel\tstatus\tgene_nt\tenv_nt_start\tenv_nt_end\tscore\t"
                  "best_model\tbest_score\tother_envelopes\tmodel_cover\tcut_at_gene_end\n")
        for gid in sorted(decisions):
            d = decisions[gid]
            if d["env_aa"] is None:
                start = end = ""
            else:
                start, end = (d["env_aa"][0] - 1) * 3 + 1, min(d["env_aa"][1] * 3, gene_len[gid])
            key = d["label"] if d["status"] == ANNOTATED else d["status"]
            by_label[key] = by_label.get(key, 0) + 1
            others = ",".join(f"{m}:{(a - 1) * 3 + 1}-{min(b * 3, gene_len[gid])}"
                              for m, (a, b) in d.get("others", []))
            out.write(f"{gid}\t{d['label']}\t{d['status']}\t{gene_len[gid]}\t{start}\t{end}\t"
                      f"{d['score']}\t{d['best_model']}\t{d['best_score']}\t{others}\t"
                      f"{d['model_cover']:.3f}\t{'yes' if d['cut'] else 'no'}\n")

    # --- the hit genes' neighbours, appended to the FASTA of the hit genes ---
    neighbours: dict[str, float] = {}
    if index == "neighbours":
        neighbours = find_neighbours(genes, fna, set(decisions), out_dir / "neighbour_search",
                                     aligner_bin=aligner_bin, threads=threads)
        with open(fna, "a") as out:
            for gid, seq in iter_fasta(genes):
                if gid in neighbours:
                    out.write(f">{gid}\n{seq}\n")
        log.info("%d genes without a hit are neighbours of a hit gene", len(neighbours))

    # --- aligner index ---
    n_indexed = {"hits": len(decisions), "neighbours": len(decisions) + len(neighbours),
                 "all": n_genes, "none": 0}[index]
    if index != "none":
        target = fna if index in ("hits", "neighbours") else Path(genes)
        log.info("Indexing %d catalog genes (%s) with %s", n_indexed, index, aligner_bin)
        if subprocess.run([aligner_bin, "index", "-p", str(fna), str(target)],
                          stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode != 0:
            raise RuntimeError(f"{aligner_bin} index failed")
    if index in ("hits", "neighbours"):
        fna.unlink(missing_ok=True)      # the index holds the sequences (.pac)

    from osmotool import __version__
    meta = {
        "built": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "osmotool_version": __version__,
        "release": str(release) if release is not None else "",
        "hmm_db": str(hmm_db),
        "hmm_sha256": sha256_of(hmm_db),
        "genes": str(genes),
        "genes_sha256": sha256_of(genes),
        "proteins": str(proteins) if proteins is not None else "",
        "n_genes_input": n_genes,
        "n_genes_annotated_or_hit": len(decisions),
        "index": index,
        "n_genes_indexed": n_indexed,
        **({"n_neighbours": len(neighbours),
            "neighbour_rule": {"window": NEIGHBOUR_WINDOW, "step": NEIGHBOUR_STEP,
                               "min_identity": NEIGHBOUR_MIN_IDENTITY,
                               "min_aligned": NEIGHBOUR_MIN_ALIGNED}}
           if index == "neighbours" else {}),
        "min_protein_length": min_protein_length,
        "hmmsearch_evalue": evalue,
        "partial_gene_rule": {"ga_scaled_by_model_cover": min_model_cover < 1.0,
                              "min_model_cover": min_model_cover,
                              "model_end_slack": MODEL_END_SLACK,
                              "gene_end_slack": GENE_END_SLACK},
        "aligner": aligner,
        "aligner_bin": aligner_bin,
        "genes_per_label": dict(sorted(by_label.items())),
    }
    (out_dir / CATALOG_META).write_text(json.dumps(meta, indent=2) + "\n")
    faa.unlink(missing_ok=True)
    log.info("Catalog written: %s (%d annotated, %d homologs, %d decoys)", out_dir,
             sum(v for k, v in by_label.items() if k not in (HOMOLOG, DECOY)),
             by_label.get(HOMOLOG, 0), by_label.get(DECOY, 0))
    return out_dir


def neighbour_windows(genes: str | Path, hits: set[str], window: int = NEIGHBOUR_WINDOW,
                      step: int = NEIGHBOUR_STEP) -> Iterator[tuple[str, str]]:
    """(<gene>|<start>, window) for every gene without a hit: windows every
    step bp, and one ending at the gene's end; a gene shorter than a window
    is one window."""
    for gid, seq in iter_fasta(genes):
        if gid in hits:
            continue
        last = max(len(seq) - window, 0)
        starts = list(range(0, last + 1, step))
        if starts[-1] != last:
            starts.append(last)
        for s in starts:
            yield f"{gid}|{s}", seq[s:s + window]


def select_neighbours(sam_lines, min_identity: float = NEIGHBOUR_MIN_IDENTITY,
                      min_aligned: int = NEIGHBOUR_MIN_ALIGNED) -> dict[str, float]:
    """{gene: best identity} of the windows (named <gene>|<start>) aligned
    to a hit gene at >= min_identity over >= min_aligned bp, the primary and
    every XA placement. Identity is 1 - NM / alignment columns, as for reads."""
    best: dict[str, float] = {}
    for line in sam_lines:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if int(f[1]) & 0x4:
            continue
        nm = next((int(t[5:]) for t in f[11:] if t.startswith("NM:i:")), None)
        placements = [(f[5], nm)] + [(c, n) for _g, _p, c, n in alternative_placements(f)]
        gene = f[0].rsplit("|", 1)[0]
        for cigar, nm in placements:
            if nm is None:
                continue
            cols = aligned = 0
            for n, op in CIGAR_RE.findall(cigar):
                n = int(n)
                if op in "M=XI":
                    cols += n; aligned += n
                elif op in "DN":
                    cols += n
            if not cols or aligned < min_aligned:
                continue
            identity = 1.0 - nm / cols
            if identity >= min_identity and identity > best.get(gene, 0.0):
                best[gene] = identity
    return best


def find_neighbours(genes: str | Path, hits_fna: Path, hits: set[str], work_dir: Path, *,
                    aligner_bin: str, threads: int = 4) -> dict[str, float]:
    """The genes without a hit close to a hit gene: their windows
    (neighbour_windows) mapped to an index of the hit genes (hits_fna) with
    `mem -a`, selected by select_neighbours. work_dir is removed afterwards,
    and kept (with the aligner's log) when a step fails."""
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix, windows = work_dir / "hits", work_dir / "windows.fa"
    if subprocess.run([aligner_bin, "index", "-p", str(prefix), str(hits_fna)],
                      stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode != 0:
        raise RuntimeError(f"{aligner_bin} index failed on the hit genes ({work_dir})")
    with open(windows, "w") as out:
        for name, seq in neighbour_windows(genes, hits):
            out.write(f">{name}\n{seq}\n")
    log.info("Mapping the windows of the genes without a hit to the hit genes (%s)", aligner_bin)
    with open(work_dir / "mem.log", "w") as err:
        proc = subprocess.Popen([aligner_bin, "mem", "-a", "-t", str(threads), str(prefix),
                                 str(windows)], stdout=subprocess.PIPE, stderr=err, text=True)
        best = select_neighbours(proc.stdout)
        if proc.wait() != 0:
            raise RuntimeError(f"{aligner_bin} mem failed on the windows (see {work_dir}/mem.log)")
    shutil.rmtree(work_dir)
    return best


# ---------------------------------------------------------------------------
# Loading a catalog
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class CatalogGene:
    label: str            # family for annotated genes, else ""
    status: str           # annotated | homolog | decoy
    length_nt: int
    env: tuple[int, int] | None   # 1-based inclusive nucleotide envelope
    others: tuple[tuple[str, int, int], ...] = ()   # other passing families' envelopes


@dataclass
class Catalog:
    root: Path
    fna: Path
    genes: dict[str, CatalogGene]
    meta: dict = field(default_factory=dict)
    aligner_bin: str = ALIGNERS[DEFAULT_ALIGNER]["bin"]
    index_kind: str = "all"          # all | hits | neighbours: which genes the index holds
    name: str = ""                   # the catalog's directory name (catalogs/<name>/)
    release: str = ""                # the osmo_refdb release whose HMMs annotated it


def index_catalog(
    genes: str | Path,
    out_dir: str | Path,
    *,
    aligner: str = DEFAULT_ALIGNER,
    aligner_bin: str | None = None,
) -> Path:
    """
    The full, competitive index of a catalog's genes, built separately from
    its annotation. It depends only on the gene file and the aligner, not on
    an osmo_refdb release, so one index serves every release whose catalog
    was annotated from the same gene file (profile --catalog_index DIR;
    checked through the gene file's checksum). Writes
    the index (prefix catalog.fna) and catalog_index.json.
    """
    if aligner not in ALIGNERS:
        raise ValueError(f"Unknown aligner {aligner!r}: expected one of {', '.join(ALIGNERS)}")
    aligner_bin = aligner_bin or ALIGNERS[aligner]["bin"]
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    n_genes = sum(1 for _ in iter_fasta(genes))
    log.info("Indexing %d catalog genes with %s", n_genes, aligner_bin)
    if subprocess.run([aligner_bin, "index", "-p", str(out_dir / CATALOG_FNA), str(genes)],
                      stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).returncode != 0:
        raise RuntimeError(f"{aligner_bin} index failed")
    from osmotool import __version__
    meta = {
        "built": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "osmotool_version": __version__,
        "index": "all",
        "genes": Path(genes).name,
        "genes_sha256": sha256_of(genes),
        "n_genes_indexed": n_genes,
        "aligner": aligner,
        "aligner_bin": aligner_bin,
    }
    (out_dir / INDEX_META).write_text(json.dumps(meta, indent=2) + "\n")
    return out_dir


def load_catalog(path: str | Path, *, hmm_db: str | Path | None = None,
                 aligner_bin: str | None = None,
                 index_dir: str | Path | None = None) -> Catalog:
    """Load a catalog directory (build_catalog). With *hmm_db*, refuse a
    catalog annotated with different HMMs (another release): its family
    calls would not be this release's.

    Reads are mapped with the catalog's own index (index "all" or "hits"),
    or with *index_dir*, a full index built by index_catalog from the same
    gene file (refused if the checksums differ). A catalog built with index
    "none" needs *index_dir*. The aligner is the one that built the index;
    *aligner_bin* swaps in another executable with the same CLI and index
    format."""
    root = Path(path)
    meta_path = root / CATALOG_META
    if not meta_path.exists():
        raise FileNotFoundError(f"{root} is not an osmotool catalog (no {CATALOG_META}); "
                                "build it with `osmotool build-catalog`")
    meta = json.loads(meta_path.read_text())
    if not (root / CATALOG_ANNOTATION).exists():
        raise FileNotFoundError(f"{root} has no {CATALOG_ANNOTATION}; rebuild it with "
                                "`osmotool build-catalog`")
    if hmm_db is not None and meta.get("hmm_sha256") != sha256_of(hmm_db):
        raise ValueError(f"{root} was annotated with a different HMM database "
                         f"({meta.get('hmm_db')}) than {hmm_db}; rebuild it for this release")

    if index_dir is not None:
        index_dir = Path(index_dir)
        imeta_path = index_dir / INDEX_META
        if not imeta_path.exists():
            raise FileNotFoundError(f"{index_dir} is not a catalog index (no {INDEX_META}); "
                                    "build it with `osmotool index-catalog`")
        imeta = json.loads(imeta_path.read_text())
        if not meta.get("genes_sha256") or imeta.get("genes_sha256") != meta.get("genes_sha256"):
            raise ValueError(f"{index_dir} was built from a different gene file "
                             f"({imeta.get('genes')}) than {root} was annotated from "
                             f"({meta.get('genes')})")
        prefix, aligner, kind = index_dir / CATALOG_FNA, imeta.get("aligner", DEFAULT_ALIGNER), \
            imeta.get("index", "all")
        default_bin = imeta.get("aligner_bin")
    else:
        kind = meta.get("index", "hits")
        if kind == "none":
            raise ValueError(f"{root} ships no index (annotation only); pass the catalog's "
                             "full index with --catalog_index (built by `osmotool index-catalog`)")
        prefix, aligner, default_bin = root / CATALOG_FNA, meta.get("aligner", DEFAULT_ALIGNER), \
            meta.get("aligner_bin")
    if aligner not in ALIGNERS:
        raise ValueError(f"{prefix.parent}: index built with unknown aligner {aligner!r}")
    missing = [Path(str(prefix) + s).name for s in ALIGNERS[aligner]["index_suffixes"]
               if not Path(str(prefix) + s).exists()]
    if missing:
        raise FileNotFoundError(f"{prefix.parent}: incomplete {aligner} index (missing "
                                f"{', '.join(missing)})")

    genes: dict[str, CatalogGene] = {}
    with open(root / CATALOG_ANNOTATION) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            env = ((int(f[idx["env_nt_start"]]), int(f[idx["env_nt_end"]]))
                   if f[idx["env_nt_start"]] else None)
            others = ()
            if "other_envelopes" in idx and len(f) > idx["other_envelopes"] and f[idx["other_envelopes"]]:
                parsed = []
                for item in f[idx["other_envelopes"]].split(","):
                    fam, rng = item.rsplit(":", 1)
                    a, b = rng.split("-")
                    parsed.append((fam, int(a), int(b)))
                others = tuple(parsed)
            genes[f[idx["gene"]]] = CatalogGene(f[idx["label"]], f[idx["status"]],
                                                int(f[idx["gene_nt"]]), env, others)
    # catalog.json's release is the DATABASE path build-catalog was given;
    # profile overrides it with the release's own name for a shipped catalog
    release = Path(meta["release"]).name if meta.get("release") else ""
    return Catalog(root=root, fna=prefix, genes=genes, meta=meta, index_kind=kind,
                   aligner_bin=aligner_bin or default_bin or ALIGNERS[aligner]["bin"],
                   name=root.resolve().name, release=release)


# ---------------------------------------------------------------------------
# Read mapping
# ---------------------------------------------------------------------------

CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
MATE_SUFFIX_RE = re.compile(r"/[12]$")


def norm_read_id(read_id: str) -> str:
    """bwa-style aligners drop a trailing /1 or /2 from read names; FASTQ IDs are compared
    after the same normalisation."""
    return MATE_SUFFIX_RE.sub("", read_id)


def classify_placement(rname: str, pos: int, cigar: str, nm: int | None, catalog: Catalog, *,
                       min_identity: float, min_aligned: int,
                       min_envelope_overlap: float = 0.5) -> tuple[str, str, float, int]:
    """
    Decision for one alignment of a read: (decision, label, identity,
    aligned_bp) with decision call | drop | fallback (module docstring).

    identity = 1 - NM / alignment columns (M/=/X + I + D); aligned_bp = read
    bases in the alignment (M/=/X + I). Soft clips do not count against
    identity: a read hanging off a gene end aligns partially, and is judged
    on its aligned part as long as that is >= min_aligned bp.
    A read anywhere on an annotated gene is called as the gene's family,
    unless >= min_envelope_overlap of its aligned span lies in the envelope
    of another family that also passes on that gene (a fused ORF), and more
    of it than in the gene's own envelope. A gene missing from the
    annotation (whole-catalog index: a gene without any HMM hit) is
    background.
    """
    cols = aligned = ref_span = 0
    for n, op in CIGAR_RE.findall(cigar):
        n = int(n)
        if op in "M=X":
            cols += n; aligned += n; ref_span += n
        elif op == "I":
            cols += n; aligned += n
        elif op in "DN":
            cols += n; ref_span += n
    if nm is None or cols == 0:
        return "fallback", "", 0.0, aligned
    identity = 1.0 - nm / cols
    if identity < min_identity or aligned < min_aligned:
        return "fallback", "", identity, aligned
    gene = catalog.genes.get(rname)
    if gene is None:
        return "drop", BACKGROUND, identity, aligned
    if gene.status != ANNOTATED or gene.env is None:
        return "drop", gene.status, identity, aligned
    # The whole gene is the family, as in translated search (a read anywhere
    # on the protein counts): the HMM envelope is usually narrower than the
    # gene, because the models are built from trimmed alignments. Only on a
    # gene where another family also passes GA (a fused ORF) does a read
    # lying mostly in that family's envelope go to it instead.
    end = pos + ref_span - 1

    def overlap(a: int, b: int) -> int:
        return max(0, min(end, b) - max(pos, a) + 1)
    own = overlap(*gene.env)
    for fam, a, b in gene.others:
        o = overlap(a, b)
        if o >= min_envelope_overlap * ref_span and o > own:
            return "call", fam, identity, aligned
    return "call", gene.label, identity, aligned


def classify_alignment(fields: list[str], catalog: Catalog, *, min_identity: float,
                       min_aligned: int, min_envelope_overlap: float = 0.5
                       ) -> tuple[str, str, float, int]:
    """classify_placement for a SAM record's own alignment."""
    if int(fields[1]) & 0x4:
        return "fallback", "", 0.0, 0
    nm = next((int(t[5:]) for t in fields[11:] if t.startswith("NM:i:")), None)
    return classify_placement(fields[2], int(fields[3]), fields[5], nm, catalog,
                              min_identity=min_identity, min_aligned=min_aligned,
                              min_envelope_overlap=min_envelope_overlap)


def alternative_placements(fields: list[str]) -> list[tuple[str, int, str, int]]:
    """(gene, pos, cigar, NM) of every alternative hit in the XA tag
    ("XA:Z:gene,+pos,CIGAR,NM;..."), which bwa-style aligners write when there
    are fewer than `mem -h` hits scoring within 80% of the best."""
    tag = next((t[5:] for t in fields[11:] if t.startswith("XA:Z:")), "")
    alts = []
    for entry in tag.split(";"):
        parts = entry.split(",")
        if len(parts) == 4:
            alts.append((parts[0], abs(int(parts[1])), parts[2], int(parts[3])))
    return alts


@dataclass
class CatalogResult:
    counts: dict[str, float]                  # family -> weighted reads called (unique)
    lengths_aa: dict[str, float]              # family -> read-weighted mean gene length
    accepted: dict[int, set[str]]             # mate (0 single, 1, 2) -> normalised read IDs
    ambiguous: dict[str, float] = field(default_factory=dict)   # family -> fractional weight
    n_reads: int = 0
    n_called: int = 0
    n_ambiguous: int = 0                      # placements disagree: settled, or (ambiguous_to_fallback) to translated search
    n_dropped: int = 0
    n_fallback: int = 0                       # reads left to translated search, fall-through and ambiguous included
    n_fallthrough: int = 0                    # of those: called as a family whose catalog calls are not reported
    n_ambiguous_fallback: int = 0             # of those: ambiguous (ambiguous_to_fallback)
    dropped_by_reason: dict[str, int] = field(default_factory=dict)


def settle_records(
    sam_lines, catalog: Catalog, *, paired: bool, min_identity: float, min_aligned: int,
    hits_out=None, fallthrough: frozenset[str] = frozenset(), ambiguous_to_fallback: bool = False,
) -> CatalogResult:
    """
    The catalog decision for every read in a SAM stream (primary records;
    secondary and supplementary ones are skipped).

    A read whose own alignment falls below the thresholds goes to fallback.
    Otherwise all its valid placements are collected: its own alignment plus
    every XA alternative that also passes min_identity / min_aligned. Each
    placement gets a label (the family for a call, "drop" otherwise):
      - one label: unique. A call counts *weight* for its family; a drop is
        dropped.
      - several labels: ambiguous. Counted in n_ambiguous. With
        *ambiguous_to_fallback* (profile with translated search) the read is
        not settled: it goes to fallback like a read below the thresholds,
        and is counted in n_ambiguous_fallback as well. Without it
        (--catalog_only, where nothing else would see the read) the read is
        settled, and each family among the labels gets weight / n_labels in
        `ambiguous`; the drop share is discarded. Ambiguous weight is kept
        out of `counts`, the way Cayman reports unique and combined counts
        separately.
    Paired mates are judged independently and weigh 0.5 each, as count_hits.
    *fallthrough*: families whose catalog calls the release does not report
    (catalog_reported "no", functions.catalog_fallthrough). A read called as
    one of them, or ambiguous with one among its labels, is not settled: it
    goes to fallback like a read below the thresholds, and is counted in
    n_fallthrough as well (not in n_ambiguous).
    *hits_out*: an open text file; every settled read is written as a TSV row
    (read, mate, gene, decision, label, identity, aligned_bp, n_placements).
    Fall-through reads, and ambiguous reads sent to fallback, are not
    settled, so they are not written.

    Why ambiguous reads go to translated search: on real genomes the label
    the catalog disagrees with is mostly "drop" on a homolog of the same
    family, a partial gene (catalogs of metagenomic assemblies hold many)
    that scores below the gathering cutoff only because it is short. The
    read is then from the family, and DIAMOND usually calls it so; settling
    it as ambiguous loses it from raw_count (osmo_refdb
    studies/mixed_strain_catalog: recall on catalogued strains 0.54 settled,
    0.70 sent on, DIAMOND alone 0.68, false calls unchanged).
    """
    weight = 0.5 if paired else 1.0
    res = CatalogResult(counts={}, lengths_aa={}, accepted={0: set(), 1: set(), 2: set()})
    len_sum: dict[str, float] = {}
    if hits_out is not None:
        hits_out.write("read\tmate\tgene\tdecision\tlabel\tidentity\taligned_bp\tn_placements\n")
    for line in sam_lines:
        if line.startswith("@"):
            continue
        fields = line.rstrip("\n").split("\t")
        flag = int(fields[1])
        if flag & 0x900:              # secondary / supplementary
            continue
        res.n_reads += 1
        mate = 1 if flag & 0x40 else 2 if flag & 0x80 else 0
        decision, label, ident, aligned = classify_alignment(
            fields, catalog, min_identity=min_identity, min_aligned=min_aligned)
        if decision == "fallback":
            res.n_fallback += 1
            continue
        placements = [(decision, label)]
        for gene, pos, cigar, nm in alternative_placements(fields):
            d, lab, _, _ = classify_placement(gene, pos, cigar, nm, catalog,
                                              min_identity=min_identity, min_aligned=min_aligned)
            if d != "fallback":
                placements.append((d, lab))
        labels = sorted({lab if d == "call" else "drop" for d, lab in placements})
        if fallthrough and not fallthrough.isdisjoint(labels):
            res.n_fallback += 1
            res.n_fallthrough += 1
            continue
        if len(labels) > 1 and ambiguous_to_fallback:
            res.n_ambiguous += 1
            res.n_fallback += 1
            res.n_ambiguous_fallback += 1
            continue
        rid = norm_read_id(fields[0])
        res.accepted[mate].add(rid)
        if len(labels) > 1:
            res.n_ambiguous += 1
            for lab in labels:
                if lab != "drop":
                    res.ambiguous[lab] = res.ambiguous.get(lab, 0.0) + weight / len(labels)
            decision, label = "ambiguous", ",".join(labels)
        elif decision == "call":
            res.n_called += 1
            res.counts[label] = res.counts.get(label, 0.0) + weight
            len_sum[label] = len_sum.get(label, 0.0) + weight * catalog.genes[fields[2]].length_nt / 3
        else:
            res.n_dropped += 1
            res.dropped_by_reason[label] = res.dropped_by_reason.get(label, 0) + 1
        if hits_out is not None:
            hits_out.write(f"{rid}\t{mate}\t{fields[2]}\t{decision}\t{label}\t"
                           f"{ident:.4f}\t{aligned}\t{len(placements)}\n")
    res.lengths_aa = {f: len_sum[f] / c for f, c in res.counts.items() if c}
    return res


def map_reads(
    catalog: Catalog,
    *,
    reads1: str | None = None,
    reads2: str | None = None,
    singles: str | None = None,
    threads: int = 4,
    min_identity: float = 0.97,
    min_aligned: int = 45,
    max_alternatives: int = 50,
    hits_out: str | Path | None = None,
    fallthrough: frozenset[str] = frozenset(),
    ambiguous_to_fallback: bool = False,
) -> CatalogResult:
    """Map reads to the catalog with its aligner (bwa-mem3 by default) and
    settle them (settle_records; *fallthrough* and *ambiguous_to_fallback*
    as there). `mem -h max_alternatives` lists up to that many alternative
    hits in XA, so ambiguity between catalog genes is seen. With *hits_out*,
    every settled read is written as a TSV for auditing and benchmarking."""
    paired = reads1 is not None and reads2 is not None
    inputs = [reads1, reads2] if paired else [singles or reads1]
    cmd = [catalog.aligner_bin, "mem", "-v", "1", "-t", str(threads),
           "-h", str(max_alternatives), str(catalog.fna), *map(str, inputs)]
    log.info("Mapping reads to the catalog with %s mem (min identity %.2f, >= %d bp)",
             catalog.aligner_bin, min_identity, min_aligned)
    out_fh = open(hits_out, "w") if hits_out else None
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    try:
        res = settle_records(proc.stdout, catalog, paired=paired, min_identity=min_identity,
                             min_aligned=min_aligned, hits_out=out_fh, fallthrough=fallthrough,
                             ambiguous_to_fallback=ambiguous_to_fallback)
    finally:
        proc.stdout.close()
        rc = proc.wait()
        if out_fh:
            out_fh.close()
    if rc != 0:
        raise RuntimeError(f"{catalog.aligner_bin} mem failed (exit {rc})")
    log.info("Catalog: %d reads, %d called, %d ambiguous%s, %d dropped (%s), %d to fallback "
             "(%d of them called as a family whose catalog calls are not reported)",
             res.n_reads, res.n_called, res.n_ambiguous,
             " (to fallback)" if ambiguous_to_fallback else " (settled, split over their families)",
             res.n_dropped,
             ", ".join(f"{k} {v}" for k, v in sorted(res.dropped_by_reason.items())) or "none",
             res.n_fallback, res.n_fallthrough)
    return res


def write_fallback_fastq(source: str | Path, accepted: set[str], dest: str | Path) -> int:
    """Copy every FASTQ record of *source* whose (normalised) read ID was not
    settled by the catalog to *dest*; returns the number written. Memory is
    proportional to the settled reads, which in a metagenome are few."""
    source = Path(source)
    opener = gzip.open if source.suffix == ".gz" else open
    n = 0
    with opener(source, "rt") as fin, open(dest, "w") as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            rec = header + fin.readline() + fin.readline() + fin.readline()
            if norm_read_id(header[1:].split()[0]) not in accepted:
                fout.write(rec)
                n += 1
    return n
