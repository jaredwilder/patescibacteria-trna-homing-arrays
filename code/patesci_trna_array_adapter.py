"""CELL-LEVEL adapter: Patescibacteriota motif arrays and their distance to tRNA genes (conjecture genome-gazing/242).

MACHINE-GAP: python -m oracle.sequitur attack / wilder.py / dmsl.py -> not applicable: not mathematics; a fixed regular
  expression counted on public genome sequence, and tRNA positions read from NCBI's own annotation files.
PROSE-DISCIPLINE: names the motif, the array rule, the distance window and the random-placement comparator; asserts no
  result.
REJECTED: finding tRNA genes with our own detector (the conjecture used ARAGORN and custom detectors; NCBI's PGAP
  annotation is independent of both); counting each motif copy as a case (one array is one case); a random comparator
  drawn from other contigs (placements stay on the array's own contig and strand, as the conjecture's control did).

Question ask_4437c97c4352. The conjecture gives one explicit rule for newer NCBI genomes: three or more same-strand copies
of GTTC[CT]AA[ACT].TCG at intervals of 150 to 3,500 nt. Its claim is that such arrays sit just after tRNA genes.

Rules, fixed before any array was read (contract 8dbd3e97, hypothesis hyp_c270c397c6d6):
  - copies are found on both strands; on the minus strand positions run 3'->5' of the plus strand, so "before" always
    means upstream along the array's own strand;
  - an array is a chain of same-strand copies, consecutive starts 150 to 3,500 nt apart; a copy under 150 nt after the
    previous one is skipped (it overlaps or crowds it), a gap over 3,500 nt ends the chain; three or more copies count;
  - adjacent = a same-strand tRNA gene whose 3' end lies 0 to 3,500 nt before the array's first copy;
  - comparator = 20 random placements of the array's first-copy position on the same contig and strand (seeded by the
    case id); baseline = the fraction of placements that are adjacent, followup = 1 if the real array is adjacent;
  - genomes whose annotation holds no tRNA gene are dropped and counted;
  - motif="reversed" runs the identical scan with the motif read backwards (GCT.[ACT]AA[CT]CTTG), the registered
    kill-test control.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import random
import re
from pathlib import Path

UNIT = "fraction (array tRNA-adjacent 0 or 1, minus the random-placement fraction)"
LEVEL = "cell"
SYSTEM = "Patescibacteriota (candidate phyla radiation bacteria), public NCBI genome assemblies with NCBI tRNA annotation"
CONDITION = "mobile DNA in Patescibacteriota (basic microbiology)"
MOTIFS = {"forward": "GTTC[CT]AA[ACT].TCG", "reversed": "GCT.[ACT]AA[CT]CTTG"}
MIN_GAP, MAX_GAP, MIN_COPIES = 150, 3500, 3
WINDOW = 3500
PLACEMENTS = 20
MIN_CASES = 10
MAX_CASES = 1000          # the evaluator's ceiling: cases x 10,000 draws <= 10,000,000
_COMP = bytes.maketrans(b"ACGTN", b"TGCAN")


class Held(ValueError):
    def __init__(self, code: str, reason: str):
        super().__init__(reason)
        self.code, self.reason = code, reason


def _rc_pattern(pattern: str) -> str:
    """Reverse complement of a simple regex made of letters, '.', and [..] classes."""
    tokens = re.findall(r"\[[^\]]+\]|.", pattern)
    comp = {"A": "T", "C": "G", "G": "C", "T": "A", ".": "."}
    out = []
    for t in reversed(tokens):
        out.append("[" + "".join(sorted(comp[c] for c in t[1:-1])) + "]" if t.startswith("[") else comp[t])
    return "".join(out)


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_trnas(gff: Path) -> dict:
    """seqid -> list of (strand, three_prime_end) for every tRNA feature, 1-based ends converted to 0-based."""
    out: dict = {}
    with gzip.open(gff, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "tRNA":
                continue
            start, end, strand = int(f[3]) - 1, int(f[4]) - 1, f[6]
            out.setdefault(f[0], []).append((strand, end if strand == "+" else start))
    return out


def read_fasta(fna: Path):
    name, parts = None, []
    with gzip.open(fna, "rb") as fh:
        for line in fh:
            if line.startswith(b">"):
                if name is not None:
                    yield name, b"".join(parts)
                name, parts = line[1:].split()[0].decode("ascii", "replace"), []
            else:
                parts.append(line.strip().upper())
    if name is not None:
        yield name, b"".join(parts)


def arrays_on_strand(positions: list) -> list:
    """positions are motif starts in strand order (ascending along the strand). Returns lists of chained copies."""
    out, chain = [], []
    for p in positions:
        if not chain:
            chain = [p]
            continue
        gap = p - chain[-1]
        if gap < MIN_GAP:
            continue
        if gap > MAX_GAP:
            if len(chain) >= MIN_COPIES:
                out.append(chain)
            chain = [p]
            continue
        chain.append(p)
    if len(chain) >= MIN_COPIES:
        out.append(chain)
    return out


def adjacent(first: int, ends: list) -> bool:
    """True if a tRNA 3' end lies 0..WINDOW before `first` (all in strand coordinates)."""
    return any(0 <= first - e <= WINDOW for e in ends)


def scan_contig(seq: bytes, trnas: list, pattern: str):
    """Yield (strand, first copy in strand coords, copies, strand length, strand tRNA ends) per array."""
    L = len(seq)
    fwd = re.compile(pattern.encode())
    rev = re.compile(_rc_pattern(pattern).encode())
    plus = [m.start() for m in fwd.finditer(seq)]
    # a minus-strand copy starting (5') at plus coordinate e-1 sits at strand coordinate L-e
    minus = sorted(L - m.end() for m in rev.finditer(seq))
    ends = {"+": sorted(e for s, e in trnas if s == "+"), "-": sorted(L - 1 - e for s, e in trnas if s == "-")}
    for strand, pos in (("+", plus), ("-", minus)):
        for chain in arrays_on_strand(pos):
            yield strand, chain[0], len(chain), L, ends[strand]


def build_table(manifest_path: Path, manifest_2_path: Path | None = None, manifest_3_path: Path | None = None,
                manifest_4_path: Path | None = None, manifest_5_path: Path | None = None,
                manifest_6_path: Path | None = None, manifest_7_path: Path | None = None,
                manifest_8_path: Path | None = None, manifest_9_path: Path | None = None,
                manifest_10_path: Path | None = None, motif: str = "forward") -> dict:
    """Build the reviewed evaluator input table. No verdict, no promotion."""
    if motif not in MOTIFS:
        raise Held("MOTIF", "motif must be one of %s" % ", ".join(MOTIFS))
    pattern = MOTIFS[motif]
    manifests = [Path(p) for p in (manifest_path, manifest_2_path, manifest_3_path, manifest_4_path, manifest_5_path,
                                   manifest_6_path, manifest_7_path, manifest_8_path, manifest_9_path,
                                   manifest_10_path) if p]
    if len(set(manifests)) != len(manifests):
        raise Held("SAME", "The same manifest was passed twice.")
    genomes, seen = [], set()
    for m in manifests:
        for row in csv.DictReader(m.open(encoding="utf-8"), delimiter="\t"):
            if row["accession"] in seen:
                continue
            seen.add(row["accession"])
            genomes.append(row)
    counts = {"genomes": len(genomes), "genomes_without_trna_annotation": 0, "genomes_scanned": 0,
              "arrays_found": 0, "arrays_adjacent": 0}
    rows = []
    for g in genomes:
        trnas = read_trnas(Path(g["gff"]))
        if not trnas:
            counts["genomes_without_trna_annotation"] += 1
            continue
        counts["genomes_scanned"] += 1
        acc = re.sub(r"[^A-Za-z0-9]", "", g["accession"])
        for contig, seq in read_fasta(Path(g["fna"])):
            for strand, first, copies, L, ends in scan_contig(seq, trnas.get(contig, []), pattern):
                cid = re.sub(r"[^A-Za-z0-9_-]", "_", "%s_%s_%s%d" % (acc, contig, "p" if strand == "+" else "m",
                                                                    first))[:80]
                obs = 1.0 if adjacent(first, ends) else 0.0
                rng = random.Random(int(hashlib.sha256(cid.encode()).hexdigest()[:16], 16))
                hits = sum(adjacent(rng.randrange(L), ends) for _ in range(PLACEMENTS))
                rows.append((cid, hits / PLACEMENTS, obs))
                counts["arrays_found"] += 1
                counts["arrays_adjacent"] += int(obs)
    if len(rows) < MIN_CASES:
        raise Held("CASES", "Only %d arrays; the server's floor is %d. Counts: %s" % (len(rows), MIN_CASES, counts))
    found = len(rows)
    rows = sorted(rows, key=lambda r: hashlib.sha256(r[0].encode()).hexdigest())[:MAX_CASES]
    out = io.StringIO(newline="")
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["case_id", "baseline", "followup"])
    for cid, base, obs in rows:
        w.writerow([cid, "%.6f" % base, "%.6f" % obs])
    data = out.getvalue().encode("utf-8")
    msha = [_sha(m) for m in manifests]
    spec = "motif=%s;gap=%d-%d;min_copies=%d;window=%d;placements=%d;trna=NCBI-GFF-type-tRNA;cap=%d" % (
        pattern, MIN_GAP, MAX_GAP, MIN_COPIES, WINDOW, PLACEMENTS, MAX_CASES)
    return {
        "status": "ADAPTER_TABLE_BUILT_NOT_A_VERDICT",
        "release": "ncbi-patesci:%d-manifests:%s:%s" % (len(manifests), hashlib.sha256("+".join(msha).encode()).hexdigest()[:16], motif),
        "source_url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/",
        "condition": CONDITION,
        "level": LEVEL,
        "system": SYSTEM,
        "eligibility": dict(counts, rows=len(rows), arrays_before_cap=found, motif=pattern,
                            manifests=[m.name for m in manifests]),
        "outcome_definition": "1 if a same-strand NCBI-annotated tRNA 3' end lies 0 to 3,500 nt before the array's "
                              "first copy (followup), against the fraction of 20 random placements on the same contig "
                              "and strand meeting the same condition (baseline)",
        "exclusions": "genomes without tRNA annotation (%d); chains of fewer than 3 copies; copies under 150 nt after "
                      "the previous one" % counts["genomes_without_trna_annotation"],
        "unit": UNIT,
        "groups": {"baseline": "random placements on the same contig and strand", "followup": "the real array"},
        "rows": len(rows),
        "shape": "paired",
        "source_sha256": hashlib.sha256("+".join(msha).encode()).hexdigest(),
        "source_files_sha256": dict(zip((m.name for m in manifests), msha)),
        "layout_sha256": hashlib.sha256(b"MANIFEST.tsv -> gzipped FASTA + gzipped GFF3").hexdigest(),
        "mapping_sha256": hashlib.sha256(spec.encode()).hexdigest(),
        "data_sha256": hashlib.sha256(data).hexdigest(),
        "split_sha256": hashlib.sha256(("paired;one-row-per-array;" + spec).encode()).hexdigest(),
        "table_csv": data.decode("utf-8"),
    }
