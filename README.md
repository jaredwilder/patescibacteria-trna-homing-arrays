# Patescibacteriota motif arrays sit right after tRNA genes: an independent test of Genome Gazing conjecture 242

An independent, preregistered test of the conjecture
[*Patescibacteriota may harbor small, recombinase-free elements that stack in tandem near tRNA genes*](https://conjectures.claude.com/genome-gazing/242)
(Genome Gazing, conjecture 242).

Jared Wilder, 19 December 2026. Every number below was computed by a deterministic tool on public data and signed
(Ed25519) by the OracleHope server. None was produced by a language model.

## The result

**58 of 150 arrays sit directly after a tRNA gene (39%). Random placement on the same contig and strand puts 11%
there.** That is 3.7 times the chance rate, in every Patescibacteriota genome NCBI has annotated.

Across **6,241 public Patescibacteriota genomes** (every assembly NCBI's own pipeline has annotated that could be
downloaded), the conjecture's explicit array rule finds **150 arrays**. The rule is three or more same-strand copies of
`GTTC[CT]AA[ACT].TCG`, spaced 150 to 3,500 nt apart. A same-strand tRNA gene ends within 3.5 kb before an array's first
copy **0.281 more often** than at 20 random positions on the same contig and strand
(**95% interval 0.211 to 0.351**). The bar registered before the data was read was 0.2, and the whole interval clears it.
The server signed **SUPPORTED**.

Everything we threw at it:

- **Chance does not produce it.** Flipping the sign of each array's real-minus-random difference 10,000 times never
  reached 0.281; the largest value was 0.151. Against the pooled random rate of 10.6%, 58 or more hits in 150 has
  probability 2.0 x 10^-19.
- **It holds array by array.** 58 arrays beat their own 20 random placements and 27 fall below them (sign test
  p = 0.001); the other 65 sit on contigs where neither the array nor any random placement is near a tRNA gene.
- **It is stronger where a tRNA gene is in reach.** On the 82 arrays whose contig lets a random placement land after a
  tRNA gene, 55 sit after one (67%) against 19% by random placement.
- **The motif read backwards does nothing.** Scanned with identical rules in the same genomes it forms only
  **5 arrays**, and **none** of them follows a tRNA gene. The arrays, and their tRNA placement, belong to the
  conjecture's motif.
- **The tRNA calls are independent of the conjecture's tools.** They come from NCBI's own genome annotation (PGAP), not
  from the conjecture's tRNA finders (ARAGORN and custom cloverleaf detectors).
- **The sample could not be steered.** Genomes were drawn in the order of the sha256 of their accession, and the
  extension to all 6,241 was fixed before any array in it was read.

The three count checks were run after the signed verdict, on the frozen case table (`code/robustness.py`,
`frozen/robustness.json`). The main test and the reversed-motif control were registered beforehand.

| Test | Genomes | Arrays | Real array minus random placements | 95% interval | Signed verdict |
|---|---|---|---|---|---|
| **All annotated genomes** | 6,241 | 150 | **+0.281** | 0.211 to 0.351 | **SUPPORTED** (bar 0.2) |
| First pass, fixed 1,000-genome sample | 1,000 | 24 | (mean +0.277, not decided) | - | NOT_TESTABLE_YET: under the 40-array floor |
| Control: reversed motif | 6,239 with tRNA annotation | 5 | - | - | too few arrays to test; 0 of 5 tRNA-adjacent |

Receipts: `frozen/signed/loop_cda1d720c3027346.json`, `loop_5acfd16b2b0323e3.json`, `loop_084f44b489678344.json`.

## What this means

Patescibacteriota (the candidate phyla radiation) are a large share of bacterial diversity and are known mostly from
DNA. The conjecture proposes that they carry roughly 1 kb units with no recombinase gene that stack in tandem just
after tRNA genes. A mobile element that homes to tRNA genes without its own recombinase would be a new kind of mobile
DNA, and a candidate tool for placing DNA at a chosen site. This test confirms the placement half of that picture on
independently annotated genomes: arrays built from the conjecture's motif sit after tRNA genes far more often than
chance, and the motif's reversal barely forms arrays at all. The next step is experimental: show that a unit excises,
integrates or moves between genomes.

## Scope of this test

- **Placement is settled here; movement is the next experiment.** This is a sequence test. The recombinase question
  (95 of 7,134 units encode a serine recombinase, per the page) is the conjecture's other half and is open.
- **One of the conjecture's rules.** The page's main analysis uses a 23-nt arm profile that the page does not publish.
  This test uses the one explicit rule the page gives (the 12-position motif, three copies, 150 to 3,500 nt). The page
  is inconsistent about whether tRNAs sit upstream or downstream of arms; this test registered one reading (the tRNA's
  3' end before the array's first copy, same strand) before reading any array.
- **The array count.** The rule is rare in annotated NCBI genomes: 150 arrays in 6,241 genomes. The page reports 1,095
  arrays from its profile search of 10,944 GTDB genomes; the two counts use different detectors and genome sets.
- **Downloads.** 66 of the 6,307 annotated assemblies failed to download (NCBI returned 503 errors); each is named in
  the fetch receipts. Two downloaded genomes had no tRNA annotation and were dropped before arrays were read.

## How it was done

1. **The question and its contract** were opened on OracleHope (`ask_4437c97c4352`) as a cell-level contract: one
   case is one array; the endpoint is whether a same-strand tRNA ends 0 to 3.5 kb before the array, minus the fraction
   of 20 random placements on the same contig and strand that meet the same condition.
2. **The hypothesis was registered before any array was read** (`hyp_c270c397c6d6`, bar 0.2, kill test including the
   reversed motif).
3. **The sample was fixed blind to content:** NCBI-pipeline-annotated Patescibacteria assemblies, ranked by the sha256 of
   the accession; the first 1,000 (list in `frozen/genome-lists/first-1000.txt`, fingerprint 1d5d5b2b9d8e0d74).
4. **First pass:** 24 arrays, under the server's 40-case floor; signed NOT_TESTABLE_YET. The server's own next step was
   to pool more of the same measurement.
5. **Extension rule fixed before reading:** every remaining annotated genome (5,307; list in
   `frozen/genome-lists/extension-5307.txt`, fingerprint ea3c460c05037b00). The same claim and bar were registered
   again as amendment `hyp_8d1daed71bba` and run on all 6,241 downloaded genomes: SUPPORTED.
6. **Control:** `hyp_c77489929c59`, the reversed motif under identical rules, registered before running: 5 arrays.
7. **The scan** (`code/patesci_trna_array_adapter.py`) passed a planted check before touching real data: an array
   after a plus-strand tRNA, an array after a minus-strand tRNA, and a distant array were scored 1, 1 and 0, and the
   reversed motif found none of them.

## Check it yourself

```
python code/replay_estimates.py
```

recomputes both signed runs' means from `frozen/case-counts/` (MATCH) and gives an independent bootstrap interval
(0.215 to 0.354 for the full run). Re-running the scan needs the public NCBI assemblies named in `frozen/genome-lists/`
and Python 3.

## Files

- `frozen/signed/` - every server receipt: three runs (supported, below floor, control refusal), and the contract.
- `DATA-SOURCES.tsv` - the genome downloads, with the sha256 of each batch's manifest.
- `frozen/contracts/` - the protocols and eligibility reviews the server installed.
- `frozen/case-counts/` - the per-array case tables collapsed to counts of each (baseline, followup) pair; each names
  the sha256 of its full table, which the signed protocol pins.
- `frozen/genome-lists/` - the exact accession lists, in the hash order they were drawn.
- `frozen/robustness.json` - the count checks on the signed case table.
- `code/` - the scan, the replay script and the robustness script.
