# GeneWeft 0.1.0

## Algorithm

GeneWeft is a CPU-only heuristic for root-level protein orthogroups. It reads the FASTA files in archive order, retaining each protein's genome and its first whitespace-delimited FASTA identifier. The program indexes unique protein 5-mers over a 12-class reduced amino acid alphabet. Each seed stores at most the first 128 input proteins containing it. A query accumulates inverse-square-root-frequency-weighted seed votes; a length-normalized vote ranks candidate proteins. At most 200 candidates per query are selected (100 above 50,000 input proteins), with a portion of the slots reserved for hits from different genomes. The sorted candidate pool is limited to 1,024 before that selection. The union of query selections is deduplicated, so a pair nominated in either direction can be examined.

For each nominated pair, matching seed positions suggest a diagonal. Pairs without two approximately co-diagonal seeds are discarded. A banded local dynamic program with BLOSUM62 and affine gap penalties (opening 11, extension 1) scores the rest. The score is divided by the geometric mean of the two proteins' BLOSUM62 self scores. A rough aligned-coverage estimate uses the span of matching seeds near the selected diagonal. It is a seed-based approximation, not a traceback. Candidate searching, scoring and graph construction use no external bioinformatics software.

The primary graph keeps a cross-genome pair when its normalized score is at least 75% of each protein's best score against the other's genome, its seed span covers at least 25% of each sequence, and the raw score is at least 90. Within-genome links additionally require a normalized score of at least 0.22 and at least 95% of the higher of the proteins' best cross-genome scores. Connected components form initial families.

A second pass can join nested-genome components that look like recent duplication branches: the smaller component must occur in 2–16 genomes, each represented in the larger component; every smaller-component genome must have a sufficiently strong hit to a protein outside that genome set; and average best-hit similarities must indicate the smaller set is closer internally than to the extra genomes. For isolated proteins of at most 120 residues, a fragment rescue requires independent support from two genomes in the same family and a sufficiently weaker competing family. All remaining isolated proteins are singletons. These are heuristics; neither a full species tree nor gene trees are reconstructed.

Scaling is controlled by the capped seed postings, candidate pool and sparse graph. The program stores sequences and seed lists, per-worker protein counters, selected pairs and observed genome-pair summaries; it does not allocate a dense protein-by-protein matrix. Per-worker counters cost O(threads × proteins), and selected pairs can still cost O(proteins × candidate limit). Genome-pair summaries are sparse, although they can become dense when most genome pairs have observed hits. Alignment work is banded, but depends on sequence length and the number of selected candidates. There is no GPU path.

## Workflow

1. `build.sh` compiles `main.cpp` to `orthologs-bin` in the tool directory using a C++17 compiler and pthreads. The binary is generated at build time.
2. `run.sh <proteomes.tar> <out.tsv> <threads>` invokes the binary. `main.cpp` reads the uncompressed flat archive directly, constructs the seed index, nominates and scores pairs, builds and refines the genome-aware graph, and writes the partition.
3. The output is a headerless two-column TSV containing a group ID and input protein ID for every input record. Independent work is distributed over at most the requested number of CPU threads. Input order and tie-breaking determine group IDs; fixed inputs produce deterministic output across the tested thread counts.

## References

- Henikoff S, Henikoff JG. Amino acid substitution matrices from protein blocks. *PNAS* 89:10915–10919 (1992). https://doi.org/10.1073/pnas.89.22.10915 — BLOSUM matrix background.
- Smith TF, Waterman MS. Identification of common molecular subsequences. *Journal of Molecular Biology* 147:195–197 (1981). https://doi.org/10.1016/0022-2836(81)90087-5 — local alignment background.
- Gotoh O. An improved algorithm for matching biological sequences. *Journal of Molecular Biology* 162:705–708 (1982). https://doi.org/10.1016/0022-2836(82)90398-9 — affine-gap dynamic programming background.

The graph, seed filtering, branch recovery and fragment rules are implemented in `main.cpp` for this tool; no competing tool implementation is used.

## Development results

The only scoring data used was the supplied `../dev/mini` set. These commands were run from the writable `work/` directory after the final source changes:

```sh
orthologs/build.sh
/usr/bin/time -f 'wall %e peak_kb %M' orthologs/run.sh ../dev/mini/proteomes.tar mini_release8.tsv 8
/usr/bin/time -f 'wall %e peak_kb %M' orthologs/run.sh ../dev/mini/proteomes.tar mini_release1.tsv 1
cmp mini_release8.tsv mini_release1.tsv
python - <<'PY'
import runpy
from pathlib import Path
score_run = runpy.run_path('../score.py')['score_run']
dev = Path('../dev/mini')
print(score_run(dev, Path('mini_release1.tsv'), dev, None))
PY
```

The archive contained 626 proteins in six genomes. The scorer reported weighted pair F1, precision and recall of 1.000; 100 predicted groups; and 100 of 100 reference families exact. The two output files were byte-identical. The eight-thread run took 0.74 seconds and 14,280 KiB peak resident memory; the one-thread run took 5.84 seconds and 13,904 KiB, as reported by `/usr/bin/time` in this development environment. These are single measurements, include archive reading and indexing, and are not estimates of hidden-set performance. Earlier experiments on the same development set informed the thresholds, so this is a development result, not an independent test.

Performance, memory and accuracy on full proteomes, hundreds of genomes, hidden benchmarks and the comparison tools were not measured because those inputs and timed reference runs were not supplied. No claim of superiority to other tools follows from the mini result.

## Limits

The fixed 5-mer index, posting cap, candidate caps and band can miss distant, rearranged or unusually long-indel homologs. Seed coverage is approximate, and shared domains, composition bias, gene loss, long-branch effects, fusion and fission proteins can cause incorrect merges or splits. The nested-genome rule can confuse an old duplication with subsequent losses for a recent duplication, and fragment rescue can be ambiguous for common domains. Scoring thresholds were developed on one small dataset and may not transfer to other panels. At large scale memory and runtime still grow with input size, candidate count, thread count and observed genome-pair relationships; those scaling limits were not empirically measured. The implementation assumes the specified uncompressed flat archive, unique non-whitespace FASTA IDs, and protein sequences.
