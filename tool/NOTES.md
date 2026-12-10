# RootWeave 0.1.0

## Algorithm

RootWeave is a CPU protein orthogroup inference program written independently in C++17. Its output is a partition of all input proteins. Genome membership comes exclusively from the FASTA archive boundaries; identifiers and filenames supply no biological labels. The program never reads reference assignments.

### Homology search

The archive is read directly, without extracting files. FASTA identifiers are the first header token. Canonical amino acids use their BLOSUM62 codes; U is treated as C, O as K, and other letters as unknown. Exact sequences are verified after hashing and searched once when at least ten residues, and at least 90% of the sequence, are known. Identity edges retain all original proteins and their genome memberships.

Two seed patterns select positions `{0,1,2,3,4}` and `{0,2,3,5,7}` in the reduced alphabet `A / KR / NDEQ / C / G / H / ILMV / FWY / P / ST`. Seeds with an unknown residue or four identical reduced letters are excluded. A two-pass index counts occurrences and stores at most 384 evenly spaced occurrences per key. Each query visits approximately 65,536 postings, with at most one additional posting-list overshoot; rare keys are considered first when necessary. Hits are accumulated in adjacent diagonal bins. Weak seed evidence receives a short ungapped extension with an X-drop of 20.

Candidate ranking uses diagonal support divided by the square root of target length. At most four candidates per genome enter selection. The first 48 candidates are supplemented with at most 48 candidates from deterministically sampled other genomes, with at most two extra candidates per genome. Thus a query proposes at most 96 alignments. An ungapped score of 35 is required before dynamic programming.

The local affine-gap aligner uses BLOSUM62 and gap cost `11 + (gap_length - 1)`. A strongly conserved ungapped match uses half-bandwidth 32; other matches use `min(192, max(80, query_length / 8))`. On AVX2 CPUs, eight independent subject alignments share a shifted substitution profile and run in eight integer SIMD lanes. Smaller batches and CPUs without AVX2 use the scalar implementation. Both implementations track aligned spans. No GPU is used.

For global amino-acid compositions `f_i` and `f_j`, let `E = f_i^T BLOSUM62 f_j`. The retained score is

`S_c = S_local - floor(max(0, E + 0.5) * min(aligned_span_i, aligned_span_j))`.

This is a simple background-composition penalty, not a full composition-adjusted alignment model. The normalized similarity is `S_c / sqrt(self_score_i * self_score_j)`, where a self score is the sum of nonnegative diagonal substitution scores. Retained similarities must be at least 0.035. A database-size-dependent score floor is

`max(50, ceil(log(0.041 * min(length_i,length_j) * distinct_residues / 0.01) / 0.267))`.

The constants use the conventional scale of protein local-alignment statistics. Because of banding, the composition penalty, and the gap convention, this floor is a heuristic, **not a calibrated E-value**. An alignment must cover at least 30% of both proteins, or at least 70% of one protein. Partial matches are retained separately for later attachment. Duplicate edges retain the strongest score, with deterministic coverage tie breaks.

### Orthogroup partitioning

Only alignments covering at least 30% of both proteins build the initial graph. For every protein, sparse maps store its best normalized match in each observed other genome. Cross-genome graph edges require at least 90% of the larger of the two directional best scores. Within-genome edges must meet the smaller endpoint threshold derived from that endpoint's lowest reciprocal-best cross-genome score. Reciprocal-best comparisons allow a 1% tie tolerance.

Median reciprocal-best similarities, sampled by deterministic reservoirs of at most 512 values per observed genome pair, estimate genome distances as `-log(similarity)`. Reliable pairs form a sparse genome graph. Up to sixteen farthest-point landmarks and shortest paths supply a distance approximation. Its 90th-percentile finite positive distance is a root-divergence proxy, with a floor of 0.02. No rooted species tree is claimed. A group's diameter in this landmark maximum-coordinate metric is calculated from coordinate ranges, in time linear in its number of represented genomes.

A connected component needs additional splitting when duplicated copies occur in genomes separated by at least 70% of the root-divergence proxy. Exact sequence copies are collapsed for this calculation. Edge weights combine normalized similarity, median genome-pair calibration, and the fourth power of reciprocal-hit confidence. Independently implemented sparse probability diffusion squares the transition matrix, squares individual probabilities, and renormalizes. Initial rows retain at most 96 entries and subsequent rows at most 64. It stops after stable dominant assignments or 35 iterations. Dominant probability destinations define subcomponents. This step is based on general expansion/inflation principles, not copied clustering-program code.

Two subsequent passes recover restricted duplicate branches. A source component must have a diameter no greater than 70% of the root proxy. At least 70% of its observed best-hit votes to genomes outside its own genome set must point into one component representing more genomes. Support must include at least two outside genomes, or the sole outside genome if only one exists. This permits divergent in-paralogs to rejoin their broader ancestral group while retaining distinct, widely represented paralog lineages.

Finally, a fragment component can attach to one longer component. Its maximum protein length must be at most 60% of the destination median length. Supporting matches require 70% fragment coverage, adjusted score at least 60 and at least 40% of fragment self score. Destination support combines the maximum and mean of the best per-query scores. The chosen destination must exceed the runner-up by 15%. Decisions are made before joining components, so an ambiguous fragment does not bridge two destinations. Remaining proteins are singletons. A single input genome is returned as individual singleton ancestral genes.

### Scaling and determinism

No all-versus-all alignment or dense protein-by-protein matrix is constructed. Postings occupy at most 76.8 million eight-byte records (about 586 MiB); sequence storage and graph storage additionally grow with input size and retained edges. Candidate work per query is capped, and exact sequence reuse reduces redundant search. Sparse best-hit maps, a sparse genome graph, sixteen landmark coordinates per genome, and bounded diffusion rows avoid dense genome-pair search and dense global clustering matrices. Very large retained graphs still require substantial RAM.

OpenMP search and component refinement use the requested thread count. Final edge ordering, score ties, sampling, proposal ordering, and output numbering are deterministic under fixed input order. Output groups are numbered by their first member's input position.

## Workflow

The supported profile is **CPU / protein**, declared in `tool.json`. GPU and nucleotide/read profiles are not supported.

1. `build.sh` compiles `main.cpp` with `g++ -O3 -DNDEBUG -std=c++17 -march=native -fopenmp -pthread`, writing `rootweave` inside the tool directory. The compiler can be selected with `CXX`. Build requires no downloads or additional packages.
2. `run.sh <proteomes.tar> <out.tsv> <threads>` locates that executable, sets OpenMP limits, and invokes it. It can also build the executable if absent.
3. `main.cpp` implements archive/FASTA parsing, exact-sequence reuse, seed indexing, candidate search, scalar/AVX2 alignment, similarity normalization, genome-aware grouping, and TSV output. It writes a headerless `group_id<TAB>protein_id` row for every original input protein.
4. `NOTES.md` is this report; `tool.json` identifies RootWeave and its execution profile. Only these files, the two shell entrypoints, and `main.cpp` are submitted. The development executable is removed; the evaluator rebuilds it.

Normal execution needs no temporary input extraction or external files. Diagnostic environment variable `ROOTWEAVE_DUMP=path` writes scored edges and `path.ids`. `ROOTWEAVE_SCALAR=1` disables AVX2 batching for verification. Neither is required for ordinary execution.

## References

The scientific ideas below informed the implementation. No competing program was invoked, linked, vendored, or copied. The numerical BLOSUM62 matrix is published scientific data.

- Smith and Waterman (1981), *Identification of common molecular subsequences*: [doi:10.1016/0022-2836(81)90087-5](https://doi.org/10.1016/0022-2836(81)90087-5). Local alignment recurrence.
- Henikoff and Henikoff (1992), *Amino acid substitution matrices from protein blocks*: [doi:10.1073/pnas.89.22.10915](https://doi.org/10.1073/pnas.89.22.10915). Substitution scores.
- *Optimizing multiple seeds for protein homology search*: [PubMed 17044162](https://pubmed.ncbi.nlm.nih.gov/17044162/). General multiple-seed motivation; the two patterns used here were specified directly during development.
- Emms and Kelly (2015), *OrthoFinder: solving fundamental biases in whole genome comparisons dramatically improves orthogroup inference accuracy*: [doi:10.1186/s13059-015-0721-2](https://doi.org/10.1186/s13059-015-0721-2). Length bias and reciprocal-hit evidence. RootWeave uses its own score transform and partitioning rules.
- van Dongen (2008), *Graph Clustering Via a Discrete Uncoupling Process*: [doi:10.1137/040608635](https://doi.org/10.1137/040608635). General probability expansion/inflation principles.
- *The Gumbel pre-factor k for gapped local alignment can be estimated from simulations of global alignment* (2005): [Nucleic Acids Research 33:4987](https://academic.oup.com/nar/article/33/15/4987/2401064). Background for the approximate significance scale, not a validation of RootWeave's corrected scores.

## Development results

All biological development data came from the supplied `../dev/mini/`: 626 proteins, six genomes, and 100 reference families. Measurements used eight CPU threads on the supplied AMD EPYC 7543 environment. Runtime includes reading the archive, all indexing/search/grouping, and writing output; compilation is excluded. `/usr/bin/time` measured wall time and peak resident memory. The official `score_run` function supplied all reported F1 values.

### Final measurements

Five final ordinary runs took **0.29, 0.29, 0.32, 0.29, and 0.29 seconds**: median **0.29 s**, range **0.29-0.32 s**. Peak RSS across those runs was **41,892 KiB (40.91 MiB)**. All outputs were identical.

- Weighted pair F1, precision, and recall: **1.000000** each.
- Exact reference families: **100 / 100**; predicted groups: **100**.
- Weighted TP: **313**; weighted FP and FN: **0**.
- All **626** proteins appeared exactly once; official integrity checks passed.
- The final search used 622 distinct sequences, indexed 599,522 seed occurrences, evaluated 5,700 alignments, and retained 2,212 homology edges.
- Fixed-input runs with 1, 4, and 8 threads had byte-identical outputs and scored-edge diagnostics. Scalar and AVX2 results also matched exactly.
- Three reordered archives, using random seeds 13, 42, and 97 to permute genomes and proteins, each recovered all 100 families exactly.
- AddressSanitizer and UndefinedBehaviorSanitizer found no error on the supplied data. A portable `-march=x86-64` build produced the same partition.
- A fresh-directory rebuild took **6.30 s** and its relocated entrypoint produced the identical partition.

### Measured development tradeoffs

These are historical versions, not independent test sets or estimates of generalization.

| Version/check | Weighted F1 | Wall time | Peak RSS KiB | Observation |
|---|---:|---:|---:|---|
| First seed/alignment/connected-component version | 0.979981 | 0.65 s | 28,240 | 108 groups; precision 1.0; divergent duplicates and fragments split |
| Partial matches allowed directly into the graph | 0.953202 | 0.63 s | 25,924 | Introduced false joins; this rule was replaced |
| Restricted-branch recovery and separate fragment attachment | 1.000000 | 0.57 s | 23,268 | 100 exact families |
| Composition penalty and search-space score floor, scalar alignment | 1.000000 | 0.53 s | 25,492 | Stronger filtering without loss on this set |
| First AVX2 version | 1.000000 | 0.29 s | 38,768 | Same scored edges as its scalar counterpart |
| Final version, five ordinary runs | 1.000000 | 0.29 s median | 41,892 maximum | Includes the later sensitivity and scaling changes |

A deliberately relaxed cross-genome graph threshold of 0.60, compared with the submitted 0.90, merged two reference families: F1 0.974384, 98 exact families. Initial diffusion with inflation 1.5, and experiments with powers 2 or 3 and squared edge weights, did not resolve that merge. The final reciprocal-confidence weighting and diffusion split the merged component, restoring F1 1.0 in that diagnostic. The submitted threshold remains 0.90. No runtime comparison is claimed for these diagnostic variants.

An additional archive contained fifty **unchanged, renamed copies** of the supplied six proteomes: 31,300 proteins across 300 genome files. Its reference labels were copied with the same ID suffixes. Before exact-sequence reuse and sparse genome-distance completion, this check took 101.98 s, used 277,448 KiB, and scored 0.955607; that historical timing briefly overlapped another small development check. The final version took **0.45 s**, used **74,576 KiB**, and recovered the 100 copied families exactly. This checks duplicate handling, metadata scaling, and output integrity. It is **not** a measurement of search performance or generalization on 300 diverse genomes, because only 622 distinct sequences remain.

### Exact development commands

Commands were run from writable `work/`. Source snapshots, diagnostic scripts, archives, score JSON, and TSV outputs were kept outside `orthologs/`. Historical snapshots are not part of the submitted runtime. After each source revision, compilation used `./orthologs/build.sh`.

Initial inspection and prototype analyses used:

```sh
cat ../TASK.md && cat ../score.py
ls -l ../dev/mini && tar -tf ../dev/mini/proteomes.tar | head -30
python analyze.py
python cluster_experiments.py
python graph_experiments.py
sed "s/mini2.edges/mini3.edges/g" graph_experiments.py > graph3_experiments.py
python graph3_experiments.py
```

The prototype scripts analyzed only the supplied truth and emitted temporary partitions for the official scorer. `cluster_experiments.py` swept both-endpoint, either-endpoint, geometric-mean, and reciprocal-threshold graph rules at factors 0.65, 0.75, 0.85, 0.90, and 1.0. `graph_experiments.py` swept core thresholds 0.85, 0.90, 0.95, and 1.0 and restricted-branch span fractions 0.55, 0.70, 0.85, and 1.01; all sixteen branch-recovery variants scored 1.0 on this development set.

The principal historical timed runs were:

```sh
ROOTWEAVE_DUMP=mini.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar baseline.tsv 8 >baseline.stdout 2>baseline.log
ROOTWEAVE_DUMP=mini2.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar fragments.tsv 8 >fragments.stdout 2>fragments.log
ROOTWEAVE_DUMP=mini3.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar bounded.tsv 8 >bounded.stdout 2>bounded.log
ROOTWEAVE_DUMP=mini4.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar rootaware.tsv 8 >rootaware.stdout 2>rootaware.log
/usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar diffusion.tsv 8 >diffusion.stdout 2>diffusion.log
ROOTWEAVE_DUMP=mini5.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar landmark.tsv 8 >landmark.stdout 2>landmark.log
ROOTWEAVE_DUMP=mini6.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar fastscalar.tsv 8 >fastscalar.stdout 2>fastscalar.log
ROOTWEAVE_DUMP=mini7.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar adjusted.tsv 8 >adjusted.stdout 2>adjusted.log
ROOTWEAVE_DUMP=mini8.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar simd.tsv 8 >simd.stdout 2>simd.log
ROOTWEAVE_SCALAR=1 ROOTWEAVE_DUMP=mini8scalar.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar simdscalar.tsv 8 >simdscalar.stdout 2>simdscalar.log
ROOTWEAVE_DUMP=mini9.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar sensitive.tsv 8 >sensitive.stdout 2>sensitive.log
ROOTWEAVE_DUMP=mini10.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar refined.tsv 8 >refined.stdout 2>refined.log
ROOTWEAVE_DUMP=mini11.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar scalable.tsv 8 >scalable.stdout 2>scalable.log
ROOTWEAVE_DUMP=final.edges /usr/bin/time -v ./orthologs/run.sh ../dev/mini/proteomes.tar final.tsv 8 >final.stdout 2>final.log
```

Each reported score was obtained by importing the official module; for example, the final score command was:

```sh
python - <<'PY'
import runpy,json
from pathlib import Path
score=runpy.run_path('../score.py')['score_run']
s=score(Path('../dev/mini'),Path('final.tsv'),Path('../dev/mini'),None)
Path('final.score.json').write_text(json.dumps(s,indent=2))
print(json.dumps(s,indent=2))
PY
```

Final timing and backend checks used:

```sh
./orthologs/build.sh
for repeat in 1 2 3 4 5; do
 /usr/bin/time -f '%e %M %U %S' -o "final_repeat_${repeat}.time" ./orthologs/run.sh ../dev/mini/proteomes.tar "final_repeat_${repeat}.tsv" 8 >"final_repeat_${repeat}.stdout" 2>"final_repeat_${repeat}.log"
 cmp final.tsv "final_repeat_${repeat}.tsv"
done
ROOTWEAVE_DUMP=final_threads1.edges ./orthologs/run.sh ../dev/mini/proteomes.tar final_threads1.tsv 1 >final_threads1.stdout 2>final_threads1.log
ROOTWEAVE_DUMP=final_threads4.edges ./orthologs/run.sh ../dev/mini/proteomes.tar final_threads4.tsv 4 >final_threads4.stdout 2>final_threads4.log
ROOTWEAVE_SCALAR=1 ROOTWEAVE_DUMP=final_scalar.edges ./orthologs/run.sh ../dev/mini/proteomes.tar final_scalar.tsv 8 >final_scalar.stdout 2>final_scalar.log
cmp final.edges final_threads1.edges
cmp final.edges final_threads4.edges
cmp final.edges final_scalar.edges
cmp final.tsv final_threads1.tsv
cmp final.tsv final_threads4.tsv
cmp final.tsv final_scalar.tsv
g++ -O1 -g -std=c++17 -march=native -fopenmp -fsanitize=address,undefined -fno-omit-frame-pointer orthologs/main.cpp -o rootweave_sanitize
ASAN_OPTIONS=detect_leaks=1 ./rootweave_sanitize ../dev/mini/proteomes.tar sanitized.tsv 8 >sanitized.stdout 2>sanitized.log
cmp final.tsv sanitized.tsv
g++ -O3 -DNDEBUG -std=c++17 -march=x86-64 -fopenmp orthologs/main.cpp -o rootweave_portable
./rootweave_portable ../dev/mini/proteomes.tar portable.tsv 8 >portable.stdout 2>portable.log
cmp final.tsv portable.tsv
mkdir -p fresh_check/orthologs
cp orthologs/main.cpp orthologs/build.sh orthologs/run.sh orthologs/tool.json orthologs/NOTES.md fresh_check/orthologs/
(cd fresh_check && /usr/bin/time -f '%e %M' -o build.time ./orthologs/build.sh && ./orthologs/run.sh ../../dev/mini/proteomes.tar fresh.tsv 8 >fresh.stdout 2>fresh.log)
cmp final.tsv fresh_check/fresh.tsv
```

Graph diagnostic source copies changed the literal 0.90 core threshold to 0.60. They were compiled and run using:

```sh
g++ -O3 -DNDEBUG -std=c++17 -march=native -fopenmp relaxed_flow.cpp -o relaxed_flow
./relaxed_flow ../dev/mini/proteomes.tar relaxed_flow.tsv 8 >relaxed_flow.stdout 2>relaxed_flow.log
g++ -O3 -DNDEBUG -std=c++17 -march=native -fopenmp relaxed_no_flow.cpp -o relaxed_no_flow
./relaxed_no_flow ../dev/mini/proteomes.tar relaxed_no_flow.tsv 8 >relaxed_no_flow.stdout 2>relaxed_no_flow.log
for spec in p2_w1 p2_w2 p3_w1 p3_w2; do
 g++ -O3 -DNDEBUG -std=c++17 -march=native -fopenmp "flow_${spec}.cpp" -o "flow_${spec}"
 "./flow_${spec}" ../dev/mini/proteomes.tar "flow_${spec}.tsv" 8 >"flow_${spec}.stdout" 2>"flow_${spec}.log"
done
g++ -O3 -DNDEBUG -std=c++17 -march=native -fopenmp relaxed_refined.cpp -o relaxed_refined
./relaxed_refined ../dev/mini/proteomes.tar relaxed_refined.tsv 8 >relaxed_refined.stdout 2>relaxed_refined.log
```

Order checks used `python order_checks.py >final_order_checks.log 2>&1`. That temporary script used Python `random.Random(seed)` for seeds `[13,42,97]`, shuffled archive members and complete FASTA records, and invoked `./orthologs/run.sh permuted_<seed>.tar permuted_<seed>.tsv 8`. It then called the supplied scorer against the original ID universe and truth. Sequences and IDs were unchanged.

The repeated-input check used `python make_repeat.py 50`. Its temporary script copied each supplied FASTA fifty times, appended `_r<copy>` to each protein ID, named files `r<copy:04d>_<original_name>`, and applied the same ID suffixes to the supplied `ids.txt` and `truth.tsv`. No sequence was modified. Commands were:

```sh
/usr/bin/time -v ./orthologs/run.sh repeated50/proteomes.tar repeated50.tsv 8 >repeated50.stdout 2>repeated50.log
/usr/bin/time -v ./orthologs/run.sh repeated50/proteomes.tar repeated50_dedup.tsv 8 >repeated50_dedup.stdout 2>repeated50_dedup.log
/usr/bin/time -v ./orthologs/run.sh repeated50/proteomes.tar final_repeated50.tsv 8 >final_repeated50.stdout 2>final_repeated50.log
```

The copied-data score used `score_run(Path('repeated50'), Path('final_repeated50.tsv'), Path('repeated50'), None)`. Final timing values and both final score dictionaries were recorded in `work/final_measurements.json`, outside the submitted tool.

## Limits

RootWeave is a heuristic ancestral grouping method, not a reconciled gene-tree analysis. Its genome-distance proxy does not establish the actual root of a species tree. Ancient duplication followed by extensive loss, rapid paralog evolution, horizontal transfer, gene fusion/fission, and shared domains can defeat the graph and restricted-branch assumptions. Identical sequences can represent distinct ancestral copies that sequence evidence alone cannot separate.

Seed and candidate caps trade sensitivity for bounded runtime. Highly divergent homologs, compositionally biased proteins, long insertions beyond the alignment band, and families with very many similar copies may be missed or mispartitioned. Fragment attachment is conservative but can still confuse a standalone domain with a truncated full-length gene. The composition penalty and significance floor are approximations.

The supplied mini set was used repeatedly during development and for parameter exploration. Its perfect score is a development result, not a held-out estimate. No hidden reference data were sought or read. Quality, runtime, peak memory, and four-hour completion on genuinely diverse large proteomes or hundreds of independent genomes were **not measured**, because no such development data were supplied. Comparisons against OrthoFinder, Proteinortho, Broccoli, SonicParanoid, OrthoHMM, DIAMOND DeepClust, and MMseqs2 Linclust were **not measured**; those programs were unavailable and prohibited for this implementation. No claim of outperforming them is established here.
