# Read-based vs assembly-based functional annotation: design (draft 1)

Status: draft for discussion. Nothing in the DRAKKAR repository has been changed.
Items marked **[verify]** are assumptions I have not confirmed in the code or on Mjolnir.

## 1. Goal

Benchmark three ways of getting functional annotations (KEGG first) from the same
preprocessed, host-removed Illumina reads, so we can choose and justify an approach
for future analyses.

| Arm | What is annotated | Status |
|-----|-------------------|--------|
| A. MAG | Genes in the (dereplicated) MAGs | Already run for your samples |
| B. Reads | Protein fragments predicted directly from the reads | To build |
| C. All contigs | Genes on the full MEGAHIT assembly (binned or not) | To build (AMR already exists in `drakkar amr`) |

Comparing A with C shows what is lost by binning/filtering. Comparing C with B
shows what is lost by assembling. A vs B is the overall effect.

## 2. Scope

- **Now:** KEGG (KOfam). Five hosts, a few samples each.
- **Later, same design:** Pfam, VFDB, then CAZy. The design uses the same file
  naming the existing rules expect, so each later database is mostly "switch it on"
  plus a decision about its thresholds (see section 6).

## 3. Arm B: read-based annotation

Input: `preprocessing/final/{sample}_1.fq.gz` and `_2.fq.gz` **[verify these are
the host-removed reads and not the pre-host-removal files]**.

Steps:

1. Concatenate R1 and R2 into one FASTA, tagging each read with its mate and pair
   ID so both mates of a fragment can be recognised later. No read merging: the
   library insert (~450 bp) is longer than R1 + R2 (300 bp), so almost no pairs overlap.
2. Predict protein fragments with FragGeneScan (already a configured module,
   `FRAGGENESCAN_MODULE`). Use the short-read mode with the Illumina error model
   **[verify exact options on Mjolnir]**.
3. A small converter script renames the proteins and writes a matching fake gene
   table (GFF), one row per fragment. `merge_gene_annotations.py` requires this
   table and rejects any hit whose gene is not in it.
4. Split the protein file into chunks (for example 200,000 fragments each) and run
   the existing `kegg` rule on each chunk in parallel, then concatenate. At ~16M
   reads per sample a single `hmmscan` job would be far too slow.
5. Apply the KOfam score cutoffs through the existing merge script.
6. Count: per sample, number of fragments per KO. A pair counts once if both
   mates hit the same KO. Report raw counts and counts per million fragments.

Threshold variants (this is a result, not just a setting):

- **Strict:** native KOfam cutoffs, as in arm A.
- **Relaxed:** lower the score cutoff (for example to a fraction of it). The value
  is chosen from the checks in section 5, not guessed.

Multi-hit handling (a fragment hitting several KOs), tested as variants:
best hit only; all hits within a set margin of the best; split the count
across hits. Report how often fragments are ambiguous.

## 4. Arm C: all contigs

Input: `cataloging/megahit/{assembly}/{assembly}.fna` (the same file `drakkar amr`
already finds automatically).

- Gene calling with Prodigal in `meta` mode. The current `prodigal` rule uses the
  default single-genome mode, which suits a single MAG, not a mixed assembly.
- Treat each assembly as a pseudo-MAG so the existing `kegg` rule and merge
  script run unchanged.
- Note: MEGAHIT is run with `--min-contig-len 1500`, so contigs shorter than
  1.5 kb are not in this arm either. Genes on short contigs are missing from
  both A and C. This matters for the hypothesis about repeats and mobile elements.

### 4b. Contig-length stratification (SECOND ROUND)

Round 1 uses the existing 1500 bp contigs only (same contig set the MAGs came from),
so arm C vs arm A isolates binning, quality filtering and dereplication.

Round 2 (after the main comparison works; pilot on one sample first):
1. Re-assemble with MEGAHIT at its default minimum length (200 bp). The 1500 bp
   filter is applied inside MEGAHIT, so existing assemblies cannot be filtered down.
2. Prodigal in `meta` mode (contigs predicted independently, so subsetting later is valid).
3. Annotate once with KOfam/HMMER; report results by contig-length class:
   200-500, 500-1000, 1000-1500, >=1500 bp. Report partial genes (flagged by Prodigal) separately.
4. Pilot first: bases, contigs and genes per length class for one sample, to decide
   how many samples are worth running.
5. If the contig-to-bin tables are usable, split the A vs C loss into: never binned,
   bins removed by quality filters, collapsed by dereplication. Also compare contigs that
   are in MAGs against the existing MAG annotation to check the effect of Prodigal mode.

## 5. How we judge the arms

Real data has no known truth, so the comparison is about differences and
how well the arms agree, with two internal checks:

- **Internal check using mapping:** `expressing` already maps reads to the MAG
  genes. For reads that map to a gene with a known KO, we can ask whether arm B
  assigns the same KO. This estimates precision for the assembled part only.
- **Decoys:** run arm B on shuffled or reversed reads to estimate the false-hit rate.

Simulated dataset: **planned for later** (section 5b). Not part of the first round.

Comparison outputs:

- KO presence and absence: shared / read-only / assembly-only (UpSet plots),
  at equal sequencing depth (rarefy) so depth does not drive the result.
- Per-KO abundance agreement between arms across samples.
- What the differences are enriched for: KEGG categories, transposases and mobile
  elements, defence, AMR genes.
- Per host: do the patterns change between reptile, mouse and the others?

## 5b. TO DO LATER: simulated dataset from EHI wild-animal MAGs

(Parked. Come back to this after the real-data comparison works. Until then,
threshold choices rely on the mapping check and the decoys from section 5.)

Idea: use real genomes you already have as the "known community", simulate
sequencing reads from them, then check how well each arm recovers what we put in.

1. **Pick the community.** From the dereplicated MAG catalogue of one host (start
   with two hosts, e.g. reptile and mouse), choose about 50-100 MAGs that cover the
   main phyla. Prefer high completeness.
2. **Set abundances.** Give each genome a relative abundance from a skewed
   (log-normal) distribution, so there are a few abundant and many rare genomes,
   as in real guts.
3. **Add what assembly tends to lose** (otherwise the test cannot show the problem
   you suspect, see the circularity note below):
   - **Mobile elements and AMR:** plasmids and AMR-carrying elements taken from
     your own unbinned contigs (found by geNomad / `drakkar amr`) or from a
     public plasmid database, at several copy numbers.
   - **Repeated genes:** extra copies of transposases/IS elements placed in
     several genomes, at known copy numbers.
   - **Strain variants:** a few genomes duplicated with 1-5% sequence differences,
     to mimic closely related strains.
   - **Low-abundance members:** genomes at very low abundance.
4. **Simulate reads** with InSilicoSeq (has a NovaSeq error model) or CAMISIM:
   2x150 bp, insert about 450 bp, about 16M pairs, matching the EHI libraries.
   Make 3 replicates with different random seeds.
5. **Run the same preprocessing** (fastp) on the simulated reads, then arms A, B
   and C. No host-removal step is needed because no host reads are simulated.
6. **Truth table:** annotate every simulated genome and added element with the
   same databases. The expected abundance of a KO is the sum, over genomes, of
   (genome abundance x copy number of that KO in the genome).

Circularity note: MAGs are what assembly + binning already managed to recover.
If the truth came only from MAGs, arm A would look artificially good and the
simulation could not show losses. The added elements in step 3 are there to
prevent this. Also, the truth is "what is in the simulated genomes", complete by
construction even if the MAG itself was only 70% complete.

Limits to state in the paper: simulation does not capture real strain mixtures,
non-bacterial DNA or sequencing biases beyond the error model. It tests whether
the methods can recover a known input, not whether the catalogue represents the
real community. Hence real data is analysed too.

## 6. Thresholds, honestly

| Database | Current rule in DRAKKAR | Problem for fragments |
|----------|------------------------|-----------------------|
| KEGG | `hmmscan -E 10`, then per-KO cutoff from `ko_list` | Cutoffs were set on full-length proteins; fragments score lower |
| Pfam | `hmmscan --cut_ga` (per-family curated cutoffs) | Same issue, usually milder |
| VFDB | `mmseqs`, then E-value 1e-10, identity 50, query and target coverage 0.5 | Target coverage 0.5 is impossible for a 50 aa fragment |
| CAZy | dbCAN HMM, E-value 1e-15, HMM coverage 0.35 | Filter applied inside dbCAN; fragments rarely reach 35% |
| AMR | AMRFinderPlus | Built for whole proteins and assemblies; fragment behaviour untested |

So "same thresholds" can only be fully true for KEGG and Pfam (the cutoffs are
the same but fragments will pass them less often). For the others we must
define fragment-appropriate thresholds and report them.

## 7. Computational comparison

- Use Snakemake `benchmark` output for each rule: wall time, CPU time, peak RAM.
  **[verify what `drakkar/benchmark.py` and the `--benchmark` flag already record]**
- Report two levels: annotation only (gene calling + KEGG) and end to end
  (reads to annotated KOs, including assembly/binning for A, and read
  processing for B).
- Subsample to 1, 5, 10 and 16M read pairs to see how cost grows with depth.
- Also record disk used and number of jobs.

## 8. Where the changes go

- A new rule file (working name `annotating_reads.smk`) and a new mode in the
  command-line interface; the existing annotation rules are reused, not edited.
- One small script for the fragment-to-GFF conversion, and one for counting.
- Work in a **fork** of the repository (as agreed with your supervisor), on a
  working branch inside the fork, so the fork's `main` can still be synced with
  the original. Pin the DRAKKAR version used for arm A.

## 9. Decisions

Decided: fork the repository; KEGG first; simulated dataset parked for later;
arm A = the existing DRAKKAR catalogue MAGs and their annotations.

Dereplication only concerns arm A and needs no work: the MAG annotations already
exist, made on the dereplicated catalogue (one genome per 98% ANI group, shared
by all samples). Arms B and C do not use dRep. The only thing to decide when
comparing is which MAGs count for a sample: those detected in that sample
(from the profiling coverage). This is a small detail for the analysis step.

## 10. Work plan

1. Fork the repository, create a working branch, confirm the **[verify]** items.
2. Pick one real sample (one host) as the test sample.
3. Build and test arm B on it, KEGG only. Pick the relaxed threshold using the
   mapping check and decoys (section 5).
4. Build arm C and test on the same sample.
5. Run the real data of all five hosts, with benchmarking.
6. Analysis and figures.
7. Add Pfam, VFDB, CAZy.
8. Round 2: contig-length stratification (section 4b).
9. Later: simulated dataset (section 5b), to get real recall/precision numbers.

## 11. Search tools: what each is for

| Tool | Compares | Strength | Weakness |
|------|----------|----------|----------|
| HMMER | protein vs profile HMM | Most sensitive; what KOfam/Pfam are built for | Slow |
| DIAMOND | protein vs protein (or translated DNA reads vs proteins) | Very fast | Needs labelled protein sequences; less sensitive than HMMs |
| MMseqs2 | like DIAMOND | Fast, tunable sensitivity; already used for VFDB | Same as DIAMOND |
| minimap2 / bowtie2 | DNA vs DNA | Very fast for counting reads per gene | Needs a near-identical reference, so misses divergent genes |

Plan: HMMER for the main (strict) read arm on subsampled reads; a DIAMOND or
eggNOG-mapper route (both configured in DRAKKAR) as the scalable version, with
HMMER as the check. minimap2 is not used for annotation. It could replace
bowtie2 in the mapping check (reads to MAG genes), which is a minor choice.

Design rule (from the articles found so far; a proper literature search is still to do): the read-vs-assembly
comparisons use DIAMOND/blastx best-hit assignment against KO-labelled proteins,
not KOfam profiles. To avoid changing two things at once (reads vs assembly AND
the KO-assignment method), run:

1. **Core comparison:** KOfam/HMMER on both arms (same method, only the input differs).
2. **Method-robustness check:** DIAMOND (or eggNOG-mapper) on both arms, so results
   can be related to the literature and shown not to depend on the method.
   Needs a KO-labelled protein database: **[verify]** whether KEGG GENES is
   licensed on Mjolnir; otherwise use eggNOG or UniRef with KO cross-references.

## 12. Project context to fill in before starting a new session

- Fork URL and local path:
- Mjolnir: DRAKKAR output folders of the five hosts (path per host):
- Host names, and the test sample:
- DRAKKAR version used for the existing MAG annotations:
- Where the `input_info` / sample tables are:
- Rule: never push to the original repository, never run the release steps in
  `CLAUDE.md`; work only on the working branch of the fork.

## 13. Literature review (round 2; four parallel searches)

Reading status: FT = full text read, SN = search snippet or abstract only.
Numbers marked SN must be checked before they go in the paper.

### 13.1 Direct reads vs assembly comparisons
- Tamames 2019 BMC Genomics 20:960 (FT). Mock + real marine/thermal/gut; DIAMOND vs
  nr -> KEGG. Raw reads over-predicted functions; assembly errors <3%; assembly best
  when >80-85% of reads assemble. No runtimes.
- Zhou, Song, Tu 2023 Brief Bioinform 24:bbac594 (FT). Targeted N/S/B12 genes in
  sediments. Usable information: multi-sample assembly 3.66%, raw reads 1.98%,
  single assembly 1.71%, merged reads 0.73%. RAM 9.8 GB (reads) vs 114 GB (single
  assembly) vs 941 GB (multi-sample); time (60 threads) 377 / 1862 / 4039 / 6286 min
  (merged / raw / single / multi).
- Golob & Minot 2020 BMC Bioinformatics 21:459 (FT). Simulated gut-like communities,
  UniRef90. Assembly: near-perfect precision, poor sensitivity below ~5x gene
  coverage. Unfiltered read mapping: more sensitive but false positives about
  160:1 over true positives; FAMLI filtering reached ~80% precision.
- Rooney 2022 mSystems 7:e00022-22 (FT, partial). ARGs, spiked E. coli. Read-based
  (KMA) more sensitive than assembly but unfiltered precision 66% (recall 93%);
  best filter 76% precision, 79% recall.
- Treiber 2020 BMC Bioinformatics 21:74 (FT). DIAMOND on reads; best e-value depends
  on read length (about 1e-10 for 100-150 bp, 1e-25 for 200-250 bp); few target proteins.
- Delgado & Andersson 2022 Microbiome 10:72 (FT). Gene catalogues of Baltic
  metagenomes: 84-88% of reads map; 54-57% map to Pfam-annotated genes.
- Xing 2020 Microorganisms 8:1563 (FT). Reads vs assembly in T2D gut and chicken
  ceca; small n, no ground truth.
- Argo, Chen et al. 2025 Nat Commun 16:1744 (partial FT): read-based best at 1-2x; assembly overtakes by correlation and L1/L2 distance at 4-8x; by F1 read-based stays above 0.9 from 4x while assembly needs 8x. ARG profiling, not KO.

Pattern: reads are more sensitive but need strict filtering to control false
positives; assembly is precise but loses genes below roughly 5x coverage. The
crossover depends on depth and community complexity.

### 13.2 What assembly and binning lose
Supported (mostly simulated data):
- IS elements: Kerkvliet 2024 PeerJ (FT): 22% of reference IS missing, 28% of the
  rest in collapsed contigs; multi-copy ARGs collapsed (sul2: 2 of 3 copies).
- Plasmids and islands: Maguire 2020 preprint (FT): plasmids correctly binned 1.5-29%;
  genomic islands assembled 38-44%; 0 of 20 plasmid-borne AMR genes binned.
- Accessory genes: Binnacle 2021 (FT), Li & Yin 2022 (FT, simulated incompleteness).

Contradicted: Chandel 2024 (FT, real Indian gut): AMR contigs more frequent in MAGs
than in unbinned contigs. So "ARGs hide in unbinned contigs" is not a safe assumption.

No evidence found: defence systems, hypervariable surface genes, effect of a 1500 bp
contig cutoff (Kerkvliet: 500 bp vs 1 kb changed nothing in simulation).
Not found: any real-data, wild-animal comparison of reads vs MAGs by function class.

### 13.3 Methods for annotating reads (no KEGG GENES licence)
- Standard: translated search (DIAMOND blastx) vs UniRef90/50, then regroup to KO
  with mapping files (HUMAnN 3). Defaults from HUMAnN code/README: translated
  identity 80 (UniRef90 mode) or 50 (UniRef50 mode), query coverage 90, subject
  coverage 50; multi-hit reads split across targets; RPK then CPM. The bioBakery 3
  paper itself was not readable.
- Alternatives: eggNOG-mapper (blastx-like mode exists; no read benchmark found),
  FMAP (KEGG-derived database, licence unclear), MGS-Fast (nucleotide mapping to IGC).
- Gene calling on reads: Trimble 2012 (FT): FragGeneScan accuracy 91.0% with no error,
  58.4% at 2.8% indel error; more sensitive but over-predicts in non-coding DNA.
- Pfam GA cutoffs under-classify short reads (SN, Short-Pair); HMMER has --fragthresh1.
- Merging: Treiber 2020 (FT): 88% of 2x151 pairs merged with 119-289 bp inserts but
  35% of 2x101 with 280-320 bp inserts. Your ~450 bp inserts will hardly overlap.
  Decision: no merging; treat R1 and R2 as separate queries.
- Normalisation: gene-length (RPK) then depth (CPM), or per genome equivalents
  (MicrobeCensus RPKG).
- Not found: decoy-based false-positive estimates for reads vs proteins;
  calibration of KOfam cutoffs for fragments.

### 13.4 KOfam, wild-animal databases, compute
- KOfam (Aramaki 2020, FT): per-KO threshold maximises F-measure on full-length
  proteins, averaged over 3 splits. Nothing on fragments.
- Adaptive thresholds (Bioinformatics Advances 2025, doi:10.1093/bioadv/vbaf039,
  partial FT): KOs with no threshold are skipped by default in KofamScan; halving
  the threshold gave about 6.5-13% more annotations confirmed by eggNOG-mapper,
  largest for non-model gut taxa. Isolate genomes only. Note: the DRAKKAR merge
  script already falls back to e-value 1e-10 for KOs without a threshold.
- EHI release 1 (GigaScience 2025, partial FT): 17,666 MAGs; per-sample MEGAHIT;
  ~5 GB per sample; no functional annotation details given.
- Databases are biased to cultured, human-associated organisms (Alberdi & Aizpurua 2026,
  ISME Commun 6:ycag168, FT; they cite Albright & Louca 2023 Sci Data 10:84).
  Gene catalogue annotation rates: pig catalogue 16.56% of non-redundant genes annotated
  to KEGG (Chen 2021, partial FT). Primates (Manara 2019, FT of key sentences): read
  mappability to the catalogue 77.6% in one captive dataset, 17.4% in one wild
  dataset, 38.2% average. Caprinae figure (60.7%) is unverified and not used.
- Compute: MEGAHIT used about half the wall time and 1/9 of the RAM of metaSPAdes
  (snippet). HUMAnN 3 timings could not be verified. No benchmark of KOfam/hmmscan
  on reads exists, so our measurement is new.

### 13.5 Profile HMMs on reads (checked in round 3)
- Done before, with limits: UProC (Meinicke 2015): HMMER recovered 50.2% of Pfam
  domains on 100 bp reads vs 76-89% for UProC, about 500x slower; on 200 bp reads HMMER
  did better (73.4%). Short-Pair (2017): about 70% of read pairs fail Pfam GA cutoffs;
  loosening to E-value 10 adds false families. fARGene (2019): HMMs work on reads when
  built per gene class (sensitivity 0.87).
- Not found: a benchmark of gene-called proteins from reads or contigs run through
  hmmscan against Pfam/KOfam compared with DIAMOND; any published Pfam/KOfam runtime on
  millions of sequences with hardware stated. Conclusion: tested and limited on raw
  reads; untested on predicted proteins; not shown to be wrong.
- Full citation list with relevance notes: read_vs_assembly_references.md.

### 13.6 Metabolic networks from reads: Greenblum 2012 (read via the author's 2014 dissertation)
- Greenblum S, Turnbaugh PJ, Borenstein E (2012) PNAS 109(2):594-599,
  doi:10.1073/pnas.1116053109. Read: chapter 2 of S. Greenblum's 2014 University of
  Washington dissertation (same title; pp. 14-15, 22-25, 36-41, 105-108), because
  PNAS and PMC blocked access. Not read: the PNAS PDF itself, and the results pages.
- Methods: KO abundance tables for 124 European gut metagenomes (MetaHIT, Illumina)
  and 6 twin-mother trios (454). The Illumina reads were not annotated from scratch:
  the authors took the MetaHIT gene catalogue (genes predicted on assembled scaffolds)
  with its KEGG annotations and mapped reads to it with SSAHA2 (DNA). The twin
  data: BLASTX against KEGG release 52 (e-value <1e-5, identity >50, score >50), top
  KO match among the top 100; ties get the union of KOs; KOs with fewer than 2 reads
  set to zero. Network: nodes are KOs, a directed edge links enzyme 1 to enzyme 2 if
  a product of 1 is a substrate of 2; topology measured with Cytoscape (betweenness
  centrality etc.).
- Why this approach: they wanted a gene-centric, community-level view because species
  composition says little about function when most genomes are unsequenced, and
  species-level decomposition of metagenomes was not reliable. They did not choose
  reads over assembly; no read vs assembly comparison is made.
- Stated limits: the networks are simplified and may be "relatively inaccurate and
  noisy". A simulation deleting up to 30% of KEGG enzyme annotations left centrality
  values highly correlated (R = 0.97), so the network results were robust to missing
  annotation.
- Relevance to us: it is a use of KO abundance tables, not a test of reads vs assembly.
  It shows that network-level conclusions can tolerate incomplete annotation, but we
  should not read it as evidence that reads are better for networks. KEGG release 52
  predates KEGG's licence change (my background knowledge, not checked here).

## 14. Consequences for the plan (added after the literature review)

1. Stratify results by gene coverage. Use the per-gene depth from the mapping step
   to show where assembly stops recovering genes (literature: below roughly 5x).
   At ~16.6M reads per sample many genes in complex wild guts will be near or
   below that.
2. Precision is the main risk of the read arm. Filtering, multi-hit handling and a
   decoy-based false-positive estimate are core, not optional. Report precision
   proxies next to every sensitivity gain.
3. Report the fraction of all reads ending up with a KO in each arm (reads mapped
   to annotated genes for assembly; reads with a hit for the read arm).
4. No read merging. Count a pair once if both mates hit the same KO.
5. Test hypotheses by function class, not as one list: IS/transposases,
   multi-copy genes, plasmid and phage genes, ARGs, defence systems. Do not
   assume ARGs are enriched in unbinned contigs.
6. The method-check arm (DIAMOND or eggNOG-mapper) needs a KO-labelled protein
   database. Licence status of UniRef-to-KO and eggNOG KO labels is unknown:
   ask the supervisor. Start from the HUMAnN 3 defaults, then tune cutoffs by read length.
7. The later simulation can copy the design of Golob & Minot 2020 (gene-level
   truth, sensitivity, PPV by coverage) plus the spiked elements of section 5b.
8. Annotation databases are biased to human-associated taxa, so a large
   unannotated share is expected in all arms. Report it, do not hide it.
9. Next literature steps: citation chasing from Tamames 2019 and Zhou 2023,
   verify the SN items, read HUMAnN 3 documentation for exact thresholds.

## 15. Extra metrics (from earlier)

- Annotation rate: genes (or fragments) with a KO / all genes (or fragments).
- Uncertainty per assignment: margin above the KOfam cutoff (rank_score in the
  merge script), e-value, number of competing KOs, gap between best and second best.
- Uncertainty of the profile: repeat arm B on 10 random subsamples; report variation per KO.
- False positives: decoy (shuffled/reversed) reads through the same pipeline.
- Later, with the simulation: sensitivity, precision, false-positive rate.

## 16. Handover notes for the new session (written 2026-12-14)

Status: design only. No code was written, no repository was changed, no fork exists
yet. Everything below was decided in the planning chat.

### Decisions already made
- Fork the DRAKKAR repository (supervisor's instruction); work on a branch in the fork.
  Never push to the original repository; never run the release steps in CLAUDE.md.
- Three arms from the same preprocessed host-removed reads: MAGs (already annotated,
  not to be redone), all contigs >=1500 bp (no binning), reads (FragGeneScan).
- Core comparison: KOfam/HMMER on all three arms. Method check later: DIAMOND or
  eggNOG-mapper on all arms. KEGG first; Pfam, VFDB, CAZy later.
- Read arm: R1 and R2 searched separately, no read merging (inserts ~450 bp);
  strict (native KOfam cutoffs) and relaxed cutoffs; decoy reads for false hits.
- Contig arm: Prodigal in meta mode, same KOfam cutoffs as the MAGs.
- Round 2: contig-length classes (re-assemble at 200 bp; section 4b).
- Parked for later: the simulated dataset (section 5b).

### Open questions (ask the supervisor / check on Mjolnir)
1. Supervisor suggested "minimap". Ask which DNA reference the reads should map to
   and where its KO labels come from (see the chat summary: mapping to the MAG genes
   only recounts what assembly already found; KEGG DNA is licensed and needs a
   near-identical reference).
2. Is KEGG GENES or the UniRef-to-KO mapping licensed on Mjolnir (needed for the
   DIAMOND method check)?
3. Which files are the host-removed reads (preprocessing/final vs the host-removal
   output)? Confirm insert sizes from the fastp JSON files.
4. FragGeneScan options and the module name/version on Mjolnir (config has
   FRAGGENESCAN_MODULE 1.32).
5. What drakkar/benchmark.py and the --benchmark flag already record.
6. For the per-sample comparison, which catalogue MAGs count as present in a sample.

### Code facts checked in the repository (v2.6.10)
- annotating_function.smk: the kegg rule takes annotating/prodigal/{mag}.faa and runs
  hmmscan -E 10 --domE 10; merge_gene_annotations.py applies per-KO cutoffs from
  ko_list and falls back to e-value 1e-10 for KOs without a threshold.
- merge_gene_annotations.py needs a Prodigal-style GFF and rejects hits whose gene is
  not in it: the read arm needs a converter that writes a matching protein FASTA and
  fake GFF (one row per fragment). Gene ID = contig + last token of the GFF ID.
- The 1500 bp contig filter is applied inside MEGAHIT (cataloging.smk,
  --min-contig-len 1500); existing assemblies cannot be filtered to shorter contigs.
- The drakkar amr workflow already reads assemblies from cataloging/megahit.
- eggNOG: the module and database path are in config.yaml but no rule runs it.
- dRep runs on the bins of all assemblies together (one shared catalogue).

### First tasks in the new session
1. Clone the fork, create a working branch, install DRAKKAR from the fork on Mjolnir.
2. Fill in section 12 and settle the open questions above.
3. Pick one test sample; check the preprocessed reads and insert size.
4. Build the read arm for KEGG on that sample (chunked hmmscan, fake GFF, counting).
5. Build the all-contigs arm (Prodigal meta, same KOfam rule).
6. Add benchmark hooks; then run the five hosts.

### Other files from the planning chat (not needed to start)
- read_vs_assembly_references.md: 41 references with relevance notes.
- figures_readvsassembly/: slide figures (three_arms_v3_0 and v4_0, .svg/.png/.pdf).
