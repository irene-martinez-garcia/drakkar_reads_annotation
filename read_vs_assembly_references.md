# References for the read-based vs assembly-based annotation study

How to read this list
- Citation details (title, authors, journal, year, DOI) were checked against
  Crossref unless marked otherwise.
- "Read" says how much of the paper was actually read: **Full** = full text (some
  fetches were cut at about 100,000 characters, noted where it matters),
  **Partial** = part of the text, **Snippet** = search-result snippet or abstract
  only. Anything marked Snippet must be read before it is cited.
- "Relevant" is what matters for this project.

---

## A. Direct comparisons: reads vs assembly

**1. Tamames J, Cobo-Simón M, Puente-Sánchez F (2019).** Assessing the performance of
different approaches for functional and taxonomic annotation of metagenomes.
*BMC Genomics* 20:960. doi:10.1186/s12864-019-6289-6. **Read: Full.**
- Relevant: mock marine, thermal and gut metagenomes plus real data. Assembly
  (MEGAHIT, Prodigal) vs raw reads, both searched with DIAMOND against NCBI nr,
  assigned to KEGG. Raw reads over-predicted functions. Assembly errors stayed
  under 3%. Assembly was best when more than 80-85% of reads assembled. No runtimes.
  No KOfam/HMMER.

**2. Zhou J, Song W, Tu Q (2022/2023).** To assemble or not to assemble: metagenomic
profiling of microbially mediated biogeochemical pathways in complex communities.
*Briefings in Bioinformatics* 24(1):bbac594. doi:10.1093/bib/bbac594. **Read: Full.**
- Relevant: 25 sediment metagenomes, targeted N/S/B12 databases, DIAMOND blastx
  (-k 1, e-value 1e-5, identity 0.3). Reads that hit target genes: multi-sample
  assembly 3.66%, raw reads 1.98%, single-sample assembly 1.71%, merged reads 0.73%.
  Compute with 60 threads: peak RAM 9.8 GB (read-based), 114 GB (single assembly),
  941 GB (multi-sample); run time 377 min (merged), 1862 (raw), 4039 (single),
  6286 (multi). Merging reads lost information.

**3. Golob JL, Minot SS (2020).** In silico benchmarking of metagenomic tools for
coding sequence detection reveals the limits of sensitivity and precision.
*BMC Bioinformatics* 21:459. doi:10.1186/s12859-020-03802-0. **Read: Full.**
- Relevant: simulated gut-like communities, UniRef90. Assembly has near-perfect
  precision but poor sensitivity below about 5x gene coverage. Unfiltered read
  mapping is more sensitive but false positives outnumbered true positives about
  160 to 1. Their FAMLI filter reached about 80% precision. A design template for
  our later simulation (gene-level truth, sensitivity and precision by coverage).

**4. Rooney AM, Raphenya AR, Melano RG, Seah C, Yee NR, MacFadden DR, McArthur AG,
Schneeberger PHH, Coburn B (2022).** Performance characteristics of next-generation
sequencing for the detection of antimicrobial resistance determinants in
*Escherichia coli* genomes and metagenomes. *mSystems* 7(3):e00022-22.
doi:10.1128/msystems.00022-22. (PMC9238399; bioRxiv preprint
doi:10.1101/2021.06.25.449921.) **Read: Partial (last ~25k characters not read).**
- Relevant: resistance genes in a spiked consortium. Read-based detection (KMA) was
  more sensitive than assembly (SPAdes/metaSPAdes + CARD/RGI) but unfiltered
  precision was 66% (recall 93%); the best filter gave 76% precision, 79% recall.
  One organism, one database.

**5. Chen X, Yin X, Xu X, Zhang T (2025).** Species-resolved profiling of antibiotic
resistance genes in complex metagenomes through long-read overlapping with Argo.
*Nature Communications* 16:1744. doi:10.1038/s41467-025-57088-y. **Read: Partial
(first 100k of ~172k characters; read via a summarising fetch tool, so wording is
second-hand).**
- Relevant: coverage downsampled to 1x-32x. Read-based profiling was best at low
  coverage (1-2x). Assembly-based profiling "tended to overtake at 4-8x" by correlation
  and L1/L2 distance. By F1, read-based stayed above 0.9 from 4x, while assembly
  needed at least 8x. At 16-32x the differences were minimal. Note: this is ARG
  profiling, and the paper's own method (Argo) uses long reads.

**6. Delgado LF, Andersson AF (2022).** Evaluating metagenomic assembly approaches
for biome-specific gene catalogues. *Microbiome* 10:72.
doi:10.1186/s40168-022-01259-2. **Read: Full.**
- Relevant: 124 Baltic Sea metagenomes. Reads mapping to the gene catalogue: 83.9%
  (individual assemblies), 84.7% (co-assembly), 87.7% (mix). Reads mapping to
  Pfam-annotated genes: 54.0%, 54.0%, 56.9%. A reference point for "share of reads
  recovered by a catalogue" and "share annotated". Not a reads-vs-assembly comparison.

**7. Xing Z, Zhang Y, Li M, Guo C, Mi S (2020).** RBUD: A new functional potential
analysis approach for whole microbial genome shotgun sequencing. *Microorganisms*
8(10):1563. doi:10.3390/microorganisms8101563. **Read: Full.**
- Relevant: read-based vs assembly-based vs gene-catalogue analysis of human T2D
  gut and chicken cecal data. Small sample, no ground truth, database-confounded.
  Weak evidence, but it is one of few that compares KEGG-function differences.

**8. Treiber ML, Taft DH, Korf I, Mills DA, Lemay DG (2020).** Pre- and
post-sequencing recommendations for functional annotation of human fecal
metagenomes. *BMC Bioinformatics* 21:74. doi:10.1186/s12859-020-3416-y. **Read: Full.**
- Relevant: DIAMOND on reads. Best e-value depends on read length (about 1e-10 for
  100-150 bp, 1e-25 for 200-250 bp). Merging: 87.9% of 2x151 pairs merged with
  119-289 bp inserts, but only 34.6% of 2x101 pairs with 280-320 bp inserts. Reads
  of 50 bp should not be used. Few target proteins, simulated reads.

**9. Galata V, Busi SB, Kunath BJ, et al. (2021).** Functional meta-omics provide
critical insights into long- and short-read assemblies. *Briefings in Bioinformatics*
22(6):bbab330. doi:10.1093/bib/bbab330. **Read: Full.**
- Relevant: compares assembly types (not reads vs assembly). Short-read and hybrid
  assemblies gave up to 3.67x more proteins than long-read ones in high-diversity
  samples. Four samples.

---

## B. What assembly and binning lose

**10. Kerkvliet JJ, Bossers A, Kers JG, Meneses R, Willems R, Schürch AC (2024).**
Metagenomic assembly is the main bottleneck in the identification of mobile genetic
elements. *PeerJ* 12:e16695. doi:10.7717/peerj.16695. **Read: Full (first ~100k of ~121k characters).**
- Relevant: simulated 20M read pairs, 7 species, metaSPAdes. Insertion sequences:
  241 found of 417 in the references; 22.3% missing and 27.8% of those present were
  in collapsed contigs. Multi-copy ARGs collapsed (sul2 found in 2 of 3 copies).
  Read coverage was not the cause. Lowering the contig cutoff from 1 kb to 500 bp
  added no ARGs.

**11. Maguire F, Jia B, Gray K, Lau WYV, Beiko RG, Brinkman FSL (2020, preprint).**
Metagenome-assembled genome binning methods with short reads disproportionately
fail for plasmids and genomic islands. bioRxiv. doi:10.1101/2020.03.31.997171.
**Read: Full (first ~100k of ~155k characters). Preprint; check for a published version.**
- Relevant: simulated 30-genome community, 12 pipelines. Chromosomes 82-94%
  recovered; plasmids correctly binned 1.5-29.2%; genomic islands assembled 37.8-44.1%;
  none of the 20 plasmid-borne AMR genes were binned. Small counts for some classes.

**12. Chandel N, Gorremuchu JP, Thakur V (2024).** Antimicrobial resistance burden,
and mechanisms of its emergence in gut microbiomes of Indian population. *Frontiers
in Microbiomes* 3:1432646. doi:10.3389/frmbi.2024.1432646. **Read: Full.**
- Relevant: real data, 141 Indian gut metagenomes co-assembled with MEGAHIT.
  AMR-carrying contigs were more frequent in MAGs than in unbinned contigs
  (p = 2.2E-16). This contradicts the idea that ARGs sit mainly in unbinned contigs.

**13. Muralidharan HS, Shah N, Meisel JS, Pop M (2021).** Binnacle: using scaffolds to
improve the contiguity and quality of metagenomic bins. *Frontiers in Microbiology*
12:638561. doi:10.3389/fmicb.2021.638561. **Read: Full (first ~100k of ~120k characters).**
- Relevant: contig-based bins hold mostly core genes; scaffold-based bins add accessory
  genes (about 10.5% of accessory genes were binned only via scaffolds). One species,
  one volunteer for that analysis.

**14. Li T, Yin Y (2022).** Critical assessment of pan-genomic analysis of
metagenome-assembled genomes. *Briefings in Bioinformatics* 23(6):bbac413.
doi:10.1093/bib/bbac413. **Read: Full (all but the last ~1k characters).**
- Relevant: simulated MAG incompleteness. Removing about 1% of sequence kept only
  36% of core-gene families. Real E. coli MAGs lost about 25% of core genes.
  Contamination affected accessory genes more than core genes.

**15. Brown CL, Keenum IM, Dai D, Zhang L, Vikesland PJ, Pruden A (2021).** Critical
evaluation of short, long, and hybrid assembly for contextual analysis of antibiotic
resistance genes in complex environmental metagenomes. *Scientific Reports* 11:3753.
doi:10.1038/s41598-021-83081-8. **Read: Full.**
- Relevant: wastewater metagenomes. At 1x coverage, IDBA-UD produced about 10x more
  misassemblies than MEGAHIT or metaSPAdes. Suggests excluding contigs below
  about 10x coverage. Not a direct reads-vs-assembly count.

**16. Abramova A, Karkman A, Bengtsson-Palme J (2024).** Metagenomic assemblies tend
to break around antibiotic resistance genes. *BMC Genomics* 25:959.
doi:10.1186/s12864-024-10876-0. **Read: Abstract only.**
- Relevant: assemblies break around resistance genes because they share conserved
  elements (rRNA genes, mobile elements). Read the full text before citing numbers.

---

## C. Methods for annotating reads

**17. Beghini F, McIver LJ, Blanco-Míguez A, et al. (2021).** Integrating taxonomic,
functional, and strain-level profiling of diverse microbial communities with bioBakery 3.
*eLife* 10:e65088. doi:10.7554/eLife.65088. **Read: Snippet only (page blocked).**
- Relevant: HUMAnN 3 is tiered. Reads are mapped to species pangenomes first; the rest
  go to a translated DIAMOND search against UniRef90 (or UniRef50). Thresholds:
  per the HUMAnN code (config.py, v3.9) and README, translated identity is 80 with
  UniRef90 and 50 with UniRef50; query coverage 90, subject coverage 50. The paper's own
  timing claim was not verified and is not used.

**18. Meinicke P (2015).** UProC: tools for ultra-fast protein domain classification.
*Bioinformatics* 31(9):1382-1388. doi:10.1093/bioinformatics/btu843. **Read: Full.**
- Relevant: Pfam domains on reads. HMMER recovered 50.2% of domains on 100 bp reads
  (UProC 76-89%); HMMER was about 500x slower; on 200 bp reads HMMER (73.4%) beat
  UProC (62.5%). Profile methods "might not be optimal" for short reads.

**19. Techa-Angkoon P, Sun Y, Lei J (2017).** A sensitive short read homology search
tool for paired-end read sequencing data (Short-Pair). *BMC Bioinformatics*
18(Suppl 12):414. doi:10.1186/s12859-017-1826-2. **Read: Full (first ~100k of ~120k characters).**
- Relevant: HMMER sensitivity "declines rapidly" on short reads. About 70% of read
  pairs could not be aligned under Pfam GA cutoffs. Loosening to E-value 10 recruited
  reads but added false families. Runtime on a metagenome: 1,377 min for HMMER without
  filters vs 40 min Short-Pair.

**20. Berglund F, Österlund T, Boulund F, Marathe NP, Larsson DGJ, Kristiansson E (2019).**
Identification and reconstruction of novel antibiotic resistance genes from
metagenomes (fARGene). *Microbiome* 7:52. doi:10.1186/s40168-019-0670-1. **Read: Full (first ~100k of ~141k characters).**
- Relevant: profile HMMs (HMMER3 hmmsearch on six-frame translated reads) built per
  resistance-gene class. Sensitivity 0.87 vs 0.55 (deepARG) and 0.52 (MEGAN-SEED).
  Shows HMMs on reads work when the models are gene-specific; general libraries are
  not adapted to short fragments.

**21. Trimble WL, Keegan KP, D'Souza M, Wilke A, Wilkening J, Gilbert J, Meyer F (2012).**
Short-read reading-frame predictors are not created equal: sequence error causes
loss of signal. *BMC Bioinformatics* 13:183. doi:10.1186/1471-2105-13-183. **Read: Full.**
- Relevant: gene calling on fragments. FragGeneScan accuracy 91.0% with no error,
  58.4% at 2.8% indel error; Prodigal 91.7% and 23.2%. FragGeneScan is more sensitive
  but over-predicts in non-coding DNA. Error-free accuracy rises from about 60-77% at 75 bp
  to 93-96% at 1000 bp.

**22. Rho M, Tang H, Ye Y (2010).** FragGeneScan: predicting genes in short and
error-prone reads. *Nucleic Acids Research* 38(20):e191. doi:10.1093/nar/gkq747. **Read: Snippet only.**
- Relevant: the tool itself, used for gene prediction on reads.

**23. Van der Jeugt F, Dawyndt P, Mesuere B (2022).** FragGeneScanRs: faster gene
prediction for short reads. *BMC Bioinformatics* 23:198. doi:10.1186/s12859-022-04736-5. **Read: Snippet only.**
- Relevant: a faster Rust reimplementation (reported up to 22x faster single-threaded).
  No accuracy comparison seen.

**24. Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J (2021).**
eggNOG-mapper v2: functional annotation, orthology assignments, and domain
prediction at the metagenomic scale. *Molecular Biology and Evolution*
38(12):5825-5829. doi:10.1093/molbev/msab293. **Read: Snippet only.**
- Relevant: DIAMOND is the default seed search (MMseqs2 and HMMER are options); a
  blastx-like mode exists for reads. No benchmark on reads seen.

**25. Kim J, Kim MS, Koh AY, Xie Y, Zhan X (2016).** FMAP: Functional Mapping and
Analysis Pipeline for metagenomics and metatranscriptomics studies. *BMC
Bioinformatics* 17:420. doi:10.1186/s12859-016-1278-0. **Read: Snippet only.**
- Relevant: DIAMOND against a KEGG-derived protein set. Licence of that set unclear.

**26. Brown SM, Chen H, Hao Y, et al. (2019).** MGS-Fast: metagenomic shotgun data
fast annotation using microbial gene catalogs. *GigaScience* 8(4):giz020.
doi:10.1093/gigascience/giz020. **Read: Snippet only.**
- Relevant: Bowtie2 mapping of reads to a gene catalogue (>90% identity). Cannot find
  distant homologues.

**27. Nayfach S, Pollard KS (2015).** Average genome size estimation improves
comparative metagenomics and sheds light on the functional ecology of the human
microbiome. *Genome Biology* 16:51. doi:10.1186/s13059-015-0611-7. **Read: Snippet only.**
- Relevant: normalising read counts per genome equivalent (RPKG) instead of per read.

**28. Bushnell B, Rood J, Singer E (2017).** BBMerge: accurate paired shotgun read
merging via overlap. *PLoS ONE* 12(10):e0185056. doi:10.1371/journal.pone.0185056. **Read: Snippet only.**
- Relevant: read merging tool. Not used (our 450 bp inserts barely overlap).

**29. Boyd JA, Woodcroft BJ, Tyson GW (2018).** GraftM: a tool for scalable,
phylogenetically informed classification of genes within metagenomes. *Nucleic Acids
Research* 46(10):e59. doi:10.1093/nar/gky174. **Read: Snippet only.**
- Relevant: HMM or DIAMOND search of reads for gene families.

**30. Lakin SM, Kuhnle A, Alipanahi B, et al. (2019).** Hierarchical hidden Markov
models enable accurate and diverse detection of antimicrobial resistance sequences
(Meta-MARC). *Communications Biology* 2:294. doi:10.1038/s42003-019-0545-9. **Read: Snippet only.**
- Relevant: another HMM-based method applied to reads (resistance genes).

**31. Wang Q, Fish JA, Gilman M, Sun Y, Brown CT, Tiedje JM, Cole JR (2015).** Xander:
employing a novel method for efficient gene-targeted metagenomic assembly.
*Microbiome* 3:32. doi:10.1186/s40168-015-0093-6. **Read: Snippet only.**
- Relevant: protein profile HMMs guide assembly of target genes from reads, so HMMs
  are applied to assembled paths, not raw reads.

---

## D. KOfam, databases, wild animals

**32. Aramaki T, Blanc-Mathieu R, Endo H, Ohkubo K, Kanehisa M, Goto S, Ogata H (2020).**
KofamKOALA: KEGG Ortholog assignment based on profile HMM and adaptive score threshold.
*Bioinformatics* 36(7):2251-2252. doi:10.1093/bioinformatics/btz859. **Read: Full.**
- Relevant: per-KO threshold maximises the F-measure on full-length KEGG GENES
  proteins, averaged over three cross-validation splits. Nothing on fragments or metagenomes.

**33. Kananen K, Veseli I, Quiles Pérez CJ, Miller SE, Eren AM, Bradley PH (2025).**
Adaptive adjustment of profile HMM significance thresholds improves functional and
metabolic insights into microbial genomes. *Bioinformatics Advances* 5(1):vbaf039.
doi:10.1093/bioadv/vbaf039. **Read: Partial (first ~100k of ~148k characters).**
- Relevant: KOs without a threshold are skipped by default in KofamScan. Halving the
  threshold gave about 6.5-13% more annotations confirmed by eggNOG-mapper, largest for
  non-model gut taxa. Isolate genomes only. (DRAKKAR's merge script falls back to
  an e-value of 1e-10 for KOs without a threshold.)

**34. Gaun N, Pietroni C, Martin-Bideguren G, et al. (2025).** The Earth Hologenome
Initiative: Data Release 1. *GigaScience* 14:giaf102. doi:10.1093/gigascience/giaf102.
**Read: Partial (first 100k of ~103k characters).**
- Relevant: your data source. 17,666 MAGs; per-sample MEGAHIT assembly; about 5 GB
  per sample. No functional annotation details or compute figures in the text read.

**35. Alberdi A, Aizpurua O (2026).** From humans to the wild: revisiting assumptions
in gut microbiome analysis. *ISME Communications* 6(1):ycag168.
doi:10.1093/ismeco/ycag168. (PMC13660476) **Read: Full (via Europe PMC).**
- Relevant: states that functional annotation "remains constrained by biases in widely
  used reference databases such as KEGG, COG, EggNOG, and CAZy", "built primarily from
  cultured, human-associated model organisms".

**36. Albright S, Louca S (2023).** Trait biases in microbial reference genomes.
*Scientific Data* 10:84. doi:10.1038/s41597-023-01994-7. **Read: Not read (only cited by item 35).**
- Relevant: the source item 35 cites for the database-bias statement.

**37. Chen C, Zhou Y, Fu H, Xiong X, Fang S, Jiang H, Wu J, Yang H, Gao J, Huang L (2021).**
Expanded catalog of microbial genes and metagenome-assembled genomes from the pig
gut microbiome. *Nature Communications* 12:1106. doi:10.1038/s41467-021-21295-0.
**Read: Partial (first ~100k of ~166k characters, via a summarising fetch).**
- Relevant: 16.56% (2,853,603) of the non-redundant genes in the PIGC90 catalogue
  were annotated to 6,363 KEGG orthologous groups. Percentages for CAZy (11.86%) and
  eggNOG (61.54%) are reported separately. The percentage is of genes, not of reads.

**38. Manara S, Asnicar F, Beghini F, et al. (2019).** Microbial genomes from non-human
primate gut metagenomes expand the primate-associated bacterial tree of life with
over 1000 novel species. *Genome Biology* 20:299. doi:10.1186/s13059-019-1923-9.
**Read: Partial (key sentences checked).**
- Relevant: metagenome mappability to the expanded catalogue averaged 38.2% across
  datasets, 77.6% in one captive dataset (LiX_2018, macaques) and 17.4% in one wild
  dataset (AmatoKR_2018, 18 wild species). These are single datasets, not "all captive"
  or "all wild".

**39. Zhang X-X, Lv Q-B, Yan Q-L, et al. (2022).** A catalog of over 5,000
metagenome-assembled microbial genomes from the Caprinae gut microbiota.
*Microbiology Spectrum* 10(6):e02211-22. doi:10.1128/spectrum.02211-22.
**Read: Not read. The "60.7% of genes KEGG-annotated" figure from a search snippet is
UNVERIFIED and is not used.**

**40. MetaHIT Consortium, Qin J, Li R, et al. (2010).** A human gut microbial gene
catalogue established by metagenomic sequencing. *Nature* 464(7285):59-65.
doi:10.1038/nature08821. **Read: Snippet only.**
- Relevant: a reference point for annotation rates in a well-studied host (snippet:
  47.0% of genes assigned to KEGG orthology). Verify before citing.

---

**41. Greenblum S, Turnbaugh PJ, Borenstein E (2012).** Metagenomic systems biology of
the human gut microbiome reveals topological shifts associated with obesity and
inflammatory bowel disease. *PNAS* 109(2):594-599. doi:10.1073/pnas.1116053109.
(Metadata from Crossref/Semantic Scholar via search; not independently checked against
Crossref.) **Read: Partial. Read chapter 2 of Greenblum's 2014 PhD dissertation
(University of Washington, "Metagenomic systems biology: frameworks for modeling and
characterizing the gut microbiome"), which is the same work: pp. 14-15, 22-25, 36-41
and supplementary methods pp. 105-108. The PNAS PDF itself was blocked.**
- Relevant: KO abundance tables from MetaHIT reads (mapped with SSAHA2 to the MetaHIT
  gene catalogue, which was built from assembled scaffolds) and from twin data (BLASTX
  against KEGG release 52, e-value <1e-5, identity >50, score >50). Builds an enzyme
  (KO) metabolic network and studies its topology. No read vs assembly comparison.
  Simulated deletion of up to 30% of KEGG enzyme annotations barely changed network
  centrality (R = 0.97).

## E. Items I could not verify (do not cite yet)

- The "52.5 CPU-hours per sample" HUMAnN 3 timing and the HUMAnN manual's "5-25
  CPU-hours per 10M reads": the sources could not be opened.
- The Cell Reports Methods paper (RFW, 2024) on HUMAnN losing function at low depth:
  page blocked.
- The Caprinae "60.7%" annotation rate (item 39).
- Any HUMAnN 4 methods: no paper found.
