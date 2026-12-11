# genomemo

A local, query-first toolkit for analysing one person's whole-genome data, and the working
base for answering their biology and medical-genetics questions. The owner asks questions in
Chinese; answer in Chinese, keep gene names, rsIDs and technical terms in English.

## Non-negotiables

- **Privacy.** Everything personal lives under `data/` (git-ignored): raw genomes, the lake,
  the notebook. Never commit it, never copy genotypes into code, tests, commit messages or
  docs. Nothing derived from a genotype is sent to any outside service. Two things are
  allowed (owner's decisions, 2026-12-05): public lookups that send only a public identifier
  (an rsID, a gene symbol); and the assistant reading query results to answer a question,
  which puts those results in the conversation and so sends them to the model provider. The
  web chat page and MCP clients are the same case: tool results go to the model provider of
  whichever application asks, and each of them says so where the user sees it.
- **Nothing personal in what goes to git.** No names, e-mail addresses, home-directory paths,
  account or purchase details in code, docs, panels, tests or logs (the project will be
  open-sourced). `tests/test_no_personal_info.py` scans every file git would publish; tools
  that write logs must write them under `data/`. Credentials are never stored by the project.
- **Absence is not a result.** A VCF lists differences from the reference. "No record" means
  homozygous reference only if the site is callable. Always go through
  `genomemo.genotype.genotype_sites` (CLI: `genomemo site`, `genomemo rs`), never a bare
  `SELECT ... FROM calls WHERE pos = ...`. An empty result must be reported as
  `hom_ref` (callable) or `unknown` (not callable), never as "normal".
- **This is not a clinical test.** Findings that could change medical care get stated with
  their evidence level and the advice to confirm in a clinical lab before acting.
- **Resources are settings, not design limits** (owner's decision, 2026-12-05). RAM and disk
  can grow (a bigger machine, an external disk, spilling to disk). Pick the scientifically
  better option and state what it needs (RAM, disk, hours); do not rule it out because of the
  machine at hand. Defaults follow the machine (`config.py`: DuckDB gets 40% of RAM and one
  thread per 2 GiB); override with `GENOMEMO_DUCKDB_MEMORY`, `GENOMEMO_DUCKDB_THREADS`, `GENOMEMO_JAVA_XMX`, and
  move all data with `GENOMEMO_DATA`. Streaming with bcftools and aggregating in SQL instead of
  pulling whole tables into Python stays the default because it is cheap, not because it must.

## Conventions (every table follows them)

- GRCh38; contigs `chr1..chr22, chrX, chrY, chrM`.
- Positions 1-based; intervals closed `[start_pos, end_pos]`.
- Alleles normalised with `bcftools norm -m -any -f <ref>` (multiallelics split, indels
  left-aligned and trimmed). Variant identity is `(chrom, pos, ref, alt)`; join on all four.
  Normalise any external allele the same way first (`genomemo.rsid.normalise`).
- ref/alt are plus-strand. Papers and SNPedia often quote the minus strand; resolve through
  the rsID (`genomemo rs`), never by matching letters.
- Copies follow the registered sex (`config.expected_copies`): a man has one copy of chrX outside
  the pseudo-autosomal regions and one of chrY. There the depth floor is 5 reads instead of 10,
  reference shows as one allele, and a heterozygous call is flagged as a likely artefact (real
  VCFs hold over a thousand of them). A woman has no chrY (`copies` 0): a call there is flagged as a likely
  artefact (one DRAGEN VCF of a woman holds 3,459, each with the caller's own PloidyConflict filter), and a
  missing record is `unknown`, never `hom_ref`, whatever a regions file lists there (a provider's BED does not
  know the sex). Every genotype result carries `copies`; the clinical
  screen, the rare-variant leads and the PharmCAT input follow the same rule.
- The alpha-globin cluster follows the same one-copy rules where the reads show a deletion on one chromosome
  (`hba` row `called`; see the `hba` table below): a homozygous call there is one copy of the variant.
- Genes with a near-identical copy (`genotype.PARALOG_REGIONS`: GBA1 exons 9-11, PMS2 exons 9 and 11-15, all of
  CYP21A2): a read that carries the variant can sit on the pseudogene with a confident mapping quality, so there
  a missing record is `unknown`, never `hom_ref`, even inside the callable regions, and a call carries a note.
  Measured for GBA1 (carriers of c.1263del read as reference before this rule); argued, not tested, for the others.
- A stretch that short reads misread (`genotype.MISREAD_REGIONS`: the repetitive middle of RPGR's exon ORF15,
  chrX:38,285,610-38,286,888, 1,279 coding bases): a missing record there is `unknown`, never `hom_ref`, with no
  `reference_hint`; a call carries a note, so it is not `confident`; gene coverage and the carrier screen count the
  stretch as not callable. Measured on 280 public people with both chromosomes assembled (2026-12-10): the VCF gave
  the assembled exon exactly in 149, and in 48 of the 159 who carry a change of length there; in 30 a change it
  lacked lay on bases that a gVCF calls confident reference. One caller (DRAGEN 4.2.7), in-frame changes only: no
  public genome with reads carries a pathogenic frameshift there. Numbers are in the docstring of `genotype.py`.
- chrM has many copies per cell: a call is a share of reads (`vaf`), and the status follows it
  (`hom` from 95%, `het` below = heteroplasmy), whatever GT the caller wrote. What a chrM allele means
  (disease, drugs, heteroplasmy) is the `mito` module's; the screen and the leads leave chrM out.

## Layout

```
src/genomemo/     config.py db.py staging.py genotype.py rsid.py queries.py screen.py candidates.py fetch.py
                     api.py cli.py report.py tools.py mcp_server.py chat.py vcftools.py mito.py phasing.py sv_leads.py
                     carrier.py carrier_plain.py utr5.py mild.py
                     ingest/ (sample, clinvar, genes, csq_all, genelists, constraint, erepo, freq, alphamissense, splice)
                     pgx/  traits/  ancestry/  prs/  reads/ (analyses that go back to the CRAM)
panels/              curated, sample-independent, in git: traits.yaml, plain_language.yaml, prs.yaml, repeats.yaml,
                     carrier_screening.yaml, mild_alleles.yaml
web/                 frontend (Vite + React), built to web/dist and served by `genomemo serve`
data/raw/<sample>/   original VCF / gVCF / CRAM, read-only
data/ref/GRCh38/     reference FASTA (bgzip + fai + gzi)
data/sources/<name>/<version>/   downloaded knowledge bases, as published
data/lake/<table>/   Parquet, the source of truth; each directory is a DuckDB view
data/lake/_meta/     one JSON per dataset: version, source, row count (view: `sources`)
data/lake/_<name>/   files a module needs that are not a table (a folder starting with `_` is no view);
                     `_staging/` is where the next version of a table is written before it is swapped in
data/results/<module>/<sample>/   what a tool wrote for one sample (PharmCAT, callable regions from the reads and `callable_gvcf` from a gVCF, CYP2D6, HLA, SMN, HBA, GBA1, CYP21A2, the CFTR tract, genedel, repeats, exoncnv, phase, haplogroups, mito)
data/tools/<name>/   outside tools the user installed (Cyrius, PyPGx, T1K, SMNCopyNumberCaller, Gauchian, ExpansionHunter, WhatsHap, Haplogrep 3, Yleaf): never bundled or committed
data/samples.toml    sample registry (`vcf`, `sex`, and at least one of `callable_bed`, `gvcf`, `cram`; optional `sv_vcf`, `cnv_vcf`)
data/notebook/       one Markdown file per question answered (see below)
data/chats/          conversations of the web chat page, one JSON file each
```

Tools on PATH: bcftools 1.25 or newer (`csq -F` and `--allow` need it; `vcftools.require_bcftools`
checks), samtools, bgzip and tabix (htslib), plink2 (ancestry only), mosdepth (reads only), uv. Java 17 or newer for
PharmCAT: `GENOMEMO_JAVA`, then Homebrew's keg-only openjdk@21, then PATH. Developed on macOS; the Linux
notes are in the README. The read-based callers are looked up as an environment variable, then `data/tools/`,
then PATH: Cyrius 1.1.1 (`GENOMEMO_CYRIUS`; PolyForm Strict: personal use, no redistribution), PyPGx (`GENOMEMO_PYPGX`,
optional second opinion), T1K (`GENOMEMO_T1K`), SMNCopyNumberCaller v1.1.2 (`GENOMEMO_SMNCOPYNUMBERCALLER`; that release
is Apache-2.0, the main branch is not), Gauchian v1.0.2 (`GENOMEMO_GAUCHIAN`, its Python `GENOMEMO_GAUCHIAN_PYTHON`;
that release is GPL-3.0 and is run as a separate program only, the main branch is PolyForm Strict), ExpansionHunter
v5.0.0 (`GENOMEMO_EXPANSIONHUNTER`; that tag's LICENSE.txt is Apache-2.0 while its COPYRIGHT.txt still carries a GPL-3.0
notice, the main branch is PolyForm Strict; run unmodified as a separate program only; the macOS build is x86_64), WhatsHap 2.0
or newer (`GENOMEMO_WHATSHAP`; MIT; tested with 2.8; `GENOMEMO_PHASE_JOBS` chromosomes at once). A missing one
is skipped with a message; its result stays not called.
The haplogroup tools are found the same way: Haplogrep 3 (`GENOMEMO_HAPLOGREP`; MIT; runs on PharmCAT's Java) and
Yleaf 4.1.7 (`GENOMEMO_YLEAF`, its Python `GENOMEMO_YLEAF_PYTHON`; GPL-3.0, run as a separate program only).
The splice predictions use SpliceAI 1.3.1 in its own environment (`GENOMEMO_SPLICEAI`, then `data/tools/spliceai/`, then
PATH; `GENOMEMO_SPLICE_JOBS` processes): that release's code is GPLv3, the trained models are CC BY-NC 4.0 (personal,
non-commercial use; the main branch is PolyForm Strict). Run unmodified as a separate program only; neither the program,
the models nor a table of its scores is ever redistributed.

## Commands

```
uv run genomemo samples                      uv run genomemo tables [view]
uv run genomemo setup [--ancestry]           fresh clone: fetch every public source, build the shared tables
uv run genomemo fetch [name] [--update]      download one public source (catalog in fetch.py: reference, clinvar,
                                             pharmcat, gnomad, gnomad_mt, wbbc, ...; `giab_hg005` is a public test genome,
                                             `dragen_hg00465` one with reads, chrX, chrY and chrM, 15 GB;
                                             `dragen_hg00464` a woman's, with her gVCF, 20 GB)
uv run genomemo ingest gvcf <id>             callable regions read from the sample's gVCF (`gvcf` in samples.toml; before
                                             `ingest sample`; refuses a gVCF that is not the VCF's own run)
uv run genomemo reads callable <id>          callable regions from the sample's CRAM (when no BED or gVCF came with the VCF;
                                             with a gVCF, still run: chrM comes from the reads, and they settle a man's
                                             chrX and chrY)
uv run genomemo reads cyp2d6 <id>            CYP2D6 with copy number and hybrids, from the CRAM (Cyrius) -> cyp2d6
uv run genomemo reads hla <id>               HLA class I and II, from the CRAM (T1K) -> hla_types; run both before `pgx run`
uv run genomemo reads smn <id>               SMN1 / SMN2 copy number, from the CRAM (SMNCopyNumberCaller) -> smn
uv run genomemo reads hba <id>               alpha-thalassaemia deletions in HBA1/HBA2, from the CRAM (samtools only) -> hba
uv run genomemo reads gba1 <id>              GBA1 variants that the pseudogene GBAP1 hides, from the CRAM (Gauchian) -> gba1
uv run genomemo reads cyp21a2 <id>           CYP21A2 beside its pseudogene CYP21A1P: copy number, and leads to carrier status of congenital
                                             adrenal hyperplasia, from the CRAM (samtools only) -> cyp21a2; before `carrier run`
uv run genomemo reads cftr-tract <id>        CFTR's intron 9 TG/T tract counted in the reads (samtools only): the second route to the 5T
                                             alleles of the mild list, however a caller spells the repeat -> cftr_tract; before `screen`
uv run genomemo reads genedel <id>           copy number of CYP2A6, GSTM1, GSTT1, UGT2B17 (whole-gene deletions), from the CRAM (samtools only) -> gene_copies
uv run genomemo reads repeats <id>           repeat expansions (HTT, FMR1, DMPK and 21 more loci of panels/repeats.yaml), from the CRAM
                                             (ExpansionHunter) -> repeats; prints counts only, most loci are sensitive
uv run genomemo reads exons <id>             deletions and duplications of whole exons in 108 carrier-screening genes, from the
                                             CRAM (read depth, samtools only) -> exon_copies; before `carrier run`
uv run genomemo reads phase <id>             which heterozygous variants share a copy of the chromosome, from the CRAM (WhatsHap)
                                             -> phase, phase_summary; before `screen`, `candidates run` and `traits run`
uv run genomemo ingest sample <id>           then: ingest csq, ingest freq, ingest alphamissense (they cover
                                             "alleles carried by any sample", so re-run after a new sample)
uv run genomemo ingest clinvar|genes|genelists|constraint|regions
uv run genomemo ingest erepo                 ClinGen expert panels' P/LP classifications, each with the mode of inheritance it was
                                             made for -> panel_moi (after `genomemo fetch clingen_erepo`; `setup` does both; before `screen`)
uv run genomemo ingest sv-reference          once: ClinGen regions and SV frequencies -> clingen_regions, sv_popfreq
                                             (after `genomemo fetch` of clingen_regions, gnomad_sv and 1kg_sv, one at a time)
uv run genomemo ingest sv <id>               the provider's SV and CNV VCFs (`sv_vcf`, `cnv_vcf` in samples.toml)
                                             -> sv, cnv_ref_segments, sv_genes, sv_regions; import only, no interpretation
uv run genomemo ingest csq-all               every transcript's coding consequence -> csq_all (for candidates)
uv run genomemo ingest splice                SpliceAI, run on this machine, on the rare alleles carried near an exon boundary of a
                                             disease gene -> splice_pred (after `ingest freq`, before `screen` and
                                             `candidates run`; skipped with a message when SpliceAI is not installed)
uv run genomemo screen [-s <id>]             ClinVar clinical screen -> findings
uv run genomemo candidates run <id>          rare damaging variants ClinVar does not classify -> candidates
uv run genomemo carrier run <id>             carrier status gene by gene for the ACMG carrier-screening list -> carrier_screen
                                             (after `screen`, the read steps and both `candidates` steps; `carrier validate`
                                             checks the panel)
uv run genomemo candidates sv <id>           structural-variant leads from the imported SV tables -> sv_leads (after `ingest sv`,
                                             `screen` and `candidates run`; prints counts only)
uv run genomemo mito run <id>                chrM: MT-RNR1 for PharmCAT, disease variants, heteroplasmy -> mito, mito_variants
                                             (before `pgx run`; `--no-reads` skips the read checks)
uv run genomemo ancestry build               once: reference from 1000 Genomes + WBBC (`genomemo fetch 1000g` and `genomemo fetch wbbc` first)
uv run genomemo ancestry run <id>            continental mixture, nearest East Asian group, Han cline -> ancestry
uv run genomemo ancestry build-groups        once, optional: wider reference groups from gnomAD's HGDP + 1000 Genomes callset
                                             (after `ancestry build` and `genomemo fetch hgdp_1kgp`)
uv run genomemo ancestry groups <id>         nearest cluster of those reference groups -> ancestry_group_match (after `ancestry run`)
uv run genomemo ancestry haplogroups <id>    maternal (mtDNA, Haplogrep 3) and paternal (chrY, Yleaf) lines -> haplogroups
uv run genomemo prs fetch|validate|build     once: PGS Catalog scores of panels/prs.yaml + reference on the ancestry reference people
uv run genomemo prs run <id>                 polygenic scores -> prs (after `genomemo ancestry run`)
uv run genomemo pgx run <id>                 PharmCAT -> pgx_genes, pgx_drugs, pgx_positions
uv run genomemo traits validate              check panels/traits.yaml; `traits run <id>` -> traits
uv run genomemo mild validate                check panels/mild_alleles.yaml (fields, English text, REF against the FASTA, each
                                             entry against ClinVar); after any edit of the list and after `ingest clinvar`
uv run genomemo pipeline <id>                every step for one sample, in order
uv run genomemo sql "SELECT ..." [--json]    DuckDB SQL over the lake
uv run genomemo site chr12:111803962 G A     genotype at a variant, all samples (-s <id> for one)
uv run genomemo rs rs671                     rsID -> GRCh38 alleles (Ensembl, cached) -> genotype
uv run genomemo gene BRCA1 -s <id>           coverage of the gene, carried variants, ClinVar context
uv run genomemo serve                        API + web UI on http://127.0.0.1:8765
uv run genomemo mcp                          the query tools over MCP (stdio) for Claude Desktop and others
uv run pytest                                tests use synthetic data only
```

## Lake

Run `uv run genomemo tables` for the live list. Core tables:

- `calls` (per sample; only alleles the sample carries): `sample, chrom, pos, ref, alt,
  vtype (snv|ins|del|mnv|complex), gt, zygosity (het|hom|het_alt|hemi), dosage, phased, ps,
  qual, filter, dp, gq, ad_ref, ad_alt, vaf, vcf_id, in_callable`.
  `het_alt` = one copy of this ALT and the other allele is a different ALT, not reference.
  One row per allele: when a caller reports the same allele twice (DRAGEN does, from its
  targeted callers), the record that passed its filters is kept.
- `callable` (per sample): `sample, chrom, start_pos, end_pos`. Macro
  `is_callable(sample, chrom, pos)` returns NULL when a sample has no callable data.
  It comes from one of three sources, in this order (`ingest.sample.callable_sources`): the BED shipped with the
  VCF; the sample's gVCF (`genomemo ingest gvcf`); the reads (`genomemo reads callable`).
  - From the reads: enough well-mapped reads (10, 5 where there is one copy, 100 on chrM), not far too many, and no
    allele in the reads that the VCF leaves unreported. Close to a gVCF for SNVs, behind it for indels.
  - From a gVCF: the caller's own confident reference blocks (FILTER passed, GQ 20 or more, the block's lowest depth
    at the same floors, not above twice the expected depth), plus the passing variant records the VCF also holds;
    everything else a variant-shaped record spans is out. The gVCF must be the VCF's own run (95% of its passing
    records at a VCF position, 98% of those with the same genotype), or the step refuses and writes nothing; sex and
    reference are checked too. That check tells two people apart, not two runs of one person: the same person's
    VCF from another run passes, and the positions where the runs differ are left out. A sample registered as male
    whose chrX has two copies' depth is refused (a woman's file does not always show its sex from chrY).
  - One copy (a man's chrX outside the PARs, chrY): a block's lowest depth throws out about a sixth of chrX, so the
    blocks that fail on that alone are settled base by base by the read-based regions when both exist (done by
    `ingest sample`; `sources` details `one_copy_bp_settled_by_reads`). Without the reads they stay not callable.
    Never done where there are two copies.
  - chrM comes from the reads whenever they were measured there, beside a gVCF too (`ingest.sample.callable_sources`):
    a chrM result is a share of reads, and only the read-based step asks whether a base at 10% of the reads or more
    went unreported. One DRAGEN gVCF left 40 gaps on chrM against 2 from the reads (its `weak_evidence` blocks; none
    hid such a base: the docstring has the count). The two chrM modules read many gaps as a sign of two people's
    DNA only where the regions come from the reads (`ingest.sample.callable_origin`; the `sources` row
    `sample_<id>` records `callable.origin_by_chrom`: bed | gvcf | gvcf+reads | reads). With a gVCF and no CRAM the
    gaps stay not callable and that check is not made.
  - The pipeline runs both steps whenever a gVCF and a CRAM are registered (the read-based one takes 37 minutes on
    a 30x genome).
  - The gVCF route is the stricter one, and it shows: DRAGEN writes GQ 0 on scattered single bases where every read
    shows the reference, and a defining position of a pharmacogene on such a base is `unknown`, so the gene is
    `incomplete` or `ambiguous` (the docstring of `ingest/gvcf.py` has the before and after of one whole pipeline).
    The rule is not relaxed, and that was measured on the trio: counting the bases left out for GQ alone as callable
    where the reads allow it (17.5 Mb) would add false "reference" at 57 times the density for SNVs and 330 times
    for indels (numbers and the sub-rules tried are in the docstring).
  - Reference as a hint (`callable_weak`: `sample, chrom, start_pos, end_pos, reason`; written by `ingest sample`
    when a gVCF and the read-based regions both exist): those same bases, left out by the gVCF for genotype quality
    alone and held by the reads. A missing record there stays `unknown`, never `hom_ref`, and `genotype_sites` adds
    `reference_hint` ("low_gq") and a note: "probably reference, a hint only". Only single-site look-ups get it
    (fewer than 2,000 sites, or `hints=True`); never inside `PARALOG_REGIONS`, never chrM, and only when the whole
    REF span lies in `callable` and such bases together. Panels, screens, carrier coverage, scores and ancestry
    do not read the table: there the base is unknown as before. The one user is the PharmCAT input (below).
  - Rules, error rates measured on a trio and cost are in the docstrings of `reads/callable.py` and `ingest/gvcf.py`:
    quote the numbers from there. Its table has about 12 times as many intervals, which is why a bulk look-up
    (`genotype_sites_from` from 2,000 sites on) meets the regions by an as-of join: the plain join took 65 s for
    the ancestry panel on such a table, the as-of join 1.2 s, with the same rows.
  - Callers: the trio test ran on one DRAGEN 4.2.7 genome. Against GIAB benchmarks, on public files of DRAGEN,
    DeepVariant (1.10.0, 0.8.0) and GATK HaplotypeCaller 3.5 (plain and reblocked), all five were read as they are,
    and a benchmark allele inside the regions that the VCF lacks (a false "reference") came at 0.26 SNVs per Mb for
    DRAGEN against 1.75 to 1.97 for the others. 88 to 98% of those lie in `hard_to_map` stretches, where neither GQ
    nor depth shows them: a reference reading there is weaker than elsewhere, most of all from a DeepVariant or GATK
    gVCF. Two people, one benchmark each, autosomes only; no GATK 4 gVCF that was not reblocked.
- `clinvar`: `chrom, pos, ref, alt, variation_id, allele_id, rsid, gene, genes[], sig
  (P|LP|P/LP|VUS|LB|B|B/LB|conflicting|drug_response|risk|protective|other|none), is_plp,
  conflicting_with_plp, low_penetrance, stars (0-4), clnsig, clnsigconf, review_status,
  conditions, disease_ids, variant_class, consequence, origin, af_*, hgvs_g`.
- `genes`, `transcripts`, `cds`: Ensembl 116, one canonical transcript per gene (MANE Select
  where it exists). `csq`: bcftools csq consequence of every carried allele on those
  transcripts: `gene, transcript_id, consequence, impact (HIGH|MODERATE|LOW|MODIFIER),
  aa_change, dna_change`. Variants that matter only in an alternative transcript are missed.
  An allele nobody carries has no `csq` row: that means "never annotated", not "outside every
  gene" (the variant API reports this as `consequences_computed: false`).
- `freq`: gnomAD v4.1 (exomes+genomes combined) `af, an, nhomalt`, East Asian `af_eas, an_eas`,
  and WBBC Han Chinese `af_wbbc` (+ north/central/south/lingnan). Holds only alleles in `calls`
  or `clinvar`. NULL = not observed in that source; small `an_eas` = noisy.
- `alphamissense`: score and class for carried / ClinVar missense SNVs. Supporting evidence only.
- `panel_moi` (`genomemo ingest erepo`; ClinGen Evidence Repository, CC0): one row per Pathogenic or Likely Pathogenic
  classification of a ClinGen expert panel that names a ClinVar variation id: `variation_id, gene, disease, mondo_id,
  moi (AR|AD|XL|SD|MT|other), moi_text, assertion, panel, approval_date, published_date, uuid`. `moi` is the mode of the
  disease the panel classified the variant for: not a statement that one copy is harmless, nor that the variant
  causes nothing else. Only the clinical screen reads it (`findings`, below). The export has no version: the
  `sources` row `clingen_erepo` carries the download date and what was kept and dropped.
- `acmg_sf` (v3.3, 84 genes, with the reporting rule), `gene_disease` (GenCC), `gene_moi`
  (inheritance modes per gene from Definitive/Strong/Moderate assertions).
- `findings` (per sample): output of `genomemo screen`. `tier` is act | look | carrier | info | review |
  check | weak; `pattern`, `moi`, `moi_source`, `reasons[]` say why. Rules live in the docstring
  of `screen.py`; change them there, with a test in `tests/test_screen.py`. chrM is left out: its
  disease variants are in `mito_variants`.
  - Splice note (since 2026-12-10): a pathogenic record can show a consequence that leaves the protein as it is
    (synonymous, intronic away from the two bases at the exon end, a UTR: 5,213 of ClinVar's 338,590 P/LP records
    with a star), and then nothing on the page says what makes it pathogenic. Every row takes the splice prediction
    made on this machine for its allele (`splice_score`, `splice_change`, `splice_region`, `splice_tool`; NULL = not
    assessed, never "no effect"; `clinvar_consequence` is ClinVar's own term), and a P/LP row of that kind gets one
    reason ("protein unchanged, ..."): a predicted effect from 0.2 up, no predicted effect below, or no prediction.
    - It explains, it does not weigh: no level, pattern or confidence changes. Word a predicted effect as one
      possible explanation and a prediction only, never as the basis of ClinVar's classification (which this
      project does not hold) and never as independent support (submitters use the same predictor); a low score is
      not "splicing is normal". A listed mild allele and an item about two variants do not get the sentence.
    - Run `ingest splice` before `screen` (the pipeline does); `details.splice` of the run counts the cases and
      says whether the table was there. On the five local samples the note went to 2 of 703 rows and nothing else
      changed. Rules are in the docstring of `screen.py` ("splice note"), wording in `report._splice_note`.
  - X-linked readings (since 2026-12-10): a record whose mode is X-linked and nothing else is not "dominant". The
    pattern says how many copies of the X carry the variant: `x_linked_het` (one of two copies: a woman),
    `hemizygous` (a man's one copy, however the caller wrote the genotype), `x_linked_hom` (every copy). GenCC
    records these conditions as plain "X-linked", so nothing says whether a woman with one copy is usually a
    carrier only or affected herself: the reason, the report and the page leave that open, say who can settle it,
    and say what it means for children (each child has a 1 in 2 chance of receiving that X; a son has no second
    copy). Never "dominant", never "one copy can be enough", and never "only a carrier" for a woman's one copy.
    - The levels did not change: all three take the level rules of a dominant reading, so a woman's one copy is
      still a health item here, and the carrier screen reads the same row as carrier status for its 16 X-linked
      genes. A gene with another mode beside the X-linked one keeps its reading.
    - Measured on a made-up carrier of every ClinVar P/LP record with a star on chrX (23,694 records, read five
      ways): no level changes, 116,605 of 118,470 patterns do. Numbers are in the docstring of `screen.py`: quote
      them from there. No local sample carries such an allele: synthetic rows, and that made-up carrier.
  - Which GenCC rows give a record's mode (since 2026-12-10; `screen.MOI_CONDITION_SQL`): the rows classified
    Definitive, Strong or Moderate (the curated rows), and a row classified Supportive unless it contradicts them.
    Every Supportive row is Orphanet's, and it carries a disease's mode into each gene listed under it. Such a row
    is read for a disease that curated rows name for the gene only when it is of a kind they give that disease (AD
    and SD are one kind: one copy has an effect; AR, XL and MT each their own); for another disease, one that says
    one copy has an effect only when the curated rows give the gene that kind, and any other as it is (a recessive
    row claims nothing more than the curated rows); and as it is in a gene without a curated row.
    - Before, every Supportive row was read, and one copy of a recessive allele could read "dominant or recessive",
      or "dominant" at tier act, because its record names a disease Orphanet lists as dominant (MUTYH, DNAH5, ABCA4).
      Measured on a made-up carrier of every ClinVar P/LP record with a star: 4,982 readings in 154 genes go to
      carrier, 329 of them from act; 147 go from dominant_or_recessive to dominant (the curated rows of the same
      disease say so); no reading leaves act except for carrier; no record that an expert panel states as
      dominant reads carrier, before or after.
    - Not measured: whether one copy matters in a gene curated as recessive only (4,733 of the 4,982; the guard
      below does not look at such genes). Numbers, the check against the panels' stated modes and the three rules
      measured and not taken are in the docstring of `screen.py`: quote them from there. On the four local samples
      no row changes its level or pattern (in two of them one row's `moi` cell changes): synthetic rows, and a
      made-up carrier of public records.
  - One copy in a gene with a dominant and a recessive disease (since 2026-12-10): the mode is GenCC's for the
    conditions the ClinVar record names, and conditions GenCC does not hold for the gene are ignored, so a record can
    read "recessive" while one copy is not harmless. One copy is therefore not read as carrier status only
    (`moi_guard`; pattern dominant_or_recessive, tier look, with the reason; `moi_source` gene) when ClinGen scores
    the gene as haploinsufficient (`gene_dosage.hi_score` 3: haploinsufficient), or ClinVar holds a P/LP record with
    a star, of the same kind of allele in the gene (loss of function or not), under dominant conditions only
    (dominant_lof_records, dominant_other_records). It only lifts a carrier reading; both copies and pairs keep
    theirs; a listed mild allele is read by its entry. The run's `details.recessive_guard` counts the rows checked
    and guarded, and says whether the scores were in the lake.
    - Measured on all of ClinVar: of 15,526 records read as recessive this way in the 630 genes with both modes,
      1,413 are loss-of-function alleles of a score-3 gene (ATM above all); the guard sends 8,405 back to "dominant
      or recessive". Numbers, the check against the expert panels' stated modes and its price are in the docstring
      of `screen.py`: quote them from there. No local sample has such a row: synthetic rows, and a made-up carrier
      of public records on the real lake.
    - The other way round, a recessive allele whose record also lists a dominant condition of the gene, is settled
      only where an expert panel classified the allele (next rule); elsewhere it reads "dominant or recessive", tier
      look. Reading the record's conditions more strictly was measured and helps 97 of 57,229 such readings: not built.
  - The mode an expert panel states (since 2026-12-10; table `panel_moi`): read after the mild list and before the
    record's conditions and the gene (`moi_source` expert_panel; rows carry `panel`, `panel_disease` and a reason that
    quotes the statement). Only for a P/LP record, from statements under the row's own gene, and only when they give
    exactly one of AR, AD, XL, SD. It is the mode of the disease the panel classified the variant for, never "one
    copy is harmless":
    - a stated AR is still pattern dominant_or_recessive (tier look, `moi_guard`) in a gene ClinGen scores as
      haploinsufficient, and for a loss-of-function allele in a gene whose loss-of-function P/LP records mostly
      name dominant conditions (at least 3 and at least a quarter of them: LZTR1 and SCN1B today). The rest of
      the guard is not applied to it: what other alleles do is no argument against a statement about this one.
    - a stated AR in a gene curated with dominant-like modes only is not read, and the row says so.
    - a stated SD keeps pattern semidominant and takes the level rules of a dominant one (act needs two stars, no
      low-penetrance flag and a rare allele); a gene that is semidominant by its curation alone stays at look.
    - GJB2 c.235delC now reads carrier. Measured on every ClinVar record with a statement (5,515): 481 readings go
      to carrier, 417 to dominant, 399 to semidominant; 1 goes from act to carrier and 1 from act to look. Numbers by
      gene and by level are in the docstring of `screen.py`: quote them from there. The run's
      `details.expert_panel` says whether the table was there and counts the rows; without the table every mode
      is read as before. No local sample has such a row: synthetic rows, and a made-up carrier of public records.
  - Placement (since 2026-12-10): a call inside `genotype.PARALOG_REGIONS` or `genotype.MISREAD_REGIONS` can pass
    every quality rule and still not be the person's sequence. One that would land at act, look or carrier is tier
    check with a reason that names the stretch; in another tier it keeps the tier and carries the reason;
    `trusted_call` is false either way, and it never counts as the second hit of a pair. The read modules answer
    for GBA1 and CYP21A2; PMS2 and RPGR's ORF15 need a clinical test. The carrier screen reads such a row by
    where it lies (`near_identical_copy_call`, `misread_stretch_call`, or a note where the read module decides),
    not as a low-quality call. Synthetic rows only: no local sample has a P/LP call in one of these stretches.
  - Mild alleles (since 2026-12-10; `panels/mild_alleles.yaml`, loader and wording in `mild.py`): GJB2 p.Val37Ile and
    p.Met34Thr, and CFTR's 5T with 11, 12 or 13 TG repeats, are pathogenic, common, mild and not fully penetrant; an
    expert panel or a professional standard says so, ClinVar's low-penetrance label does not. A row that stands for
    one is read by its entry, not by the general rules (which called p.Val37Ile "dominant or recessive" and too common,
    and a 5T allele a plain cystic fibrosis carrier or, twice, the disease genotype).
    - One copy, nothing else in the gene: tier carrier. Both copies, or another P/LP variant of the gene in trans or
      with phase unknown: tier look, never act. In cis: carrier. The other variant's row follows (`mild_partner`).
    - Rows carry `mild_allele`, `mild_case` (one_copy | two_copies | with_another | with_mild), `mild_partner`;
      `moi_source` is mild_allele_list; the run's `details.mild` names matched and inactive entries. An entry whose own
      ClinVar record is no longer P/LP with a star under its gene is not applied.
    - TG13-5T is written by DRAGEN as two insertions that ClinVar calls "conflicting" each: the two records are one
      row that shows ClinVar's own record of the allele. The forms were checked on DRAGEN 4.2.7 only, records against
      the reads of the same people (512 East Asian founders: the same 28 carriers either way; counts in the docstring
      of `mild.py`): 比较确定 at most for the three CFTR entries. Another caller's spelling matches nothing, and nothing
      is said: not a statement that the allele is absent. Where the reads were counted (`cftr_tract`, below), the
      screen reads that count beside the records (`mild_evidence`).
    - Wording is the list's own, with each source and how much of it was read; where two sources differ (TG11-5T) both
      are named. Never "carrier of cystic fibrosis" for 5T alone, never the classic genotype for two copies. The report
      (`_mild_text`), the carrier screen (reason `mild_allele`), the API (`mild` on a row) and the `clinical_findings`
      tool all read `mild.row_wording`. A lead whose second hit is a listed allele carries `second_hit_is_mild_allele`.
    - Nothing is added to the list from memory, and no entry is chosen by what a sample carries. No local sample has a
      listed allele: synthetic rows only.
- `pgx_genes`, `pgx_drugs`, `pgx_positions` (per sample): PharmCAT 3.4.0 via `genomemo pgx run <id>`.
  Raw outputs in `data/results/pharmcat/<id>/`.
  - Input rule: a PGx position missing from the VCF is never assumed reference. A `0/0` is
    added only where no record overlaps and the whole REF span is callable; the rest stays
    missing. PharmCAT's missing-to-reference option is never used.
  - One case between (`ref_fill_weak`): no record overlaps and the whole REF span is a hint of reference
    (`reference_hint`, see `callable`). PharmCAT then gets a `0/0` too, the position is `ref_weak` in
    `pgx_positions`, and the gene carries `n_ref_weak` and `weak_positions`. Such a call is 仅是线索 whatever its
    status, with a sentence saying which doubt it rests on; a gene called from the reads does not count them.
    On the one genome it was run on, three genes that were `incomplete` or `ambiguous` came out as on the
    read-based regions (numbers in the docstring of `ingest/gvcf.py`).
  - `pgx_genes.status`: called | incomplete (called, but some defining positions missing; the
    call can change if they were typed) | ambiguous | not_called. CYP2D6 and HLA-A/B cannot be called
    from a small-variant VCF, and PharmCAT matches no chrM position: all three come in as outside calls.
  - Calls from the reads (`pgx/outside.py`): `genomemo reads cyp2d6` and `genomemo reads hla` store their
    result (`cyp2d6`, `hla_types`), and `pgx run` hands a confident one to PharmCAT as an outside call.
    MT-RNR1 comes the same way from `genomemo mito run` (the chrM calls, read-checked when there is a CRAM).
    `call_from` is vcf | reads | mito, `call_tool` names the tool and database, `call_note` carries its caveat,
    `call_doubt` marks a call passed on with a doubt still open; `pgx_drugs.outside_genes` lists the genes.
    Such a call is an inferred genotype: 比较确定 at most, 仅是线索 with `call_doubt`, never a clinical result.
    A gene the tool could not settle stays not_called with the tool's reason, never "negative".
  - `pgx_drugs`: one row per drug x source (CPIC / DPWG / FDA). `matched=false` rows say why
    there is no recommendation (e.g. "CYP2D6 not called"). `actionable` is a reading aid
    (non-default phenotype + a recommendation), not a clinical judgement.
  - `pgx_positions` traces every diplotype back to genotypes.
  - `cyp2d6` (one row per sample): Cyrius's call with copy number and hybrids; `status` called |
    low_confidence | ambiguous | no_call, and only `called` reaches PharmCAT. PyPGx, when installed, is a
    second opinion (`agreement`): a different phenotype flags the call (`second_tool_differs`) and never
    removes it. Rules and the validation on 60 GeT-RM samples are in the docstring of `reads/cyp2d6.py`.
  - `hla_types` (per sample and gene): HLA-A, -B, -C, -DRB1, -DQA1, -DQB1, -DPA1, -DPB1 at two fields from
    T1K and one pinned IPD-IMGT/HLA release; `status` typed | low_confidence | not_typed with `reasons[]`.
    HLA-A and HLA-B go to PharmCAT when typed (and in one narrow case of an ambiguity that no drug allele
    takes part in). Rules and the validation against Sanger types are in the docstring of `reads/hla.py`.
    The first run downloads the non-chromosome contigs of the CRAM's reference by their checksum (a public
    identifier; `GENOMEMO_OFFLINE=1` skips them). The T1K index is derived IPD-IMGT/HLA data: built locally,
    kept under `data/`, never redistributed.
  - Star-allele names follow PharmCAT/PharmVar's current definitions, which change: e.g.
    NUDT15*2 no longer exists (it is now part of *3). Check the definition file in the PharmCAT
    bundle before quoting an older paper's nomenclature.
  - PharmCAT's default phenotypes (CFTR "ivacaftor non-responsive", RYR1/CACNA1S "Uncertain
    Susceptibility") are what it prints when no variant is found; they are not findings. MT-RNR1 "uncertain
    risk" is treated the same way: CPIC gives it the standard-dose text of normal risk.
- `smn` (one row per sample): SMN1 and SMN2 copy number from the reads, for spinal muscular atrophy carrier
  status. `status` called | low_confidence | no_call with `reasons[]` and `flags[]`; a no_call row carries no
  copy numbers. One SMN1 copy = carrier, zero = no SMN1 (confirm before any conclusion), two or more = no
  sign of carrier status, which does not rule it out (both copies on one chromosome, or a small variant).
  SMN2 does not change carrier status. The marker g.27134T>G is stored as read and never changes the status:
  in East Asians it is rare and weakly linked. Two read checks guard against an alignment that would bias the
  count (ambiguous reads dropped, reads split onto an ALT contig). Rules and validation (MLPA truth, two
  aligners, trios) are in the docstring of `reads/smn.py`. An inferred copy number, never a clinical result.
- `hba` (one row per sample): alpha-thalassaemia deletions from the reads, by this project's own method (depth
  over segments of the cluster counting every read, a fit over pairs of known arrangements, reads across the
  published breakpoints). `status` called | low_confidence | no_call with `reasons[]`; `genotype` such as
  `--SEA/αα`, `-α3.7/αα`, `αα/αα`; `alpha_genes`; `clinical_class`; `alpha0_chromosomes`, which is what matters
  for children (two genes missing may be `--/αα` or `-α/-α`); `not_assessed[]`. `αα/αα` means none of the
  assessed deletions was found: point mutations (Hb Constant Spring and others are in the VCF), rarer
  deletions and a deletion with the matching triplication on the other chromosome are not covered. Types
  never seen in the validation (--THAI, --FIL, --MED, -(α)20.5) are low_confidence at most. Rules and
  validation (long reads, two aligners, trios) are in the docstring of `reads/hba.py`.
  - Small variants opposite a deletion: where one chromosome lacks a stretch (`hba.LOST`; for -α3.7 the last exon
    of HBA2 onwards, for -α4.2 all of HBA2, for a two-gene deletion its interval), a carried variant is written as
    homozygous in `calls`. With a `called` row, `genotype_sites` reads it as `hemi` with `copies` 1 and a note that
    names the deletion, and the screen gives `pattern` over_alpha0_deletion (three of four genes out: the genotype
    of non-deletional haemoglobin H disease, tier act) or over_alpha_plus_deletion (two of four, tier carrier)
    instead of "biallelic". A low_confidence row changes nothing and adds a reason; without a CRAM the VCF's
    "homozygous" stands. The report words both by chromosome and caps them at 比较确定. Checked as the absence of
    heterozygous calls in carriers' deleted stretch (numbers in the docstring), not on a real carrier of both.
- `gba1` (one row per sample): GBA1 from the reads with Gauchian, for the Gaucher-disease variants that the
  pseudogene GBAP1 hides from a small-variant VCF (p.Leu483Pro = legacy L444P, and the recombinant alleles
  RecNciI, RecTL, c.1263del+RecTL), about 100 other known pathogenic variants, and GBA1/GBAP1 copy changes.
  - `status` called | low_confidence | no_call with `reasons[]` and `flags[]`. A no_call row carries no verdict:
    never "no variant", never "four copies". Two read checks guard the input (reads that fit both copies must
    still be in the file; none split onto the ALT contig).
  - `gaucher` none_found | carrier | biallelic | phase_unknown. `none_found` covers only the tool's list of known
    variants; two unphased variants are `phase_unknown`, never compound heterozygous.
  - Ten of the tool's variants lie where GBA1 and GBAP1 are identical, and the tool counts the reads of both copies
    together. The module places the read pairs by the neighbouring bases that differ: on GBAP1 the variant goes
    to `gbap1_variants[]` and is not counted (flag `variant_on_gbap1`); when the reads cannot tell, the call stays
    and is low_confidence (`variant_copy_unplaced`). `placement[]` keeps the counts.
  - `variants[]` use the tool's names on NM_000157.4; `legacy_names[]` give the numbering most papers use (minus
    39: L483P = L444P, N409S = N370S). `variant_classes[]` gaucher_pathogenic | pd_risk_only (p.Glu365Lys,
    p.Thr408Met: a Parkinson's risk factor that does not cause Gaucher disease).
  - `total_cn` is GBA1 + GBAP1 (4 in most people); `cnv` loss | gain | none. A gain is not pathogenic by itself; a
    loss is pathogenic only when the fusion point lies inside GBA1 (`deletion_in_gene`).
  - Every called variant is also a risk factor for Parkinson's disease (`pd_risk_variant`). That is a population
    statement (odds ratios and cumulative risk with their PMIDs are in `report.py` and the module docstring),
    never a personal probability, and it is sensitive: not shown or said unprompted.
  - Rules, validation and the Parkinson's sources are in the docstring of `reads/gba1.py`: quote the numbers from
    there. An inferred genotype, never a clinical result: 比较确定 at most. PMS2 has no caller here (why is in
    ROADMAP.md); CYP21A2 has its own module (next bullet).
- `cyp21a2` (one row per sample, `genomemo reads cyp21a2 <id>`): CYP21A2 (21-hydroxylase; congenital adrenal
  hyperplasia) from the reads, by this project's own method (samtools only, about a second): depth over the repeated
  unit that holds the gene and its pseudogene CYP21A1P, counting the reads of both copies together, and read counts at
  the bases that tell the two apart (`reads/cyp21a2_sites.tsv`: 179 sites, aggregate numbers only).
  - `status` called | low_confidence | no_call with `reasons[]` and `flags[]`; `copies` (gene plus pseudogene, 4 in
    most people, 2 to 8 seen) and `gene_like_copies`. A no_call row carries no copy number and no finding.
  - `finding` none_seen | carrier_pattern | no_intact_copy_pattern | cannot_tell. The copy number is the solid part,
    比较确定 at most. Every carrier reading is a lead: `carrier_pattern` and `no_intact_copy_pattern` are 仅是线索
    whatever the status, worded "if real", never "you are a carrier", and never in the top list; the second is
    always low_confidence.
  - `cannot_tell` is no verdict: the copy number was read, but the reads with a disease base cannot be placed on the
    gene or the pseudogene, or the variant sits beside two or more other gene-like copies. About one genome in eight
    (one in six East Asians). It and no_call are 无法判断, never a negative and never "probably a carrier".
  - `none_seen` is "no sign of carrier status in what was assessed", never "not a carrier". Not seen
    (`not_assessed[]`, in every row): two intact copies on one chromosome with none on the other, variants outside
    the list, and variants in the last third of the gene, where no base tells the copies apart.
  - `variants[]` are ClinVar's names on NM_000500.9 with `legacy_names[]`; `variant_classes[]` classic | non_classic |
    mixed | not_listed is the EMQN guideline's label of the variant (PMID 32616876), never a statement about the person.
  - Confirmation: sequencing together with MLPA in a clinical laboratory, with the parents' samples (the EMQN
    guideline); for a no-intact-copy reading also a 17-hydroxyprogesterone blood test.
  - The module changes no genotype: a VCF record or a missing record in CYP21A2 stays what `PARALOG_REGIONS` makes it.
  - Rules and validation (280 public people with both chromosomes assembled, split into two halves before the rules
    were frozen; two aligners; 3,202 genomes; trios) are in the docstring of `reads/cyp21a2.py`: quote the numbers
    from there, and the independent row first (frozen rules on the test half: 8 of 10 carriers found, 1 of 145
    non-carriers called a carrier). No laboratory-confirmed carrier was in any data. An inferred result, never a
    clinical result.
- `cftr_tract` (one row per sample, `genomemo reads cftr-tract <id>`; samtools only, under a second): the TG and T
  counts of CFTR's intron 9 tract (chr7:117,548,607-117,548,635; (TG)11 T7 on GRCh38), read in the sample's own reads
  by this project's own rule, so that the three 5T entries of the mild list do not depend on how a caller spells
  the repeat.
  - `status` called | no_call with `reasons[]` (few_fragments, unparsed_fragments, close_alternative,
    reference_mismatch, no_chr7); `alleles[]` (two, as "TGn-Tm"; empty when no_call), `listed[]` (entry, allele,
    copies: the list's three 5T alleles only), `five_t_copies`, `unlisted_short_t` (a called allele with 5 Ts or fewer
    that is no entry of the list: stored, never interpreted), `counts[]`, `n_fragments`, `lod`, `not_assessed[]`.
  - A no_call is no verdict, never "no 5T": about one genome in ten at 20x and one in three at 15x gets none (too
    few reads across the repeat). A called row without a listed allele is "no listed 5T allele seen in the reads".
  - Reads are taken by placement (the region, MAPQ 20 or more), never by sequence alone: GRCh38 holds three more
    copies of the stretch on chr20, each with a short tract of its own.
  - The screen reads the row beside the VCF for the three entries; every such row of `findings` carries
    `mild_evidence`: vcf (no count: read as before) | vcf+reads (the same allele in the same copies: the same reads
    read twice, never worded as confirmed) | reads (a row made from the entry's own ClinVar record, with no GT, GQ or
    FILTER and `tract_allele_fragments` of `tract_fragments` instead; the site look-up reads the VCF only, can show
    reference there, and says so: `cftr_tract.site_note`) | differ (tier check, `trusted_call` false, 无法判断; when
    one entry differs every 5T row of the sample does, and no row is made from the reads). 比较确定 at most whatever
    the route.
  - Two different listed alleles of the tract are two versions of one stretch, so each copy of the gene carries
    one: the pair is in_trans with `phase_source` same_repeat (level look), never "phase unknown"; a row made from
    the reads is het_alt when the other allele is not the reference's TG11-T7.
  - Report: a check of the carrier section (`reads:cftr_tract`). No listed allele seen is listed as checked, 比较确定
    at most, not counted; a listed allele is said by the finding's own item, with where it was read; differ and
    no_call are 无法判断; not run while the sample has a CRAM is a blind spot with the command. Carrier screen: a
    note on CFTR's row (`tract_note`); `tract_routes_differ` makes the gene unclear.
  - Rules and validation (281 public people with both chromosomes assembled, the rule chosen on 126 of them and then
    run once on the other 155; a second aligner; thinning; the 7 people whose reads and assembly differ) are in the
    docstring of `reads/cftr_tract.py`: quote the numbers from there, the test half first (152 of 155 called, 145
    equal to the assembly, all 9 carriers' 5T found, no 5T given to 143 non-carriers). No laboratory-typed result and
    no other caller's VCF was in any data; no local sample carries a listed 5T, so the screen's side rests on
    synthetic rows. An inferred genotype, never a clinical result.
- `gene_copies` (one row per sample and gene, `genomemo reads genedel <id>`): copy number of four genes that are often
  deleted outright, most of all in East Asians, read from depth by this project's own method (samtools only): CYP2A6
  (the deletion is *4), GSTM1, GSTT1, UGT2B17.
  - `status` called | low_confidence | no_call with `reasons[]` and `flags[]`; `copies` 0 to 4 (NULL when no_call);
    `deletion_state` two_copies | one_copy_deleted | both_copies_deleted | more_than_two_copies. A no_call is never
    "two copies". More than two copies is low_confidence at most (truth in five people only).
  - A deletion here is common and is not a disease: zero copies = no enzyme, one = less, not none, two = no whole-gene
    deletion, which says nothing about small variants inside the gene. Depth cannot tell a CYP2A6 deletion from a
    CYP2A6/CYP2A7 hybrid.
  - GSTT1 is not on GRCh38's primary chr22 (the reference carries the deleted version): it is read from the ALT
    contig `chr22_KI270879v1_alt`, whose length and checksum are checked. A file aligned without that contig gives a
    result from the homologous flank only, low_confidence at most.
  - `guideline` holds what CPIC, the FDA table and ClinPGx say, with the date it was checked; `star_alleles`,
    `star_meaning`, `evidence`, `not_assessed[]` are in every row. Only UGT2B17 at zero copies has a regulator's note
    (belzutifan: FDA Table of Pharmacogenetic Associations and the US label). None of the four goes to PharmCAT.
  - Frequencies quoted in the report were counted from the public 1000 Genomes copy-number calls or come from a
    cited paper; say which. Rules and validation (assemblies, GeT-RM, two aligners, trios) are in the docstring of
    `reads/genedel.py`: quote the numbers from there. An inferred copy number, never a clinical result.
- `repeats` (one row per sample and locus, `genomemo reads repeats <id>`): disease-causing repeat expansions sized from
  the reads with ExpansionHunter, for the 24 loci of `panels/repeats.yaml` (HTT, FMR1, AFF2, DMPK, CNBP, C9orf72, FXN, AR, the
  spinocerebellar ataxia genes, ATN1, JPH3, NOTCH2NLC, PABPN1, PHOX2B, CSTB, TCF4).
  - `status` called (every allele read across and normal) | low_confidence (with `reasons[]`) | no_call (no size at
    all, never "normal"). Per allele: `sizing` exact | weak | at_least; `repeats` holds a number only for exact;
    `repeat_min` / `repeat_max` are the tool's interval, and `repeat_max` is never an upper bound; `allele_class`
    normal | intermediate | reduced_penetrance | full | uncertain_size with `possible_classes` and `class_terms` (the
    locus's own word: premutation, gray zone, mutable normal). `finding`, `expanded_alleles`, `copies` (one on chrX
    in a man), `flags[]`, `not_assessed[]`.
  - An allele longer than a read, or one no read spans, is "at least N", never a number, and its class is judged on
    [N, infinity). FMR1 full mutations cannot be told from premutations.
  - Every allele that may lie outside the normal range is low_confidence (`expansion_not_validated`): no genome with
    a laboratory-confirmed expansion could be run. Word it 仅是线索 and name the clinical laboratory (PCR,
    repeat-primed PCR, Southern blot). Such results are common in healthy people (the cohort's own count is in the
    docstring); an intermediate allele is information, not a finding.
  - A called normal row is "no expansion seen", 比较确定 at most, never "no expansion": a long expansion can be
    missed outright, and two alleles of one size cannot be told from one allele plus an unseen long one.
  - `sensitive` loci (16 of 24: adult-onset neurodegeneration without a treatment that changes its course) are not
    shown or said unprompted, whatever the result: the command prints counts only, the report hides them by default
    and keeps them out of its counts. FMR1 is among them and also matters for children; the page says so without
    giving the result away.
  - The catalogue's ranges carry their sources and how each was read; never add a range from memory. After a panel
    edit the loader's checks must pass (`tests/test_reads_repeats.py`) and the coordinates be re-checked against
    the FASTA. Not assessed, with reasons in the file: RFC1, FGF14, SCA31, SCA37, FAME, PRNP, ATXN8OS, and five loci
    of the tool's own catalogue (CBL, DIP2B, GIPC1, GLS, NIPA1) whose sources give no boundary a short-read count
    can be held against.
  - AFF2 (FRAXE, X-linked intellectual disability; not sensitive) has no professional guideline: its classes are the
    Wessex survey's (normal to 30, grey zone 31-60, premutation 61-200, full above 200), evidence limited, and its
    count is the tool's stretch less 5 units, which is an inference from the reference sequence. An allele above
    about 38 repeats is longer than a 150-base read: a premutation or full mutation shows as "at least N". No
    premutation or full mutation was in any data.
  - Rules, validation (long-read assemblies, trios, two aligners, long alleles against long reads) and cost are in
    the docstring of `reads/repeats.py`: quote the numbers from there. An inferred size, never a clinical result.
- `exon_copies` (one row per sample and gene, `genomemo reads exons <id>`): deletions and duplications of whole coding
  exons in 108 of the 113 carrier-screening genes, read from depth by this project's own method (samtools only; about
  5 seconds a genome). Not read: SMN1, HBA1, HBA2, GBA1 and CYP21A2 (their own modules answer copy number).
  - Fragments at mapping quality 20 or more are counted per exon window and held against a calibration from 100
    public genomes (`reads/exoncnv_calibration.tsv`: aggregate numbers only, rebuilt with `reads exons-count` and
    `reads exons-calibrate`); a per-gene model reports runs of exons at another copy number, each with a score.
  - `status` called | low_confidence | no_call; `finding` none | deletion | duplication | both (NULL when no_call);
    `segments[]` (kind, level confident | weak, exon ranks, copies, expected, score, ratio); `n_read` of `n_exons`,
    `unread_ranks`, `reasons[]`, `flags[]`, `not_assessed[]`.
  - An event is confident at score 8 or more over 2 or more read exons or the whole gene; weak when it is one exon
    at 8 or more, or 2 or more exons at 6 to 8. A weak event makes the row low_confidence.
  - no_call is no verdict, never "no change": a noisy file, a chromosome where 3 or more list genes change in one
    direction (`large_scale_change`: a whole arm or chromosome, common in cell lines), chrX that does not match the
    registered sex, no registered sex (chrX), or no readable exon.
  - An exon is not read when the calibration people cannot be read there (the NEB triplicate region, 14 TNXB exons, 1
    CBS exon) or when this file's reads lack a confident placement where theirs have one (`mapq_below_panel`: every
    CBS exon in a BWA-MEM file aligned to the full GRCh38).
  - A row with nothing reported is "no copy change seen in N of M exons", with the measured limits: in simulation a
    lost copy is found for 70% of 2-exon, 97% of 3-to-5-exon and 99% of whole-gene deletions, and a single exon for
    16%, as a weak event only. Never "no deletion".
  - Wording: a confident deletion is 比较确定 at most as a copy number and 仅是线索 wherever its meaning is stated
    (carrier status, or an effect on the person); every duplication and every weak event is 仅是线索. Depth cannot
    tell where an extra copy sits. A deletion needs MLPA or qPCR in a clinical laboratory.
  - FMR1's row is hidden wherever the carrier page hides FMR1, and stays out of the command's counts.
  - Rules, the frozen-rule test (thresholds fixed first, then run on 165 and on 66 people who took no part in choosing
    them), two aligners and cost are in the docstring of `reads/exoncnv.py`: quote the numbers from there. No
    laboratory-confirmed carrier of an exon deletion and no independent truth for any duplication was in the data;
    one pipeline (DRAGEN 4.2.7) made the calibration, and only BWA-MEM was tested besides.
- `phase` (one row per phased heterozygous allele) and `phase_summary` (one row per sample), from
  `genomemo reads phase <id>`: WhatsHap on the sample's own reads, per chromosome with two copies. `hap` 0 | 1 is
  the copy that carries the ALT, `ps` the phase set; two alleles compare only within one chrom and ps.
  - Two sources of phase, combined in `phasing.py` (`relation`, `hint`, `together`): the VCF's own phased
    genotypes (`calls.gt`, `calls.ps`) answer where they cover the alleles; the reads are relied on only for
    SNVs less than 500 bases apart. A pair with an insertion or deletion, or further apart, is a hint: it is
    shown as a remark and never acted on. The two sources disagreeing means no answer.
  - Users: the screen (two heterozygous P/LP alleles in a recessive gene: `two_variants_in_trans` tier act,
    `two_variants_in_cis` tier carrier, else `two_variants_phase_unknown` tier look with `phase_hint` trans | cis
    when the reads only suggest it), the leads (`biallelic` with reason `in_trans:`, `phase_from_reads`;
    `reads_suggest_trans` / `reads_suggest_cis` as reasons only) and the multi-site trait rules. The report words
    an in-trans or in-cis pair 比较确定 at most and asks for confirmation (testing the parents).
  - Unknown is the usual answer: read pairs reach about a kilobase and two variants of one gene are usually
    further apart. Unknown is never cis or trans; no row in `phase_summary` means the step never ran.
  - `phase_summary.status` ok | partial (a chromosome failed, `reasons[]`) | failed; `chromosomes[]`, counts,
    `block_n50`, tool and version. Not phased: a man's chrX, chrY, chrM. PharmCAT is not given the phase.
  - Rules, validation against a trio (error by variant type and distance) and cost are in the docstring of
    `reads/phase.py`: quote the numbers from there. One trio, one caller, no long-read truth.
- `mito` (one row per sample) and `mito_variants` (one row per chrM allele worth showing), from
  `genomemo mito run <id>`: the mitochondrial genome beyond the haplogroup. Every result is a share of reads
  (`share`), never one or two copies: `state` homoplasmic (95% and up) | heteroplasmic (10% to 95%) |
  low_level (below 10%: counted, kept as a `check` row when ClinVar lists the allele, never shown as a finding).
  - `mito.status`: ok | no_data (nothing on chrM: the GIAB samples) | no_callable | no_chrm_calls. Only `ok`
    supports a statement; the rest are 无法判断, never "nothing found".
  - MT-RNR1 (`mt_rnr1_status` called | low_confidence | no_call | no_data | not_run): one of PharmCAT's named
    alleles or `Reference`, handed to PharmCAT as an outside call. An increased-risk allele seen only below 10%,
    filtered or looking like an artefact is no_call, and MT-RNR1 stays not called with that reason. Reference
    means none of CPIC's increased-risk variants was found: CPIC itself says that is not "no risk".
  - Disease variants: `kinds` holds `disease`; `tier` act | look | info | review | check. Dominant, recessive
    and carrier wording does not apply. A heteroplasmic P/LP is never a diagnosis: the share in blood neither
    confirms nor excludes disease, which depends on the affected tissue. The report words it 比较确定 at most
    after the read checks, 仅是线索 from a VCF alone.
  - Heteroplasmy: `status` heteroplasmy | uncertain | likely_artefact with `flags[]`. The read checks (strand,
    reads from nuclear copies of mtDNA) need the CRAM; `read_checked` says whether they ran. A mixed position
    with no disease record is information, not a health finding. `mixture_suspected` turns every row into a hint
    (more than 5 clean mixed positions, or more than 10 gaps in chrM regions that were made from the reads; the
    maternal haplogroup uses the same gap rule, and neither counts gaps in regions read from a gVCF).
  - gnomAD v3.1's chrM file is optional (`genomemo fetch gnomad_mt`, `GENOMEMO_GNOMAD_MT`): without it the
    "too common" rules are not applied. MITOMAP is not used.
  - Rules and validation (3,202 public genomes, mother-child pairs, two aligners, PharmCAT end to end) are in
    the docstring of `mito.py`: quote the numbers from there. No real carrier of m.1555A>G or m.1494C>T was in
    any data, the public DNA is from cell lines, and no laboratory heteroplasmy level was available. Not
    covered: large mtDNA deletions, mtDNA copy number, shares below 10%, tissues other than the one sequenced.
- `traits` (per sample): `genomemo traits run <id>` evaluates `panels/traits.yaml` (56 entries in 9
  categories: single sites and multi-site haplotype rules such as APOE, TAS2R38, UGT1A1, ABO)
  through `genotype_sites`.
  - `status`: read | phase_assumed (only one named diplotype fits; the assumption is in
    `notes`) | ambiguous (several fit) | other_haplotype | unknown | other_allele |
    low_confidence. The last four never carry a reading.
  - Phase: when every heterozygous site of a multi-site rule is phased in one set and that phase can be relied
    on (the `phase` bullet above), the status is `read` with a note naming the source, or `other_haplotype`.
    Otherwise the unphased rules apply; read-backed phase that is not relied on only adds a note.
  - `sensitive` rows (APOE, RNF213, and the two LRRK2 Parkinson's risk variants G2385R and R1628P) are not shown
    unprompted. The LRRK2 entries are population statements (odds ratio about 2, most carriers never develop the
    disease, nothing to do about it without symptoms), never a personal probability.
  - The ABO group and FUT2 secretor status (category `blood_type`) are inferred from three and two sites: never a
    blood-type test, never for transfusion or pregnancy care (every ABO reading and the FUT2 caveat say so). Subtypes (A2, weak
    alleles), hybrid alleles, O alleles without c.261delG and the Rh group cannot be seen.
  - After any panel edit `genomemo traits validate` must pass (REF vs FASTA, rsID vs stored allele;
    palindromic sites are listed for a hand check). The GRCh38 reference allele is sometimes
    the "variant" one (ADH1B rs1229984, APOA5 rs662799, TAS2R38), so readings are keyed by what
    the allele means, never "same as reference = typical".
  - Panel text is written from primary papers, nothing from OwnGenome or SNPedia. Each entry
    carries an evidence grade (strong | moderate | limited, defined in the file). OR5A1's
    direction is an inference and says so.
- `csq_all`: like `csq`, but on every protein-coding transcript, kept only where a transcript is
  coding-affected (`is_canonical`, `is_mane_select`, exon and CDS position, distance to the last
  exon junction). `gene_dosage` (ClinGen haploinsufficiency / triplosensitivity scores) and
  `gene_constraint` (gnomAD v4.1 LOEUF, pLI, missense Z).
- `hard_to_map` (`genomemo ingest regions`; GIAB genome stratifications v3.6): `chrom, start_pos, end_pos, kind`,
  where short reads cannot be placed with certainty: `segdup` (segmental duplication), `nonunique_100` (100-base
  windows that match another place with up to 2 mismatches and 1 indel), `nonunique_250` (250-base windows that
  match exactly). It describes GRCh38, not a person's own copy number. Only the leads use it (next bullet); the
  per-site rule for genes with a near-identical copy stays `genotype.PARALOG_REGIONS`.
- `tandem_repeats` (same command and release; GIAB's AllTandemRepeatsandHomopolymers_slop5): `chrom, start_pos,
  end_pos`, 252 Mb of tandem repeats and homopolymers with 5 bases either side. A separate table, not a kind of
  `hard_to_map`: it says what an insertion or deletion inside it is likely to be, not whether reads can be placed.
  Only the in-frame leads read it. An install made before 2026-12-09 gets it from `genomemo fetch giab_strat`
  (only the missing file is downloaded) and `genomemo ingest regions`; `genomemo setup` does both.
- `sv` (per sample; `genomemo ingest sv <id>`), with `cnv_ref_segments`, `sv_genes`, `sv_regions` and the reference tables
  `clingen_regions` and `sv_popfreq` (`genomemo ingest sv-reference`): structural variants and copy-number changes as the
  provider's own files report them (a breakpoint caller from 50 bases, a depth caller from 10 kb). Import and
  annotation only: no row here is a finding (a healthy person carries about 13,000 confident events, about 50 in
  coding sequence). Which of them are worth a look is `sv_leads` (next bullet).
  - Count rows with `is_representative` only: an event both callers report is two rows that name each other (`support`
    both_callers | breakpoints_only | depth_only).
  - `confident` (reasons in `not_confident[]`): passed the callers' filters, and a deletion or duplication of 10 kb or
    more needs both callers. A rare large event only one caller reports is mostly wrong. Deletions of 50 to 299 bases
    are the noisiest, in whether they are real and in their zygosity.
  - `gnomad_match` / `kg_match` matched | no_match | not_assessed. `no_match` is not rare: a person has about 3,200
    confident events matched in neither set. A frequency is written only for a matched site, never 0.
  - Absence is not a result: short reads find about half of the real deletions and fewer insertions, so no row never
    means "no structural variant". A `cnv_ref_segments` row is "no copy change of 10 kb or more seen", never "no deletion".
  - The read modules stay the answer for their genes (CYP2A6, GSTM1, GSTT1, UGT2B17, CYP2D6, SMN1, GBA1, alpha-globin):
    the files see the two-gene alpha-globin deletions but almost none of the single-gene ones and no triplication.
  - `sv_genes` (event x gene, `hit` whole_gene | coding | utr | exonic | intronic, `frame` only where it can be told)
    and `sv_regions` (event x ClinGen region): join to `sv` and filter on `confident` first, since one artefact of
    several megabases gives hundreds of rows. A gene hit is a fact about coordinates, not a finding.
  - Rules, validation (long-read assemblies, a trio, the read modules, two population sets) and cost are in the
    docstring of `ingest/sv.py`: quote the numbers from there. Checked on DRAGEN 4.2.7 files of cell-line DNA only
    (somatic events, flag `ig_tr_locus`); no real carrier of a pathogenic structural variant was in any data.
- `sv_leads` (per sample; `genomemo candidates sv <id>`, in the pipeline after `candidates run` when SV files are
  registered): the imported events read against disease genes and ClinGen regions. One row per event: `gene` is the
  one with the strongest reading, `genes[]` every disease gene, `gene_calls[]` each gene's own reading; `tier`
  lead | look | carrier | weak, `pattern`, `mechanism`, `reasons[]`, `not_assessed[]`.
  - Read: representative, `confident` deletions, duplications and insertions of 300 bases or more with a known
    length, over coding sequence or over 70% of a scored ClinGen region, at 5% or less in both population sets.
    Never read: shorter events, breakends, inversions, immunoglobulin and T-cell receptor loci, a duplication of
    part of a gene, a duplication of a gene without ClinGen triplosensitivity.
  - The `sources` row `sv_leads_<id>` counts every event at the rule that set it aside (`details.excluded`). No such
    row = not run. A run without a lead is "nothing found in what was assessed", with stage 1's detection rates.
  - Genes a read module answers (CYP2A6, GSTM1, GSTT1, UGT2B17, CYP2D6, SMN1, SMN2, GBA1, HBA1, HBA2) stay that
    module's: an event over them is not a row, or carries a pointer reason when it also covers another disease gene.
  - One deleted copy follows the small-variant leads (`candidates.lof_mechanism`: ClinGen HI 3 lead, HI 2 or low
    LOEUF look). One copy of a recessive gene is carrier; both copies, or a man's only copy, is the strongest reading.
    Frequency lines: 1e-4 for the one-copy dominant readings, 5% for the recessive ones (the two-gene alpha-globin
    deletion is at 1.4-1.9% in East Asians).
  - A deleted copy plus a small variant of `candidates` or `findings` in the same recessive gene is
    `two_hits_phase_unknown`, never compound heterozygous. When that variant lies inside the deleted stretch and the
    VCF writes it homozygous, it can only sit on the copy that is left (`second_hit_inside_deletion`,
    `inside_deletion`): the report says so, at the row's tier. `genotype_sites` still reads it as homozygous.
  - Matched in neither population set is not rare (`not_in_population_sets`); a breakpoint-only event loses a level.
  - Every row is 仅是线索. In 91 public genomes nobody got tier lead. The dominant, duplication, region, insertion
    and second-hit readings never met a true positive or a real row: synthetic tests only. Rules and validation are
    in the docstring of `sv_leads.py`: quote the numbers from there.
- `candidates` (per sample): output of `genomemo candidates run <id>`; run after `genomemo screen`. Rare,
  predicted-damaging alleles (loss of function, or missense that AlphaMissense calls likely
  pathogenic), and rare changes of the protein's length that keep the reading frame (`kind` inframe, below), in a
  GenCC disease gene that ClinVar does not already settle. `tier` is lead | look |
  carrier | check | weak; `kind`, `pattern`, `mechanism`, `reasons[]` say why. Nothing here is an
  ACMG classification: every row is a lead, and the report words it as 仅是线索. Rules (frequency
  cut-offs, mechanism by ClinGen dosage then LOEUF, demotions for NMD escape, late truncation,
  minor transcripts, and an allele inside a `hard_to_map` stretch: reason `hard_to_map:<kinds>`, one level off,
  measured in the docstring: about two in three rare trusted alleles there are artefacts of read placement, which
  neither the quality rule nor a trio catches) live in the docstring of `candidates.py`; change them there with a test in
  `tests/test_candidates.py`. Not assessed: in-frame changes that replace bases and change the length at once
  ("delins", counted in `details.inframe`), deep intronic variants, regulatory variants other than the one class
  `kind` uorf reads (below),
  splicing beyond what `splice_pred` reads (next bullet; all of it beyond the two bases at each exon end when that
  table is missing), and chrM (no frequency data; see `mito`).
  - `kind` inframe: an in-frame deletion or insertion, or a stop loss, on any coding transcript (`csq_all`); an allele
    that is already a loss-of-function, missense or splice row keeps that kind. No predictor is used, so the row is
    capped at tier look and loses a level for each of: inside a `tandem_repeats` stretch (`inframe_repeat`;
    `inframe_repeat_unknown` when the table is missing), the last exon or the first 10% of the protein
    (`inframe_terminal`), an insertion (`inframe_insertion`), minor transcripts only. A stop loss takes neither the
    repeat nor the position rule. Rows carry `inframe_change`, `inframe_aa`, `in_tandem_repeat`.
  - The demotions were measured on ClinVar's two-star in-frame records (in a repeat stretch, at the ends of the protein
    or adding amino acids: mostly benign there), which are biased towards common repeat-length changes; the docstring
    says so. Six genomes gave 1 to 6 in-frame rows a person, none at look or lead. Every row is 仅是线索 and says the
    protein's length changes, never that the change is harmful. No genome here has a functional test of one.
  - `kind` uorf (since 2026-12-10; classifier in `utr5.py`): an allele wholly inside the 5' UTR of a disease gene's
    canonical transcript, on one exon, that creates an upstream ATG, or changes or bypasses the stop of an existing
    upstream reading frame, so that a start with a strong or moderate Kozak context (-3 A or G, +4 G) reads into the
    coding sequence, out of frame or in frame (Whiffin et al. 2020, PMID 32461616). An allele that is already a row of
    another kind keeps that kind. Capped at tier look, never lead, and one level off for each of: in frame with the
    coding sequence (`uorf_n_terminal_extension`), a UTR that already holds such a start (`uorf_existing_oorf`), one
    copy in a recessive gene (`uorf_carrier_only`: weak). Set aside and counted in the run's `details.uorf`: a new
    reading frame that stops inside the UTR, a weak or unreadable Kozak, an ATG inside a frame already open. Rows carry
    `uorf_effect`, `uorf_kozak`, `uorf_distance`; `details.uorf.assessed` false (an older run, or gene models, FASTA or
    samtools missing) means the class was not assessed.
  - Measured before the build: in ClinVar the class holds 14% of the P/LP alleles of these UTRs against 1.2% of the
    rare benign ones, a comparison that is partly circular; six genomes carried no rare allele of the class, and about
    one genome in ten is expected to get a row, nearly always weak (numbers in the docstrings of `utr5.py` and
    `candidates.py`: quote them from there). Every row is 仅是线索 and says that ribosomes may start there and that in
    some genes such a start lowers the amount of normal protein, never that the change is harmful or that it lowers
    the protein. Not assessed: other transcripts' 5' UTRs (about one in five of the paper's known examples lie there),
    the loss of an upstream start, a change of the bases around an existing start, promoters, 3' UTRs and every other
    regulatory variant. No genome here has a functional test.
- `splice_pred` (`genomemo ingest splice`; sample-independent, one row per allele and canonical transcript): SpliceAI
  1.3.1 run locally (raw scores, window 50) on the alleles some sample carries in a disease gene at 1% or less.
  - Scope: scored and read are `region` donor_region, acceptor_region, intron_near (intronic, up to 50 bases from an
    exon) and exon (coding bases). Never scored, never assessed: intron_far, exon_noncoding (UTRs), single_exon,
    outside_transcript. The canonical +-1, 2 stay with the loss-of-function rule. Readers filter with
    `ingest.splice.scope_sql`.
  - Deep intronic alleles (intron_far) were measured on 2026-12-09 and stay out: scoring them would add 28 to 47
    flagged alleles a person, of which fewer than one in a thousand is a known pathogenic allele (numbers in the
    docstring of `ingest/splice.py`). They remain "not assessed", never "no effect". For a question about one gene
    they can be scored by hand with the settings given there; the answer is 仅是线索 and needs an RNA test.
  - `status` scored | not_scored (`not_scored_reason`). No row and not_scored are "not assessed"; a score below 0.2 is
    "no predicted effect", never "splicing is normal": against laboratory splicing assays it found 74% of the real
    changes in scope in one collection and 38% in another, and 41% of those inside an exon away from the boundary.
  - The clinical screen reads it as a note only (`findings`, "Splice note"): it never moves a ClinVar row.
  - The leads read it as `kind` splice: `ds_max` of 0.2 or more (the ClinGen SVI cut-off), capped at tier look, an
    insertion or deletion one level lower (`splice_indel`, precautionary). An allele that is already a loss-of-function
    or missense row keeps that kind. `candidates` rows carry `splice_score`, `splice_change`, `splice_region`; the
    run's `details.splice` says whether it was assessed and counts every rare allele by where it falls
    (`n_in_scope`, `not_assessed_by_region`).
  - A healthy person has 10 to 18 such predictions at 1% or less (six genomes); most flagged alleles are expected to
    be benign. Every splice row is 仅是线索, and only an RNA test or a clinical laboratory can confirm it.
  - Rules, validation (laboratory splicing assays of two papers, ClinVar, six genomes) and cost are in the docstrings
    of `ingest/splice.py` and `candidates.py`: quote the numbers from there. No genome here has an RNA test.
- `carrier_screen` (one row per sample and gene; `genomemo carrier run <id>`, last analysis step of the pipeline): carrier
  status for the 113 genes of `panels/carrier_screening.yaml`, the ACMG Tier 3 list (Gregg et al. 2021, PMID 34285390:
  97 autosomal recessive, 16 X-linked; read from the PubMed Central full text, twice, by two routes that agree).
  - It decides nothing the other tables have not: it reads `findings`, `smn`, `hba`, `gba1`, `cyp21a2`, `repeats`, `exon_copies` and the leads, and
    adds per gene how much could be assessed. `status` carrier | see_findings | unclear | none_found | not_assessable,
    with `pattern`, `basis`, `confidence`, `reasons[]`, `evidence[]`, `not_seen[]`, the coverage columns and `sensitive`.
  - `see_findings` is every pattern that may affect the person (both copies, two variants with phase unknown, a man's one
    X-linked copy, a dominant reading): it is worded on the clinical pages and never re-worded here. `unclear` is
    something seen that is neither carrier nor nothing (a low-quality call, a call next to a near-identical copy, an
    X-linked call with no registered sex, a repeat allele that could not be sized, a deletion of whole exons, a
    CYP21A2 carrier pattern read from the reads, a P/LP call in the stretch of RPGR that short reads misread).
  - `none_found` needs at least half the canonical coding bases callable and shows how many ClinVar P/LP sites could be
    assessed (`plp2_*` two stars and up, `plp_*` all). Word it "nothing found in what could be assessed", never "not a
    carrier", 比较确定 at most. No residual-risk number: the project holds no sourced detection rates.
  - SMN1, HBA1 / HBA2, GBA1, CYP21A2, FMR1, FXN and AFF2 take their status from the read modules; without that step they are
    not_assessable, never a negative (a `repeats` run made before a locus joined the panel: reason
    `locus_not_in_run`). FXN and AFF2 read the repeat from that step and small variants from the VCF. A woman's heterozygous X-linked P/LP allele is
    carrier here while the screen keeps it as a health item; the card says both.
  - CYP21A2 (`cyp21a2`, since 2026-12-09) never becomes `carrier` from its module: none_seen is none_found (pattern
    cyp21a2_none_seen, with what the method cannot see), a carrier pattern is `unclear` and 仅是线索
    (cyp21a2_carrier_pattern; cyp21a2_no_intact_copy with reason `may_affect_person`), cannot_tell is not_assessable
    (module_cannot_tell). A VCF P/LP call in the gene stays `unclear` whether or not the module ran. A row written
    before the module existed has pattern no_caller: run the step and the screen again.
  - Leads (`candidates`, `sv_leads`) and disputed ClinVar records are notes on a gene, never a status, with one
    exception: a deletion of whole exons.
  - Whole-exon deletions (since 2026-12-09) make a gene `unclear`, pattern `exon_deletion_seen`, 仅是线索, from two
    routes: a confident deletion in `exon_copies`, or an `sv_leads` deletion of tier lead, look or carrier that removes
    at least one whole coding exon. Reasons say which (`exon_deletion_depth`, `exon_deletion_sv`, `both_routes_agree`,
    `depth_saw_two_copies` when depth read those exons and saw nothing), and `may_affect_person` when no copy is left.
    With a carrier result in the same gene the pattern is `exon_deletion_and_variant` (phase unknown). Weak events and
    every duplication are notes. Worded "if real, this is how a carrier looks; confirm by MLPA or qPCR", never
    "carrier".
  - Every row carries `exon_status` (called | low_confidence | no_call | not_run | not_read for the five genes
    outside the step), `exons_read`, `exons_total`, `exon_reasons`, `exon_events[]`. `none_found` then also means
    "no copy change seen in the exons read"; not_run and no_call are not a negative.
  - F8 and RPGR (since 2026-12-10) each carry a sentence of their own in `not_seen`, with sourced numbers
    (`carrier.GENE_NOT_SEEN`, wording in `carrier_plain.NOT_SEEN_ZH`). Both were measured before deciding against a
    caller: no public genome with reads carries either kind of variant, so no method could be validated.
    - F8: the intron 22 and intron 1 inversions (about 45% of families with severe haemophilia A, PMID 8275087; 167
      and 10 of 374 Chinese patients with severe disease, PMID 33245802) arise between repeats of about 9.5 kb and
      1 kb that no read pair spans, and change no copy number: short reads do not show them. `none_found` for F8 is
      therefore 仅是线索 whatever the coverage (reason `main_cause_not_seen`), and the note says so.
    - RPGR: the middle of exon ORF15 never counts as callable (`MISREAD_REGIONS`), which leaves at most 63% of the
      coding bases, so `none_found` is coverage_level partial and 仅是线索. A P/LP call inside the stretch is
      `unclear`, pattern `misread_stretch_call`. The clinical screen sets the same call aside (tier check, next rule).
    - Confirmation: long-range PCR, inverse PCR or long reads for the F8 inversions; a dedicated ORF15 test for RPGR.
      Numbers and sources are in the docstring of `carrier.py`: quote them from there.
  - FMR1 is `sensitive` once `repeats` ran: hidden on the page until the reader chooses, outside every count, withheld
    by the tool unless FMR1 is asked for by name (a status filter never lists it). The GBA1 Parkinson's statement is no
    part of this view.
  - The paper's own carrier-frequency column is shown as the paper's (highest gnomAD population, not East Asian), never
    as the reader's chance. The list was drawn up for the United States, not for Chinese populations; the page says so.
  - Rules are in the docstring of `carrier.py`, wording in `carrier_plain.py`, tests in `tests/test_carrier.py`. No
    local sample carries a P/LP allele in a list gene: the carrier path was checked on synthetic rows and on the read
    modules' validation data only. Not a clinical carrier screen.
- `ancestry` (per sample), with the reference `ancestry_sites`, `ancestry_ref`, `ancestry_model`
  and the genotype matrix in `data/lake/_ancestry/` (built by `genomemo ancestry build`: about 7.5 min,
  2.3 GB RAM, plink2 needs `--memory` 6500 or more; `run` takes under a minute).
  - Three answers, in falling order of certainty: continental mixture (1000 Genomes
    superpopulations); the nearest of five East Asian reference groups (CHB, CHS, CDX, JPT, KHV)
    with a PCA position; a north-south position among Han Chinese against the WBBC regional
    frequencies (marks: north, central, south, Lingnan).
  - Only sites whose genotype is known count (`genotype_sites_from`, the bulk form of
    `genotype_sites`), and the reference people are re-scored on exactly those sites, so missing
    sites cannot shift a sample. `status` is ok | too_few_sites | no_callable.
  - The panel (262,777 sites) is sample-independent and was never chosen by regional difference.
    Validation numbers are stored in the `sources` row `ancestry_ref` (`details`) and shown on
    the page: quote them from there.
  - Reference people: the 1000 Genomes founders (no parent in the pedigree file) less one of each pair of close
    relatives that the pedigree file does not record. Close is a KING-robust kinship above 0.0442 (third degree,
    first cousins, or closer), looked for within each continental group; the person with the most such relatives
    leaves first, ties by id (`find_relatives` in `ancestry/panel.py`). 49 of 2,583 founders leave; of the 512
    East Asians 12 do, which leaves 500. `ancestry_ref` keeps a row for every East Asian founder (`in_reference`,
    `exclusion`, `relatives`, `kinship_max`), so every reader filters on `in_reference`. Counts per population are
    in the `sources` row `ancestry_ref` (`details.relatives`): quote them from there. A reference built before
    this rule is refused with a message to rebuild, and `prs build` must follow an `ancestry build`.
  - Wording rule: never name a province. Public data supports a position on a north-south
    gradient, not a place. A group missing from the reference cannot be recognised; say so.
    Haplogroups are a separate table (next bullet), not part of this result.
  - WBBC-derived numbers stay under `data/`: none in code, tests, fixtures, docs or screenshots
    that are published (WBBC grants no redistribution; see DATA_SOURCES.md).
- `ancestry_group_match` (per sample; `genomemo ancestry groups <id>`), with the reference `ancestry_groups` (one row per
  reference group: `cluster`, `region`, `project`, `n_people`, its hold-out shares), `ancestry_group_ref` (one row per
  person of the callset: `in_reference`, `exclusion`) and the group sums in `data/lake/_ancestry_groups/`: a fourth,
  optional answer of the ancestry module. Which of 78 reference groups of gnomAD's HGDP + 1000 Genomes callset the
  genome is closest to (24 of them East Asian, among them the 14 minority groups of China that the HGDP sampled).
  - Built by `genomemo ancestry build-groups` on the ancestry panel's sites: the genotypes are read over HTTPS at those
    sites only (266 MB, about 10 minutes, kept under `data/sources/hgdp_1kgp/`), then about 4 minutes and 2.5 GB RAM;
    `groups` takes about 40 seconds and 1.3 GB a sample. It needs the ancestry reference and never rewrites it: the
    `ancestry` row, the Han cline and the score reference stay as they are. Not part of `setup --ancestry`; the
    pipeline runs it after `ancestry run` once the reference exists and skips it with a message otherwise.
  - Only a cluster is ever reported. Groups that the hold-out placement confuses are merged (78 groups in 49
    clusters; the East Asian ones in 14), and `cluster` / `groups_in_cluster` are what the page, the report and the
    tool show. The single nearest `group` stays in the table and is never shown or said: held out, a single group is
    right 74% of the time (61% in East Asia).
  - `status` ok | unclear (the two nearest clusters are closer than `margin_min`) | too_few_sites | no_callable. Only
    ok names a cluster; the rest are 无法判断. No row means not run and no reference means not built: neither is a result.
  - Wording rule: "closest to these reference people". Never an ethnicity, a nationality, a place of family origin
    or a share of ancestry. A group missing from the reference cannot be recognised and nothing in the result shows
    it (the data hold no Korean, Tibetan, Zhuang, Hui or Manchu group, among others): say so. 比较确定 at most;
    仅是线索 when the top continental share is below 0.9 or unknown (`report.groups_plain`).
  - Validation: the hold-out shares are optimistic, because the same people chose the clusters and the margin. The
    test that shares nothing with the reference is `known_answer` (an HGDP-only reference, with the 1000 Genomes
    populations of the same name placed in it). It is stored, with the Fst between the two projects' samples of one
    population, in the `sources` row `ancestry_groups` (`details.known_answer`, `details.fst`) and shown on the page:
    quote it first, and the checks that were measured once from the docstring of `ancestry/groups.py`. Nobody's
    self-reported group was available as truth.
  - Reference people: children in the pedigree, close relatives (the ancestry module's `find_relatives` rule),
    contaminated samples and groups of fewer than 6 people leave; 3,374 of 4,091 stay. The callset's own related flag
    is stored and not acted on (why is in the docstring). Who left and who was placed where is per-person data: it
    stays under `data/`, aggregate counts only anywhere else. gnomAD's terms: no attempt to re-identify participants;
    nothing downloaded from the callset is redistributed.
- `haplogroups` (one row per sample and line, `genomemo ancestry haplogroups <id>`): `line` maternal (mitochondrial
  DNA; Haplogrep 3 on PhyloTree 17 FU 1.3, from `calls` + `callable`) | paternal (Y chromosome; Yleaf on YFull
  v14.01, from the reads when there is a CRAM, else from the VCF through `genotype_sites_from`). It needs neither
  the ancestry reference nor plink2.
  - `status`: called | low_confidence (with `reasons[]`) | no_call | no_data (nothing on that chromosome: the GIAB
    samples) | not_applicable (paternal line of a woman) | sex_unknown | not_run (tool not installed). Only the
    first two carry a haplogroup; the rest are never a negative.
  - Absence is not a result here either: a chrM position that is mixed (10-95% of reads), filtered or outside the
    callable regions is handed to Haplogrep as unknown; a Y marker counts only with 5 or more reads of which 90%
    agree (reads), or a confident call / callable reference (VCF).
  - `haplogroup` is the tree's own name; for the Y, YFull's marker form (R-L21 style; `marker_form` adds a marker
    to a backbone branch). The paternal call stops at the deepest branch with at least two supporting positions;
    what Yleaf gives beyond that is `deeper_branch`, a hint. `path`, `depth`, `subclades_below`, `tool`,
    `tool_version` and `tree` are in every row: quote a name with its tree and version.
  - Wording rule: one line of ancestors out of thousands. Never ethnicity, a share of ancestry, a place of origin
    or a health fact, and no statement of how common a haplogroup is (the project holds no such number). A called
    row is a tool's inference with no laboratory check: 比较确定 at most; low_confidence is 仅是线索.
  - From a VCF a two-person mixture is invisible; only the reads input can flag it. Rules and validation (published
    calls, families, two aligners, mixtures) are in the docstring of `ancestry/haplogroups.py`: quote the numbers
    from there. Not covered: Y deletions, Y-STRs. Heteroplasmy and mitochondrial disease variants are in `mito`.
- `prs` (per sample), with the reference `prs_scores`, `prs_sites`, `prs_weights` and the genotypes in
  `data/lake/_prs/` (`genomemo prs build`: about 2 min and 2.5 GB RAM; `run` takes 3 to 4 min and 1.9 GB).
  - Scores are PGS Catalog files harmonised to GRCh38, listed in `panels/prs.yaml` (18 scores, shown in the groups
    cardiometabolic, cancer and other, plus height as the pipeline check) with their East
    Asian performance metric (PPM id) and an evidence grade. Choice rules are in the file: developed or evaluated
    in East Asians, one per condition, no behaviour, cognition or psychiatric traits, and licence terms that allow
    personal use (read from the header or metadata; research-only scores are left out). `genomemo prs validate` checks
    every number against the downloaded metadata.
  - A new score needs grade strong or moderate and at least 75% of its weight matched on the reference. Adult-onset
    neurodegeneration (Alzheimer's disease and the like) is not added without the owner's decision. What was
    considered and left out, with the reason, is in ROADMAP.md.
  - A score of something a routine check measures (`measurement_zh`: blood pressure, body weight, blood lipids, bone
    density) says in every reading that the measured value is the answer, the score only an inherited tendency, and
    a low score no reason to skip the measurement. `evaluation.caveat_zh` is a sentence shown right after the effect
    size when the study's design makes its number read too large (hypertension: controls below 120/80 only; LDL
    cholesterol: the R2 is that of the score together with age and sex).
  - A quantitative score other than the check (LDL cholesterol) is a score of the trait's level: it carries no
    disease framing, says that a higher score points to a higher value, and gives an R2 (share of the differences
    explained), never a risk.
  - SNVs on autosomes only, matched to 1000 Genomes by (chrom, pos, ref, alt). A palindromic SNP is kept only when
    the file gives an Asian frequency that agrees with the reference on the minor allele (both MAF <= 0.4). A row
    whose other allele the file leaves open between several bases takes it from the one 1000 Genomes record at the
    position, on the plus strand only (measured in the docstring of `prs/model.py`); a file that gives no other
    allele at all is not matched.
  - The sample is scored on genotype-known sites only (`genotype_sites_from`, confident calls and callable
    reference), and the reference people on exactly those sites. Below 75% of a score's absolute weight the status
    is `too_few_sites` and no number is given.
  - Placement: among the 500 East Asian reference people of the ancestry module, after regressing the scores on
    ancestry PC1/PC2. Two is a measured choice, not a storage limit: by two held-out tests of different design,
    run before and after the relatives were taken out, more components never predicted a held-out person's score
    better, and what is left between the five reference groups (adjusted range 0.09-0.36 SD) is the size chance
    gives with about 100 people per group. Both tests covered the first eight scores; the ten added later went
    through the comparison with chance only (adjusted range 0.06-0.39 SD over all 18; one, the seven-site stomach
    cancer score, lies just above the 95th percentile of chance, which is what chance gives among 18). The build
    stores that chance level beside the observed range
    (`pop_mean_range_chance`, `pop_mean_range_p_adjusted` in the `sources` row `prs_ref`): quote both from there,
    and the test numbers from the docstring of `prs/model.py`.
  - Wording for the reference people: "no close relatives among them" (first cousins or closer, by the genomes),
    never plainly "unrelated": more distant relationships are not checked, and one pair sits just under the
    cut-off. No principal component follows a family any more: components 3 and 4 are linkage blocks, 5 is one
    further ancestry axis (Dai against Kinh) that did not improve the placement.
  - `status`: ok | too_few_sites | reference_mismatch (ancestry missing, not ok, or East Asian share < 0.8) |
    not_applicable (other sex) | sex_unknown | no_callable.
  - Every placed score is 仅是线索, outside the report's counts and top list. No absolute risk without a cited
    baseline; a clearly low disease score says it is no reason to skip routine screening.
  - Validation numbers (plink2 exactness, population means before and after adjustment) are in the `sources` row
    `prs_ref` and on the page: quote them from there.
- `sources`: provenance of everything ingested. Cite versions from here.

Macro `chrom_rank(chrom)` gives karyotype order for `ORDER BY`.

## Web UI (`web/`)

Vite + React + TypeScript, plain CSS. No CDN, fonts or analytics; external links (ClinVar,
dbSNP, gnomAD, PubMed) are followed only when clicked. The browser talks only to 127.0.0.1.
Every page is offline except 提问 (chat), whose backend calls the Claude API.

```
cd web && npm install && npm run build   build to web/dist, served by `uv run genomemo serve`
npm run dev                              http://127.0.0.1:5173, proxies /api to :8765
npm run shots                            headless Chrome over every page; fails on console errors,
                                         outbound requests or unexpected API errors
npm run demo-shots                       README images into docs/screenshots/, from a public GIAB sample only
                                         (`-- --lang en` writes the English set to docs/screenshots/en/)
npm run chat-e2e                         real browser test of the chat page. Spends money (two
                                         questions + one note, about 0.3 USD); test samples only
```

- All data comes from the API at runtime; never put genotypes in `web/` source.
  `web/screenshots/` holds rendered genotypes: git-ignored, never commit it. The one exception is the README's
  demo images in `docs/screenshots/`, made by `npm run demo-shots`: a public GIAB sample only (the script refuses
  any other), no picture that shows WBBC or PharmGKB guideline text (the script checks), and a person looks at
  every image before it is committed.
- Labels and the translation of API enums and `screen.py` reason strings live in
  `web/src/lib/labels.ts`, in both languages (next section). A new tier, status, pattern or reason wording needs
  an entry there (unknown values fall back to the English original).
- Unknown / not callable is drawn hatched + dashed + "?"; hom_ref solid + "=". Green never means
  "all clear". An empty result reads "nothing found in what could be assessed", never "healthy".
- Pages: 报告 `/`, 临床发现 (with 携带者筛查 at `#carrier` and 线粒体 DNA at `#mito`), 罕见变异线索 `/leads` (with 大片段变化 at `#sv`), 用药, 性状, 祖源 `/ancestry` (with 更广的参考人群 at `#anc-groups` and 母系和父系), 多基因评分 `/prs`, 基因 and 位点 lookups,
  数据概况, 已回答的问题, 提问.
- Charts (祖源) are plain SVG and follow one set of rules: the form is chosen before colour;
  series colours are the validated tokens `--seg-1`, `--seg-2`, `--seg-5` and a group keeps its
  colour and shape everywhere; the sample is drawn in the text ink; every figure has a legend,
  a hover layer and a table with the same numbers; no dual axes. Check light, dark and 720 px.
- Restart `genomemo serve` after the first build (web/dist is mounted at start-up).
- The API refuses requests whose Host header is not this machine (DNS-rebinding guard;
  `GENOMEMO_ALLOWED_HOSTS` adds names), and the chat endpoints refuse cross-site Origins.

## Two languages (Chinese and English)

Everything a reader sees exists in Chinese and in English: pages, the report, the panels, the stored trait text.
Chinese is the source; the English says the same thing with the same numbers and the same caution, and where the two
differ the Chinese is right. The English was written and read against the Chinese by the assistant, pair by pair; no
translator or clinician has reviewed it, and the README says so. A new text is never pasted from a translation
tool unread.

- Backend: `T("中文", "English")` from `genomemo.i18n`, both versions side by side where the text is used. The
  language is set per request by `LangMiddleware` (header `X-Genomemo-Lang`, then `?lang=`; default `GENOMEMO_LANG`,
  else zh). A module-level table holds `(zh, en)` pairs and is resolved with `T(*TABLE[key])` when used, never at
  import. `plural(n, one, many)` for English counts; `keep(...)` marks a text that is deliberately the same in
  both languages (a regex class, a prompt written for the model).
- Frontend: `t("中文", "English")` from `web/src/lib/i18n.ts`. The language is fixed for a page load (the stored
  choice, then `?lang=`, then the browser's language); the header button stores the choice and reloads, and every
  API request carries it.
- Panels: the Chinese file is the panel. `panels/en/<name>.yaml` holds only the English text and is laid over it by
  `i18n.localise`. It can change words and nothing else: only the counterpart of a Chinese text is taken, so a
  position, an allele, a grade or a flag always comes from the Chinese file. Lists of mappings match through `id`,
  `symbol` or `key`, never by position. A text the English file lacks stays Chinese.
- Stored text: `traits` keeps each reader-facing text column twice (the Chinese in the usual column, the English in
  `<name>_en`); readers go through `genomemo.traits.localise_rows`. `prs_scores.panel_json_en` holds the English panel
  entry. Other tables store codes, and the wording is made when the page is built.
- What the model is given does not vary with the language: the tool definitions, `tools.INSTRUCTIONS` and the chat
  system prompt are byte-identical in both (a test checks it), and the model answers in the language the person
  writes in. Notebook entries, sample labels and quoted guideline text are not translated.
- Checks, all of which must be at zero: `uv run python -m genomemo.i18n <file.py | panels/x.yaml>` and
  `cd web && npm run i18n-check`. They flag Chinese outside `T()` / `t()`, Chinese on the English side, an empty
  English text, and a pair whose digits or `[[key|` glossary keys differ ("16 万" and "160,000" count as the same
  number). `tests/test_i18n.py` runs them on every module and every panel (a panel with no Chinese text, such as
  `repeats.yaml`, needs no English file); a text change in one language needs the same change in the other, in the
  same commit.
- Wording that both languages share: a level is named by its page label, never "tier"; 可评估区域 is "callable
  regions"; 无法判断 is "cannot tell"; the confidence labels are certain / fairly certain / a hint only / cannot tell.
  English condition names are in sentence case; a drug is shown by its English name only.

## Plain-language report (`report.py`, page `/`)

The landing page, written for a reader with no genetics background (owner's request,
2026-12-05: the detailed pages had too much jargon). `build_report` composes it from
`findings`, `pgx_*`, `traits`, `candidates`, `ancestry`, `callable` and `sources` by fixed
rules: no LLM, offline, the same every time, printable for a doctor.

- Each item says what it means for the reader first, then how sure. Confidence is the lower of
  how the genotype is known and how strong the evidence is, shown as 确定 / 比较确定 / 仅是线索.
  无法判断 is counted separately and never worded as a negative. A star-allele call, and a CYP2D6 or HLA
  call made from the reads, is at most
  比较确定; an incomplete or phase-assumed one is 仅是线索. A module that has not run reads
  "not run", never "nothing found".
- Carrier checks made from the reads (`smn`, `hba`) sit in the carrier section: a carrier result is an item,
  比较确定 at most; a clear result is listed as checked, with what it does not rule out, and is not counted;
  a no_call is 无法判断, never "two copies" or "four genes". Alpha-thalassaemia is worded by chromosome
  (a chromosome missing both genes first), not by gene count. GBA1 (`gba1`) gives the Gaucher result the same
  way (two phased alleles are a health item that asks for confirmation; two unphased ones say that carrier and
  affected cannot be told apart), and, when any variant was called, a second item `reads:gba1_pd` with the
  Parkinson's statement: `sensitive`, in the health section, hidden until the reader chooses to see it, kept out
  of the counts and the top list, with the odds ratios and the 10-30% cumulative risk by about age 80 next to
  "most carriers never develop it" and "nothing to do about it". The carrier item itself does not mention it.
- CYP21A2 (`cyp21a2`, item `reads:cyp21a2`) follows its own rule. Nothing seen is listed as checked, 比较确定 at
  most, with the three things the method cannot see, and is not counted. A carrier pattern is an item of the carrier
  section and a no-intact-copy pattern an item of the health section: both 仅是线索 whatever the row's status,
  counted as hints, never in the top list, each with the validation numbers and the clinical test that confirms it.
  `cannot_tell` and no_call are 无法判断. A variant's class (classic, non-classic) is said as a fact about the
  variant, next to "this is not a statement about you".
- Repeat expansions (`repeats`) are a block at the end of the health section (`report["repeats"]`): a locus read as
  normal is listed as "no expansion seen" with what that does not rule out; anything else is an item and 仅是线索
  (finding | unclear | info | unknown), an unsized allele is "at least N" and never a number, an intermediate allele is
  information. A sensitive locus is hidden by default whatever its result, clear ones included, and is outside the
  counts whether shown or not; only a non-sensitive full-range finding can enter the top list, and one expanded
  allele of a recessive locus is worded as possible carrier status. Not run: absent, named in the blind spots.
- The four whole-gene deletions (`gene_copies`) are a block at the end of the drug section (`report["gene_copies"]`):
  information, never counted and never in the top list; no sentence calls a deletion a disease; a called copy number
  is 比较确定 at most, low_confidence 仅是线索, no_call 无法判断. A frequency names where it was counted, a disease
  association carries its effect size, populations and PMIDs and says it does not predict one person. Drug names in
  that block stay in English. Not run: absent from the page, named in the blind spots and next steps.
- Mitochondrial DNA (`mito`, worded by `report.mito_checks` for the report and the 临床发现 page) sits in the
  health section: a disease variant is an item (确定 only when nearly every copy carries it and ClinVar has two
  stars; a variant in part of the copies is 比较确定 at most and says the share neither confirms nor excludes
  disease); "no disease variant found" is listed as checked and not counted; mixed positions without a disease
  record are information, not counted; chrM that cannot be read is 无法判断. Nothing on chrM is worded as one or
  two copies, dominant, recessive or carrier. MT-RNR1 read from the chrM calls is 比较确定 at most.
- PharmCAT default phenotypes are not findings; only guideline rows make a drug item
  prominent; guideline text is quoted in the original English.
- Curated wording lives in `panels/plain_language.yaml` (glossary, what each pharmacogene does,
  phenotype wording, Chinese drug names) and holds no genotype. Backend strings mark glossary
  terms as `[[key|text]]`; the page turns them into hover explanations (`Term.tsx`).
- Chinese drug names carry only names confirmed in NMPA documents (the source is noted beside
  the entry); a drug with no confirmed name shows in English. Do not add a name from memory.
- What a pharmacogene phenotype means is written from the guideline text PharmCAT ships (CPIC,
  DPWG, FDA label). Where the sources disagree the sentence names each one; it never presents
  the mildest position as the consensus.
- The gene-by-gene carrier screen (`carrier_screen`) is one line at the end of the carrier section
  (`report["carrier"]["screen"]`) with a link to `/findings#carrier`: no item, no count, nothing in the top list. A
  carrier item of that section whose gene is not on the list is named as outside the list. Not run: the line says so.
- Whole-exon copy number of the carrier genes (`exon_copies`, `report["carrier"]["exons"]`) is a block at the end of
  the carrier section. Nothing seen: one line listed as checked, with the detection limits, not counted. A confident
  deletion: an item, 仅是线索, counted like the leads' items, never in the top list, asking for MLPA or qPCR; when
  `sv_leads` already shows the same deletion the block points to that item instead of repeating it. Duplications and
  weak events: one information line, not counted. FMR1 is left out. Not run: no block; the blind spots and next
  steps name the command when the sample has reads.
- Structural-variant leads (`sv_leads`, `report["sv_leads"]`, in the leads part): at most two items (lead, then
  look), one per event, all 仅是线索; only tier lead may enter the top list; the items count as hints like the
  candidates' items. Ran with nothing to show: "nothing found in what could be assessed" with the detection rates;
  files registered but not read: "not run" with the commands; no SV file: no block, and the blind spot says so.
- 罕见变异线索 (rows of `candidates`) are always 仅是线索 whatever the tier, at most three items,
  and only tier lead can enter the top list. 祖源 is not a health item: it stays out of the
  counts and the top list, and no sentence names a province. The maternal and paternal lines
  (`haplogroups`, worded by `report.lineages_plain` for the report and the 祖源 page) follow the same rule, and so
  does the nearest cluster of the wider reference groups (`ancestry_group_match`, worded by `report.groups_plain`):
  one line, a cluster and never a single group, 比较确定 at most, "not run" with its two commands when not built.
- A frequency that rests on five or fewer observed copies is worded as that count among N people,
  never as "1 in N" (`_freq_sentence`).
- Rules live in the docstring of `report.py`; change them there with a test in
  `tests/test_report.py`. Sensitive items (traits, and the Parkinson's statement of a GBA1 variant) follow the
  same hide-by-default setting as 性状, in every section of the page.

## Tools, MCP server, chat

`tools.py` defines each query tool once: a description written for a model, a JSON Schema, a
function returning bounded JSON. Three ways out use it, so they behave the same:
`genomemo mcp` (`mcp_server.py`, stdio), the web chat page (`chat.py`), and
`tools.anthropic_tools()` / `tools.run_tool()` for anything else.

- `tools.INSTRUCTIONS` is what every client's model is told (absence is not a result, the
  wording rules, the blind spots). Keep it under 4,096 characters and in step with "How to
  write the answer" below.
- Genotype tools go through `genotype_sites`; results keep `status` and add `known_by`
  (direct_call | callable_reference | unknown). Results are capped and say when truncated.
- `run_sql` runs on its own connection: file access limited to the lake, no extensions,
  settings locked, exactly one parsed SELECT, row / size / time limits. DuckDB itself would
  allow `COPY ... TO` inside the lake, so the single-SELECT check is what keeps it read-only.
  Every attack tried is a test in `tests/test_sql_sandbox.py`; add one with any change. Needs
  DuckDB >= 2.0.
- Every tool result and error passes through `tools.redact`: absolute paths of this machine
  (lake, data, project, home directory) are replaced by `<lake>`, `<data>`, `<project>`, `~`
  before anything reaches a model, because a home path carries the account name.
- Chat (`chat.py`, `/api/chat`): the backend runs the tool loop against the Claude API and
  streams events to the page. Credentials come from the machine (`ant auth login` profile or
  `ANTHROPIC_API_KEY`), never from the browser or the repository. Default model
  `claude-opus-5-5` (`GENOMEMO_CHAT_MODEL`), effort `medium` (`GENOMEMO_CHAT_EFFORT`; low | medium | high on
  the page); measured 0.03-0.20 USD a question at medium (the large tool results, ancestry and polygenic
  scores, are at the upper end). Model and effort are fixed when a
  conversation starts.
  - The history sent to the API is append-only and a conversation keeps its model: thinking
    blocks are valid only while the system prompt, the tools and every earlier message are
    byte-identical. Nothing volatile (dates, ids) goes into the system prompt. A turn that
    fails, is refused or is cut off inside a tool call is not saved.
  - "存为笔记" asks the model for a notebook entry in a side request and writes
    `data/notebook/` with `origin: chat`; it never overwrites an entry.
  - Tests use a scripted stand-in for the API (`tests/test_chat.py`); `npm run chat-e2e` is
    the real thing.
- Env: `GENOMEMO_DEFAULT_SAMPLE` (MCP), `GENOMEMO_OFFLINE=1` (no Ensembl lookup), `GENOMEMO_CHAT_MODEL`,
  `GENOMEMO_CHAT_EFFORT`, `GENOMEMO_LANG` (zh | en: the language of text in tool results over MCP and on the command
  line; the pages send their own with each request).
- A chrM question goes to the `mitochondrial_dna` tool, not to `clinical_findings` (which holds no chrM row).
- A structural-variant question goes to `structural_variant_leads`; rows of the raw `sv` tables are not findings.
- A carrier-screening question goes to `carrier_screening`. Its guidance lives in the tool's description, because
  `tools.INSTRUCTIONS` has no room left.

## Answering a question

1. Pin down the variant(s) or gene(s) on GRCh38 from a primary source (ClinVar, dbSNP via
   `genomemo rs`, CPIC, the original paper), not from memory alone.
2. Read the genotype with `genomemo site` / `genomemo rs`; check `status`, `confident`, `notes`.
3. Interpret with: zygosity vs inheritance mode, ClinVar stars and conflicts, frequency in
   East Asian populations, effect size, and what the data cannot see (below).
4. State the evidence level plainly; separate what the data shows from what is inferred.
5. Save the answer as `data/notebook/YYYY-MM-DD-<slug>.md` with front matter
   (`title, date, question, samples, genes, variants, confidence, sources`) so the UI can
   show it later.

Questions are asked in three places: the Claude Code conversation (the only one that can
write code, add data sources and search the literature, so the place for anything deep), the
web chat page, and MCP clients. The "已回答的问题" tab lists the saved entries from all of
them; an entry saved from the chat page carries `origin: chat` and was not put through the
checklist below by a person.

### How to write the answer

- Open with what it means for the owner in one or two plain sentences, then how sure we are.
  Numbers, methods and caveats come after.
- Every conclusion rests on two things, and the wording follows them:
  - how the genotype is known: a direct call in the VCF; reference read from a callable site
    with no record; inferred (assumed phase, a haplotype rule, a star-allele call); or unknown.
  - how strong the interpretation is: strong | moderate | limited, as defined in
    `panels/traits.yaml` (for ClinVar: >= 2 stars without conflict is strong).
  Only a direct or callable-reference genotype with strong evidence is stated as plain fact
  ("you carry ...", "you do not carry ..."). Everything else is worded as a tendency or a
  possibility. Unknown is never worded as a negative.
- When an answer covers several findings, group them: solid, fairly solid, hints only.
- Risk is a statement about a population: give the effect size, the population it was measured
  in and the baseline when known ("about 1 in N"), not a bare "high risk".
- A negative is a result too: say what was checked and found absent, and what could not be
  checked.
- Behaviour, cognition and personality: genotypes predict very little for one person. Say what
  the evidence supports next to the popular claim; do not present a personal prediction.
- Front matter `confidence`: high (direct or callable-reference genotype, strong evidence) |
  medium | low.

### Before saving a notebook entry, check

1. Alleles were resolved through `genomemo rs` or ClinVar on GRCh38, plus strand; for palindromic
   SNPs the reference base was checked.
2. Every "not carried" rests on a callable site; every carried call shows GQ, DP and FILTER.
3. "Same as reference" was not treated as "typical": which allele the reference carries was
   looked up.
4. Zygosity fits the inheritance mode claimed; two hets in one gene are not called
   compound-heterozygous without phase.
5. Frequencies are East Asian or WBBC where available, and `an_eas` is large enough.
6. Star-allele and HGVS names follow the current definition files, not an older paper.
7. The blind spots that apply (copy number, HLA, repeats, pseudogenes, chrX, chrM) are stated.
8. Sources carry versions from `sources`; effect sizes carry a PMID or a guideline.
9. Anything that could change medical care says it is not a clinical test and needs
   confirmation in a clinical lab.

If a point cannot be answered, write that in the entry. Do not guess.

## What a short-read VCF cannot see

Structural variants and copy number (CYP2D6 deletions/duplications, SMN1; a provider's SV and CNV files are imported
into `sv` and read for leads in `sv_leads`, but short reads find about half of the real deletions, so a missing record
or an empty `sv_leads` is never "no deletion"), HLA types, repeat
expansions (and, even with the reads, the size of one longer than a read), low-level mitochondrial heteroplasmy (below 10% of reads) and large mtDNA deletions, and genes
with close pseudogenes (GBA1, PMS2, CYP21A2, CYP2D6). These need the reads (CRAM) and a targeted tool; say
so instead of reporting a negative. Heteroplasmy from 10% up is read by `genomemo mito run` (check the `mito`
row: `no_data` and never-run are not a negative). Nine of them have that tool now: CYP2D6 (`genomemo reads cyp2d6`), HLA
(`genomemo reads hla`), SMN1 copy number (`genomemo reads smn`), the alpha-thalassaemia deletions
(`genomemo reads hba`), GBA1 (`genomemo reads gba1`), CYP21A2 (`genomemo reads cyp21a2`: the copy number, and leads to
carrier status only), the whole-gene deletions of CYP2A6, GSTM1, GSTT1 and UGT2B17
(`genomemo reads genedel`), 24 repeat loci (`genomemo reads repeats`) and deletions and duplications of whole
exons in 108 carrier-screening genes (`genomemo reads exons`: most changes of two or more exons, seldom a single
one). Check `pgx_genes.call_from`, or the `smn` /
`hba` / `gba1` / `cyp21a2` / `gene_copies` / `repeats` / `exon_copies` row, before saying which case a sample is in; a repeat locus read as normal is
"no expansion seen", and a sensitive one is not brought up unprompted; an HLA allele is "not found" only for a gene that was typed, two SMN1
copies are "no sign of carrier status", not "not a carrier", `αα/αα` covers only the assessed deletions, and
`gba1` none_found only the tool's list of known variants, and an `exon_copies` row with nothing reported is "no
copy change seen in the exons read", never "no deletion", and a `cyp21a2` none_seen is "no sign of carrier status
seen", its carrier pattern a lead and never "a carrier". PMS2 remains a blind spot, and so does CYP21A2 beyond its
copy number and those leads.
CFTR's 5T alleles are a case of their own: a VCF can hold them under a spelling the mild list does not know, and then
nothing is said. With the reads, `genomemo reads cftr-tract` counts the tract itself (`cftr_tract`); a no_call, or a
step that never ran, is never "no 5T".
Two blind spots stay whatever files there are: the F8 intron 22 and intron 1 inversions (no read pair spans the
repeats they arise between; "nothing found" for F8 says nothing about them), and the repetitive middle of RPGR's
exon ORF15 (the exon holds about two thirds of that gene's pathogenic variants in patients; a missing record in its
middle is `unknown`, `genotype.MISREAD_REGIONS`). Name the clinical test that answers each instead of reporting a
negative.
Phase is a blind spot of its own: whether two variants sit on the same copy is known only where the VCF phased
them or, after `genomemo reads phase`, for SNVs less than 500 bases apart. Beyond that it takes the parents
or long reads; say "unknown", never compound heterozygous and never "only a carrier".

## Checks worth keeping

- Zero rows from a join usually means a naming or normalisation mismatch, not a clean result.
- A writer never empties a table's folder or writes inside it: `out_dir = staging.stage(LAKE / table / ...)`, write,
  `staging.publish(out_dir)` (or `with staging.replacing(...)`, `staging.replacing_file(...)` for one file of a table).
  Every request opens every table (`db.connect`), so a table that is missing or half written breaks every page for
  as long as the write takes. What the swap does and does not guarantee is in the docstring of `staging.py`;
  `tests/test_staging.py` fails on a `shutil.rmtree` of a lake path and on a temporary `.parquet` beside a table.
- An ordered result is read with `fetchall`, `fetchnumpy` or `con.sql(...).pl()`, never as Arrow from a cursor:
  with `preserve_insertion_order=false` (set on every connection) DuckDB 2.0.1 returns
  `con.execute("... ORDER BY ...").to_arrow_table()` out of order. The ancestry and score references line a matrix
  up with such rows. `tests/test_db_views.py` checks the forms in use and fails on an Arrow export in `src/`.
- ClinVar P/LP with a high population frequency is rarely a high-penetrance *dominant* finding.
  Recessive founder alleles are real at 1-3% in one population (SERPINB7 R266*, GJB2 c.235delC,
  SLC25A13 in East Asians), so the screen's "common" cut-off is 5% for recessive patterns and 1%
  otherwise. Always look at the East Asian and WBBC frequencies, not only the global one.
- Joining a large compressed text file to a small table in DuckDB: call `db.keep_join_order(con)`
  and write `FROM big SEMI JOIN small`. DuckDB guesses a gz file holds a few dozen rows, hashes
  the big side and runs out of memory otherwise.
- A heterozygous P/LP in a recessive gene is carrier status, not a diagnosis. Two
  heterozygous variants in one gene are compound-heterozygous only if they are in trans.
- Low GQ (< 20), low depth (< 10) or FILTER other than PASS: report as low confidence.
- Palindromic SNPs (A/T, C/G) are where strand mistakes hide; verify against the reference.

## Test samples

HG005 (son), HG006 (father), HG007 (mother): GIAB v4.2.1 benchmark calls for the Han Chinese
trio. They cover chr1-22 only, are reliable inside each sample's benchmark BED (ingested as
`callable`), and carry summed multi-platform depths, so DP/GQ are not like a real 30x genome.
X, Y and MT logic cannot be validated on them. A real genome is added with
`genomemo pipeline <id>` (with a `callable_bed`, or a `cram` the regions are computed from); family
analysis is not a core feature.

HG00465 (1000 Genomes, a Southern Han Chinese man; `genomemo fetch dragen_hg00465`) is the real-format
stand-in: Illumina's public DRAGEN re-analysis with a 30x CRAM and a VCF that has chrX, chrY and chrM. The
read-based steps, the one-copy rules and the mitochondrial rule were developed and checked on it; his
parents and the gVCF are public too and gave the error rates quoted in `reads/callable.py`. Like every
sample, his genotypes, star alleles, HLA types and haplogroups stay under `data/`: none in code, tests or docs.

HG00464 (his mother in the 1000 Genomes pedigree; `genomemo fetch dragen_hg00464`, 20 GB with her gVCF) is the
same kind of delivery for a woman. The whole pipeline was run on her files once (2026-12-10, 2 hours 10 minutes
with every read step): chrX with two copies in every module, no chrY, the women-only scores, and her son's one X
as a test of her reference readings on chrX (numbers in the docstring of `ingest/gvcf.py`). No local sample
carries a P/LP allele in an X-linked list gene, so a woman's X-linked carrier reading still rests on synthetic
rows. Her results stay under `data/` like everyone's.

## Working style

- Subagents run on Opus 5.5 with effort xhigh (owner's instruction).
- Discuss large design choices before long builds; tool names the owner mentions are
  suggestions.
- Ideas and curated tables may be borrowed from `../OwnGenome` (GPL-3.0-or-later): import
  factual columns at build time into `data/`, do not copy its files or interpretation text
  into this repository.
