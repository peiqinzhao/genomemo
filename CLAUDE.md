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
  VCFs hold over a thousand of them). Every genotype result carries `copies`; the clinical
  screen, the rare-variant leads and the PharmCAT input follow the same rule.
- Genes with a near-identical copy (`genotype.PARALOG_REGIONS`: GBA1 exons 9-11, PMS2 exons 9 and 11-15, all of
  CYP21A2): a read that carries the variant can sit on the pseudogene with a confident mapping quality, so there
  a missing record is `unknown`, never `hom_ref`, even inside the callable regions, and a call carries a note.
  Measured for GBA1 (carriers of c.1263del read as reference before this rule); argued, not tested, for the others.
- chrM has many copies per cell: a call is a share of reads (`vaf`), and the status follows it
  (`hom` from 95%, `het` below = heteroplasmy), whatever GT the caller wrote. What a chrM allele means
  (disease, drugs, heteroplasmy) is the `mito` module's; the screen and the leads leave chrM out.

## Layout

```
src/genomemo/     config.py db.py genotype.py rsid.py queries.py screen.py candidates.py fetch.py
                     api.py cli.py report.py tools.py mcp_server.py chat.py vcftools.py mito.py
                     ingest/ (sample, clinvar, genes, csq_all, genelists, constraint, freq, alphamissense)
                     pgx/  traits/  ancestry/  prs/  reads/ (analyses that go back to the CRAM)
panels/              curated, sample-independent, in git: traits.yaml, plain_language.yaml, prs.yaml
web/                 frontend (Vite + React), built to web/dist and served by `genomemo serve`
data/raw/<sample>/   original VCF / gVCF / CRAM, read-only
data/ref/GRCh38/     reference FASTA (bgzip + fai + gzi)
data/sources/<name>/<version>/   downloaded knowledge bases, as published
data/lake/<table>/   Parquet, the source of truth; each directory is a DuckDB view
data/lake/_meta/     one JSON per dataset: version, source, row count (view: `sources`)
data/lake/_<name>/   files a module needs that are not a table (a folder starting with `_` is no view)
data/results/<module>/<sample>/   what a tool wrote for one sample (PharmCAT, callable regions, CYP2D6, HLA, SMN, HBA, GBA1, haplogroups, mito)
data/tools/<name>/   outside tools the user installed (Cyrius, PyPGx, T1K, SMNCopyNumberCaller, Gauchian, Haplogrep 3, Yleaf): never bundled or committed
data/samples.toml    sample registry (`vcf`, `sex`, and `callable_bed` or `cram`)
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
that release is GPL-3.0 and is run as a separate program only, the main branch is PolyForm Strict). A missing one
is skipped with a message; its result stays not called.
The haplogroup tools are found the same way: Haplogrep 3 (`GENOMEMO_HAPLOGREP`; MIT; runs on PharmCAT's Java) and
Yleaf 4.1.7 (`GENOMEMO_YLEAF`, its Python `GENOMEMO_YLEAF_PYTHON`; GPL-3.0, run as a separate program only).

## Commands

```
uv run genomemo samples                      uv run genomemo tables [view]
uv run genomemo setup [--ancestry]           fresh clone: fetch every public source, build the shared tables
uv run genomemo fetch [name] [--update]      download one public source (catalog in fetch.py: reference, clinvar,
                                             pharmcat, gnomad, gnomad_mt, wbbc, ...; `giab_hg005` is a public test genome,
                                             `dragen_hg00465` one with reads, chrX, chrY and chrM, 15 GB)
uv run genomemo reads callable <id>          callable regions from the sample's CRAM (when no BED came with the VCF)
uv run genomemo reads cyp2d6 <id>            CYP2D6 with copy number and hybrids, from the CRAM (Cyrius) -> cyp2d6
uv run genomemo reads hla <id>               HLA class I and II, from the CRAM (T1K) -> hla_types; run both before `pgx run`
uv run genomemo reads smn <id>               SMN1 / SMN2 copy number, from the CRAM (SMNCopyNumberCaller) -> smn
uv run genomemo reads hba <id>               alpha-thalassaemia deletions in HBA1/HBA2, from the CRAM (samtools only) -> hba
uv run genomemo reads gba1 <id>              GBA1 variants that the pseudogene GBAP1 hides, from the CRAM (Gauchian) -> gba1
uv run genomemo ingest sample <id>           then: ingest csq, ingest freq, ingest alphamissense (they cover
                                             "alleles carried by any sample", so re-run after a new sample)
uv run genomemo ingest clinvar|genes|genelists|constraint
uv run genomemo ingest csq-all               every transcript's coding consequence -> csq_all (for candidates)
uv run genomemo screen [-s <id>]             ClinVar clinical screen -> findings
uv run genomemo candidates run <id>          rare damaging variants ClinVar does not classify -> candidates
uv run genomemo mito run <id>                chrM: MT-RNR1 for PharmCAT, disease variants, heteroplasmy -> mito, mito_variants
                                             (before `pgx run`; `--no-reads` skips the read checks)
uv run genomemo ancestry build               once: reference from 1000 Genomes + WBBC (`genomemo fetch 1000g wbbc` first)
uv run genomemo ancestry run <id>            continental mixture, nearest East Asian group, Han cline -> ancestry
uv run genomemo ancestry haplogroups <id>    maternal (mtDNA, Haplogrep 3) and paternal (chrY, Yleaf) lines -> haplogroups
uv run genomemo prs fetch|validate|build     once: PGS Catalog scores of panels/prs.yaml + reference on the ancestry founders
uv run genomemo prs run <id>                 polygenic scores -> prs (after `genomemo ancestry run`)
uv run genomemo pgx run <id>                 PharmCAT -> pgx_genes, pgx_drugs, pgx_positions
uv run genomemo traits validate              check panels/traits.yaml; `traits run <id>` -> traits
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
  It comes from the BED shipped with the VCF or from `genomemo reads callable`: enough well-mapped reads
  (10, 5 where there is one copy, 100 on chrM), not far too many, and no allele in the reads that the VCF
  leaves unreported. Rules, measured error rates against a gVCF and a trio, and cost are in the docstring of
  `reads/callable.py`: close to a gVCF for SNVs, behind it for indels. Quote the numbers from there.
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
- `acmg_sf` (v3.3, 84 genes, with the reporting rule), `gene_disease` (GenCC), `gene_moi`
  (inheritance modes per gene from Definitive/Strong/Moderate assertions).
- `findings` (per sample): output of `genomemo screen`. `tier` is act | look | carrier | info | review |
  check | weak; `pattern`, `moi`, `moi_source`, `reasons[]` say why. Rules live in the docstring
  of `screen.py`; change them there, with a test in `tests/test_screen.py`. chrM is left out: its
  disease variants are in `mito_variants`.
- `pgx_genes`, `pgx_drugs`, `pgx_positions` (per sample): PharmCAT 3.4.0 via `genomemo pgx run <id>`.
  Raw outputs in `data/results/pharmcat/<id>/`.
  - Input rule: a PGx position missing from the VCF is never assumed reference. A `0/0` is
    added only where no record overlaps and the whole REF span is callable; the rest stays
    missing. PharmCAT's missing-to-reference option is never used.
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
  validation (long reads, two aligners, trios) are in the docstring of `reads/hba.py`. Under a single-gene
  deletion the HBA2 point-variant sites have one copy, so a carried variant reads as homozygous in `calls`.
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
    there. An inferred genotype, never a clinical result: 比较确定 at most. CYP21A2 and PMS2 have no caller here
    (why is in ROADMAP.md).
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
    with no disease record is information, not a health finding. `mixture_suspected` turns every row into a hint.
  - gnomAD v3.1's chrM file is optional (`genomemo fetch gnomad_mt`, `GENOMEMO_GNOMAD_MT`): without it the
    "too common" rules are not applied. MITOMAP is not used.
  - Rules and validation (3,202 public genomes, mother-child pairs, two aligners, PharmCAT end to end) are in
    the docstring of `mito.py`: quote the numbers from there. No real carrier of m.1555A>G or m.1494C>T was in
    any data, the public DNA is from cell lines, and no laboratory heteroplasmy level was available. Not
    covered: large mtDNA deletions, mtDNA copy number, shares below 10%, tissues other than the one sequenced.
- `traits` (per sample): `genomemo traits run <id>` evaluates `panels/traits.yaml` (37 entries in 8
  categories: single sites and multi-site haplotype rules such as APOE, TAS2R38, UGT1A1)
  through `genotype_sites`.
  - `status`: read | phase_assumed (only one named diplotype fits; the assumption is in
    `notes`) | ambiguous (several fit) | other_haplotype | unknown | other_allele |
    low_confidence. The last four never carry a reading.
  - Phase is not used yet: multi-site rules treat every sample as unphased.
  - `sensitive` rows (APOE, RNF213) are not shown unprompted.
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
- `candidates` (per sample): output of `genomemo candidates run <id>`; run after `genomemo screen`. Rare,
  predicted-damaging alleles (loss of function, or missense that AlphaMissense calls likely
  pathogenic) in a GenCC disease gene that ClinVar does not already settle. `tier` is lead | look |
  carrier | check | weak; `kind`, `pattern`, `mechanism`, `reasons[]` say why. Nothing here is an
  ACMG classification: every row is a lead, and the report words it as 仅是线索. Rules (frequency
  cut-offs, mechanism by ClinGen dosage then LOEUF, demotions for NMD escape, late truncation,
  minor transcripts) live in the docstring of `candidates.py`; change them there with a test in
  `tests/test_candidates.py`. Not assessed: inframe indels, deep intronic and regulatory variants,
  splicing beyond the two bases at each exon end, and chrM (no frequency data; see `mito`).
- `ancestry` (per sample), with the reference `ancestry_sites`, `ancestry_ref`, `ancestry_model`
  and the genotype matrix in `data/lake/_ancestry/` (built by `genomemo ancestry build`: about 5 min,
  1.5 GB RAM, plink2 needs `--memory` 6500 or more; `run` takes under a minute).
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
  - Wording rule: never name a province. Public data supports a position on a north-south
    gradient, not a place. A group missing from the reference cannot be recognised; say so.
    Haplogroups are a separate table (next bullet), not part of this result.
  - WBBC-derived numbers stay under `data/`: none in code, tests, fixtures, docs or screenshots
    that are published (WBBC grants no redistribution; see DATA_SOURCES.md).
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
  `data/lake/_prs/` (`genomemo prs build`: about 80 s and 2.2 GB RAM; `run` takes about 3 min and 1 GB).
  - Scores are PGS Catalog files harmonised to GRCh38, listed in `panels/prs.yaml` (8 scores) with their East
    Asian performance metric (PPM id) and an evidence grade. Choice rules are in the file: developed or evaluated
    in East Asians, one per condition, no behaviour, cognition or psychiatric traits, and licence terms that allow
    personal use (read from the header or metadata; research-only scores are left out). `genomemo prs validate` checks
    every number against the downloaded metadata.
  - SNVs on autosomes only, matched to 1000 Genomes by (chrom, pos, ref, alt). A palindromic SNP is kept only when
    the file gives an Asian frequency that agrees with the reference on the minor allele (both MAF <= 0.4).
  - The sample is scored on genotype-known sites only (`genotype_sites_from`, confident calls and callable
    reference), and the reference people on exactly those sites. Below 75% of a score's absolute weight the status
    is `too_few_sites` and no number is given.
  - Placement: among the 512 East Asian founders, after regressing the scores on ancestry PC1/PC2. Only two PCs
    are stored, so some scores keep about 0.3 SD of difference between East Asian groups after adjustment.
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
npm run chat-e2e                         real browser test of the chat page. Spends money (two
                                         questions + one note, about 0.3 USD); test samples only
```

- All data comes from the API at runtime; never put genotypes in `web/` source.
  `web/screenshots/` holds rendered genotypes: git-ignored, never commit it. The one exception is the README's
  demo images in `docs/screenshots/`, made by `npm run demo-shots`: a public GIAB sample only (the script refuses
  any other), no picture that shows WBBC or PharmGKB guideline text (the script checks), and a person looks at
  every image before it is committed.
- Chinese labels and the translation of API enums and `screen.py` reason strings live in
  `web/src/lib/labels.ts`. A new tier, status, pattern or reason wording needs an entry there
  (unknown values fall back to the English original).
- Unknown / not callable is drawn hatched + dashed + "?"; hom_ref solid + "=". Green never means
  "all clear". An empty result reads "nothing found in what could be assessed", never "healthy".
- Pages: 报告 `/`, 临床发现 (with 线粒体 DNA at `#mito`), 罕见变异线索 `/leads`, 用药, 性状, 祖源 `/ancestry` (with 母系和父系), 多基因评分 `/prs`, 基因 and 位点 lookups,
  数据概况, 已回答的问题, 提问.
- Charts (祖源) are plain SVG and follow one set of rules: the form is chosen before colour;
  series colours are the validated tokens `--seg-1`, `--seg-2`, `--seg-5` and a group keeps its
  colour and shape everywhere; the sample is drawn in the text ink; every figure has a legend,
  a hover layer and a table with the same numbers; no dual axes. Check light, dark and 720 px.
- Restart `genomemo serve` after the first build (web/dist is mounted at start-up).
- The API refuses requests whose Host header is not this machine (DNS-rebinding guard;
  `GENOMEMO_ALLOWED_HOSTS` adds names), and the chat endpoints refuse cross-site Origins.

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
- 罕见变异线索 (rows of `candidates`) are always 仅是线索 whatever the tier, at most three items,
  and only tier lead can enter the top list. 祖源 is not a health item: it stays out of the
  counts and the top list, and no sentence names a province. The maternal and paternal lines
  (`haplogroups`, worded by `report.lineages_plain` for the report and the 祖源 page) follow the same rule.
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
  `GENOMEMO_CHAT_EFFORT`.
- A chrM question goes to the `mitochondrial_dna` tool, not to `clinical_findings` (which holds no chrM row).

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

Structural variants and copy number (CYP2D6 deletions/duplications, SMN1), HLA types, repeat
expansions, low-level mitochondrial heteroplasmy (below 10% of reads) and large mtDNA deletions, and genes
with close pseudogenes (GBA1, PMS2, CYP21A2, CYP2D6). These need the reads (CRAM) and a targeted tool; say
so instead of reporting a negative. Heteroplasmy from 10% up is read by `genomemo mito run` (check the `mito`
row: `no_data` and never-run are not a negative). Five of them have that tool now: CYP2D6 (`genomemo reads cyp2d6`), HLA
(`genomemo reads hla`), SMN1 copy number (`genomemo reads smn`), the alpha-thalassaemia deletions
(`genomemo reads hba`) and GBA1 (`genomemo reads gba1`). Check `pgx_genes.call_from`, or the `smn` / `hba` / `gba1`
row, before saying which case a sample is in; an HLA allele is "not found" only for a gene that was typed, two SMN1
copies are "no sign of carrier status", not "not a carrier", `αα/αα` covers only the assessed deletions, and
`gba1` none_found only the tool's list of known variants. PMS2 and CYP21A2 remain blind spots.

## Checks worth keeping

- Zero rows from a join usually means a naming or normalisation mismatch, not a clean result.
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

## Working style

- Subagents run on Opus 5.5 with effort xhigh (owner's instruction).
- Discuss large design choices before long builds; tool names the owner mentions are
  suggestions.
- Ideas and curated tables may be borrowed from `../OwnGenome` (GPL-3.0-or-later): import
  factual columns at build time into `data/`, do not copy its files or interpretation text
  into this repository.
