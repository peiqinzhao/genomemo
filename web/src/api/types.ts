// Response shapes of the local API (src/genomemo/api.py).
// The backend is extended often, so anything not guaranteed is optional and every
// renderer copes with a field being absent or null.

export interface Sample {
  id: string;
  label: string;
  sex?: string | null;
  role?: string | null;
  notes?: string | null;
  n_calls?: number | null;
  has_callable?: boolean;
}

export interface SourceRow {
  name: string;
  kind: string | null;
  version: string | null;
  url: string | null;
  ingested_at: string | null;
  n_rows: number | null;
}

export interface Meta {
  samples: Sample[];
  tables: string[];
  sources: SourceRow[];
}

export interface Summary {
  sample: string;
  totals: {
    n_calls: number;
    n_snv: number;
    n_ins: number;
    n_del: number;
    n_other: number;
    n_het: number;
    n_hom: number;
    n_het_alt: number;
    n_hemi: number;
    n_not_pass: number;
    n_in_callable: number;
    titv: number | null;
    het_hom_ratio: number | null;
  };
  by_chrom: { chrom: string; n: number; n_het: number; n_hom: number }[];
  callable_bp: number | null;
  genome_bp: number;
  impact: Record<string, number>;
  findings_by_tier: Record<string, number>;
}

export type Tier = "act" | "look" | "carrier" | "info" | "review" | "check" | "weak";

export interface Finding {
  sample?: string;
  chrom: string;
  pos: number;
  ref: string;
  alt: string;
  vtype?: string | null;
  zygosity: string;
  gt?: string | null;
  phased?: boolean | null;
  dp?: number | null;
  gq?: number | null;
  vaf?: number | null;
  filter?: string | null;
  in_callable?: boolean | null;
  gene?: string | null;
  rsid?: string | null;
  variation_id?: number | null;
  sig?: string | null;
  stars?: number | null;
  clnsig?: string | null;
  clnsigconf?: string | null;
  review_status?: string | null;
  conditions?: string | null;
  low_penetrance?: boolean | null;
  impact?: string | null;
  aa_change?: string | null;
  dna_change?: string | null;
  transcript_id?: string | null;
  in_acmg_sf?: boolean | null;
  consequence?: string | null;
  moi?: string | null;
  moi_source?: string | null;
  moi_guard?: string | null;
  /** The ClinGen expert panel(s) whose statement of this variant's mode was read (moi_source expert_panel, or a
   *  recessive statement that was set aside, see moi_guard); several joined by "; ". */
  panel?: string | null;
  /** The disease(s) the panel classified the variant for, as the Evidence Repository names them. */
  panel_disease?: string | null;
  acmg_conditions?: string | null;
  acmg_rule_met?: boolean | null;
  af_max?: number | null;
  af_gnomad?: number | null;
  af_gnomad_eas?: number | null;
  af_wbbc?: number | null;
  common?: boolean | null;
  trusted_call?: boolean | null;
  n_plp_in_gene?: number | null;
  pattern?: string | null;
  tier: Tier | string;
  reasons?: string[] | null;
  /** The entry of panels/mild_alleles.yaml this row stands for (a listed mild pathogenic allele). */
  mild_allele?: string | null;
  /** one_copy | two_copies | with_another | with_mild: the gene's case, on every row that takes part. */
  mild_case?: string | null;
  /** On the gene's other P/LP rows: the listed allele beside them. */
  mild_partner?: string | null;
  /** What the list says about the allele and this genotype, in the page's language. */
  mild?: MildWording | null;
  /** Listed CFTR 5T rows only: where the allele was read. vcf | reads (counted in the reads, no VCF record) |
   *  vcf+reads | differ (the two readings disagree: not relied on). */
  mild_evidence?: string | null;
  /** fragments over the 5T tract used by the count in the reads, and those that carry the row's allele */
  tract_fragments?: number | null;
  tract_allele_fragments?: number | null;
  [key: string]: unknown;
}

/** Where a listed 5T allele was read (`mild.evidence_wording`). */
export interface MildFoundBy {
  route: "vcf" | "reads" | "vcf+reads" | "differ" | string;
  text: string;
  fragments: number | null;
  of: number | null;
}

/** The wording of a listed mild allele (`genomemo.mild.wording`); the text fields carry `[[key|text]]` marks. */
export interface MildWording {
  id: string;
  gene: string;
  name: string;
  hgvs: string;
  case: string;
  condition: string;
  what: string;
  frequency: string;
  meaning: string;
  todo: string;
  evidence: string;
  in_repeat: boolean;
  caveat: string | null;
  sources: { pmid: number; read: "full_text" | "abstract" }[];
  label: string;
  /** listed CFTR 5T rows: where the allele was read */
  found_by?: MildFoundBy | null;
}

/** One row of `candidates`: a rare predicted-damaging variant ClinVar does not classify (a lead). */
export interface Candidate {
  sample?: string;
  chrom: string;
  pos: number;
  ref: string;
  alt: string;
  gene?: string | null;
  gene_id?: string | null;
  rsid?: string | null;
  zygosity: string;
  gt?: string | null;
  phased?: boolean | null;
  dp?: number | null;
  gq?: number | null;
  vaf?: number | null;
  filter?: string | null;
  in_callable?: boolean | null;
  kind: "lof" | "missense" | "splice" | "inframe" | "uorf" | string;
  consequence?: string | null;
  consequence_canonical?: string | null;
  transcript_id?: string | null;
  on_canonical_transcript?: boolean | null;
  lof_transcripts?: string[] | null;
  n_tx_lof?: number | null;
  n_coding_tx_spanning?: number | null;
  aa_change?: string | null;
  exon_rank?: number | null;
  n_exons?: number | null;
  nmd_escape?: string | null;
  protein_pos?: number | null;
  protein_length?: number | null;
  am_score?: number | null;
  am_class?: string | null;
  /** kind = splice only: SpliceAI's largest raw delta score (0-1), which change, where, and where the allele sits. */
  splice_score?: number | null;
  splice_change?: "acceptor_gain" | "acceptor_loss" | "donor_gain" | "donor_loss" | string | null;
  splice_change_pos?: number | null;
  splice_score_masked?: number | null;
  splice_region?: string | null;
  splice_junction_distance?: number | null;
  splice_junction_side?: string | null;
  splice_tool?: string | null;
  splice_ds_ag?: number | null;
  splice_ds_al?: number | null;
  splice_ds_dg?: number | null;
  splice_ds_dl?: number | null;
  /** kind = inframe only: what the change does to the protein, how many amino acids, and whether it touches a
   *  tandem repeat or homopolymer stretch (null: the table was missing, so it is not known). */
  inframe_change?: "deletion" | "insertion" | "stop_lost" | "other" | string | null;
  inframe_aa?: number | null;
  in_tandem_repeat?: boolean | null;
  /** kind = uorf only: what the 5' UTR allele does (a start gained or an upstream stop lost, running into the coding
   *  sequence out of frame or in frame), the Kozak strength of that start, and its distance in bases to the CDS. */
  uorf_effect?: "uaug_oorf" | "uaug_extension" | "ustop_oorf" | "ustop_extension" | string | null;
  uorf_kozak?: "strong" | "moderate" | string | null;
  uorf_distance?: number | null;
  af_max?: number | null;
  af_gnomad?: number | null;
  af_gnomad_eas?: number | null;
  an_gnomad_eas?: number | null;
  af_wbbc?: number | null;
  nhomalt_gnomad?: number | null;
  clinvar_sig?: string | null;
  clinvar_stars?: number | null;
  clinvar_review_status?: string | null;
  clinvar_variation_id?: number | null;
  clinvar_conditions?: string | null;
  clinvar_clnsigconf?: string | null;
  moi?: string | null;
  diseases?: string[] | null;
  n_diseases?: number | null;
  in_acmg_sf?: boolean | null;
  hi_score?: number | null;
  loeuf?: number | null;
  pli?: number | null;
  mis_z?: number | null;
  n_hits_in_gene?: number | null;
  phase?: string | null;
  pattern?: string | null;
  trusted_call?: boolean | null;
  tier: string;
  reasons?: string[] | null;
  [key: string]: unknown;
}

export interface GeneSetCoverage {
  n_genes: number;
  n_with_cds: number;
  cds_bp: number;
  callable_bp: number;
  callable_pct: number | null;
  n_genes_under_90pct: number;
}

export interface CandidatesResponse {
  rows: Candidate[];
  available: boolean;
  run: {
    version: string | null;
    ingested_at: string | null;
    by_tier?: Record<string, number>;
    excluded?: Record<string, number>;
    n_alleles_predicted_damaging?: number;
    n_lof_alleles_any_transcript?: number;
    n_lof_alleles_canonical?: number;
    gene_set_coverage?: Record<string, GeneSetCoverage> | null;
    inputs_present?: Record<string, boolean>;
    input_versions?: Record<string, string>;
    rules?: Record<string, number>;
    splice?: SpliceRun | null;
    inframe?: InframeRun | null;
    uorf?: UorfRun | null;
  } | null;
}

/** The 5' UTR part of a leads run (`details.uorf`, kind uorf); missing or `assessed` false = not assessed (a run from
 *  before the rule, or the gene models, the FASTA or samtools were missing). Counts are allele x gene pairs. */
export interface UorfRun {
  assessed: boolean;
  reason?: string;
  max_tier?: string;
  kozak_read?: string[];
  n_transcripts?: number;
  utr_bases?: number;
  /** Carried alleles touching a canonical 5' UTR of a disease gene, at any frequency. */
  n_alleles?: number;
  /** Of those, at or below 1%: assessed, not assessed (by reason), no upstream start or stop changed, set aside (by
   *  the rule that set them aside), gathered. */
  n_rare?: number;
  n_rare_assessed?: number;
  rare_not_assessed?: Record<string, number>;
  n_rare_no_event?: number;
  rare_set_aside?: Record<string, number>;
  n_rare_gathered?: number;
  n_gathered?: number;
  n_left_to_other_kind?: number;
  excluded?: Record<string, number>;
  by_tier?: Record<string, number>;
}

/** The in-frame part of a leads run (`details.inframe`); missing or `assessed` false = a run from before the rule. */
export interface InframeRun {
  assessed: boolean;
  reason?: string;
  terms?: string[];
  max_tier?: string;
  /** false: no `tandem_repeats` table, so every insertion or deletion lost a level (a repeat could not be ruled out). */
  tandem_repeats_present?: boolean;
  n_alleles?: number;
  n_rare_alleles_in_disease_genes?: number;
  n_left_to_other_kind?: number;
  excluded?: Record<string, number>;
  by_tier?: Record<string, number>;
  n_rows_in_tandem_repeat?: number;
  /** Rare in-frame "delins" over a disease gene's coding sequence: not assessed (null: gene models missing). */
  n_delins_not_assessed?: number | null;
}

/** The splice-prediction part of a leads run (`details.splice`); `assessed` false = not assessed at all. */
export interface SpliceRun {
  assessed: boolean;
  reason?: string;
  n_rare_alleles_in_disease_genes?: number;
  /** The regions SpliceAI scores (near an exon boundary); everything else is counted in `not_assessed_by_region`. */
  scored_regions?: string[];
  n_in_scope?: number | null;
  /** On the two bases right at an exon boundary: read by the loss-of-function rule, not by SpliceAI. */
  n_canonical_left_to_lof_rule?: number | null;
  not_assessed_by_region?: Record<string, number | null>;
  n_scored?: number;
  n_not_scored?: number;
  not_scored_by_reason?: Record<string, number>;
  n_not_in_table?: number;
  min_score?: number;
  max_tier?: string;
  n_alleles_at_or_above?: number;
  n_left_to_other_kind?: number;
  excluded?: Record<string, number>;
  by_tier?: Record<string, number>;
}

/** One gene's reading of a structural-variant lead (sv_leads.gene_calls). */
export interface SvGeneCall {
  gene: string;
  hit?: string | null;
  effect?: string | null;
  frame?: string | null;
  moi?: string | null;
  hi_score?: number | null;
  ts_score?: number | null;
  loeuf?: number | null;
  pattern?: string | null;
  mechanism?: string | null;
  tier?: string | null;
  reasons?: string[] | null;
}

/** One row of `sv_leads`: one event of the provider's SV / CNV files read against disease genes (a lead). */
export interface SvLead {
  sample?: string;
  sv_id: string;
  chrom: string;
  start_pos: number;
  end_pos: number;
  svtype: "DEL" | "DUP" | "INS" | string;
  svlen?: number | null;
  ins_kind?: string | null;
  source?: string | null;
  zygosity?: string | null;
  copies?: number | null;
  copy_number?: number | null;
  copies_lost?: "one" | "both" | "only" | string | null;
  support?: string | null;
  gq?: number | null;
  segdup_share?: number | null;
  ends_in_segdup?: number | null;
  flags?: string[] | null;
  gene?: string | null;
  genes?: string[] | null;
  n_genes?: number | null;
  other_genes?: string[] | null;
  n_other_genes?: number | null;
  region?: string | null;
  regions?: string[] | null;
  hit?: string | null;
  effect?: string | null;
  frame?: string | null;
  exons_hit?: number[] | null;
  n_exons?: number | null;
  moi?: string | null;
  moi_class?: string | null;
  hi_score?: number | null;
  ts_score?: number | null;
  loeuf?: number | null;
  in_acmg_sf?: boolean | null;
  diseases?: string[] | null;
  n_diseases?: number | null;
  pattern?: string | null;
  mechanism?: string | null;
  tier: string;
  reasons?: string[] | null;
  gene_calls?: SvGeneCall[] | null;
  inside_deletion?: string[] | null;
  af_max?: number | null;
  freq_basis?: string | null;
  gnomad_match?: string | null;
  gnomad_af_max?: number | null;
  gnomad_af_eas?: number | null;
  gnomad_an_eas?: number | null;
  kg_match?: string | null;
  kg_af_max?: number | null;
  kg_af_eas?: number | null;
  kg_an_eas?: number | null;
  not_assessed?: string[] | null;
  [key: string]: unknown;
}

export interface SvLeadsResponse {
  rows: SvLead[];
  available: boolean;
  files_registered?: boolean;
  imported?: boolean;
  run: {
    version: string | null;
    ingested_at: string | null;
    n_events?: number;
    events_by_type?: Record<string, number>;
    excluded?: Record<string, number>;
    n_rows?: number;
    by_tier?: Record<string, number>;
    read_module_pointers?: Record<string, number>;
    input_versions?: Record<string, string>;
    rules?: Record<string, number | string | boolean>;
    not_assessed?: Record<string, string>;
  } | null;
}

export interface FindingsResponse {
  rows: Finding[];
  available: boolean;
}

export interface TableResponse<T = Record<string, unknown>> {
  table: string;
  columns: string[];
  total: number;
  rows: T[];
}

export interface GeneHit {
  symbol: string;
  gene_id: string;
  biotype: string | null;
  chrom: string | null;
  start_pos: number | null;
  end_pos: number | null;
  description: string | null;
}

export interface GeneVariant {
  chrom: string;
  pos: number;
  ref: string;
  alt: string;
  vtype?: string | null;
  zygosity: string;
  /** set when a homozygous-looking call lies opposite an alpha-globin deletion: one copy, not two */
  opposite_deletion?: string | null;
  gt?: string | null;
  dp?: number | null;
  gq?: number | null;
  vaf?: number | null;
  filter?: string | null;
  in_callable?: boolean | null;
  consequence?: string | null;
  impact?: string | null;
  aa_change?: string | null;
  dna_change?: string | null;
  transcript_id?: string | null;
  rsid?: string | null;
  clinvar_sig?: string | null;
  clinvar_stars?: number | null;
  clinvar_conditions?: string | null;
  variation_id?: number | null;
  af_gnomad?: number | null;
  af_gnomad_eas?: number | null;
  an_gnomad_eas?: number | null;
  nhomalt_gnomad?: number | null;
  af_wbbc?: number | null;
  [key: string]: unknown;
}

export interface GeneReport {
  gene: {
    gene_id: string;
    symbol: string;
    biotype: string | null;
    chrom: string;
    start_pos: number;
    end_pos: number;
    strand?: string | null;
    description?: string | null;
    canonical_transcript?: string | null;
    has_mane_select?: boolean | null;
    [key: string]: unknown;
  };
  sample: string;
  has_callable_data: boolean;
  cds_bp: number | null;
  plp_known: number | null;
  cds_callable_pct: number | null;
  plp_assessable: number | null;
  /** The near-identical copy (pseudogene) of this gene, when part of it cannot be read from a VCF. */
  paralog?: string | null;
  paralog_cds_bp?: number | null;
  plp_in_paralog?: number | null;
  /** A stretch of this gene that short reads often misread (the middle of RPGR's exon ORF15), when it has one. */
  misread?: string | null;
  misread_cds_bp?: number | null;
  plp_in_misread?: number | null;
  n_variants_in_gene: number | null;
  variants: GeneVariant[];
  inheritance?: {
    gene: string;
    moi_set?: string[] | null;
    n_diseases?: number | null;
    in_acmg_sf?: boolean | null;
    acmg_inheritance?: string[] | null;
    acmg_rules?: string[] | null;
    acmg_conditions?: string | null;
    [key: string]: unknown;
  } | null;
  diseases?: { disease: string; classification: string; moi: string | null; submitter: string | null }[];
}

export interface ClinvarHit {
  variation_id: number | null;
  rsid: string | null;
  gene: string | null;
  sig: string | null;
  stars: number | null;
  clnsig: string | null;
  clnsigconf: string | null;
  review_status: string | null;
  conditions: string | null;
  consequence: string | null;
}

export interface CsqHit {
  gene: string | null;
  transcript_id: string | null;
  consequence: string | null;
  impact: string | null;
  aa_change: string | null;
  dna_change: string | null;
}

export type GenotypeStatus = "hom_ref" | "het" | "hom" | "het_alt" | "hemi" | "other_allele" | "unknown";

export interface SiteGenotype {
  site_id: string | null;
  chrom: string;
  pos: number;
  ref: string;
  alt: string;
  gt: string | null;
  dosage: number | null;
  phased: boolean | null;
  dp: number | null;
  gq: number | null;
  vaf: number | null;
  filter: string | null;
  overlapping: string | null;
  in_callable: boolean | null;
  status: GenotypeStatus | string;
  genotype: string | null;
  confident: boolean;
  notes: string[];
  clinvar: ClinvarHit[];
  consequences: CsqHit[];
  /** false: the allele is carried by no sample, so its consequence was never annotated. */
  consequences_computed?: boolean;
  frequency?: Record<string, unknown> | null;
  /** an allele in CFTR's 5T tract: what counting the repeat in the reads gave (the genotype above reads the VCF only) */
  tract?: { status: string; alleles: string[]; text: string } | null;
}

export interface VariantLookup {
  resolved_via: string;
  genotypes: SiteGenotype[];
}

export interface BrowserRow extends GeneVariant {
  gene?: string | null;
}

export interface BrowserResponse {
  total: number;
  rows: BrowserRow[];
}

export interface NotebookMeta {
  slug: string;
  title?: string;
  date?: string;
  question?: string;
  samples?: string[] | string;
  genes?: string[] | string;
  variants?: string[] | string;
  confidence?: string;
  sources?: string[] | string;
  [key: string]: unknown;
}

export interface NotebookEntry extends NotebookMeta {
  body: string;
}

// ---- pharmacogenomics (lake tables pgx_genes / pgx_drugs / pgx_positions)

export interface PgxGene {
  gene: string;
  chrom?: string | null;
  call_source?: string | null;
  status: string;
  not_called_reason?: string | null;
  diplotype?: string | null;
  diplotypes?: string[] | null;
  haplotype1?: string | null;
  haplotype1_function?: string | null;
  haplotype2?: string | null;
  haplotype2_function?: string | null;
  phenotype?: string | null;
  activity_score?: string | number | null;
  lookup_diplotype?: string | null;
  lookup_phenotype?: string | null;
  lookup_activity_score?: string | number | null;
  n_positions?: number | null;
  n_missing?: number | null;
  missing_positions?: string[] | null;
  n_ref_callable?: number | null;
  n_carried?: number | null;
  n_not_callable?: number | null;
  n_ref_weak?: number | null;
  weak_positions?: string[] | null;
  undocumented_positions?: string[] | null;
  undocumented_as_reference?: boolean | null;
  uncallable_haplotypes?: string[] | null;
  phased?: boolean | null;
  effectively_phased?: boolean | null;
  match_score?: number | null;
  related_drugs?: string[] | null;
  messages?: string | null;
  /** Where the call came from: "vcf" (PharmCAT matched the VCF), "reads" (another tool, from the CRAM), null when not called. */
  /** mito: MT-RNR1 read by `genomemo mito run` from the chrM calls */
  call_from?: "vcf" | "reads" | "mito" | null;
  call_tool?: string | null;
  call_note?: string | null;
  /** A call from the reads that was passed on with a doubt still open. */
  call_doubt?: boolean | null;
  pharmcat_version?: string | null;
  definitions_version?: string | null;
  [key: string]: unknown;
}

export interface PgxDrug {
  drug: string;
  drug_id?: string | null;
  source?: string | null;
  source_type?: string | null;
  guideline_id?: string | null;
  guideline?: string | null;
  url?: string | null;
  matched?: boolean | null;
  genes?: string[] | null;
  genotype?: string | null;
  phenotype?: string | null;
  activity_score?: string | null;
  lookup_key?: string | null;
  population?: string | null;
  implication?: string | null;
  recommendation?: string | null;
  classification?: string | null;
  dosing_information?: boolean | null;
  alternate_drug?: boolean | null;
  other_guidance?: boolean | null;
  actionable?: boolean | null;
  notes?: string | null;
  pharmcat_version?: string | null;
  [key: string]: unknown;
}

export interface PgxPosition {
  gene?: string | null;
  chrom: string;
  pos: number;
  ref?: string | null;
  alt?: string | null;
  rsid?: string | null;
  is_poi?: boolean | null;
  status: string;
  input_state?: string | null;
  callable?: boolean | null;
  in_pharmcat_input?: boolean | null;
  pharmcat_input_gt?: string | null;
  pharmcat_missing?: boolean | null;
  pharmcat_call?: string | null;
  undocumented_allele?: boolean | null;
  defines_alleles?: string[] | null;
  sample_records?: string | null;
  genotype_sites?: string | null;
  pharmcat_warnings?: string | null;
  [key: string]: unknown;
}

// ---------------------------------------------------------------- plain-language report (genomemo.report)

export type Confidence = "solid" | "fairly" | "hint" | "unknown";

export interface ReportLink {
  to: string;
  label: string;
}

export interface ReportDrugRow {
  source: string | null;
  source_type: string | null;
  source_label: string;
  classification: string | null;
  classification_label: string | null;
  kind: "change" | "calc" | "fyi";
  text: string | null;
  url: string | null;
  uncalled_genes: string[];
}

export interface ReportDrug {
  drug: string;
  drug_zh: string | null;
  rows: ReportDrugRow[];
}

export interface ReportGeneBlock {
  gene: string;
  status: string | null;
  diplotype: string | null;
  phenotype: string | null;
  phenotype_short: string;
  phenotype_text: string;
  what: string | null;
  population: string | null;
  n_positions: number | null;
  n_missing: number | null;
  caveats: string[];
  fyi?: ReportDrug[];
  link?: ReportLink;
}

export interface ReportItem {
  id: string;
  kind:
    | "finding"
    | "drug_gene"
    | "trait"
    | "uncalled_gene"
    | "candidate"
    | "reads_carrier"
    | "mito_finding"
    | "mito_check"
    | "gene_copy"
    | "repeat"
    | "carrier_unclear"
    | "exon_cnv";
  /** reads_carrier, mito_*: what the check found (info: mixed mitochondrial positions, not a health item) */
  state?: "carrier" | "finding" | "clear" | "unknown" | "info" | "unclear";
  section?: string;
  tier?: string;
  title: string;
  what?: string | null;
  sure?: string;
  confidence: Confidence;
  todo?: string | null;
  caveats?: string[];
  sensitive?: boolean;
  links?: ReportLink[];
  facts?: Record<string, unknown>;
  // drug_gene
  genes?: ReportGeneBlock[];
  drugs?: ReportDrug[];
  fyi?: ReportDrug[];
  impact?: "high" | "medium";
  // trait
  entry_id?: string;
  category?: string;
  category_title?: string;
  result?: string | null;
  evidence?: string | null;
  reason?: string;
  // uncalled_gene
  gene?: string;
  drugs_text?: string | null;
  n_drugs?: number;
}

/** A repeat locus where every allele was read as normal: listed, not carded. */
export interface ReportRepeatClear {
  locus: string;
  gene: string;
  name: string;
  sensitive: boolean;
  confidence: Confidence;
  /** why the reading is weaker than usual (a locus with near-identical copies elsewhere), or null */
  doubt: string | null;
}

export interface ReportRepeats {
  status: "ok";
  intro: string;
  n_loci: number;
  /** loci with something to say: finding | unclear | info | unknown */
  items: ReportItem[];
  clear: ReportRepeatClear[];
  clear_note: string;
  n_sensitive: number;
  sensitive_note: string | null;
  not_assessed: string;
}

export interface ReportPartNotRun {
  status: "not_run";
  text: string;
  command: string;
  /** checks that do not depend on the screen: carrier part, from the reads; health part, mitochondrial DNA */
  checks?: ReportItem[];
  /** carrier part: the one line about the gene-by-gene carrier screen */
  screen?: ReportCarrierScreenLine;
  /** carrier part: exon-level copy number of the carrier genes */
  exons?: ReportExonsBlock;
}

/** Exon-level copy number of the carrier genes (`genomemo reads exons`; report.py, "exon copies"). Absent when the
 *  step never ran. Items are confident deletions (仅是线索, counted, never in the top list); pointers name an item of
 *  the leads part that shows the same change; `info` covers duplications and weak events (not counted). */
export interface ReportExonsBlock {
  status: "ok";
  line: string;
  items: ReportItem[];
  pointers: { id: string; to: string; text: string }[];
  info?: string;
  link?: ReportLink;
}

/** The report's one line about `genomemo carrier run` (no item, no count). */
export interface ReportCarrierScreenLine {
  status: "ok" | "not_run";
  text: string;
  link?: ReportLink;
  command?: string;
}

export interface ReportFindingsPart {
  status: "ok";
  items: ReportItem[];
  scope: string;
  empty: string;
  /** what was checked and found clear or could not be settled: carrier part, from the reads; health part,
   *  mitochondrial DNA */
  checks?: ReportItem[];
  /** carrier part: the one line about the gene-by-gene carrier screen */
  screen?: ReportCarrierScreenLine;
  /** carrier part: exon-level copy number of the carrier genes */
  exons?: ReportExonsBlock;
}

export interface ReportLowerPart {
  status: "ok";
  counts: Record<string, number>;
  text: string;
  links: ReportLink[];
}

export interface ReportDrugsPart {
  status: "ok";
  pharmcat_version: string | null;
  definitions_version: string | null;
  n_genes: number;
  intro: string;
  items: ReportItem[];
  empty: string;
  no_change: ReportGeneBlock[];
  typical: { genes: string[]; incomplete: string[]; text: string };
  uncalled: ReportItem[];
}

export interface ReportLeadsPart {
  status: "ok";
  items: ReportItem[];
  counts: Record<string, number>;
  total: number;
  rest: string;
  intro: string;
  scope: string;
  empty: string;
  links: ReportLink[];
}

export interface ReportTraitsPart {
  status: "ok";
  panel_version: string | null;
  items: ReportItem[];
  hints: ReportItem[];
  unreadable: ReportItem[];
  intro: string;
}

export interface Report {
  sample: { id: string; label: string; sex: string | null; role: string | null };
  notice: string;
  warning?: string;
  modules: Record<string, { ran: boolean; n_rows: number; version: string | null }>;
  coverage: {
    has_calls: boolean;
    has_callable: boolean;
    callable_bp: number | null;
    genome_bp: number;
    callable_fraction: number | null;
    missing_chroms: string[];
    chroms_with_data: string[];
  };
  summary: {
    counts: Record<Confidence, number>;
    counts_sensitive: Record<Confidence, number>;
    group_labels: Record<Confidence, string>;
    top: string[];
    top_unknown: string | null;
    top_empty: string;
  };
  health: ReportFindingsPart | ReportPartNotRun;
  carrier: ReportFindingsPart | ReportPartNotRun;
  lower: ReportLowerPart | ReportPartNotRun;
  drugs: ReportDrugsPart | ReportPartNotRun;
  /** whole-gene deletions read from depth (CYP2A6, UGT2B17, GSTM1, GSTT1): information, never counted */
  gene_copies?: { status: "ok"; intro: string; items: ReportItem[] } | { status: "not_run" };
  /** repeat expansions sized from the reads; a sensitive locus is hidden whatever its result, clear ones included */
  repeats?: ReportRepeats | { status: "not_run" };
  traits: ReportTraitsPart | ReportPartNotRun;
  leads?: ReportLeadsPart | ReportPartNotRun;
  /** structural-variant leads; null or missing: no SV file registered (or a server older than this page) */
  sv_leads?: ReportLeadsPart | ReportPartNotRun | null;
  ancestry?: AncestryPlain;
  prs?: PrsPlain;
  blind_spots: { kind: "sample" | "method"; title: string; text: string }[];
  next_steps: { kind: string; text: string }[];
  sources: { name: string; label: string; version: string | null }[];
  terms: string[];
}

export type Glossary = Record<string, { term: string; text: string }>;

// ------------------------------------------------------------------ ancestry (`genomemo ancestry run`)

export interface AncestryLine {
  id: "continental" | "east_asia" | "han_cline";
  title: string;
  text: string;
  confidence: Confidence;
}

/** One line of ancestors: the maternal (mitochondrial DNA) or the paternal (Y chromosome) haplogroup. */
export interface LineageLine {
  id: "maternal" | "paternal";
  title: string;
  /** unknown = no_call, no_data or sex_unknown: never a negative */
  state: "called" | "low_confidence" | "unknown" | "not_applicable" | "not_run";
  confidence: Confidence | null;
  haplogroup: string | null;
  text: string;
  /** a deeper branch the tool points at: a hint beside the call, never the call */
  hint?: string;
  note?: string;
  command?: string;
  why: string[];
  facts: {
    status: string;
    clade: string | null;
    depth: number | null;
    subclades_below: number | null;
    tool: string | null;
    tree: string | null;
    input: string | null;
    path: string[];
    /** the module's own wording (English), for the technical details */
    reasons: string[];
    notes: string[];
  };
}

/** Plain-Chinese reading of table `haplogroups` (report.lineages_plain); shared by the report and the 祖源 page. */
export interface LineagesPlain {
  status: "ok" | "not_run";
  text?: string;
  command: string;
  lines?: LineageLine[];
  limits?: string;
}

/** Plain-Chinese reading composed by the backend (report.ancestry_plain); shared with the report page. */
export interface AncestryPlain {
  status: "ok" | "not_run" | "unknown";
  text?: string;
  command?: string;
  lines?: AncestryLine[];
  limits?: string;
  used?: string;
  links?: ReportLink[];
  /** the wider reference groups, one line in the report's ancestry part */
  groups?: AncestryGroupsPlain;
  /** present in the report; the 祖源 page reads AncestryResponse.lineages */
  lineages?: LineagesPlain;
}

export interface AncestrySpread {
  n: number;
  p10: number;
  median: number;
  p90: number;
}

export interface AncestryPoint {
  population: string;
  pc1: number;
  pc2: number;
  cline: number;
}

export interface AncestryValidation {
  n_sites?: number | null;
  n_reference_people?: number | null;
  cline_reliability?: number | null;
  cline_vs_pc1_r_han?: number | null;
  nearest_pop_correct?: Record<string, number> | null;
  own_continent_share?: Record<string, { n: number; median: number; p05: number; min: number }> | null;
  /** the build's record of close relatives taken out of the reference (East Asian part by population) */
  relatives?: AncestryRelatives | null;
}

export interface AncestryRelatives {
  estimator?: string | null;
  cutoff?: number | null;
  cutoff_degree?: string | null;
  rule?: string | null;
  /** pairs among the East Asian founders by degree: first | second | third */
  pairs_east_asian?: Record<string, number>;
  founders?: Record<string, number>;
  removed?: Record<string, number>;
  reference?: Record<string, number>;
  founders_all_groups?: number | null;
  removed_all_groups?: number | null;
}

// ---- the wider reference groups (`genomemo ancestry groups`): a separate, additive answer

/** One cluster of the wider reference: groups this method cannot tell apart, only ever named together. */
export interface AncestryGroupCluster {
  cluster: string;
  /** the cluster's name in the reader's language, groups joined with "+" */
  label: string;
  region: string;
  region_label: string;
  n_people: number;
  groups: { group: string; label: string; project: string; project_label: string; n_people: number; loo_own_cluster: number }[];
}

/** Plain-language reading of `ancestry_group_match` (report.groups_plain); shared with the report page. */
export interface AncestryGroupsPlain {
  status: "ok" | "unclear" | "unknown" | "not_run";
  confidence?: Confidence;
  text?: string;
  command?: string;
  limits?: string;
  used?: string;
  cluster?: string;
  groups_in_cluster?: string[];
  n_groups?: number | null;
  n_clusters?: number | null;
}

export interface AncestryGroups {
  available: boolean;
  /** when not available: reference_missing | not_run */
  reason?: string;
  status?: "ok" | "unclear" | "too_few_sites" | "no_callable";
  n_sites?: number;
  n_assessed?: number;
  notes?: string[];
  margin?: number | null;
  margin_min?: number;
  cluster?: string;
  groups_in_cluster?: string[];
  second_cluster?: string;
  top?: { cluster: string; label: string; score: number }[];
  clusters?: AncestryGroupCluster[];
  reference_version?: string | null;
  computed_at?: string | null;
  validation?: {
    n_sites_used?: number | null;
    n_reference_people?: number | null;
    n_groups?: number | null;
    n_clusters?: number | null;
    loo_cluster?: number | null;
    loo_cluster_east_asia?: number | null;
    loo_group?: number | null;
    loo_group_east_asia?: number | null;
    loo_cluster_named?: number | null;
    share_unclear?: number | null;
    loo_by_region?: Record<string, { n: number; cluster: number; group: number }> | null;
    loo_fewer_sites?: Record<string, { group: number; cluster: number; cluster_east_asia: number }> | null;
    /** the test with no leak: 1000 Genomes people against a reference built from the HGDP people only */
    known_answer?: {
      reference: { people: number; groups: number; clusters: number };
      n_tested: number;
      same_name: Record<string, { n: number; cluster: string | null; named_right: number; named_wrong: number; unclear: number }>;
      same_name_total: { n: number; named_right: number; named_wrong: number; unclear: number };
      absent: { population: string; label?: string; n: number; unclear: number; clusters_named: number };
    } | null;
    /** Hudson's Fst: one population in the two projects, two neighbouring populations, random halves of one */
    fst?: {
      same_name?: Record<string, number>;
      neighbours?: Record<string, number>;
      random_halves?: [number, number];
    } | null;
  };
  plain: AncestryGroupsPlain;
}

export interface AncestryResponse {
  sample: string;
  available: boolean;
  /** when not available: reference_missing | not_run */
  reason?: string;
  status?: "ok" | "too_few_sites" | "no_callable";
  n_panel?: number;
  n_assessed?: number;
  notes?: string[];
  reference_version?: string | null;
  computed_at?: string | null;
  validation?: AncestryValidation;
  continental?: {
    shares: Record<string, number>;
    top_group: string;
    reference_like_you?: { population: string; median: number; p05: number; p95: number };
  };
  east_asia?: { nearest_pop: string; second_pop: string; loglik_per_site: Record<string, number>; pc1: number; pc2: number };
  han_cline?: {
    score: number;
    position: number;
    zone: string;
    marks: Record<string, number>;
    mark_people?: Record<string, number>;
    between?: [string, string];
    nearer?: string;
    at_or_beyond?: string;
    reference: Record<string, AncestrySpread>;
  };
  reference_points?: AncestryPoint[];
  plain: AncestryPlain;
  /** the wider reference groups: its own `available`, built and run separately */
  groups?: AncestryGroups;
  /** maternal and paternal lines: present whatever `available` says (they need no ancestry reference) */
  lineages?: LineagesPlain;
}

// ------------------------------------------------------------------ polygenic scores (`genomemo prs run`)

export type PrsStatus = "ok" | "too_few_sites" | "reference_mismatch" | "not_applicable" | "sex_unknown" | "no_callable";
/** The panel's groups (prs/panel.py GROUPS), in the order they are shown; null for a reference built before them. */
export type PrsGroup = "cardiometabolic" | "cancer" | "other" | "check";

export interface PrsPlainItem {
  id: string;
  title: string;
  pgs_id: string;
  status: PrsStatus;
  kind: "disease" | "quantitative";
  group?: PrsGroup | null;
  evidence: "strong" | "moderate" | "limited";
  confidence?: Confidence;
  text: string;
  /** the same reading without the effect-size detail, for the report */
  short?: string;
  percentile?: number;
  z?: number;
  band?: string;
}

/** Plain-Chinese reading composed by the backend (prs.plain.prs_plain); shared with the report page. */
export interface PrsPlain {
  status: "ok" | "not_run" | "unknown";
  text?: string;
  command?: string;
  intro?: string;
  hint_reason?: string;
  reference?: string;
  items?: PrsPlainItem[];
  skipped?: PrsPlainItem[];
  used?: string;
  limits?: string;
  no_absolute?: string;
  links?: ReportLink[];
}

export interface PrsEffect {
  ppm: string;
  pss: string;
  cohorts: string;
  population: string;
  population_zh: string;
  design: string;
  design_zh: string;
  n: number;
  cases: number | null;
  follow_up?: string;
  metric: "HR" | "OR" | "R2";
  estimate: number;
  ci: [number, number] | null;
  per_sd: boolean;
  unit_note: string;
  covariates: string;
  discrimination?: { metric: string; value: number; ci: [number, number] | null } | null;
  independent: boolean;
}

export interface PrsPopulationCheck {
  n: number;
  mean_raw_z: number;
  mean_adjusted_z: number;
  sd_adjusted_z: number;
  mean_loo_percentile_raw?: number;
  mean_loo_percentile?: number;
  se_mean?: number;
}

export interface PrsScore {
  key: string;
  pgs_id: string;
  pgs_name: string;
  trait_en: string;
  trait_zh: string;
  group?: PrsGroup | null;
  /** what a routine check measures directly (blood pressure, ...), in the reader's language; null otherwise */
  measurement?: string | null;
  kind: "disease" | "quantitative";
  sex: "any" | "female" | "male";
  evidence: "strong" | "moderate" | "limited";
  status: PrsStatus;
  notes: string[];
  coverage: {
    n_variants: number;
    n_rows_file: number;
    n_sites_matched: number;
    n_sites_assessed: number;
    weight_share_matched: number;
    weight_share_assessed: number;
    r_partial: number | null;
  };
  result: { z: number; percentile: number; z_raw: number; percentile_raw: number; pc_r2: number } | null;
  effect: PrsEffect | null;
  context: { kind: string; top: number; bottom: number; to_age: number; source: string } | null;
  publication: { first_author: string; year: number; journal: string; pmid: number; doi: string } | null;
  development: { method: string; gwas_ancestry: string; training: string } | null;
  why: string | null;
  unconfirmed: string[] | null;
  licence: { terms: string | null; source: string | null; verdict: string | null };
  citation: string | null;
  harmonised: string | null;
  matching: Record<string, { n: number; weight_share: number }> | null;
  validation: {
    exact_max_diff_sd: number | null;
    loo_decile_counts: number[] | null;
    loo_chi2_9df: number | null;
    loo_ks_d: number | null;
    loo_ks_d_95: number | null;
    by_population: Record<string, PrsPopulationCheck> | null;
    pop_mean_range_raw: number | null;
    pop_mean_range_adjusted: number | null;
    /** range of the five group means that chance alone gives at these group sizes (labels shuffled) */
    pop_mean_range_chance?: { median: number; p95: number; draws: number } | null;
    /** share of shuffles at least as wide as the adjusted range */
    pop_mean_range_p_adjusted?: number | null;
    pc_r2_full: number | null;
  };
  /** adjusted z of every reference person, in the order of `reference_populations` */
  ref_z?: number[];
}

export interface PrsResponse {
  sample: string;
  available: boolean;
  /** when not available: reference_missing | not_run */
  reason?: string;
  computed_at?: string | null;
  reference?: { text: string; n: number | null; by_population: Record<string, number> | null; version: string | null };
  ancestry?: { status: string | null; share_eas: number | null; threshold: number };
  min_weight_share?: number;
  panel_version?: string | null;
  palindromic_rule?: string | null;
  limits?: string[];
  excluded?: { pgs_id: string; reason: string; terms?: string }[];
  status_counts?: Record<string, number>;
  scores?: PrsScore[];
  reference_populations?: string[];
  population_order?: string[];
  plain: PrsPlain;
}

/** One row of `mito_variants`: a chrM allele worth showing, with its share of reads. */
export interface MitoVariant {
  pos: number;
  ref: string;
  alt: string;
  kinds: string[];
  share: number | null;
  state: string;
  status: string | null;
  flags: string[];
  filter: string | null;
  dp: number | null;
  alt_reads: number | null;
  in_callable: boolean | null;
  read_checked: boolean | null;
  mt_rnr1_allele: string | null;
  gene: string | null;
  rsid: string | null;
  sig: string | null;
  stars: number | null;
  conditions: string | null;
  tier: string | null;
  reasons: string[];
}

export interface MitoSummary {
  status: string;
  input: string | null;
  median_depth: number | null;
  n_calls: number | null;
  n_homoplasmic: number | null;
  n_heteroplasmy: number | null;
  n_uncertain: number | null;
  n_likely_artefact: number | null;
  n_low_level: number | null;
  mixture_suspected: boolean | null;
  mt_rnr1_status: string | null;
  mt_rnr1_allele: string | null;
  pharmcat_version: string | null;
  gnomad_version: string | null;
}

/** GET /api/samples/{id}/mito. `available: false`: the module never ran, which is not a result. */
export interface MitoResponse {
  sample: string;
  available: boolean;
  command: string;
  summary?: MitoSummary;
  variants?: MitoVariant[];
  /** the same plain entries the report shows */
  checks?: ReportItem[];
}

// ---------------------------------------------------------------- carrier screening (genomemo carrier run)

export type CarrierStatus = "carrier" | "see_findings" | "unclear" | "none_found" | "not_assessable";

export interface CarrierNotSeen {
  key: string;
  /** plain Chinese, may carry glossary markup */
  text: string;
}

export interface CarrierGene {
  gene: string;
  paper_symbol: string | null;
  table_no: number | null;
  inheritance: "AR" | "XL";
  condition_zh: string;
  conditions: string[] | null;
  status: CarrierStatus | string;
  pattern: string | null;
  confidence: Confidence;
  reasons: string[] | null;
  /** FMR1 when the repeats were sized: hidden until the reader chooses to see sensitive items, never counted */
  sensitive: boolean;
  module: string | null;
  basis: string | null;
  /** one plain sentence: what the status rests on */
  note: string;
  coverage: {
    coverage_level: "good" | "partial" | "poor" | "none" | string;
    cds_bp: number | null;
    cds_callable_share: number | null;
    cds_hard_to_map_share: number | null;
    plp_sites: number | null;
    plp_sites_assessable: number | null;
    plp2_sites: number | null;
    plp2_sites_assessable: number | null;
  };
  not_seen: CarrierNotSeen[];
  leads: { source: string; ref: string; tier: string | null; kind: string | null }[];
  lead_note: string | null;
  review_note: string | null;
  /** the paper's own carrier-frequency column, as the paper's */
  paper_frequency: string | null;
  /** where a see_findings / unclear result is worded (this view does not re-word it) */
  link: ReportLink | null;
  /** exon-level copy number (`genomemo reads exons`): called | low_confidence | no_call | not_run | not_read (the
   *  five genes outside its scope) */
  exon_status?: string | null;
  exons_read?: number | null;
  exons_total?: number | null;
  /** the gene's exon-level line: exons read and nothing seen with the limits, cannot tell, or not run */
  exon_line?: string | null;
  /** weak events and duplications from depth: a note that changes no status */
  exon_note?: string | null;
  /** CFTR only: whether its 5T tract was also counted in the reads (genomemo reads cftr-tract) */
  tract_note?: string | null;
}

/** One reported exon-level change on the carrier page (sensitive rows left out). */
export interface CarrierExonEvent {
  gene: string;
  condition: string;
  status: string;
  kind: "deletion" | "duplication" | string;
  /** confident | weak (read depth), or the SV lead's tier (source sv_leads) */
  level: string | null;
  source: "exon_copies" | "sv_leads" | string;
  ref: string | null;
  first_rank: number | null;
  last_rank: number | null;
  copies: number | null;
  expected: number | null;
  /** a deletion that makes the gene unclear; the rest are notes */
  sets_status: boolean;
  confidence: Confidence;
  text: string;
}

export interface CarrierExons {
  ran: boolean;
  command: string;
  line: string;
  limits?: string;
  events?: CarrierExonEvent[];
  n_genes_read?: number;
  n_no_call?: number;
  not_clinical?: string;
}

/** GET /api/samples/{id}/carrier. `available: false`: the step never ran, which is not a result. */
export interface CarrierResponse {
  sample: string;
  available: boolean;
  command: string;
  run?: Record<string, unknown> & { version?: string; ingested_at?: string; sex?: string | null };
  intro?: string;
  not_clinical?: string;
  negative?: string;
  list_note?: string;
  freq_note?: string;
  sex_note?: string | null;
  /** carrier rows of the clinical findings in genes the list does not hold */
  off_list_note?: string | null;
  general_not_seen?: CarrierNotSeen[];
  summary?: {
    counts: Record<CarrierStatus, number>;
    n_genes: number;
    n_counted: number;
    hidden_genes: string[];
    sentence: string;
    hidden_note?: string;
  };
  /** report-style items: the carrier genes first, then the unclear ones */
  cards?: ReportItem[];
  genes?: CarrierGene[];
  /** read-based steps that did not run for this sample, as commands */
  missing_steps?: string[];
  /** exon-level copy number of the carrier genes: what ran and the short list of reported events */
  exons?: CarrierExons;
  panel?: { citation: string | null; pmid: number | null; read: string | null; version: string | null; counts: Record<string, number> };
}
