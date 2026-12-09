import { useApi } from "../api/client";
import type { FindingsResponse } from "../api/types";
import { GeneSearchBox } from "../components/GeneSearchBox";
import { PageHeader, Section } from "../components/ui";
import { t } from "../lib/i18n";
import { TIERS } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

// Entry points only; nothing about any sample is embedded here.
const EXAMPLES: { symbol: string; note: string }[] = [
  { symbol: "BRCA1", note: t("遗传性乳腺癌/卵巢癌", "Hereditary breast/ovarian cancer") },
  { symbol: "BRCA2", note: t("遗传性乳腺癌/卵巢癌", "Hereditary breast/ovarian cancer") },
  { symbol: "MLH1", note: t("林奇综合征", "Lynch syndrome") },
  { symbol: "LDLR", note: t("家族性高胆固醇血症", "Familial hypercholesterolaemia") },
  { symbol: "APOE", note: t("脂代谢、阿尔茨海默病风险", "Lipid metabolism, Alzheimer's disease risk") },
  { symbol: "GJB2", note: t("遗传性耳聋", "Hereditary deafness") },
  { symbol: "SLC25A13", note: t("希特林蛋白缺乏症", "Citrin deficiency") },
  { symbol: "HBB", note: t("β 地中海贫血", "β-thalassaemia") },
  { symbol: "ALDH2", note: t("乙醛代谢（喝酒脸红）", "Acetaldehyde metabolism (alcohol flush)") },
  { symbol: "CFTR", note: t("囊性纤维化", "Cystic fibrosis") },
];

export default function GeneSearch() {
  const { sample } = useSample();
  const id = sample!.id;
  const findings = useApi<FindingsResponse>(`/api/samples/${id}/findings`);
  const fromFindings = new Map<string, string>();
  for (const f of findings.data?.rows ?? []) {
    if (!f.gene || !["act", "look", "carrier", "info"].includes(String(f.tier))) continue;
    if (!fromFindings.has(f.gene)) fromFindings.set(f.gene, String(f.tier));
  }

  return (
    <div className="page">
      <PageHeader
        title={t("基因查询", "Gene lookup")}
        lead={t(
          "查看一个基因在这个样本中能评估多少、已知有多少致病变异、以及样本实际携带了哪些变异。",
          "See how much of one gene could be assessed in this sample, how many known pathogenic variants it has, and which variants the sample actually carries.",
        )}
      />
      <GeneSearchBox autoFocus />

      {fromFindings.size ? (
        <Section
          title={t("本样本临床发现涉及的基因", "Genes in this sample's clinical findings")}
          sub={t("来自“临床发现”页中前四个分级。", "From the first four levels of the Clinical findings page.")}
        >
          <div className="chip-row">
            {[...fromFindings.entries()].map(([g, tier]) => (
              <SLink key={g} to={`/gene/${encodeURIComponent(g)}`} className={`chip tier-${tier}`}>
                <span className="mono">{g}</span>
                <span className="chip-note">{TIERS.find((x) => x.id === tier)?.short}</span>
              </SLink>
            ))}
          </div>
        </Section>
      ) : null}

      <Section
        title={t("常被问到的基因", "Genes people often ask about")}
        sub={t("只是入口示例，与样本结果无关。", "Examples to start from only; they have nothing to do with the sample's results.")}
      >
        <div className="chip-row">
          {EXAMPLES.map((e) => (
            <SLink key={e.symbol} to={`/gene/${e.symbol}`} className="chip">
              <span className="mono">{e.symbol}</span>
              <span className="chip-note">{e.note}</span>
            </SLink>
          ))}
        </div>
      </Section>
    </div>
  );
}
