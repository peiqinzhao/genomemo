import { useApi } from "../api/client";
import type { FindingsResponse } from "../api/types";
import { GeneSearchBox } from "../components/GeneSearchBox";
import { PageHeader, Section } from "../components/ui";
import { TIERS } from "../lib/labels";
import { SLink, useSample } from "../lib/sample";

// Entry points only; nothing about any sample is embedded here.
const EXAMPLES: { symbol: string; note: string }[] = [
  { symbol: "BRCA1", note: "遗传性乳腺癌/卵巢癌" },
  { symbol: "BRCA2", note: "遗传性乳腺癌/卵巢癌" },
  { symbol: "MLH1", note: "林奇综合征" },
  { symbol: "LDLR", note: "家族性高胆固醇血症" },
  { symbol: "APOE", note: "脂代谢、阿尔茨海默病风险" },
  { symbol: "GJB2", note: "遗传性耳聋" },
  { symbol: "SLC25A13", note: "希特林蛋白缺乏症" },
  { symbol: "HBB", note: "β 地中海贫血" },
  { symbol: "ALDH2", note: "乙醛代谢（喝酒脸红）" },
  { symbol: "CFTR", note: "囊性纤维化" },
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
        title="基因查询"
        lead="查看一个基因在这个样本中能评估多少、已知有多少致病变异、以及样本实际携带了哪些变异。"
      />
      <GeneSearchBox autoFocus />

      {fromFindings.size ? (
        <Section title="本样本临床发现涉及的基因" sub="来自“临床发现”页中前四个分级。">
          <div className="chip-row">
            {[...fromFindings.entries()].map(([g, tier]) => (
              <SLink key={g} to={`/gene/${encodeURIComponent(g)}`} className={`chip tier-${tier}`}>
                <span className="mono">{g}</span>
                <span className="chip-note">{TIERS.find((t) => t.id === tier)?.short}</span>
              </SLink>
            ))}
          </div>
        </Section>
      ) : null}

      <Section title="常被问到的基因" sub="只是入口示例，与样本结果无关。">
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
