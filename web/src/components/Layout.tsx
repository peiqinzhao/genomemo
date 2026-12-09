import { useEffect, useRef, useState, type ReactNode, type RefObject } from "react";
import { useLocation } from "react-router";
import { keep, lang, setLang, t } from "../lib/i18n";
import { SNavLink, useSample } from "../lib/sample";
import { Icon } from "./Icon";

const NAV = [
  { to: "/", label: t("报告", "Report"), icon: "report", end: true },
  { to: "/chat", label: t("提问", "Ask"), icon: "chat" },
  { to: "/data", label: t("数据概况", "Data overview"), icon: "data" },
  { to: "/findings", label: t("临床发现", "Clinical findings"), icon: "clinic" },
  { to: "/leads", label: t("罕见变异线索", "Rare-variant leads"), icon: "lead" },
  { to: "/pgx", label: t("用药", "Drugs"), icon: "pill" },
  { to: "/traits", label: t("性状", "Traits"), icon: "trait" },
  { to: "/prs", label: t("多基因评分", "Polygenic scores"), icon: "curve" },
  { to: "/ancestry", label: t("祖源", "Ancestry"), icon: "globe" },
  { to: "/gene", label: t("基因查询", "Gene lookup"), icon: "gene" },
  { to: "/variant", label: t("位点查询", "Site lookup"), icon: "locus" },
  { to: "/variants", label: t("变异浏览", "Variant browser"), icon: "table" },
  { to: "/notebook", label: t("已回答的问题", "Answered questions"), icon: "book" },
];

type Theme = "auto" | "light" | "dark";

function useTheme(): [Theme, () => void] {
  const [theme, setTheme] = useState<Theme>(() => {
    try {
      const stored = localStorage.getItem("lg-theme");
      return stored === "light" || stored === "dark" ? stored : "auto";
    } catch {
      return "auto";
    }
  });
  useEffect(() => {
    const root = document.documentElement;
    if (theme === "auto") root.removeAttribute("data-theme");
    else root.setAttribute("data-theme", theme);
    try {
      if (theme === "auto") localStorage.removeItem("lg-theme");
      else localStorage.setItem("lg-theme", theme);
    } catch {
      /* storage unavailable */
    }
  }, [theme]);
  const cycle = () => setTheme((current) => (current === "auto" ? "light" : current === "light" ? "dark" : "auto"));
  return [theme, cycle];
}

const THEME_LABEL: Record<Theme, string> = t(
  { auto: "跟随系统", light: "浅色", dark: "深色" },
  { auto: "follows the system", light: "light", dark: "dark" },
);
const THEME_ICON: Record<Theme, string> = { auto: "auto", light: "sun", dark: "moon" };

function SampleSelect() {
  const { meta, sample, setSample } = useSample();
  const samples = meta.data?.samples ?? [];
  if (!samples.length) return <span className="sample-select muted">{meta.error ? t("样本列表不可用", "Sample list unavailable") : t("加载样本…", "Loading samples…")}</span>;
  return (
    <label className="sample-select">
      <span className="sample-select-label">{t("样本", "Sample")}</span>
      <select value={sample?.id ?? ""} onChange={(e) => setSample(e.target.value)} aria-label={t("选择样本", "Choose a sample")}>
        {samples.map((s) => (
          <option key={s.id} value={s.id}>
            {s.id}
            {s.role === "test" ? t("（公开测试样本）", " (public test sample)") : ""}
          </option>
        ))}
      </select>
    </label>
  );
}

export function DisclaimerDialog({ dialogRef }: { dialogRef: RefObject<HTMLDialogElement | null> }) {
  return (
    <dialog ref={dialogRef} className="dialog" aria-labelledby="disclaimer-title">
      <form method="dialog">
        <div className="dialog-head">
          <h2 id="disclaimer-title">
            <Icon name="shield" size={20} /> {t("这不是临床检测", "This is not a clinical test")}
          </h2>
          <button className="icon-btn" aria-label={t("关闭", "Close")} value="close">
            <Icon name="close" />
          </button>
        </div>
        <ul className="dialog-list">
          <li>
            {t(
              "这里的结果来自研究级的测序数据和公开数据库，没有经过临床实验室的验证流程，不能作为诊断依据。",
              "The results here come from research-grade sequencing data and public databases. They have not gone through a clinical laboratory's validation process and cannot be used as a basis for diagnosis.",
            )}
          </li>
          <li>
            {t(
              <>
                任何可能影响医疗决定的发现（致病变异、携带者状态、用药建议等），都需要先在<strong>有资质的临床实验室复核</strong>，
                并与医生或遗传咨询师讨论后再采取行动。
              </>,
              <>
                Any finding that could affect a medical decision (a disease-causing variant, carrier status, a drug recommendation
                and so on) must first be <strong>confirmed by an accredited clinical laboratory</strong> and discussed with a doctor or
                genetic counsellor before you act on it.
              </>,
            )}
          </li>
          <li>
            {t(
              "不要根据本页内容自行开始、停止或调整任何药物。",
              "Do not start, stop or change any medicine on your own on the basis of this page.",
            )}
          </li>
          <li>
            {t(
              "“没有发现”不等于“没有风险”：部分基因组不可评估；结构变异、拷贝数、HLA 分型、重复扩增和有假基因的区域，小变异列表看不到。其中一部分在有原始读段时由专门的步骤去看，结果在报告页；那一步没有运行的，仍然是未知。",
              '"Nothing found" does not mean "no risk": part of the genome could not be assessed, and structural variants, copy number, HLA types, repeat expansions and regions with a pseudogene cannot be seen in the list of small variants. Some of them are looked at by dedicated steps when the raw reads are available, and the results are on the report page; where such a step did not run, the answer is still unknown.',
            )}
          </li>
          <li>
            {t(
              "所有数据只在本机处理；点击外部链接（ClinVar、dbSNP、gnomAD 等）时，只会发送公开的标识符。",
              "All data are processed on this computer only; when you click an external link (ClinVar, dbSNP, gnomAD and others), only public identifiers are sent.",
            )}
          </li>
        </ul>
        <div className="dialog-foot">
          <button className="btn" value="close">
            {t("我知道了", "I understand")}
          </button>
        </div>
      </form>
    </dialog>
  );
}

export function Layout({ children }: { children: ReactNode }) {
  const [theme, cycleTheme] = useTheme();
  const dialogRef = useRef<HTMLDialogElement>(null);
  const location = useLocation();
  const mainRef = useRef<HTMLElement>(null);
  const { sample } = useSample();

  // Move focus to the page on navigation so keyboard and screen-reader users land in the content.
  const first = useRef(true);
  useEffect(() => {
    if (first.current) {
      first.current = false;
      return;
    }
    if (!location.hash) {
      window.scrollTo(0, 0);
      mainRef.current?.focus({ preventScroll: true });
    }
  }, [location.pathname, location.hash]);

  const openDisclaimer = () => dialogRef.current?.showModal();

  return (
    <div className="app">
      <a className="skip-link" href="#main">
        {t("跳到主要内容", "Skip to main content")}
      </a>
      <aside className="sidebar">
        <div className="brand">
          <Icon name="gene" size={22} />
          <div>
            <div className="brand-name">genomemo</div>
            <div className="brand-sub">{t("个人基因组 · 本地", "Personal genome · local")}</div>
          </div>
        </div>
        <nav aria-label={t("主导航", "Main navigation")}>
          <ul className="nav">
            {NAV.map((n) => (
              <li key={n.to}>
                <SNavLink to={n.to} end={n.end} className={({ isActive }) => (isActive ? "nav-link active" : "nav-link")}>
                  <Icon name={n.icon} size={18} />
                  <span>{n.label}</span>
                </SNavLink>
              </li>
            ))}
          </ul>
        </nav>
        <button type="button" className="sidebar-note" onClick={openDisclaimer}>
          <Icon name="shield" size={16} />
          <span>
            {t(
              <>
                <strong>非临床检测。</strong>任何医疗决定前，结果需经临床实验室确认。
              </>,
              <>
                <strong>Not a clinical test.</strong> Before any medical decision, the results must be confirmed by a clinical
                laboratory.
              </>,
            )}
          </span>
        </button>
      </aside>

      <div className="main-col">
        <header className="topbar">
          <SampleSelect />
          {sample?.role === "test" ? (
            <span className="pill pill-neutral topbar-tag" title={sample.label}>
              {t(<>公开测试样本 · {sample.label}</>, <>Public test sample · {sample.label}</>)}
            </span>
          ) : null}
          <div className="topbar-right">
            <button type="button" className="disclaimer-chip" onClick={openDisclaimer}>
              <Icon name="shield" size={15} />
              {t("非临床检测", "Not a clinical test")}
            </button>
            <button
              type="button"
              className="lang-btn"
              onClick={() => setLang(lang === "en" ? "zh" : "en")}
              lang={lang === "en" ? "zh-CN" : "en"}
              aria-label={lang === "en" ? keep("切换到中文") : "Switch to English"}
              title={lang === "en" ? keep("切换到中文") : "Switch to English"}
            >
              {lang === "en" ? keep("中文") : "EN"}
            </button>
            <button
              type="button"
              className="icon-btn"
              onClick={cycleTheme}
              aria-label={t(`配色：${THEME_LABEL[theme]}（点击切换）`, `Colour scheme: ${THEME_LABEL[theme]} (click to change)`)}
              title={t(`配色：${THEME_LABEL[theme]}`, `Colour scheme: ${THEME_LABEL[theme]}`)}
            >
              <Icon name={THEME_ICON[theme]} size={18} />
            </button>
          </div>
        </header>
        <main id="main" ref={mainRef} tabIndex={-1} className="main">
          {children}
        </main>
        <footer className="footer">
          <span>
            {t(
              <>
                genomemo 本地报告 · 数据只在本机处理 · <strong>非临床检测</strong>：发现需经临床实验室确认后，才能用于任何医疗决定。
              </>,
              <>
                genomemo local report · data are processed on this computer only · <strong>not a clinical test</strong>: findings
                must be confirmed by a clinical laboratory before they are used for any medical decision.
              </>,
            )}
          </span>
          <button type="button" className="link-btn" onClick={openDisclaimer}>
            {t("完整说明", "Full notice")}
          </button>
        </footer>
      </div>
      <DisclaimerDialog dialogRef={dialogRef} />
    </div>
  );
}
