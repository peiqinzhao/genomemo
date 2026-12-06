import { useEffect, useRef, useState, type ReactNode, type RefObject } from "react";
import { useLocation } from "react-router";
import { SNavLink, useSample } from "../lib/sample";
import { Icon } from "./Icon";

const NAV = [
  { to: "/", label: "报告", icon: "report", end: true },
  { to: "/chat", label: "提问", icon: "chat" },
  { to: "/data", label: "数据概况", icon: "data" },
  { to: "/findings", label: "临床发现", icon: "clinic" },
  { to: "/leads", label: "罕见变异线索", icon: "lead" },
  { to: "/pgx", label: "用药", icon: "pill" },
  { to: "/traits", label: "性状", icon: "trait" },
  { to: "/prs", label: "多基因评分", icon: "curve" },
  { to: "/ancestry", label: "祖源", icon: "globe" },
  { to: "/gene", label: "基因查询", icon: "gene" },
  { to: "/variant", label: "位点查询", icon: "locus" },
  { to: "/variants", label: "变异浏览", icon: "table" },
  { to: "/notebook", label: "已回答的问题", icon: "book" },
];

type Theme = "auto" | "light" | "dark";

function useTheme(): [Theme, () => void] {
  const [theme, setTheme] = useState<Theme>(() => {
    try {
      const t = localStorage.getItem("lg-theme");
      return t === "light" || t === "dark" ? t : "auto";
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
  const cycle = () => setTheme((t) => (t === "auto" ? "light" : t === "light" ? "dark" : "auto"));
  return [theme, cycle];
}

const THEME_LABEL: Record<Theme, string> = { auto: "跟随系统", light: "浅色", dark: "深色" };
const THEME_ICON: Record<Theme, string> = { auto: "auto", light: "sun", dark: "moon" };

function SampleSelect() {
  const { meta, sample, setSample } = useSample();
  const samples = meta.data?.samples ?? [];
  if (!samples.length) return <span className="sample-select muted">{meta.error ? "样本列表不可用" : "加载样本…"}</span>;
  return (
    <label className="sample-select">
      <span className="sample-select-label">样本</span>
      <select value={sample?.id ?? ""} onChange={(e) => setSample(e.target.value)} aria-label="选择样本">
        {samples.map((s) => (
          <option key={s.id} value={s.id}>
            {s.id}
            {s.role === "test" ? "（公开测试样本）" : ""}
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
            <Icon name="shield" size={20} /> 这不是临床检测
          </h2>
          <button className="icon-btn" aria-label="关闭" value="close">
            <Icon name="close" />
          </button>
        </div>
        <ul className="dialog-list">
          <li>这里的结果来自研究级的测序数据和公开数据库，没有经过临床实验室的验证流程，不能作为诊断依据。</li>
          <li>
            任何可能影响医疗决定的发现（致病变异、携带者状态、用药建议等），都需要先在<strong>有资质的临床实验室复核</strong>，
            并与医生或遗传咨询师讨论后再采取行动。
          </li>
          <li>不要根据本页内容自行开始、停止或调整任何药物。</li>
          <li>
            “没有发现”不等于“没有风险”：部分基因组不可评估；结构变异、拷贝数、HLA 分型、重复扩增和有假基因的区域，这份数据看不到。
          </li>
          <li>所有数据只在本机处理；点击外部链接（ClinVar、dbSNP、gnomAD 等）时，只会发送公开的标识符。</li>
        </ul>
        <div className="dialog-foot">
          <button className="btn" value="close">
            我知道了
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
        跳到主要内容
      </a>
      <aside className="sidebar">
        <div className="brand">
          <Icon name="gene" size={22} />
          <div>
            <div className="brand-name">genomemo</div>
            <div className="brand-sub">个人基因组 · 本地</div>
          </div>
        </div>
        <nav aria-label="主导航">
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
            <strong>非临床检测。</strong>任何医疗决定前，结果需经临床实验室确认。
          </span>
        </button>
      </aside>

      <div className="main-col">
        <header className="topbar">
          <SampleSelect />
          {sample?.role === "test" ? (
            <span className="pill pill-neutral topbar-tag" title={sample.label}>
              公开测试样本 · {sample.label}
            </span>
          ) : null}
          <div className="topbar-right">
            <button type="button" className="disclaimer-chip" onClick={openDisclaimer}>
              <Icon name="shield" size={15} />
              非临床检测
            </button>
            <button
              type="button"
              className="icon-btn"
              onClick={cycleTheme}
              aria-label={`配色：${THEME_LABEL[theme]}（点击切换）`}
              title={`配色：${THEME_LABEL[theme]}`}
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
            genomemo 本地报告 · 数据只在本机处理 · <strong>非临床检测</strong>：发现需经临床实验室确认后，才能用于任何医疗决定。
          </span>
          <button type="button" className="link-btn" onClick={openDisclaimer}>
            完整说明
          </button>
        </footer>
      </div>
      <DisclaimerDialog dialogRef={dialogRef} />
    </div>
  );
}
