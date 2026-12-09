import { useEffect, useId, useRef, useState, type KeyboardEvent } from "react";
import { useNavigate } from "react-router";
import { apiGet, withQuery } from "../api/client";
import { t } from "../lib/i18n";
import type { GeneHit } from "../api/types";
import { useSample } from "../lib/sample";
import { Icon } from "./Icon";

/** ARIA combobox over /api/genes/search. Enter opens the highlighted gene, or the typed symbol. */
export function GeneSearchBox({ autoFocus = false, initial = "" }: { autoFocus?: boolean; initial?: string }) {
  const [q, setQ] = useState(initial);
  const [hits, setHits] = useState<GeneHit[]>([]);
  const [open, setOpen] = useState(false);
  const [active, setActive] = useState(-1);
  const [failed, setFailed] = useState(false);
  const [busy, setBusy] = useState(false);
  const listId = useId();
  const navigate = useNavigate();
  const { to } = useSample();
  const boxRef = useRef<HTMLDivElement>(null);

  useEffect(() => {
    const term = q.trim();
    if (!term) {
      setHits([]);
      setBusy(false);
      return;
    }
    const ctl = new AbortController();
    setBusy(true);
    const timer = setTimeout(() => {
      apiGet<GeneHit[]>(withQuery("/api/genes/search", { q: term, limit: 12 }), ctl.signal)
        .then((h) => {
          setHits(h);
          setFailed(false);
          setActive(h.length ? 0 : -1);
          setBusy(false);
        })
        .catch((e: Error) => {
          if (e.name === "AbortError") return;
          setFailed(true);
          setHits([]);
          setBusy(false);
        });
    }, 140);
    return () => {
      clearTimeout(timer);
      ctl.abort();
    };
  }, [q]);

  useEffect(() => {
    const onDoc = (e: MouseEvent) => {
      if (boxRef.current && !boxRef.current.contains(e.target as Node)) setOpen(false);
    };
    document.addEventListener("mousedown", onDoc);
    return () => document.removeEventListener("mousedown", onDoc);
  }, []);

  const go = (symbol: string) => {
    setOpen(false);
    navigate(to(`/gene/${encodeURIComponent(symbol)}`));
  };

  const onKey = (e: KeyboardEvent<HTMLInputElement>) => {
    if (e.key === "ArrowDown") {
      e.preventDefault();
      setOpen(true);
      setActive((a) => Math.min(hits.length - 1, a + 1));
    } else if (e.key === "ArrowUp") {
      e.preventDefault();
      setActive((a) => Math.max(0, a - 1));
    } else if (e.key === "Enter") {
      e.preventDefault();
      if (open && active >= 0 && hits[active]) go(hits[active].symbol);
      else if (q.trim()) go(q.trim().toUpperCase());
    } else if (e.key === "Escape") {
      setOpen(false);
    }
  };

  const showList = open && q.trim().length > 0;

  return (
    <div className="combo" ref={boxRef}>
      <label className="search-field search-field-lg">
        <Icon name="search" size={18} />
        <span className="sr-only">{t("基因符号", "Gene symbol")}</span>
        <input
          role="combobox"
          aria-expanded={showList}
          aria-controls={listId}
          aria-autocomplete="list"
          aria-activedescendant={showList && active >= 0 ? `${listId}-${active}` : undefined}
          autoFocus={autoFocus}
          autoComplete="off"
          spellCheck={false}
          value={q}
          placeholder={t("输入基因符号，例如 BRCA2、CFTR、APOE", "Type a gene symbol, for example BRCA2, CFTR, APOE")}
          onChange={(e) => {
            setQ(e.target.value);
            setOpen(true);
          }}
          onFocus={() => setOpen(true)}
          onKeyDown={onKey}
        />
      </label>
      {showList ? (
        <ul className="combo-list" id={listId} role="listbox" aria-label={t("匹配的基因", "Matching genes")}>
          {hits.map((h, i) => (
            <li
              key={h.gene_id}
              id={`${listId}-${i}`}
              role="option"
              aria-selected={i === active}
              className={i === active ? "is-active" : ""}
              onMouseEnter={() => setActive(i)}
              onMouseDown={(e) => {
                e.preventDefault();
                go(h.symbol);
              }}
            >
              <span className="combo-sym mono">{h.symbol}</span>
              <span className="combo-desc">{h.description ?? ""}</span>
              <span className="combo-meta">
                {h.biotype === "protein_coding" ? t("蛋白编码", "protein coding") : (h.biotype ?? "").replace(/_/g, " ")}
                {h.chrom ? ` · ${h.chrom}` : ""}
              </span>
            </li>
          ))}
          {!hits.length ? (
            <li className="combo-empty" role="option" aria-selected={false} aria-disabled>
              {busy
                ? t("搜索中…", "Searching…")
                : failed
                  ? t("搜索失败：无法连接本地 API", "Search failed: cannot connect to the local API")
                  : t("没有以此开头的基因符号", "No gene symbol starts with this")}
            </li>
          ) : null}
        </ul>
      ) : null}
    </div>
  );
}
