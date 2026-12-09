// Two languages for everything the page shows: Chinese (zh) and English (en).
//
// Both versions sit side by side where the text is used:
//
//   t("临床发现", "Clinical findings")
//   <p>{t("没有发现", "Nothing found")}</p>
//   t(<>这是<strong>重点</strong></>, <>This is <strong>the point</strong></>)
//
// The language is read once when the page loads (the stored choice, then `?lang=`, then the
// browser's language) and never changes while the page is open: switching stores the choice
// and reloads. That is why t() may be called anywhere, including in module-level tables.
// The same language is sent to the API with every request (LANG_HEADERS), so the text the
// backend writes matches the page.
//
// Rules, checked by `npm run i18n-check`: Chinese appears only as the first argument of t();
// the English side holds no Chinese; numbers written as digits agree on both sides. A text that
// must hold Chinese in both languages is wrapped in keep().

export type Lang = "zh" | "en";

const KEY = "lg-lang";

function parse(value: string | null | undefined): Lang | null {
  const head = (value ?? "").trim().toLowerCase().split(/[-_]/)[0];
  return head === "zh" || head === "en" ? head : null;
}

function initial(): Lang {
  let stored: Lang | null = null;
  try {
    const fromUrl = parse(new URLSearchParams(window.location.search).get("lang"));
    if (fromUrl) localStorage.setItem(KEY, fromUrl);
    stored = parse(localStorage.getItem(KEY));
  } catch {
    /* storage unavailable: fall through to the browser's language */
  }
  if (stored) return stored;
  return typeof navigator !== "undefined" && parse(navigator.language) === "zh" ? "zh" : "en";
}

/** The language of this page load. */
export const lang: Lang = initial();

if (typeof document !== "undefined") document.documentElement.lang = lang === "en" ? "en" : "zh-CN";

/** The Chinese or the English version of a text (or of any value: a node, a list, a table). */
export function t<T>(zh: T, en: T): T {
  return lang === "en" ? en : zh;
}

/** A text that is deliberately the same in both languages and may hold Chinese: the name of the other
 *  language on the language button, a character class. Marks it for the check; returns it unchanged. */
export function keep<T>(text: T): T {
  return text;
}

/** "1 copy", "2 copies": the count with the right English noun form. */
export function plural(n: number, one: string, many: string): string {
  return `${n} ${n === 1 ? one : many}`;
}

/** Store the choice and reload, so every table and every request follows it. */
export function setLang(next: Lang): void {
  try {
    localStorage.setItem(KEY, next);
  } catch {
    /* storage unavailable: the URL parameter below still carries the choice for this load */
  }
  const url = new URL(window.location.href);
  url.searchParams.delete("lang");
  if (parse(readStored()) !== next) url.searchParams.set("lang", next);
  window.location.assign(url.toString());
}

function readStored(): string | null {
  try {
    return localStorage.getItem(KEY);
  } catch {
    return null;
  }
}

/** Sent with every API request. */
export const LANG_HEADERS: Record<string, string> = { "X-Genomemo-Lang": lang };
