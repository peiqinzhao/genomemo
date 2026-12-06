import { useEffect, useId, useLayoutEffect, useRef, useState, type KeyboardEvent, type ReactNode } from "react";
import { apiGet } from "../api/client";
import type { Glossary } from "../api/types";

// Plain-language explanations of jargon (GET /api/glossary, from panels/plain_language.yaml).
// Loaded once per session and shared by every <Term>.

let cache: Glossary | null = null;
let pending: Promise<Glossary> | null = null;

function loadGlossary(): Promise<Glossary> {
  pending ??= apiGet<Glossary>("/api/glossary").then(
    (g) => (cache = g),
    (e) => {
      pending = null; // try again on the next mount
      throw e;
    },
  );
  return pending;
}

export function useGlossary(): Glossary | null {
  const [g, setG] = useState<Glossary | null>(cache);
  useEffect(() => {
    if (cache) return;
    let live = true;
    loadGlossary()
      .then((x) => live && setG(x))
      .catch(() => {
        /* without a glossary, terms render as plain text */
      });
    return () => {
      live = false;
    };
  }, []);
  return g;
}

/**
 * A word with a plain explanation: shown on mouse hover, keyboard focus, or tap/click.
 * Escape or moving away closes it. Prints as plain text with a dotted underline.
 */
export function Term({ k, children }: { k: string; children?: ReactNode }) {
  const glossary = useGlossary();
  const entry = glossary?.[k];
  const [open, setOpen] = useState(false);
  const [shift, setShift] = useState(0);
  const pointer = useRef<string>("mouse");
  const tipRef = useRef<HTMLSpanElement>(null);
  const id = useId();

  // Keep the bubble inside the viewport on narrow screens.
  useLayoutEffect(() => {
    if (!open || !tipRef.current) return;
    const r = tipRef.current.getBoundingClientRect();
    const margin = 8;
    // On phones an overflowing bubble widens the layout viewport, so measure the visible one.
    const vw = Math.min(window.innerWidth, document.documentElement.clientWidth, window.visualViewport?.width ?? Infinity);
    if (r.right > vw - margin) setShift(Math.max(margin - r.left, vw - margin - r.right));
    else if (r.left < margin) setShift(margin - r.left);
  }, [open]);
  useEffect(() => {
    if (!open) setShift(0);
  }, [open]);

  const label = children ?? entry?.term ?? k;
  if (!entry) return <>{label}</>;

  const onKey = (e: KeyboardEvent) => {
    if (e.key === "Escape") setOpen(false);
    if (e.key === "Enter" || e.key === " ") {
      e.preventDefault();
      setOpen((o) => !o);
    }
  };

  return (
    <span
      className={`term ${open ? "is-open" : ""}`}
      tabIndex={0}
      role="button"
      aria-expanded={open}
      aria-describedby={open ? id : undefined}
      onPointerDown={(e) => (pointer.current = e.pointerType)}
      onPointerEnter={(e) => e.pointerType === "mouse" && setOpen(true)}
      onPointerLeave={(e) => e.pointerType === "mouse" && setOpen(false)}
      onFocus={(e) => {
        if (e.currentTarget.matches(":focus-visible")) setOpen(true);
      }}
      onBlur={() => setOpen(false)}
      onClick={() => setOpen((o) => (pointer.current === "mouse" ? true : !o))}
      onKeyDown={onKey}
    >
      {label}
      {open ? (
        <span role="tooltip" id={id} className="term-tip" ref={tipRef} style={shift ? { transform: `translateX(${shift}px)` } : undefined}>
          <strong>{entry.term}</strong>
          <span>{entry.text}</span>
        </span>
      ) : null}
    </span>
  );
}

const MARK = /\[\[([a-z0-9_]+)\|([^\]]+)\]\]/g;

/** Text from the report API with `[[key|shown text]]` markup turned into <Term>s. */
export function Marked({ text }: { text: string | null | undefined }) {
  if (!text) return null;
  const out: ReactNode[] = [];
  let last = 0;
  for (const m of text.matchAll(MARK)) {
    const at = m.index ?? 0;
    if (at > last) out.push(text.slice(last, at));
    out.push(
      <Term key={`${at}-${m[1]}`} k={m[1]}>
        {m[2]}
      </Term>,
    );
    last = at + m[0].length;
  }
  if (last < text.length) out.push(text.slice(last));
  return <>{out}</>;
}

/** Plain text of a marked-up string (for titles and aria labels). */
export function unmark(text: string | null | undefined): string {
  return (text ?? "").replace(MARK, "$2");
}
