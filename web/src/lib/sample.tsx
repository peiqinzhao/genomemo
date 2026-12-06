import { createContext, useCallback, useContext, useEffect, useMemo, type ReactNode } from "react";
import { Link, NavLink, useSearchParams, type LinkProps, type NavLinkProps } from "react-router";
import { useApi, type ApiResult } from "../api/client";
import type { Meta, Sample } from "../api/types";

// The selected sample lives in the URL (?s=HG005) so every page is linkable.
// localStorage only remembers the last choice for URLs that do not name one.

const LAST_KEY = "lg-sample";

interface SampleCtx {
  meta: ApiResult<Meta>;
  sample: Sample | undefined;
  sampleId: string | undefined;
  setSample: (id: string) => void;
  /** Path with the current sample attached. */
  to: (path: string, params?: Record<string, string | number | null | undefined>) => string;
}

const Ctx = createContext<SampleCtx | null>(null);

export function SampleProvider({ children }: { children: ReactNode }) {
  const meta = useApi<Meta>("/api/meta");
  const [params, setParams] = useSearchParams();
  const requested = params.get("s");
  const samples = meta.data?.samples ?? [];
  const sample = samples.find((s) => s.id === requested);

  // No (or an unknown) sample in the URL: pick the remembered or the first one.
  useEffect(() => {
    if (!samples.length || sample) return;
    let last: string | null = null;
    try {
      last = localStorage.getItem(LAST_KEY);
    } catch {
      /* storage unavailable */
    }
    const fallback = samples.find((s) => s.id === last) ?? samples[0];
    setParams(
      (p) => {
        const n = new URLSearchParams(p);
        n.set("s", fallback.id);
        return n;
      },
      { replace: true },
    );
  }, [samples, sample, setParams]);

  useEffect(() => {
    if (!sample) return;
    try {
      localStorage.setItem(LAST_KEY, sample.id);
    } catch {
      /* storage unavailable */
    }
  }, [sample]);

  const setSample = useCallback(
    (id: string) =>
      setParams((p) => {
        const n = new URLSearchParams(p);
        n.set("s", id);
        n.delete("page");
        return n;
      }),
    [setParams],
  );

  const sampleId = sample?.id;
  const to = useCallback(
    (path: string, extra?: Record<string, string | number | null | undefined>) => {
      const hashAt = path.indexOf("#");
      const hash = hashAt >= 0 ? path.slice(hashAt) : "";
      const [base, existing] = (hashAt >= 0 ? path.slice(0, hashAt) : path).split("?");
      const q = new URLSearchParams(existing);
      if (sampleId && !q.has("s")) q.set("s", sampleId);
      for (const [k, v] of Object.entries(extra ?? {})) {
        if (v === null || v === undefined || v === "") q.delete(k);
        else q.set(k, String(v));
      }
      const s = q.toString();
      return `${base}${s ? `?${s}` : ""}${hash}`;
    },
    [sampleId],
  );

  const value = useMemo(() => ({ meta, sample, sampleId, setSample, to }), [meta, sample, sampleId, setSample, to]);
  return <Ctx.Provider value={value}>{children}</Ctx.Provider>;
}

export function useSample(): SampleCtx {
  const c = useContext(Ctx);
  if (!c) throw new Error("useSample outside SampleProvider");
  return c;
}

/** A Link that keeps the selected sample. */
export function SLink({ to, ...rest }: Omit<LinkProps, "to"> & { to: string }) {
  const { to: withSample } = useSample();
  return <Link to={withSample(to)} {...rest} />;
}

export function SNavLink({ to, ...rest }: Omit<NavLinkProps, "to"> & { to: string }) {
  const { to: withSample } = useSample();
  return <NavLink to={withSample(to)} {...rest} />;
}
