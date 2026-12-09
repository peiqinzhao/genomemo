import { lazy, Suspense } from "react";
import { Route, Routes } from "react-router";
import { Layout } from "./components/Layout";
import { ErrorState, Loading } from "./components/ui";
import { t } from "./lib/i18n";
import { SampleProvider, useSample } from "./lib/sample";
import { Report } from "./pages/Report";

// Pages other than the report load on first visit; the Markdown renderer only ships with the notebook.
const Overview = lazy(() => import("./pages/Overview").then((m) => ({ default: m.Overview })));
const Findings = lazy(() => import("./pages/Findings"));
const Leads = lazy(() => import("./pages/Leads"));
const Pgx = lazy(() => import("./pages/Pgx"));
const Traits = lazy(() => import("./pages/Traits"));
const Ancestry = lazy(() => import("./pages/Ancestry"));
const Prs = lazy(() => import("./pages/Prs"));
const GeneSearch = lazy(() => import("./pages/GeneSearch"));
const GenePage = lazy(() => import("./pages/GenePage"));
const VariantLookup = lazy(() => import("./pages/VariantLookup"));
const VariantBrowser = lazy(() => import("./pages/VariantBrowser"));
const Notebook = lazy(() => import("./pages/Notebook"));
const NotebookEntry = lazy(() => import("./pages/NotebookEntry"));
const Chat = lazy(() => import("./pages/Chat"));
const NotFound = lazy(() => import("./pages/NotFound"));

function Pages() {
  const { meta, sample } = useSample();
  if (meta.error) return <ErrorState error={meta.error} onRetry={meta.reload} title={t("无法读取样本列表", "Could not read the sample list")} />;
  if (!sample) return <Loading label={t("正在读取样本…", "Reading the samples…")} />;
  return (
    <Suspense fallback={<Loading />}>
      <Routes>
        <Route path="/" element={<Report />} />
        <Route path="/chat" element={<Chat />} />
        <Route path="/data" element={<Overview />} />
        <Route path="/findings" element={<Findings />} />
        <Route path="/leads" element={<Leads />} />
        <Route path="/pgx" element={<Pgx />} />
        <Route path="/traits" element={<Traits />} />
        <Route path="/ancestry" element={<Ancestry />} />
        <Route path="/prs" element={<Prs />} />
        <Route path="/gene" element={<GeneSearch />} />
        <Route path="/gene/:symbol" element={<GenePage />} />
        <Route path="/variant" element={<VariantLookup />} />
        <Route path="/variants" element={<VariantBrowser />} />
        <Route path="/notebook" element={<Notebook />} />
        <Route path="/notebook/:slug" element={<NotebookEntry />} />
        <Route path="*" element={<NotFound />} />
      </Routes>
    </Suspense>
  );
}

export function App() {
  return (
    <SampleProvider>
      <Layout>
        <Pages />
      </Layout>
    </SampleProvider>
  );
}
