import { Empty, PageHeader } from "../components/ui";
import { t } from "../lib/i18n";
import { SLink } from "../lib/sample";

export default function NotFound() {
  return (
    <div className="page">
      <PageHeader title={t("页面不存在", "Page not found")} />
      <Empty title={t("没有这个页面", "There is no such page")} icon="help">
        <p>
          {t(
            <>
              链接可能有误。返回<SLink to="/">报告</SLink>。
            </>,
            <>
              The link may be wrong. Back to the <SLink to="/">Report</SLink>.
            </>,
          )}
        </p>
      </Empty>
    </div>
  );
}
