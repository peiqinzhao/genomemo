import { Empty, PageHeader } from "../components/ui";
import { SLink } from "../lib/sample";

export default function NotFound() {
  return (
    <div className="page">
      <PageHeader title="页面不存在" />
      <Empty title="没有这个页面" icon="help">
        <p>
          链接可能有误。返回<SLink to="/">报告</SLink>。
        </p>
      </Empty>
    </div>
  );
}
