"""The local API answers only when addressed as this machine (DNS-rebinding guard)."""

from fastapi.testclient import TestClient

from genomemo import api


def test_requests_for_another_host_name_are_refused():
    web = TestClient(api.app, base_url="http://127.0.0.1:8765")
    assert web.get("/api/chat/status").status_code == 200
    assert web.get("/api/chat/status", headers={"Host": "localhost:8765"}).status_code == 200
    for host in ("evil.example", "evil.example:8765", "127.0.0.1.evil.example"):
        assert web.get("/api/chat/status", headers={"Host": host}).status_code == 400
        assert web.get("/api/meta", headers={"Host": host}).status_code == 400
