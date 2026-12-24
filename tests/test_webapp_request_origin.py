"""The web GUI accepts its own requests and refuses those sent by other sites."""
import http.client
import json
import threading

import pytest

from primerblast_oss.webapp import server

JSON = {"Content-Type": "application/json"}


@pytest.fixture
def gui(monkeypatch):
    submitted = []
    monkeypatch.setattr(server.JOBS, "submit",
                        lambda mode, params: submitted.append((mode, params)) or "job")
    httpd = server.serve("127.0.0.1", 0)
    thread = threading.Thread(target=httpd.serve_forever, daemon=True)
    thread.start()
    port = httpd.server_address[1]

    def request(method, path, headers=None, host=None):
        conn = http.client.HTTPConnection("127.0.0.1", port, timeout=10)
        try:
            conn.putrequest(method, path, skip_host=True)
            conn.putheader("Host", host or f"127.0.0.1:{port}")
            body = json.dumps({"params": {"title": "x"}}).encode() if method == "POST" else b""
            for key, value in (headers or {}).items():
                conn.putheader(key, value.replace("{port}", str(port)))
            conn.putheader("Content-Length", str(len(body)))
            conn.endheaders(body)
            response = conn.getresponse()
            return response.status, response.read()
        finally:
            conn.close()

    request.submitted = submitted
    request.port = port
    yield request
    httpd.shutdown()
    httpd.server_close()


@pytest.mark.parametrize("headers", [
    {"Content-Type": "text/plain", "Origin": "https://other.example"},
    {"Content-Type": "application/json", "Origin": "https://other.example"},
    {"Content-Type": "application/json", "Origin": "null"},
    {"Content-Type": "application/json", "Origin": "http://127.0.0.1:1"},
    {"Content-Type": "application/json", "Origin": "http://localhost:{port}"},
    {"Content-Type": "application/json", "Origin": "https://127.0.0.1:{port}@other.example"},
    {"Content-Type": "application/json", "Sec-Fetch-Site": "cross-site"},
    {"Content-Type": "application/json", "Sec-Fetch-Site": "same-site"},
])
def test_another_site_cannot_start_a_database_build(gui, headers):
    status, body = gui("POST", "/api/run/makedb", headers)
    assert status == 403
    assert "another site" in json.loads(body)["error"]
    assert gui.submitted == []


@pytest.mark.parametrize("content_type", [
    "text/plain", "application/x-www-form-urlencoded", "multipart/form-data; boundary=x"])
def test_post_requires_json_even_without_an_origin(gui, content_type):
    assert gui("POST", "/api/run/makedb", {"Content-Type": content_type})[0] == 415
    assert gui("POST", "/api/run/makedb")[0] == 415
    assert gui.submitted == []


@pytest.mark.parametrize("host", ["other.example", "other.example:8799", "127.0.0.1.other.example",
                                  "user@127.0.0.1", "127.0.0.1/x", "[bad"])
def test_a_rebound_domain_name_is_refused_everywhere(gui, host):
    for method, path in (("POST", "/api/run/makedb"), ("GET", "/api/databases"), ("GET", "/")):
        assert gui(method, path, JSON, host=host)[0] == 403
    assert gui.submitted == []


def test_the_gui_itself_and_local_scripts_are_accepted(gui):
    same_origin = dict(JSON, Origin="http://127.0.0.1:{port}")
    same_origin["Sec-Fetch-Site"] = "same-origin"
    assert gui("POST", "/api/run/makedb", same_origin)[0] == 200
    charset = {"Content-Type": "application/json; charset=utf-8", "Origin": "http://localhost:{port}"}
    assert gui("POST", "/api/run/makedb", charset, host=f"localhost:{gui.port}")[0] == 200
    assert gui("POST", "/api/run/makedb", JSON)[0] == 200
    assert gui.submitted == [("makedb", {"title": "x"})] * 3
    assert gui("GET", "/api/enzymes", {"Sec-Fetch-Site": "same-origin"})[0] == 200


def test_a_link_from_another_site_still_opens_the_page_but_not_the_api(gui):
    cross = {"Sec-Fetch-Site": "cross-site"}
    assert gui("GET", "/", cross)[0] == 200
    assert gui("GET", "/api/databases", cross)[0] == 403


def test_host_names_for_a_server_shared_on_purpose():
    names = frozenset({"localhost", "labpc", "labpc.local"})
    accepts = lambda host, bind="0.0.0.0": server._is_local_host(host, bind, names)
    assert all(accepts(h) for h in ("localhost", "labpc", "labpc.local", "192.0.2.10", "::1"))
    assert accepts("gui.lab.example", bind="gui.lab.example")
    assert not accepts("gui.lab.example")
