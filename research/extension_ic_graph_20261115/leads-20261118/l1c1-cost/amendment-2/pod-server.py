"""Amendment 2 pod-side transfer server (glue only; never touches measurements).
Port 8000. Every request needs header X-Token equal to env A2_TOKEN.
PUT /chunk/N         store chunk N of the bundle (Cloudflare caps request bodies near 100 MB)
POST /start?sha=HEX  join the chunks, check SHA-256, extract to /, start pod-wall.sh on CPU 2
GET /status          progress, stop and done markers, ledger tail
GET /result          tar.gz of the outputs (log/, targets.tsv, controls.kv, analysis.json, wall files)"""
import hashlib, http.server, io, os, subprocess, tarfile, urllib.parse
TOK = os.environ["A2_TOKEN"]; CH = "/root/a2-chunks"; os.makedirs(CH, exist_ok=True)
class H(http.server.BaseHTTPRequestHandler):
    def ok(self, body, ctype="text/plain"):
        self.send_response(200); self.send_header("Content-Type", ctype); self.send_header("Content-Length", str(len(body))); self.end_headers(); self.wfile.write(body)
    def auth(self):
        if self.headers.get("X-Token") != TOK:
            self.send_response(403); self.end_headers(); return False
        return True
    def do_PUT(self):
        if not self.auth(): return
        n = int(self.path.rsplit("/", 1)[1]); L = int(self.headers["Content-Length"])
        with open(f"{CH}/{n:04d}", "wb") as f:
            while L:
                b = self.rfile.read(min(L, 1 << 20)); f.write(b); L -= len(b)
        self.ok(b"stored\n")
    def do_POST(self):
        if not self.auth(): return
        q = urllib.parse.parse_qs(urllib.parse.urlparse(self.path).query)
        h = hashlib.sha256()
        with open("/root/a2-bundle.tar.gz", "wb") as out:
            for c in sorted(os.listdir(CH)):
                b = open(f"{CH}/{c}", "rb").read(); h.update(b); out.write(b)
        if h.hexdigest() != q["sha"][0]:
            return self.ok(f"sha mismatch {h.hexdigest()}\n".encode())
        if os.path.exists("/work"):
            return self.ok(b"already started\n")
        subprocess.run(["tar", "-C", "/", "-xzf", "/root/a2-bundle.tar.gz"], check=True)
        subprocess.Popen(["setsid", "bash", "-c", "W=/work CPU=2 bash /work/pod-wall.sh > /root/a2-run.log 2>&1"], start_new_session=True)
        self.ok(b"started\n")
    def do_GET(self):
        if not self.auth(): return
        if self.path == "/status":
            out = subprocess.run("for f in /work/log/progress.txt /work/log/stop.txt /work/log/done.txt; do [ -e $f ] && echo \"$f: $(cat $f)\"; done; tail -3 /work/log/cpu.tsv; tail -3 /root/a2-run.log", shell=True, capture_output=True, text=True).stdout
            return self.ok(out.encode())
        if self.path == "/result":
            buf = io.BytesIO()
            with tarfile.open(fileobj=buf, mode="w:gz") as t:
                for p in ["log", "targets.tsv", "controls.kv", "analysis.json"]:
                    if os.path.exists(f"/work/{p}"): t.add(f"/work/{p}", arcname=p)
                for d in sorted(os.listdir("/work/out")):
                    for f in sorted(os.listdir(f"/work/out/{d}")):
                        if ".primary.wall." in f or f == "line.primary.tsv":
                            t.add(f"/work/out/{d}/{f}", arcname=f"out/{d}/{f}")
            return self.ok(buf.getvalue(), "application/gzip")
        self.send_response(404); self.end_headers()
http.server.ThreadingHTTPServer(("0.0.0.0", 8000), H).serve_forever()
