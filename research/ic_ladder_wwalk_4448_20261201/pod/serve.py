"""Token-gated file drop for the RunPod job: PUT /<token>/<name> stores
/work/up/<name>; GET /<token>/<name> serves /work/pub/<name>. Nothing else."""
import http.server, os, re
TOKEN = os.environ["DROP_TOKEN"]
OK = re.compile(r"^[A-Za-z0-9._-]+$")
os.makedirs("/work/up", exist_ok=True); os.makedirs("/work/pub", exist_ok=True)
class H(http.server.BaseHTTPRequestHandler):
    def _name(self):
        p = self.path.strip("/").split("/")
        return p[1] if len(p) == 2 and p[0] == TOKEN and OK.match(p[1]) else None
    def do_PUT(self):
        n = self._name()
        if not n: self.send_response(404); self.end_headers(); return
        size = int(self.headers.get("Content-Length", 0)); left = size
        with open(f"/work/up/{n}.part", "wb") as f:
            while left > 0:
                b = self.rfile.read(min(left, 1 << 20))
                if not b: break
                f.write(b); left -= len(b)
        os.replace(f"/work/up/{n}.part", f"/work/up/{n}")
        self.send_response(200); self.end_headers(); self.wfile.write(f"{size}\n".encode())
    def do_GET(self):
        n = self._name(); p = f"/work/pub/{n}" if n else None
        if not p or not os.path.isfile(p): self.send_response(404); self.end_headers(); return
        self.send_response(200); self.send_header("Content-Length", str(os.path.getsize(p))); self.end_headers()
        with open(p, "rb") as f:
            while (b := f.read(1 << 20)): self.wfile.write(b)
    def log_message(self, *a): pass
http.server.ThreadingHTTPServer(("0.0.0.0", 8000), H).serve_forever()
