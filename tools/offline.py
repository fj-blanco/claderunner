"""Write a self-contained offline copy to the given path."""

import base64
import hashlib
import json
import sys
from html import escape
from pathlib import Path


def build(dest):
    root = Path(__file__).resolve().parents[1] / "docs"
    index = (root / "index.html").read_text()
    style = (root / "style.css").read_text()
    module = base64.b64encode((root / "claderunner.wasm").read_bytes()).decode()
    worker = (root / "worker.js").read_text()
    app = (root / "app.js").read_text()
    app = "const module64 = " + json.dumps(module) + ";\n" + app
    app = app.replace(
        "new Worker('worker.js?v=6')",
        """(() => {const url=URL.createObjectURL(new Blob(["self.moduleBytes=Uint8Array.from(atob('",module64,"'),x=>x.charCodeAt(0));", """
        + json.dumps(worker)
        + "],{type:'text/javascript'}));const w=new Worker(url); URL.revokeObjectURL(url);return w})()",
    )

    def digest(s):
        return (
            " 'sha256-"
            + base64.b64encode(hashlib.sha256(s.encode()).digest()).decode()
            + "'"
        )

    index = index.replace(
        "script-src 'self' 'wasm-unsafe-eval'; worker-src 'self'; connect-src 'self'; style-src 'self'",
        "script-src 'wasm-unsafe-eval'"
        + digest(app)
        + "; worker-src blob:; connect-src 'none'; style-src"
        + digest(style),
    )
    index = index.replace(
        '<link rel="stylesheet" href="style.css?v=5">', "<style>" + style + "</style>"
    )
    index = index.replace('<script defer src="app.js?v=6"></script>', "")
    index = index.replace("</body>", "<script>" + app + "</script></body>")
    license_text = escape((root / "GPL-3.txt").read_text())
    index = index.replace(
        '<a href="GPL-3.txt" target="_blank" rel="noreferrer">GPL v3</a>', "GPL v3"
    )
    index = index.replace(
        "</dialog>",
        "<details><summary>GPL v3</summary><pre>"
        + license_text
        + "</pre></details></dialog>",
        1,
    )
    dest.write_text(index, encoding="utf-8")


if __name__ == "__main__":
    build(Path(sys.argv[1]))
