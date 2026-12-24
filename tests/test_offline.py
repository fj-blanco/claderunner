"""Check the downloadable page stays self-contained as asset versions change."""

import base64
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from tools.offline import build


class OfflinePage(unittest.TestCase):
    def test_assets_and_dialogs(self):
        with TemporaryDirectory() as folder:
            page = Path(folder) / "offline.html"
            build(page)
            html = page.read_text()
        self.assertNotIn("<script defer src=", html)
        self.assertNotIn('rel="stylesheet"', html)
        self.assertNotIn("new Worker('worker.js", html)
        self.assertIn("connect-src 'none'", html)
        self.assertIn("new Worker(url)", html)
        self.assertEqual(html.count("<summary>GPL v3</summary>"), 1)
        self.assertNotIn("<details>", html.split('<dialog id="marker"')[1])
        for tag in ("style", "script"):
            start = html.index(f"<{tag}>") + len(tag) + 2
            end = html.index(f"</{tag}>", start)
            digest = hashlib.sha256(html[start:end].encode()).digest()
            self.assertIn("'sha256-" + base64.b64encode(digest).decode() + "'", html[:start])
