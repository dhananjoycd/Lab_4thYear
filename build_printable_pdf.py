"""Build a print-friendly PDF from README.md using installed Chrome."""

from __future__ import annotations

import html
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import mistune


ROOT = Path(__file__).resolve().parent
README = ROOT / "README.md"
OUTPUT = ROOT / "Numerical_Methods_Laboratory.pdf"


def find_browser() -> str | None:
    candidates = [
        shutil.which("chrome"),
        shutil.which("msedge"),
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files\Mozilla Firefox\firefox.exe",
    ]
    return next((item for item in candidates if item and Path(item).is_file()), None)


def main() -> int:
    if not README.is_file():
        print("README.md was not found next to this script.", file=sys.stderr)
        return 1

    browser = find_browser()
    if not browser:
        print("Install Chrome or Microsoft Edge to print this document to PDF.", file=sys.stderr)
        return 1

    markdown = mistune.create_markdown(
        plugins=["table", "strikethrough", "task_lists", "url"],
        escape=True,
    )
    rendered = markdown(README.read_text(encoding="utf-8"))
    source = html.escape(str(ROOT).replace("\\", "/"), quote=True)

    document = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Numerical Methods Laboratory</title>
  <base href="file:///{source}/">
  <style>
    @page {{ size: A4; margin: 16mm 15mm 17mm; }}
    * {{ box-sizing: border-box; }}
    body {{ color: #172033; font: 10pt/1.48 Arial, Helvetica, sans-serif; overflow-wrap: anywhere; }}
    main {{ max-width: 100%; }}
    h1, h2, h3, h4 {{ color: #12315a; page-break-after: avoid; }}
    h1 {{ font-size: 23pt; }} h2 {{ font-size: 17pt; border-bottom: 1px solid #dbe4ef; padding-bottom: 4px; }}
    h3 {{ font-size: 13pt; }} p, li {{ orphans: 3; widows: 3; }}
    a {{ color: #0758a6; text-decoration: none; }}
    img {{ max-width: 100%; height: auto; }}
    table {{ border-collapse: collapse; width: 100%; font-size: 9pt; }}
    th, td {{ border: 1px solid #cbd5e1; padding: 5px 7px; vertical-align: top; }}
    tr, blockquote {{ break-inside: avoid; }}
    pre {{ white-space: pre-wrap; overflow-wrap: anywhere; word-break: normal; max-width: 100%;
           background: #f3f6fa; border: 1px solid #d8e0eb; border-radius: 4px;
           padding: 8px; font: 7.1pt/1.35 Consolas, "Courier New", monospace;
           tab-size: 4; break-inside: auto; }}
    code {{ font-family: Consolas, "Courier New", monospace; }}
    :not(pre) > code {{ background: #f1f5f9; padding: 1px 3px; }}
    pre code {{ white-space: inherit; }}
    blockquote {{ border-left: 3px solid #60a5fa; margin-left: 0; padding-left: 10px; color: #334155; }}
    @media screen {{ body {{ max-width: 210mm; margin: 18px auto; padding: 16mm; box-shadow: 0 2px 16px #94a3b8; }} }}
  </style>
</head>
<body><main>{rendered}</main></body>
</html>
"""

    temp_root = Path(tempfile.mkdtemp(prefix="numerical-lab-pdf-"))
    html_file = temp_root / "print.html"
    html_file.write_text(document, encoding="utf-8")

    # Chrome and Edge emit PDF directly, without opening a print dialog.
    command = [
        browser,
        "--headless",
        "--disable-gpu",
        "--disable-gpu-compositing",
        "--disable-software-rasterizer",
        "--disable-dev-shm-usage",
        "--disable-features=VizDisplayCompositor",
        f"--user-data-dir={temp_root / 'chrome-profile'}",
        "--no-first-run",
        "--no-default-browser-check",
        "--disable-extensions",
        "--allow-file-access-from-files",
        f"--print-to-pdf={OUTPUT}",
        html_file.as_uri(),
    ]
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    shutil.rmtree(temp_root, ignore_errors=True)
    if result.returncode != 0 or not OUTPUT.is_file() or OUTPUT.stat().st_size == 0:
        detail = re.sub(r"\s+", " ", result.stderr or result.stdout).strip()
        print(f"Could not create the PDF. {detail}", file=sys.stderr)
        return 1

    print(f"Created: {OUTPUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
