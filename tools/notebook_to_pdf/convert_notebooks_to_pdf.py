#!/usr/bin/env python3
"""Convert SNPcaster template Jupyter Notebooks (.ipynb) to text-selectable PDFs."""

from __future__ import annotations

import argparse
import base64
import html
import json
import mimetypes
import os
import re
import shutil
import subprocess
import sys
import tempfile
import uuid
from pathlib import Path

ANSI_ESCAPE_RE = re.compile(r"\x1b\[[0-9;]*[A-Za-z]")
IMG_SRC_RE = re.compile(r'(<img\b[^>]*?\bsrc=["\'])([^"\']+)(["\'][^>]*>)', re.IGNORECASE)

HTML_CSS = """
@page {
  size: A4;
  margin: 14mm 14mm 16mm 14mm;
}
* {
  box-sizing: border-box;
}
body {
  font-family: "Yu Gothic UI", "Meiryo", "Hiragino Sans", "Noto Sans CJK JP", "Segoe UI", sans-serif;
  font-size: 10pt;
  line-height: 1.55;
  color: #1f2328;
  margin: 0;
  padding: 0;
}
.doc-header {
  border-bottom: 2px solid #0969da;
  padding-bottom: 8px;
  margin-bottom: 16px;
}
.doc-title {
  font-size: 15pt;
  font-weight: 700;
  margin: 0 0 2px 0;
  color: #0969da;
}
.doc-meta {
  font-size: 8.5pt;
  color: #57606a;
  font-family: "Consolas", "MeiryoKe_Console", "Courier New", monospace;
}
.cell {
  margin-bottom: 12px;
}
.markdown-cell h1 {
  font-size: 16pt;
  border-bottom: 1px solid #d0d7de;
  padding-bottom: 4px;
  margin: 14px 0 8px 0;
}
.markdown-cell h2 {
  font-size: 13pt;
  border-bottom: 1px solid #eaeef2;
  padding-bottom: 3px;
  margin: 12px 0 6px 0;
}
.markdown-cell h3 {
  font-size: 11.2pt;
  margin: 10px 0 4px 0;
}
.markdown-cell h4, .markdown-cell h5, .markdown-cell h6 {
  font-size: 10.2pt;
  margin: 8px 0 4px 0;
}
.markdown-cell p {
  margin: 4px 0 8px 0;
}
.markdown-cell ul, .markdown-cell ol {
  margin: 4px 0 8px 0;
  padding-left: 22px;
}
.markdown-cell li {
  margin: 2px 0;
}
.markdown-cell hr {
  border: 0;
  border-top: 1px solid #d0d7de;
  margin: 12px 0;
}
.markdown-cell blockquote {
  margin: 6px 0;
  padding: 4px 12px;
  border-left: 3px solid #d0d7de;
  color: #57606a;
}
.markdown-cell code {
  font-family: "Consolas", "MeiryoKe_Console", "Courier New", monospace;
  font-size: 9pt;
  background: #f6f8fa;
  padding: 1px 4px;
  border-radius: 3px;
}
.markdown-cell pre {
  background: #f6f8fa;
  border: 1px solid #d0d7de;
  border-radius: 4px;
  padding: 8px 10px;
  overflow-x: auto;
  white-space: pre-wrap;
  overflow-wrap: anywhere;
}
.markdown-cell pre code {
  background: transparent;
  padding: 0;
}
.markdown-cell table {
  border-collapse: collapse;
  width: 100%;
  margin: 8px 0;
  font-size: 9pt;
}
.markdown-cell th, .markdown-cell td {
  border: 1px solid #d0d7de;
  padding: 5px 8px;
  text-align: left;
  vertical-align: top;
  word-break: break-word;
}
.markdown-cell th {
  background: #f6f8fa;
  font-weight: 600;
}
.markdown-cell img {
  display: block;
  max-width: 100%;
  height: auto;
  margin: 8px 0;
  break-inside: avoid;
}
.code-cell {
  border: 1px solid #d0d7de;
  border-radius: 5px;
  background: #f6f8fa;
  margin: 10px 0 14px 0;
}
.code-header {
  font-family: "Consolas", "MeiryoKe_Console", "Courier New", monospace;
  font-size: 8pt;
  font-weight: 600;
  color: #57606a;
  background: #eaeef2;
  padding: 3px 10px;
  border-bottom: 1px solid #d0d7de;
}
.code-cell pre {
  margin: 0;
  padding: 8px 10px;
  font-family: "Consolas", "MeiryoKe_Console", "Courier New", monospace;
  font-size: 8.6pt;
  line-height: 1.45;
  white-space: pre-wrap;
  overflow-wrap: anywhere;
}
.output-block {
  border-top: 1px solid #d0d7de;
  background: #ffffff;
  padding: 6px 10px;
}
.output-label {
  font-family: "Consolas", "MeiryoKe_Console", "Courier New", monospace;
  font-size: 7.5pt;
  color: #6e7781;
  margin-bottom: 3px;
}
.output-block pre {
  margin: 0;
  padding: 0;
  font-size: 8.4pt;
  color: #24292f;
}
.output-error pre {
  color: #cf222e;
}
.output-block img {
  max-width: 100%;
  height: auto;
  break-inside: avoid;
}
"""


def _join_source(source: str | list[str] | None) -> str:
    """Normalize Jupyter cell source/text field into a single string."""
    if source is None:
        return ""
    if isinstance(source, list):
        return "".join(source)
    return str(source)


def _strip_ansi(text: str) -> str:
    """Remove ANSI escape sequences from terminal output."""
    return ANSI_ESCAPE_RE.sub("", text)


def _file_to_data_uri(file_path: Path) -> str | None:
    """Read an image file and encode it as a base64 data URI."""
    if not file_path.is_file():
        return None
    mime_type, _ = mimetypes.guess_type(file_path.name)
    if not mime_type:
        mime_type = "application/octet-stream"
    encoded = base64.b64encode(file_path.read_bytes()).decode("ascii")
    return f"data:{mime_type};base64,{encoded}"


def _fallback_markdown_to_html(md_text: str) -> str:
    """Convert basic Markdown to HTML using only the Python standard library."""
    lines = md_text.splitlines()
    out: list[str] = []
    in_ul = False
    in_ol = False
    in_code = False

    def close_lists() -> None:
        nonlocal in_ul, in_ol
        if in_ul:
            out.append("</ul>")
            in_ul = False
        if in_ol:
            out.append("</ol>")
            in_ol = False

    def format_inline(text: str) -> str:
        text = re.sub(
            r"!\[([^\]]*)\]\(([^)]+)\)",
            lambda m: f'<img src="{html.escape(m.group(2), quote=True)}" alt="{html.escape(m.group(1), quote=True)}">',
            text,
        )
        text = re.sub(
            r"\[([^\]]+)\]\(([^)]+)\)",
            lambda m: f'<a href="{html.escape(m.group(2), quote=True)}">{m.group(1)}</a>',
            text,
        )
        text = re.sub(r"`([^`]+)`", lambda m: f"<code>{html.escape(m.group(1))}</code>", text)
        return text

    for line in lines:
        stripped = line.strip()
        if stripped.startswith("```"):
            close_lists()
            if not in_code:
                out.append("<pre><code>")
                in_code = True
            else:
                out.append("</code></pre>")
                in_code = False
            continue
        if in_code:
            out.append(html.escape(line))
            continue
        if not stripped:
            close_lists()
            continue
        heading_match = re.match(r"^(#{1,6})\s+(.*)$", stripped)
        if heading_match:
            close_lists()
            level = len(heading_match.group(1))
            out.append(f"<h{level}>{format_inline(heading_match.group(2))}</h{level}>")
            continue
        if re.match(r"^[-*]{3,}$", stripped):
            close_lists()
            out.append("<hr>")
            continue
        ul_match = re.match(r"^[-*]\s+(.*)$", stripped)
        if ul_match:
            if in_ol:
                out.append("</ol>")
                in_ol = False
            if not in_ul:
                out.append("<ul>")
                in_ul = True
            out.append(f"<li>{format_inline(ul_match.group(1))}</li>")
            continue
        ol_match = re.match(r"^\d+\.\s+(.*)$", stripped)
        if ol_match:
            if in_ul:
                out.append("</ul>")
                in_ul = False
            if not in_ol:
                out.append("<ol>")
                in_ol = True
            out.append(f"<li>{format_inline(ol_match.group(1))}</li>")
            continue
        close_lists()
        out.append(f"<p>{format_inline(line)}</p>")

    close_lists()
    if in_code:
        out.append("</code></pre>")
    return "\n".join(out)


def _run_pandoc(md_text: str, pandoc_path: str) -> str:
    """Convert GFM Markdown (with inline HTML) to HTML5 via pandoc."""
    result = subprocess.run(
        [pandoc_path, "-f", "gfm+raw_html", "-t", "html5", "--wrap=none"],
        input=md_text,
        text=True,
        encoding="utf-8",
        capture_output=True,
        check=True,
    )
    return result.stdout


def _render_markdown_cells(md_sources: list[str], pandoc_path: str | None) -> list[str]:
    """Batch-render markdown cells via Pandoc, falling back if needed."""
    if not md_sources:
        return []
    if not pandoc_path:
        return [_fallback_markdown_to_html(src) for src in md_sources]

    token = uuid.uuid4().hex
    marker = f"<!-- NB_CELL_SPLIT_{token} -->"
    combined = f"\n\n{marker}\n\n".join(md_sources)
    try:
        rendered = _run_pandoc(combined, pandoc_path)
        parts = rendered.split(marker)
        if len(parts) == len(md_sources):
            return [part.strip() for part in parts]
        return [_run_pandoc(src, pandoc_path).strip() for src in md_sources]
    except (subprocess.SubprocessError, OSError) as exc:
        print(f"[WARN] Pandoc failed ({exc}); using fallback Markdown converter.", file=sys.stderr)
        return [_fallback_markdown_to_html(src) for src in md_sources]


def _resolve_images(html_fragment: str, nb_dir: Path, attachments: dict | None) -> str:
    """Inline cell attachments and local image paths as base64 data URIs."""
    attachments = attachments or {}

    def replace_src(match: re.Match[str]) -> str:
        prefix, src, suffix = match.groups()
        if src.startswith("data:") or src.startswith("http://") or src.startswith("https://"):
            return match.group(0)
        if src.startswith("attachment:"):
            att_name = src[len("attachment:") :]
            att_data = attachments.get(att_name)
            if isinstance(att_data, dict):
                for mime_type, payload in att_data.items():
                    b64 = _join_source(payload).replace("\n", "").strip()
                    return f"{prefix}data:{mime_type};base64,{b64}{suffix}"
            return match.group(0)

        candidate = (nb_dir / src).resolve()
        data_uri = _file_to_data_uri(candidate)
        if data_uri:
            return f"{prefix}{data_uri}{suffix}"
        return match.group(0)

    return IMG_SRC_RE.sub(replace_src, html_fragment)


def _render_outputs(outputs: list[dict]) -> str:
    """Render notebook code cell outputs into HTML."""
    blocks: list[str] = []
    for output in outputs:
        out_type = output.get("output_type", "")
        if out_type == "stream":
            text = _strip_ansi(_join_source(output.get("text")))
            if text.strip():
                blocks.append(
                    '<div class="output-block"><div class="output-label">Output</div>'
                    f"<pre>{html.escape(text)}</pre></div>"
                )
        elif out_type in ("execute_result", "display_data"):
            data = output.get("data", {})
            if "image/png" in data:
                b64 = _join_source(data["image/png"]).replace("\n", "").strip()
                blocks.append(
                    '<div class="output-block"><div class="output-label">Output</div>'
                    f'<img src="data:image/png;base64,{b64}" alt="Cell output image"></div>'
                )
            elif "image/jpeg" in data:
                b64 = _join_source(data["image/jpeg"]).replace("\n", "").strip()
                blocks.append(
                    '<div class="output-block"><div class="output-label">Output</div>'
                    f'<img src="data:image/jpeg;base64,{b64}" alt="Cell output image"></div>'
                )
            elif "text/html" in data:
                blocks.append(
                    '<div class="output-block"><div class="output-label">Output</div>'
                    f'{_join_source(data["text/html"])}</div>'
                )
            elif "text/plain" in data:
                text = _strip_ansi(_join_source(data["text/plain"]))
                if text.strip():
                    blocks.append(
                        '<div class="output-block"><div class="output-label">Output</div>'
                        f"<pre>{html.escape(text)}</pre></div>"
                    )
        elif out_type == "error":
            tb = _strip_ansi("\n".join(output.get("traceback", [])))
            if not tb:
                tb = f"{output.get('ename', 'Error')}: {output.get('evalue', '')}"
            blocks.append(
                '<div class="output-block output-error"><div class="output-label">Error</div>'
                f"<pre>{html.escape(tb)}</pre></div>"
            )
    return "\n".join(blocks)


def notebook_to_html(nb_path: Path, rel_path: Path, pandoc_path: str | None) -> str:
    """Convert an .ipynb file into a standalone, print-styled HTML5 document."""
    nb = json.loads(nb_path.read_text(encoding="utf-8"))
    cells = nb.get("cells", [])

    md_indices = [idx for idx, cell in enumerate(cells) if cell.get("cell_type") == "markdown"]
    md_sources = [_join_source(cells[idx].get("source")) for idx in md_indices]
    rendered_md_list = _render_markdown_cells(md_sources, pandoc_path)
    rendered_md_by_idx = dict(zip(md_indices, rendered_md_list))

    sections: list[str] = []
    for idx, cell in enumerate(cells):
        cell_type = cell.get("cell_type")
        if cell_type == "markdown":
            body_html = _resolve_images(
                rendered_md_by_idx.get(idx, ""),
                nb_path.parent,
                cell.get("attachments"),
            )
            sections.append(f'<section class="cell markdown-cell">\n{body_html}\n</section>')
        elif cell_type == "code":
            source = _join_source(cell.get("source"))
            exec_count = cell.get("execution_count")
            header_label = f"Code [{exec_count}]" if exec_count is not None else "Code"
            outputs_html = _render_outputs(cell.get("outputs", []))
            sections.append(
                '<section class="cell code-cell">\n'
                f'  <div class="code-header">{html.escape(header_label)}</div>\n'
                f"  <pre><code>{html.escape(source)}</code></pre>\n"
                f"{outputs_html}\n"
                "</section>"
            )

    rel_display = rel_path.as_posix()
    title = nb_path.stem
    return (
        "<!DOCTYPE html>\n"
        '<html lang="en">\n'
        "<head>\n"
        '  <meta charset="utf-8">\n'
        f"  <title>{html.escape(title)}</title>\n"
        f"  <style>{HTML_CSS}</style>\n"
        "</head>\n"
        "<body>\n"
        '  <header class="doc-header">\n'
        f'    <div class="doc-title">{html.escape(title)}</div>\n'
        f'    <div class="doc-meta">Source: {html.escape(rel_display)}</div>\n'
        "  </header>\n"
        f'  <main>\n{"".join(sections)}\n  </main>\n'
        "</body>\n"
        "</html>\n"
    )


def find_browser(explicit_browser: str | None) -> str | None:
    """Locate a Chromium-based browser executable for headless PDF printing."""
    if explicit_browser:
        candidate = shutil.which(explicit_browser) or explicit_browser
        return candidate if Path(candidate).is_file() else None

    for name in ("chrome", "google-chrome", "chromium", "chromium-browser", "msedge", "microsoft-edge"):
        found = shutil.which(name)
        if found:
            return found

    local_appdata = os.environ.get("LOCALAPPDATA", "")
    standard_paths = [
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe",
        str(Path(local_appdata) / "Google" / "Chrome" / "Application" / "chrome.exe") if local_appdata else "",
        r"C:\Program Files\Microsoft\Edge\Application\msedge.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
    ]
    for path_str in standard_paths:
        if path_str and Path(path_str).is_file():
            return path_str
    return None


def html_to_pdf(html_path: Path, pdf_path: Path, browser_path: str) -> None:
    """Render a local HTML file to PDF via headless Chrome or Edge."""
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    html_uri = html_path.resolve().as_uri()
    abs_pdf = str(pdf_path.resolve())

    last_error = ""
    for headless_flag in ("--headless=new", "--headless"):
        if pdf_path.exists():
            pdf_path.unlink()
        cmd = [
            browser_path,
            headless_flag,
            "--disable-gpu",
            "--no-pdf-header-footer",
            f"--print-to-pdf={abs_pdf}",
            html_uri,
        ]
        result = subprocess.run(cmd, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if result.returncode == 0 and pdf_path.is_file() and pdf_path.stat().st_size > 0:
            return
        last_error = f"exit={result.returncode}; stderr={result.stderr.strip()}"

    raise RuntimeError(f"Browser PDF generation failed for {html_path.name}: {last_error}")


def discover_notebooks(input_dir: Path, lang: str) -> list[tuple[Path, Path]]:
    """Find .ipynb files under input_dir, excluding hidden/checkpoint directories."""
    search_root = input_dir if lang == "all" else input_dir / lang
    if not search_root.is_dir():
        raise FileNotFoundError(f"Input directory not found: {search_root}")

    notebooks: list[tuple[Path, Path]] = []
    for path in sorted(search_root.rglob("*.ipynb")):
        rel_to_input = path.relative_to(input_dir)
        if any(part.startswith(".") for part in rel_to_input.parts):
            continue
        notebooks.append((path, rel_to_input))
    return notebooks


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    """Parse CLI arguments."""
    script_dir = Path(__file__).resolve().parent
    repo_root = script_dir.parent.parent
    default_input = repo_root / "app" / "notebook" / "template"
    default_output = script_dir / "output"

    parser = argparse.ArgumentParser(
        description="Convert template Jupyter Notebooks (.ipynb) into PDFs for Gemini Notebook."
    )
    parser.add_argument(
        "--input-dir",
        type=Path,
        default=default_input,
        help=f"Input template directory (default: {default_input})",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=default_output,
        help=f"Output PDF directory (default: {default_output})",
    )
    parser.add_argument(
        "--lang",
        choices=("all", "en", "jp"),
        default="all",
        help="Language subdirectory to convert (default: all)",
    )
    parser.add_argument(
        "--browser",
        default=None,
        help="Explicit path to Chrome/Edge/Chromium executable",
    )
    parser.add_argument(
        "--keep-html",
        action="store_true",
        help="Keep intermediate HTML files alongside generated PDFs",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    """Entry point for notebook-to-PDF batch conversion."""
    args = parse_args(argv)
    input_dir = args.input_dir.resolve()
    output_dir = args.output_dir.resolve()

    browser_path = find_browser(args.browser)
    if not browser_path:
        print(
            "[ERROR] Chrome/Edge/Chromium executable not found. Pass --browser <path>.",
            file=sys.stderr,
        )
        return 1

    pandoc_path = shutil.which("pandoc")
    if not pandoc_path:
        print("[WARN] pandoc not found on PATH; falling back to basic Markdown converter.", file=sys.stderr)

    try:
        notebooks = discover_notebooks(input_dir, args.lang)
    except FileNotFoundError as exc:
        print(f"[ERROR] {exc}", file=sys.stderr)
        return 1

    if not notebooks:
        print(f"[WARN] No .ipynb files found under {input_dir}", file=sys.stderr)
        return 0

    print(f"Browser : {browser_path}")
    print(f"Pandoc  : {pandoc_path or 'fallback (stdlib)'}")
    print(f"Input   : {input_dir}")
    print(f"Output  : {output_dir}")
    print(f"Found   : {len(notebooks)} notebook(s)\n")

    failures: list[tuple[Path, str]] = []
    with tempfile.TemporaryDirectory() as tmp_dir_str:
        tmp_dir = Path(tmp_dir_str)
        for nb_path, rel_path in notebooks:
            pdf_path = output_dir / rel_path.with_suffix(".pdf")
            html_path = (
                pdf_path.with_suffix(".html")
                if args.keep_html
                else tmp_dir / rel_path.with_suffix(".html")
            )
            html_path.parent.mkdir(parents=True, exist_ok=True)
            try:
                html_doc = notebook_to_html(nb_path, rel_path, pandoc_path)
                html_path.write_text(html_doc, encoding="utf-8")
                html_to_pdf(html_path, pdf_path, browser_path)
                size_kb = pdf_path.stat().st_size / 1024
                print(f"[OK] {rel_path.as_posix()} -> {pdf_path} ({size_kb:.1f} KB)")
            except Exception as exc:  # noqa: BLE001
                failures.append((rel_path, str(exc)))
                print(f"[FAIL] {rel_path.as_posix()}: {exc}", file=sys.stderr)

    print(f"\nCompleted: {len(notebooks) - len(failures)}/{len(notebooks)} succeeded.")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
