# Template Notebook to PDF Converter

A utility script that batch-converts template Jupyter Notebooks (`.ipynb`) under `app/notebook/template` into text-selectable PDFs suitable as sources for Gemini Notebook (NotebookLM).

- The script lives outside `app/` (the Docker build context), so it is tracked in Git without being copied into the Docker image.
- The default output directory (`tools/notebook_to_pdf/output/`) is ignored by Git via `.gitignore`.

## Prerequisites

- Python 3 (standard library only; no `pip install` required)
- Google Chrome, Microsoft Edge, or Chromium (used for headless HTML-to-PDF rendering)
- Pandoc (recommended; falls back to a basic built-in Markdown converter if not found)

## Usage

Run the script from the repository root:

```powershell
python tools/notebook_to_pdf/convert_notebooks_to_pdf.py
```

By default, it converts all `.ipynb` files under `app/notebook/template` (`en/` and `jp/`) and writes PDFs to `tools/notebook_to_pdf/output/` while preserving the subdirectory structure.

### Options

| Option | Description | Default |
| --- | --- | --- |
| `--lang {all,en,jp}` | Language subdirectory to convert | `all` |
| `--input-dir PATH` | Input template directory | `app/notebook/template` |
| `--output-dir PATH` | Output PDF directory | `tools/notebook_to_pdf/output` |
| `--browser PATH` | Explicit path to the Chrome/Edge/Chromium executable | Auto-detected |
| `--keep-html` | Keep intermediate HTML files alongside generated PDFs | Off |

Example (convert only the Japanese notebooks):

```powershell
python tools/notebook_to_pdf/convert_notebooks_to_pdf.py --lang jp
```
