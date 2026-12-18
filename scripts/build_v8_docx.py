"""Build the v8 manuscript and response DOCX from Markdown sources."""
from __future__ import annotations
from pathlib import Path
from tencent_docx import Document

ROOT = Path(__file__).resolve().parents[1]


def build_manuscript():
    md = (ROOT / "manuscript" / "D1_manuscript_v8.md").read_text(encoding="utf-8")
    md = md.replace("](figures/v8/", f"]({(ROOT / 'figures/v8').as_posix()}/")
    out = ROOT / "manuscript" / "D1_manuscript_v8.docx"
    doc = Document(); doc.insert_markdown(md); doc.mark_aigc()
    max_h = int(7.25 * 914400)
    for sh in doc.inline_shapes:
        w, h = sh.width, sh.height
        if h > max_h:
            sh.height = max_h; sh.width = int(w * max_h / h)
    paras = doc.paragraphs
    for i, p in enumerate(paras):
        if p.text.strip().startswith(tuple(f"Figure {n}." for n in (1, 2, 3, 4))):
            if i > 0:
                paras[i - 1].paragraph_format.page_break_before = True
                paras[i - 1].paragraph_format.keep_with_next = True
            p.paragraph_format.keep_together = True
    doc.save(str(out)); print("wrote", out)


def build_response():
    md = (ROOT / "docs" / "v8_response_to_reviewers.md").read_text(encoding="utf-8")
    out = ROOT / "docs" / "v8_response_to_reviewers.docx"
    doc = Document(); doc.insert_markdown(md); doc.mark_aigc(); doc.save(str(out)); print("wrote", out)


if __name__ == "__main__":
    build_manuscript(); build_response()
