"""
Portable offline Markdown -> Semantic Academic HTML5 -> Chrome Headless PDF compiler
for OpenRubyPaperOfficial and OpenRubyPaperFalsification inside openRubyRA.
"""
from __future__ import annotations

import base64
import html
import os
import re
import shutil
import subprocess
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
PAPERS_DIR = REPO_ROOT / "papers"
REPRO_DIR = REPO_ROOT / "reproducibility"


def _find_chrome() -> Path:
    candidates = [
        Path(r"C:\Program Files\Google\Chrome\Application\chrome.exe"),
        Path(r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe"),
        Path("/usr/bin/google-chrome"),
        Path("/usr/bin/chromium"),
        Path("/usr/bin/chromium-browser"),
        Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"),
    ]
    for c in candidates:
        if c.exists():
            return c
    found = shutil.which("google-chrome") or shutil.which("chromium") or shutil.which("chrome")
    if found:
        return Path(found)
    raise FileNotFoundError("Google Chrome / Chromium not found in standard locations or PATH.")


LATEX_SYMBOLS = {
    r"\Phi": "Φ", r"\Sigma": "Σ", r"\Delta": "Δ", r"\alpha": "α", r"\beta": "β",
    r"\gamma": "γ", r"\delta": "δ", r"\epsilon": "ε", r"\eta": "η", r"\theta": "θ",
    r"\lambda": "λ", r"\mu": "μ", r"\rho": "ρ", r"\sigma": "σ", r"\tau": "τ",
    r"\equiv": "≡", r"\approx": "≈", r"\sim": "∼", r"\in": "∈", r"\ge": "≥",
    r"\le": "≤", r"\neq": "≠", r"\times": "×", r"\cdot": "·", r"\to": "→",
    r"\pm": "±", r"\infty": "∞", r"\qquad": "\u2003\u2003", r"\quad": "\u2003",
    r"\;": "\u2009", r"\,": "\u200A", r"\left(": "(", r"\right)": ")",
    r"\left[": "[", r"\right]": "]", r"\left\{": "{", r"\right\}": "}",
    r"\{": "{", r"\}": "}", r"\_": "_",
}
MATH_FUNCS = {"ln", "min", "max", "exp", "log", "sin", "cos"}


def _extract_brace_group(s: str, idx: int) -> tuple[str, int]:
    depth, start, i = 0, idx + 1, idx
    while i < len(s):
        if s[i] == "{":
            depth += 1
        elif s[i] == "}":
            depth -= 1
            if depth == 0:
                return s[start:i], i + 1
        i += 1
    return s[start:], len(s)


def _render_latex_expr(expr: str) -> str:
    out: list[str] = []
    i, n = 0, len(expr)
    while i < n:
        ch = expr[i]
        if ch.isspace():
            if out and not out[-1].endswith(" "):
                out.append(" ")
            i += 1
            continue
        if ch == "\\":
            if expr.startswith(r"\frac", i):
                j = i + 5
                while j < n and expr[j].isspace():
                    j += 1
                num, j = _extract_brace_group(expr, j)
                while j < n and expr[j].isspace():
                    j += 1
                den, j = _extract_brace_group(expr, j)
                out.append(f'<span class="m-frac"><span class="m-num">{_render_latex_expr(num)}</span><span class="m-den">{_render_latex_expr(den)}</span></span>')
                i = j
                continue
            if expr.startswith(r"\text", i):
                j = i + 5
                while j < n and expr[j].isspace():
                    j += 1
                txt, j = _extract_brace_group(expr, j)
                out.append(f'<span class="m-rm">{html.escape(txt.replace(r"\_", "_"))}</span>')
                i = j
                continue
            if expr.startswith(r"\mathcal", i):
                j = i + 8
                while j < n and expr[j].isspace():
                    j += 1
                txt, j = _extract_brace_group(expr, j)
                out.append(f'<span class="m-cal">{html.escape(txt)}</span>')
                i = j
                continue
            if expr.startswith(r"\mathbb", i):
                j = i + 7
                while j < n and expr[j].isspace():
                    j += 1
                txt, j = _extract_brace_group(expr, j)
                out.append(f'<span class="m-rm">{html.escape({"I": "𝟙", "R": "ℝ", "N": "ℕ"}.get(txt, txt))}</span>')
                i = j
                continue
            matched = False
            for cmd in sorted(LATEX_SYMBOLS.keys(), key=len, reverse=True):
                if expr.startswith(cmd, i):
                    end_pos = i + len(cmd)
                    if cmd[-1].isalpha() and end_pos < n and expr[end_pos].isalpha():
                        continue
                    sym = LATEX_SYMBOLS[cmd]
                    cls = "m-op" if sym in ("=", "+", "−", "≡", "≈", "∼", "∈", "≥", "≤", "≠", "×", "→", "±") else "m-sym"
                    out.append(f'<span class="{cls}">{sym}</span>')
                    i = end_pos
                    matched = True
                    break
            if matched:
                continue
            m_fn = re.match(r"\\([a-zA-Z]+)", expr[i:])
            if m_fn and m_fn.group(1) in MATH_FUNCS:
                out.append(f'<span class="m-rm">{m_fn.group(1)}</span>')
                i += len(m_fn.group(0))
                continue
            m_any = re.match(r"\\([a-zA-Z]+|.)", expr[i:])
            if m_any:
                out.append(html.escape(m_any.group(1)))
                i += len(m_any.group(0))
                continue
        if ch in ("_", "^"):
            tag = "sub" if ch == "_" else "sup"
            j = i + 1
            if j < n and expr[j] == "{":
                grp, j = _extract_brace_group(expr, j)
                inner = _render_latex_expr(grp)
            elif j < n:
                inner = _render_latex_expr(expr[j])
                j += 1
            else:
                inner = ""
            out.append(f"<{tag}>{inner}</{tag}>")
            i = j
            continue
        if ch == "{":
            grp, j = _extract_brace_group(expr, i)
            out.append(_render_latex_expr(grp))
            i = j
            continue
        if ch.isdigit():
            j = i
            while j < n and (expr[j].isdigit() or expr[j] == "."):
                j += 1
            out.append(f'<span class="m-num-lit">{expr[i:j]}</span>')
            i = j
            continue
        if ch.isalpha():
            j = i
            while j < n and expr[j].isalpha():
                j += 1
            tok = expr[i:j]
            out.append(f'<span class="m-rm">{html.escape(tok)}</span>' if len(tok) >= 2 and tok.isupper() else f'<var class="m-var">{html.escape(tok)}</var>')
            i = j
            continue
        if ch == "-":
            out.append('<span class="m-op">−</span>')
        elif ch in ("+", "=", "<", ">"):
            out.append(f'<span class="m-op">{html.escape(ch)}</span>')
        elif ch == ",":
            out.append(", ")
        else:
            out.append(html.escape(ch))
        i += 1
    return "".join(out)


def render_inline_md(text: str) -> str:
    tokens: list[str] = []

    def stash(frag: str) -> str:
        idx = len(tokens)
        tokens.append(frag)
        return f"\x00TOK{idx}\x00"

    text = re.sub(r"`([^`]+)`", lambda m: stash(f"<code>{html.escape(m.group(1))}</code>"), text)
    text = re.sub(r"\$([^$\n]+?)\$", lambda m: stash(f'<span class="math-inline">{_render_latex_expr(m.group(1).strip())}</span>'), text)
    text = html.escape(text, quote=False).replace(r"\*", "&#42;")
    text = re.sub(r"\*\*\*((?:(?!\*\*\*).)+?)\*\*\*", r"<strong><em>\1</em></strong>", text)
    text = re.sub(r"\*\*((?:(?!\*\*).)+?)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"\*([^*\n]+?)\*", r"<em>\1</em>", text)
    return re.sub(r"\x00TOK(\d+)\x00", lambda m: tokens[int(m.group(1))], text)


def _img_to_data_uri(md_dir: Path, rel_path: str) -> str:
    data = (md_dir / rel_path).resolve().read_bytes()
    return f"data:image/png;base64,{base64.b64encode(data).decode('ascii')}"


def _parse_table(lines: list[str]) -> str:
    rows = [[c.strip() for c in ln.strip().strip("|").split("|")] for ln in lines]
    aligns = ["center" if a.startswith(":") and a.endswith(":") else ("right" if a.endswith(":") else "left") for a in rows[1]]
    parts = ['<div class="table-wrap"><table><thead><tr>']
    parts += [f'<th style="text-align:{al}">{render_inline_md(c)}</th>' for c, al in zip(rows[0], aligns)]
    parts.append("</tr></thead><tbody>")
    for r in rows[2:]:
        parts.append("<tr>" + "".join(f'<td style="text-align:{aligns[idx] if idx < len(aligns) else "left"}">{render_inline_md(c)}</td>' for idx, c in enumerate(r)) + "</tr>")
    parts.append("</tbody></table></div>")
    return "".join(parts)


def compile_markdown_to_html(md_path: Path, accent: str, accent_bg: str, short_title: str, badge: str) -> str:
    lines = md_path.read_text(encoding="utf-8").splitlines()
    md_dir = md_path.parent
    title_html, meta_rows, body_parts = "", [], []
    i, n = 0, len(lines)
    if i < n and lines[i].startswith("# "):
        title_html = render_inline_md(lines[i][2:].strip())
        i += 1
    while i < n and lines[i].strip() != "---":
        ln = lines[i].strip()
        if ln.startswith("**") and ":**" in ln:
            k, v = ln.split(":**", 1)
            meta_rows.append((k.lstrip("*").strip(), render_inline_md(v.strip())))
        i += 1
    if i < n and lines[i].strip() == "---":
        i += 1

    in_abstract, abstract_parts, in_references = False, [], False

    def flush_abstract():
        nonlocal in_abstract, abstract_parts
        if in_abstract and abstract_parts:
            body_parts.append('<section class="abstract-box"><div class="abstract-label">ABSTRACT</div>' + "\n".join(abstract_parts) + "</section>")
            abstract_parts, in_abstract = [], False

    def append_block(frag: str):
        (abstract_parts if in_abstract else body_parts).append(frag)

    while i < n:
        stripped = lines[i].strip()
        if not stripped:
            i += 1
            continue
        if stripped == "---":
            flush_abstract()
            i += 1
            continue
        if stripped.startswith("## "):
            flush_abstract()
            h = stripped[3:].strip()
            if h.lower() == "abstract":
                in_abstract = True
            else:
                in_references = "references" in h.lower()
                body_parts.append(f'<h2 class="sec-h2">{render_inline_md(h)}</h2>')
            i += 1
            continue
        if stripped.startswith("### "):
            flush_abstract()
            body_parts.append(f'<h3 class="sec-h3">{render_inline_md(stripped[4:].strip())}</h3>')
            i += 1
            continue
        if stripped.startswith("$$") and stripped.endswith("$$") and len(stripped) > 4:
            append_block(f'<div class="eq-block">{_render_latex_expr(stripped[2:-2].strip())}</div>')
            i += 1
            continue
        if stripped.startswith(">"):
            q = []
            while i < n and lines[i].strip().startswith(">"):
                q.append(lines[i].strip().lstrip(">").strip())
                i += 1
            append_block(f'<div class="callout-box">{render_inline_md(" ".join(q))}</div>')
            continue
        m_img = re.match(r"^!\[([^\]]*)\]\(([^)]+)\)$", stripped)
        if m_img:
            cap = ""
            if i + 1 < n and lines[i + 1].strip().startswith("*") and lines[i + 1].strip().endswith("*"):
                cap = f"<figcaption>{render_inline_md(lines[i + 1].strip()[1:-1])}</figcaption>"
                i += 2
            else:
                i += 1
            append_block(f'<figure class="sci-fig"><img src="{_img_to_data_uri(md_dir, m_img.group(2))}" alt="{html.escape(m_img.group(1))}" />{cap}</figure>')
            continue
        if stripped.startswith("|") and i + 1 < n and lines[i + 1].strip().startswith("|") and "---" in lines[i + 1]:
            tbl = []
            while i < n and lines[i].strip().startswith("|"):
                tbl.append(lines[i])
                i += 1
            append_block(_parse_table(tbl))
            continue
        if stripped.startswith("```"):
            code = []
            i += 1
            while i < n and not lines[i].strip().startswith("```"):
                code.append(lines[i])
                i += 1
            i += 1
            append_block(f'<pre class="code-block"><code>{html.escape(chr(10).join(code))}</code></pre>')
            continue
        if stripped.startswith("- "):
            items = []
            while i < n and lines[i].strip().startswith("- "):
                items.append(f"<li>{render_inline_md(lines[i].strip()[2:].strip())}</li>")
                i += 1
            append_block("<ul>" + "".join(items) + "</ul>")
            continue
        m_ol = re.match(r"^(\d+)\.\s+", stripped)
        if m_ol:
            start_num = int(m_ol.group(1))
            ol_attrs = (' class="ref-list"' if in_references else "") + (f' start="{start_num}"' if start_num != 1 else "")
            items = []
            while i < n and re.match(r"^\d+\.\s+", lines[i].strip()):
                item_html = render_inline_md(re.sub(r"^\d+\.\s+", "", lines[i].strip()))
                i += 1
                if i < n and lines[i].startswith("   ```"):
                    i += 1
                    c_lines = []
                    while i < n and not lines[i].strip().startswith("```"):
                        c_lines.append(lines[i].strip())
                        i += 1
                    if i < n:
                        i += 1
                    item_html += f'<pre class="code-block"><code>{html.escape(chr(10).join(c_lines))}</code></pre>'
                items.append(f"<li>{item_html}</li>")
            append_block(f"<ol{ol_attrs}>" + "".join(items) + "</ol>")
            continue
        if stripped.startswith("*") and stripped.endswith("*") and not stripped.startswith("**"):
            append_block(f'<p class="table-note">{render_inline_md(stripped[1:-1])}</p>')
            i += 1
            continue
        p = [stripped]
        i += 1
        while i < n and lines[i].strip() and not lines[i].strip().startswith(("#", "---", "$$", ">", "![", "|", "```", "- ")) and not re.match(r"^\d+\.\s+", lines[i].strip()):
            p.append(lines[i].strip())
            i += 1
        append_block(f"<p>{render_inline_md(' '.join(p))}</p>")

    flush_abstract()
    meta_html = "\n".join(f'<div class="meta-row"><span class="meta-k">{html.escape(k)}:</span> <span class="meta-v">{v}</span></div>' for k, v in meta_rows)
    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8" /><title>{short_title}</title>
<style>
  @page {{ size: letter; margin: 0.66in 0.68in 0.70in 0.68in;
    @top-left {{ content: "{short_title}"; font-family: "Segoe UI", Arial, sans-serif; font-size: 7.5pt; color: #64748b; border-bottom: 0.5pt solid #cbd5e1; padding-bottom: 4pt; margin-bottom: 8pt; }}
    @top-right {{ content: "OpenRuby RA QSP Initiative (2026)"; font-family: "Segoe UI", Arial, sans-serif; font-size: 7.5pt; color: #64748b; border-bottom: 0.5pt solid #cbd5e1; padding-bottom: 4pt; margin-bottom: 8pt; }}
    @bottom-center {{ content: "Page " counter(page) " of " counter(pages); font-family: "Segoe UI", Arial, sans-serif; font-size: 8pt; color: #475569; }}
  }}
  @page :first {{ @top-left {{ content: none; border: none; }} @top-right {{ content: none; border: none; }} }}
  * {{ box-sizing: border-box; }}
  body {{ font-family: "Georgia", "Times New Roman", serif; font-size: 9.45pt; line-height: 1.43; color: #0f172a; margin: 0; }}
  .title-block {{ border-top: 4pt solid {accent}; border-bottom: 1pt solid #cbd5e1; padding: 12pt 0 10pt 0; margin-bottom: 12pt; }}
  .doc-badge {{ display: inline-block; font-family: "Segoe UI", Arial, sans-serif; font-size: 7.5pt; font-weight: 700; letter-spacing: 0.08em; text-transform: uppercase; color: {accent}; background: {accent_bg}; padding: 2.5pt 7pt; border-radius: 3pt; margin-bottom: 6pt; }}
  h1.paper-title {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 16.5pt; line-height: 1.22; font-weight: 700; margin: 0 0 9pt 0; }}
  .meta-box {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.1pt; line-height: 1.38; color: #334155; background: #f8fafc; border-left: 2.5pt solid {accent}; padding: 6pt 9pt; }}
  .meta-k {{ font-weight: 700; color: #0f172a; }}
  .abstract-box {{ background: {accent_bg}; border: 0.75pt solid {accent}44; border-radius: 4pt; padding: 9pt 12pt; margin: 0 0 13pt 0; font-size: 9.0pt; line-height: 1.42; }}
  .abstract-label {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 8.5pt; font-weight: 800; letter-spacing: 0.1em; color: {accent}; margin-bottom: 5pt; }}
  h2.sec-h2 {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 12.2pt; font-weight: 700; color: {accent}; border-bottom: 1pt solid #cbd5e1; padding-bottom: 2.5pt; margin: 14pt 0 6pt 0; break-after: avoid; }}
  h3.sec-h3 {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 10.2pt; font-weight: 700; color: #1e293b; margin: 10pt 0 4pt 0; break-after: avoid; }}
  p {{ margin: 0 0 6.5pt 0; text-align: justify; hyphens: auto; }}
  .table-note {{ font-size: 8.1pt; color: #475569; font-style: italic; margin: -3pt 0 8pt 0; text-align: left; }}
  ul, ol {{ margin: 4pt 0 7pt 0; padding-left: 17pt; }}
  li {{ margin-bottom: 3.5pt; text-align: justify; }}
  ol.ref-list {{ font-size: 8.2pt; line-height: 1.36; padding-left: 18pt; }}
  ol.ref-list li {{ margin-bottom: 2.8pt; text-align: left; }}
  .callout-box {{ background: #fef2f2; border-left: 3.5pt solid #b91c1c; border: 0.5pt solid #fecaca; border-left-width: 3.5pt; padding: 7pt 10pt; margin: 7pt 0 9pt 0; font-family: "Segoe UI", Arial, sans-serif; font-size: 9.2pt; color: #7f1d1d; break-inside: avoid; }}
  code {{ font-family: "Consolas", "Courier New", monospace; font-size: 8.2pt; background: #f1f5f9; padding: 0.6pt 2.8pt; border-radius: 2pt; word-break: break-word; }}
  pre.code-block {{ background: #0f172a; color: #e2e8f0; border-radius: 3.5pt; padding: 6.5pt 9pt; margin: 4pt 0 7pt 0; white-space: pre-wrap; word-break: break-all; break-inside: avoid; }}
  pre.code-block code {{ background: transparent; color: #e2e8f0; padding: 0; font-size: 7.6pt; }}
  .eq-block {{ text-align: center; background: #f8fafc; border-left: 2pt solid #94a3b8; padding: 6.5pt 10pt; margin: 6pt 0 8pt 0; font-family: "Cambria Math", "Georgia", serif; font-size: 9.8pt; line-height: 1.65; break-inside: avoid; }}
  .math-inline {{ font-family: "Cambria Math", "Georgia", serif; font-size: 9.6pt; white-space: nowrap; }}
  .m-var {{ font-style: italic; }} .m-rm {{ font-style: normal; }} .m-cal {{ font-style: italic; font-weight: 600; }} .m-op {{ padding: 0 2pt; }}
  .m-frac {{ display: inline-flex; flex-direction: column; vertical-align: middle; text-align: center; margin: 0 2pt; line-height: 1.12; font-size: 0.90em; }}
  .m-frac > .m-num {{ border-bottom: 0.65pt solid #0f172a; padding: 0 2.5pt 1pt 2.5pt; }}
  .m-frac > .m-den {{ padding: 1pt 2.5pt 0 2.5pt; }}
  sub, sup {{ font-size: 72%; line-height: 0; }}
  .table-wrap {{ margin: 7pt 0 9pt 0; break-inside: avoid; }}
  table {{ width: 100%; border-collapse: collapse; font-family: "Segoe UI", Arial, sans-serif; font-size: 7.55pt; line-height: 1.30; border-top: 1.4pt solid #0f172a; border-bottom: 1.4pt solid #0f172a; }}
  thead th {{ background: #f1f5f9; font-weight: 700; padding: 4.5pt 4pt; border-bottom: 0.9pt solid #475569; }}
  tbody td {{ padding: 4pt 4pt; border-bottom: 0.4pt solid #e2e8f0; vertical-align: top; }}
  tbody tr:nth-child(even) {{ background: #fafbfd; }}
  table code {{ font-size: 7.05pt; padding: 0.3pt 2pt; white-space: nowrap; }}
  figure.sci-fig {{ margin: 8pt 0 10pt 0; padding: 5.5pt; border: 0.6pt solid #cbd5e1; border-radius: 4pt; background: #fff; text-align: center; break-inside: avoid; }}
  figure.sci-fig img {{ display: block; margin: 0 auto; max-width: 100%; max-height: 4.35in; }}
  figure.sci-fig figcaption {{ font-family: "Segoe UI", Arial, sans-serif; font-size: 7.9pt; line-height: 1.36; color: #334155; text-align: justify; margin-top: 5.5pt; padding-top: 4.5pt; border-top: 0.5pt solid #e2e8f0; }}
</style></head>
<body><header class="title-block"><div class="doc-badge">{html.escape(badge)}</div><h1 class="paper-title">{title_html}</h1><div class="meta-box">{meta_html}</div></header><main>{''.join(body_parts)}</main></body></html>"""


def main() -> None:
    chrome = _find_chrome()
    specs = [
        ("OpenRubyPaperOfficial.md", "OpenRubyPaperOfficial.pdf", "#1e3a8a", "#eff6ff", "OpenRubyPaperOfficial — Validated v5 RA QSP Simulator", "Official Validated Scientific Manuscript  |  OpenRuby v5"),
        ("OpenRubyPaperFalsification.md", "OpenRubyPaperFalsification.pdf", "#991b1b", "#fef2f2", "OpenRubyPaperFalsification — Forensic Audit of v1–v4 Failures", "Companion Falsification & Negative-Results Manuscript  |  OpenRuby v1–v4 Audit"),
    ]
    for md_name, pdf_name, accent, bg, title, badge in specs:
        html_path = REPRO_DIR / md_name.replace(".md", "_rendered.html")
        pdf_path = PAPERS_DIR / pdf_name
        html_path.write_text(compile_markdown_to_html(PAPERS_DIR / md_name, accent, bg, title, badge), encoding="utf-8")
        subprocess.run([str(chrome), "--headless=new", "--disable-gpu", "--no-pdf-header-footer", f"--print-to-pdf={pdf_path}", html_path.resolve().as_uri()], check=True)
        print(f"Compiled {pdf_path.name} ({pdf_path.stat().st_size / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
