"""NOTE.md を、そのまま印刷できる 1 枚の HTML にする。

なぜ生成器にするか
  Zenodo に単独レコードとして置くには、読みやすい 1 ファイルが要る。
  だが **本文をもう 1 つコピーすると必ず片方が古くなる**。
  この研究が 19 番までで何度もやった失敗がそれなので、コピーは作らず
  NOTE.md から毎回組み立てる。

PDF の作り方
  この HTML をブラウザで開いて Ctrl+P → 「PDF に保存」。A4 の段組みと
  余白、表の体裁は CSS で指定してある。pandoc も LaTeX も要らない。

使い方: python3 make_note_html.py [出力先ファイル] [--print]
  既定は ../NOTE.html（リポジトリには入れない。.gitignore 済み）
  --print は暗色テーマへの追従を切る。PDF に回すとき用。

PDF の作り方（pandoc も LaTeX も要らない）
  Chrome か Edge の headless で直接出せる。**実際に通ったのはこの形**:

    chrome.exe --headless=new --disable-gpu --user-data-dir=<一時フォルダ> \\
      --no-first-run --no-pdf-header-footer \\
      --print-to-pdf=NOTE.pdf "file:///<絶対パス>/NOTE_print.html"

  旧来の `--headless` に `--no-sandbox` を付けた形は、ここでは何も
  出さずに終了コード 0 で終わった。`--headless=new` と
  `--user-data-dir` の指定が要る。`--no-pdf-header-footer` が無いと
  日付・URL・ページ番号が刷り込まれる。
  手でやるなら、この HTML をブラウザで開いて Ctrl+P →「PDF に保存」。
  A4 の用紙・余白・表の体裁は CSS の @media print で指定してある。
"""
import io
import os
import re
import sys

CSS = """
:root{--ink:#1a1a1a;--mute:#555;--rule:#d8d8d8;--bg:#fff;--acc:#1b3a6b}
*{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{max-width:46em;margin:0 auto;padding:2.5em 1.5em 4em;
  font:16px/1.65 Georgia,"Times New Roman",serif;color:var(--ink);
  background:var(--bg)}
h1{font-size:1.75em;line-height:1.25;margin:0 0 .2em;color:var(--acc)}
h2{font-size:1.25em;margin:2.2em 0 .5em;padding-bottom:.25em;
  border-bottom:1px solid var(--rule)}
h3{font-size:1.05em;margin:1.8em 0 .4em}
p,li{margin:.7em 0}
code{font:0.88em/1.4 "SFMono-Regular",Consolas,monospace;
  background:#f4f4f4;padding:.1em .3em;border-radius:3px}
pre{background:#f7f7f7;border:1px solid var(--rule);border-radius:4px;
  padding:.8em 1em;overflow-x:auto}
pre code{background:none;padding:0}
table{border-collapse:collapse;width:100%;margin:1em 0;font-size:.92em}
th,td{border:1px solid var(--rule);padding:.42em .6em;text-align:left;
  vertical-align:top}
th{background:#f2f4f7;font-weight:600}
blockquote{margin:1em 0;padding:.1em 1.1em;border-left:3px solid var(--acc);
  color:var(--mute)}
hr{border:none;border-top:1px solid var(--rule);margin:2.2em 0}
a{color:var(--acc)}
em{font-style:italic}
.meta{color:var(--mute);font-size:.9em;margin:.2em 0 2em}
@media print{
  @page{size:A4;margin:18mm 16mm}
  body{max-width:none;padding:0;font-size:10.5pt}
  h2{page-break-after:avoid}h3{page-break-after:avoid}
  table,pre,blockquote{page-break-inside:avoid}
  a{color:var(--ink);text-decoration:none}
  a[href^="http"]::after{content:" (" attr(href) ")";font-size:.8em;
    color:var(--mute);word-break:break-all}
}
@media (prefers-color-scheme:dark){
  :root:not([data-theme="light"]){--ink:#e8e8e8;--mute:#a0a0a0;
    --rule:#3a3a3a;--bg:#161616;--acc:#8ab4f8}
  :root:not([data-theme="light"]) code{background:#242424}
  :root:not([data-theme="light"]) pre{background:#1e1e1e}
  :root:not([data-theme="light"]) th{background:#232323}
}
"""


def inline(t):
    """最小限の行内記法だけ処理する。NOTE.md が使っているものに限る。"""
    t = (t.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))
    t = re.sub(r"`([^`]+)`", r"<code>\1</code>", t)
    t = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', t)
    # 太字を先に、非貪欲で取る。**19.3% of *clbK* ...** のように
    # 太字の中に斜体が入るので [^*]+ では落ちる（最初はそれで落ちていた）
    t = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", t)
    t = re.sub(r"\*([^*\n]+)\*", r"<em>\1</em>", t)
    return t


def render(md):
    out, i, lines = [], 0, md.split("\n")
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("```"):
            i += 1
            buf = []
            while i < len(lines) and not lines[i].startswith("```"):
                buf.append(lines[i].replace("&", "&amp;")
                           .replace("<", "&lt;").replace(">", "&gt;"))
                i += 1
            out.append("<pre><code>%s</code></pre>" % "\n".join(buf))
            i += 1
            continue
        if ln.startswith("|") and i + 1 < len(lines) \
                and set(lines[i + 1].replace("|", "").strip()) <= set("-: "):
            head = [c.strip() for c in ln.strip().strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                rows.append([c.strip() for c in
                             lines[i].strip().strip("|").split("|")])
                i += 1
            out.append("<table><thead><tr>%s</tr></thead><tbody>%s</tbody>"
                       "</table>" % (
                           "".join("<th>%s</th>" % inline(c) for c in head),
                           "".join("<tr>%s</tr>" % "".join(
                               "<td>%s</td>" % inline(c) for c in r)
                               for r in rows)))
            continue
        m = re.match(r"^(#{1,4})\s+(.*)$", ln)
        if m:
            lv = len(m.group(1))
            out.append("<h%d>%s</h%d>" % (lv, inline(m.group(2)), lv))
            i += 1
            continue
        if ln.strip() == "---":
            out.append("<hr>")
            i += 1
            continue
        if ln.startswith(">"):
            buf = []
            while i < len(lines) and lines[i].startswith(">"):
                buf.append(lines[i].lstrip(">").strip())
                i += 1
            out.append("<blockquote>%s</blockquote>"
                       % render("\n".join(buf)))
            continue
        if re.match(r"^\s*(?:[-*]|\d+\.)\s+", ln):
            ordered = bool(re.match(r"^\s*\d+\.", ln))
            items, cur = [], None
            while i < len(lines) and (
                    re.match(r"^\s*(?:[-*]|\d+\.)\s+", lines[i])
                    or (lines[i].startswith("  ") and lines[i].strip()
                        and cur is not None)):
                m2 = re.match(r"^\s*(?:[-*]|\d+\.)\s+(.*)$", lines[i])
                if m2:
                    if cur is not None:
                        items.append(cur)
                    cur = m2.group(1)
                else:
                    cur += " " + lines[i].strip()
                i += 1
            if cur is not None:
                items.append(cur)
            tag = "ol" if ordered else "ul"
            out.append("<%s>%s</%s>" % (tag, "".join(
                "<li>%s</li>" % inline(x) for x in items), tag))
            continue
        if not ln.strip():
            i += 1
            continue
        buf = []
        while i < len(lines) and lines[i].strip() \
                and not re.match(r"^(#{1,4}\s|\||>|```|\s*(?:[-*]|\d+\.)\s)",
                                 lines[i]) and lines[i].strip() != "---":
            buf.append(lines[i])
            i += 1
        out.append("<p>%s</p>" % inline(" ".join(buf)))
    return "\n".join(out)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(here)
    md = io.open(os.path.join(root, "NOTE.md"), encoding="utf-8").read()
    args = [a for a in sys.argv[1:] if a != "--print"]
    # 画面用は暗色テーマに追従させたいが、PDF は必ず明色にしたい。
    # --print のときだけ <html data-theme="light"> を出して追従を切る
    forced_light = "--print" in sys.argv
    dest = args[0] if args else os.path.join(root, "NOTE.html")

    raw_title = md.split("\n", 1)[0].lstrip("# ").strip()
    # <title> は装飾を落とした素のテキスト、<h1> は斜体を効かせたもの
    title = raw_title.replace("**", "").replace("*", "")
    h1 = inline(raw_title)
    body = render(md.split("\n", 1)[1])
    doi = "10.5281/zenodo.24759878"
    html = (
        '<!doctype html>\n<html lang="en"%s>\n<head>\n<meta charset="utf-8">\n'
        '<meta name="viewport" content="width=device-width,initial-scale=1">\n'
        '<title>%s</title>\n'
        '<meta name="description" content="A short methods note on two '
        'properties of the pks island reference AM229678.1.">\n'
        '<style>%s</style>\n</head>\n<body>\n'
        '<h1>%s</h1>\n'
        '<p class="meta">Part of <a href="https://doi.org/%s">%s</a> &middot; '
        'source: <a href="https://github.com/et-ushiku/pks-crc-reanalysis">'
        'github.com/et-ushiku/pks-crc-reanalysis</a> &middot; CC BY 4.0'
        '<br>Generated from <code>NOTE.md</code> by '
        '<code>code/make_note_html.py</code> &mdash; do not edit this file; '
        'edit the Markdown and regenerate.</p>\n'
        '%s\n</body>\n</html>\n'
        % (' data-theme="light"' if forced_light else "",
           title, CSS, h1, doi, doi, body))
    io.open(dest, "w", encoding="utf-8", newline="\n").write(html)
    print("書いた: %s（%d バイト）" % (dest, len(html.encode("utf-8"))))
    print("PDF: ブラウザで開いて Ctrl+P →「PDF に保存」。A4 指定済み")


if __name__ == "__main__":
    main()
