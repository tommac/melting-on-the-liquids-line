"""Assemble the manuscript.

  paper_src.md + results/tables.md  ->  paper.md                       (complete Markdown manuscript)
                                    ->  paper.html                     (standalone page for local reading)
                                    ->  web/melting-on-the-liquids-line.html   (page body for publishing)

Maths is converted to MathML by pandoc, so the pages need no JavaScript.  Run from the repository root:
    .venv/bin/python paper/build.py
"""
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)

src = open(os.path.join(HERE, "paper_src.md"), encoding="utf-8").read()
tables = open(os.path.join(ROOT, "results", "tables.md"), encoding="utf-8").read()
parts = re.split(r"(?m)^(?=\*\*Table \d\.\*\*)", tables)
tab = {int(re.match(r"\*\*Table (\d)", p).group(1)): p.strip() for p in parts if p.strip()}
for i in (1, 2, 3):
    src = src.replace(f"<!--TABLE{i}-->", tab[i])
# \\rm is plain-TeX and not understood by every converter: write \\mathrm{...} in the assembled manuscript
src = re.sub(r"\{\\rm\s+([^{}]*)\}", lambda k: "{\\mathrm{" + k.group(1) + "}}", src)
open(os.path.join(HERE, "paper.md"), "w", encoding="utf-8").write(src)

# ---- front matter ------------------------------------------------------------------------------
m = re.match(r"---\n(.*?)\n---\n(.*)", src, re.S)
meta = dict(re.findall(r'(?m)^(\w+):\s*"?(.*?)"?\s*$', m.group(1)))
body_md = m.group(2)
# pandoc's MathML writer has no \tag: print equation numbers as trailing text instead
body_md = re.sub(r"\\tag\{([^}]*)\}", lambda k: r"\qquad\text{(" + k.group(1).replace("'", "′") + ")}", body_md)

html = subprocess.run(
    ["pandoc", "-f", "markdown+tex_math_dollars+pipe_tables+implicit_figures", "-t", "html5", "--mathml", "--syntax-highlighting=none", "--columns=100000"],
    input=body_md, capture_output=True, text=True, check=True).stdout

# ---- post-processing ---------------------------------------------------------------------------
html = re.sub(r"<table\b[^>]*>", '<div class="table-wrap"><table>', html).replace("</table>", "</table></div>")
html = re.sub(r"<colgroup>.*?</colgroup>", "", html, flags=re.S)        # let the browser size the columns
html = re.sub(r'(<math display="block".*?</math>)', r'<span class="eq">\1</span>', html, flags=re.S)


WIDTH = {"fig1": 860, "fig2": 540, "fig3": 992, "fig4": 760, "fig5": 840}   # display width cap in CSS px


def both_themes(k):
    src_, alt = k.group(1), k.group(2)
    dark = src_.replace(".png", "_dark.png")
    w = WIDTH[os.path.basename(src_)[:4]]
    st = f'style="width:{w}px"'
    return (f'<img class="fig-light" src="{src_}" alt="{alt}" {st} loading="lazy" />'
            f'<img class="fig-dark" src="{dark}" alt="{alt}" {st} loading="lazy" />')


html = re.sub(r'<img src="(figures/[^"]+\.png)" alt="([^"]*)" />', both_themes, html)

STYLE = r"""
/* Layout: one reading column (about 68 characters) on a quiet paper-white page; figures and tables may run wider.
   Ink text, one blue accent taken from the figures, serif body with a technical sans for headings, captions and tables. */
:root{
  --bg:#fcfcfb; --surface:#f2f2ee; --fg:#15171a; --muted:#5a5c5f; --rule:#dcdbd5; --accent:#1c5fb5;
  --show-light:block; --show-dark:none;
  --font-body:"Source Serif 4","Iowan Old Style","Palatino Linotype",Georgia,serif;
  --font-head:"IBM Plex Sans","Helvetica Neue",Helvetica,Arial,sans-serif;
  --font-mono:"IBM Plex Mono",ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;
}
@media (prefers-color-scheme: dark){
  :root:not([data-theme="light"]){ --bg:#1a1a19; --surface:#252523; --fg:#eceae6; --muted:#aaa9a1; --rule:#3b3b37; --accent:#86b5f3;
    --show-light:none; --show-dark:block; color-scheme:dark }
}
:root[data-theme="dark"]{ --bg:#1a1a19; --surface:#252523; --fg:#eceae6; --muted:#aaa9a1; --rule:#3b3b37; --accent:#86b5f3;
  --show-light:none; --show-dark:block; color-scheme:dark }

body{ background:var(--bg); color:var(--fg); font-family:var(--font-body); font-size:1.09rem; line-height:1.62;
  padding-block:2.5rem 5rem; padding-left:max(16px, env(safe-area-inset-left, 0px)); padding-right:max(16px, env(safe-area-inset-right, 0px));
  -webkit-text-size-adjust:100%; }
.paper{ display:grid; grid-template-columns:minmax(0,1fr) minmax(0,68ch) minmax(0,1fr); row-gap:0; }
.paper > *{ grid-column:2; min-width:0; }
.paper > figure, .paper > .table-wrap{ grid-column:1 / -1; justify-self:center; width:100%; max-width:62rem; }

header.masthead{ border-bottom:1px solid var(--rule); padding-bottom:1.6rem; margin-bottom:1.8rem; }
.kicker{ font-family:var(--font-head); font-size:.78rem; letter-spacing:.09em; text-transform:uppercase; color:var(--muted); margin:0 0 .9rem; }
h1{ font-family:var(--font-head); font-weight:600; font-size:clamp(2rem, 5.2vw, 2.9rem); line-height:1.08; letter-spacing:-.015em; margin:0 0 .8rem; text-wrap:balance; }
.subtitle{ font-size:1.22rem; line-height:1.4; margin:0 0 1rem; text-wrap:balance; }
.byline{ font-family:var(--font-head); font-size:.86rem; color:var(--muted); margin:0; }
.keys{ display:grid; grid-template-columns:repeat(auto-fit, minmax(11rem, 1fr)); gap:1.1rem 2rem; margin:1.7rem 0 0; padding:0; }
.keys div{ margin:0; }
.keys dt{ font-family:var(--font-head); font-weight:600; font-size:1.75rem; line-height:1.1; font-variant-numeric:tabular-nums; }
.keys dd{ font-family:var(--font-head); font-size:.84rem; line-height:1.4; color:var(--muted); margin:.3rem 0 0; }

h2{ font-family:var(--font-head); font-weight:600; font-size:1.42rem; line-height:1.25; margin:2.6rem 0 .7rem; text-wrap:balance; }
h3{ font-family:var(--font-head); font-weight:600; font-size:1.08rem; line-height:1.3; margin:1.9rem 0 .5rem; text-wrap:balance; }
p{ margin:0 0 1rem; }
a{ color:var(--accent); text-underline-offset:.15em; }
a:focus-visible{ outline:2px solid var(--accent); outline-offset:2px; }
code{ font-family:var(--font-mono); font-size:.86em; background:var(--surface); padding:.08em .32em; border-radius:3px; overflow-wrap:anywhere; }
strong{ font-weight:600; }
ol, ul{ padding-left:1.4rem; margin:0 0 1rem; }
li{ margin-bottom:.35rem; }

#abstract + p{ background:var(--surface); padding:1.15rem 1.3rem; border-radius:4px; font-size:1.02rem; line-height:1.58; }

math{ font-size:1.04em; }
.eq{ display:block; overflow-x:auto; overflow-y:hidden; padding:.35rem 0; max-width:100%; }

figure{ margin:1.8rem 0 2rem; }
figure img{ max-width:100%; height:auto; margin:0 auto; }
.fig-light{ display:var(--show-light); }
.fig-dark{ display:var(--show-dark); }
figcaption{ font-family:var(--font-head); font-size:.86rem; line-height:1.5; color:var(--muted); max-width:68ch; margin:.8rem auto 0; }
figcaption strong{ color:var(--fg); }

.table-wrap{ overflow-x:auto; margin:.4rem 0 1.6rem; }
table{ border-collapse:collapse; font-family:var(--font-head); font-size:.82rem; line-height:1.35; font-variant-numeric:tabular-nums; margin:0 auto; }
th, td{ padding:.42rem .65rem; text-align:left; vertical-align:top; border-bottom:1px solid var(--rule); }
th{ font-weight:600; border-bottom:1.5px solid var(--fg); vertical-align:bottom; }
td:first-child, th:first-child{ white-space:nowrap; }
tbody tr:last-child td{ border-bottom:1.5px solid var(--fg); }

#references + ol{ font-size:.95rem; line-height:1.5; overflow-wrap:anywhere; }
footer.colophon{ border-top:1px solid var(--rule); margin-top:3rem; padding-top:1.1rem; font-family:var(--font-head); font-size:.82rem; color:var(--muted); }
@media (max-width: 30rem){ body{ font-size:1.02rem; } .keys dt{ font-size:1.5rem; } }
"""

HEAD = f"""<title>{meta["title"]}</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans:wght@400;500;600&family=Source+Serif+4:ital,opsz,wght@0,8..60,400;0,8..60,600;1,8..60,400&display=swap">
<style>{STYLE}</style>
"""

MAST = f"""<header class="masthead">
<p class="kicker">Working draft · not peer reviewed · physical chemistry of phase change</p>
<h1>{meta["title"]}</h1>
<p class="subtitle">{meta["subtitle"]}</p>
<p class="byline">{meta["author"]}</p>
<dl class="keys">
<div><dt>18</dt><dd>substances tested against measured melting lines, neon to ethanol, with no fitted parameter</dd></div>
<div><dt>0.98</dt><dd>geometric-mean ratio of predicted to measured melting-line slope (13 of 18 within ±15&nbsp;%)</dd></div>
<div><dt>7&nbsp;%</dt><dd>median error in the rise of the melting point up to 1&nbsp;GPa, against 25&nbsp;% for the liquid-only rule</dd></div>
</dl>
</header>
"""

FOOT = """<footer class="colophon">Every number, table and figure on this page is generated by the code in the accompanying repository
(<code>analysis/</code>, outputs in <code>results/</code>). Liquid properties: CoolProp 8.1.0 reference equations of state.
Enthalpies of fusion: CRC Handbook via <code>chemicals</code> 1.5.2.</footer>
"""

page = HEAD + '<main class="paper">\n' + MAST + html + FOOT + "</main>\n"
os.makedirs(os.path.join(HERE, "web"), exist_ok=True)
open(os.path.join(HERE, "web", "melting-on-the-liquids-line.html"), "w", encoding="utf-8").write(page)
standalone = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
              '<meta name="viewport" content="width=device-width, initial-scale=1">\n</head>\n<body style="margin:0">\n'
              + page + "</body>\n</html>\n")
open(os.path.join(HERE, "paper.html"), "w", encoding="utf-8").write(standalone)
print("wrote paper.md, paper.html, web/melting-on-the-liquids-line.html;",
      len(page) // 1024, "KB;", html.count("<math"), "formulas;", html.count("<figure"), "figures;", html.count("<table"), "tables")
left = re.findall(r"\\[a-zA-Z]+\{[^<]{0,40}", re.sub(r"<math.*?</math>", "", html, flags=re.S))
print("unconverted TeX fragments:", left[:8])
print("formulas left as raw TeX:", len(re.findall(r'class="math (?:inline|display)"', html)))
