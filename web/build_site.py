
"""Build the OligoScout site (web/site/) from the UI sources and the bundled evidence.

The page shell is small; code, data and styles go to content-hashed files under
site/static/ so browsers can cache them, and the icons, manifest, robots.txt and
sitemap.xml sit at the site root.
"""
import base64
import hashlib
import shutil
import csv
import json
from pathlib import Path

WEB = Path(__file__).resolve().parent
SOURCE = WEB / "src"
SITE = WEB / "site"
STATIC = SITE / "static"
PUBLIC_URL = "https://oligoscout.org"


def read(name):
    return (SOURCE / name).read_text(encoding="utf-8")


def asset_url(name, mime):
    encoded = base64.b64encode((SOURCE / "assets" / name).read_bytes()).decode("ascii")
    return f"data:{mime};base64,{encoded}"


def rule_guide(catalog):
    fields = ("name", "check", "why")
    guide, translations = {}, {}
    rows = csv.DictReader(read("qc_rules.tsv").splitlines(), delimiter="\t")
    for number, row in enumerate(rows, 2):
        rid = row["id"]
        if rid in guide or None in row or not all(row.get(f"{key}_{lang}", "").strip()
                                                 for key in fields for lang in ("tr", "en")):
            raise ValueError(f"qc_rules.tsv:{number}: duplicate ID or incomplete translation: {rid}")
        guide[rid] = {key: row[f"{key}_tr"] for key in fields}
        for key in fields:
            translations[row[f"{key}_tr"]] = row[f"{key}_en"]
    ids = [rule["id"] for rule in catalog]
    if len(ids) != len(set(ids)) or set(guide) != set(ids):
        raise ValueError(f"QC catalog and guide IDs differ: missing {set(ids) - guide.keys()}, "
                         f"extra {guide.keys() - set(ids)}")
    return guide, translations


def script_json(value):
    return json.dumps(value, ensure_ascii=False).replace("</", r"<\/")


def english_catalog(guide_translations):
    messages = {}
    for number, line in enumerate(read("english.tsv").splitlines(), 1):
        if not line or line.startswith("#"):
            continue
        source, separator, english = line.partition("\t")
        if not separator or not source or not english:
            raise ValueError(f"english.tsv:{number}: expected a source and a translation")
        if source in messages:
            raise ValueError(f"english.tsv:{number}: duplicate message {source!r}")
        messages[source] = english
    return script_json(messages | guide_translations)


def hashed(name, data):
    """Write data to site/static/<stem>.<hash><suffix> and return its URL."""
    stem, dot, suffix = name.rpartition(".")
    digest = hashlib.sha256(data).hexdigest()[:10]
    target = STATIC / f"{stem}.{digest}.{suffix}"
    target.write_bytes(data)
    return f"/static/{target.name}"


def asset_file(name):
    return hashed(name, (SOURCE / "assets" / name).read_bytes())


if SITE.exists():
    shutil.rmtree(SITE)
STATIC.mkdir(parents=True)

shell = read("shell.html")
for theme in ("light", "dark"):
    shell = shell.replace(f"__LOGO_{theme.upper()}__", asset_file(f"oligoscout-logo-{theme}.png"))

css = read("styles.css")
for name in ("geist", "instrument-sans"):
    for subset in ("latin", "latin-ext"):
        token = f"__{name}_{subset}__".upper().replace("-", "_")
        css = css.replace(token, asset_url(f"{name}-{subset}.woff2", "font/woff2"))

scripts = (
    "engine.js", "i18n.js", "core.js", "viz.js", "views1.js", "views2.js",
    "views3.js", "catalog.js", "live.js", "multiplex.js", "docs.js", "init.js",
)
raw = (WEB / "oligoscout_data.json").read_text(encoding="utf-8")
guide, translations = rule_guide(json.loads(raw)["catalog"])
js = '"use strict";\nconst OS_DATA = ' + raw.strip() + ';\n'
js += 'const ENGLISH_MESSAGES = ' + english_catalog(translations) + ';\n'
js += 'const QC_RULE_GUIDE = ' + script_json(guide) + ';\n'
js += "\n".join(read(name) for name in scripts)
js = js.replace("__OVERVIEW_ART__", asset_file("overview-helix.png"))
css_url = hashed("app.css", css.encode("utf-8"))
js_url = hashed("app.js", js.encode("utf-8"))

DESCRIPTION = ("OligoScout designs and checks PCR primers and probes on GRCh38: genome-wide "
               "specificity, gnomAD variants, dimers, secondary structure and thermodynamics, "
               "with an evidence record for every rule.")
head_tags = f"""<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">
<title>__PAGE_TITLE__</title>
<meta name="description" content="{DESCRIPTION}">
<link rel="canonical" href="__PAGE_URL__">
<meta name="theme-color" content="#f3f6fb" media="(prefers-color-scheme: light)">
<meta name="theme-color" content="#0b111a" media="(prefers-color-scheme: dark)">
<link rel="icon" href="/favicon.ico" sizes="any">
<link rel="icon" href="/favicon.svg" type="image/svg+xml">
<link rel="apple-touch-icon" href="/apple-touch-icon.png">
<link rel="manifest" href="/manifest.webmanifest">
<meta property="og:type" content="website">
<meta property="og:site_name" content="OligoScout">
<meta property="og:title" content="__PAGE_TITLE__">
<meta property="og:description" content="{DESCRIPTION}">
<meta property="og:url" content="__PAGE_URL__">
<meta property="og:image" content="{PUBLIC_URL}/og-image.png">
<meta property="og:image:width" content="1200">
<meta property="og:image:height" content="630">
<meta property="og:image:alt" content="OligoScout logo: a magnifying glass over a DNA double helix">
<meta name="twitter:card" content="summary_large_image">
<link rel="stylesheet" href="{css_url}">
<script src="{js_url}" defer></script>"""
html = ('<!doctype html>\n<html lang="tr">\n<head>\n' + head_tags + '\n</head>\n<body>\n'
        + shell + '\n</body>\n</html>\n')
(SITE / "index.html").write_text(html, encoding="utf-8")

for name in ("favicon.ico", "favicon.svg", "apple-touch-icon.png", "icon-192.png",
             "icon-512.png", "icon-maskable-512.png", "og-image.png"):
    shutil.copyfile(SOURCE / "assets" / "icons" / name, SITE / name)
manifest = {
    "name": "OligoScout", "short_name": "OligoScout",
    "description": DESCRIPTION, "lang": "en", "start_url": "/", "scope": "/",
    "display": "standalone", "background_color": "#f3f6fb", "theme_color": "#08796f",
    "icons": [
        {"src": "/icon-192.png", "sizes": "192x192", "type": "image/png"},
        {"src": "/icon-512.png", "sizes": "512x512", "type": "image/png"},
        {"src": "/icon-maskable-512.png", "sizes": "512x512", "type": "image/png", "purpose": "maskable"},
        {"src": "/favicon.svg", "sizes": "any", "type": "image/svg+xml"},
    ],
}
(SITE / "manifest.webmanifest").write_text(json.dumps(manifest, indent=1) + "\n", encoding="utf-8")
(SITE / "robots.txt").write_text(
    f"User-agent: *\nAllow: /\nDisallow: /api/\nDisallow: /mcp\n\nSitemap: {PUBLIC_URL}/sitemap.xml\n",
    encoding="utf-8")
pages = ["", "design", "multiplex", "analysis", "catalog", "docs", "docs/panel", "docs/pair",
         "docs/multiplex", "docs/probes", "docs/melt", "docs/validation", "contact"]
(SITE / "sitemap.xml").write_text(
    '<?xml version="1.0" encoding="UTF-8"?>\n<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'
    + "".join(f"  <url><loc>{PUBLIC_URL}/{page}</loc></url>\n" for page in pages) + "</urlset>\n",
    encoding="utf-8")
size = sum(f.stat().st_size for f in SITE.rglob("*") if f.is_file())
print(f"web/site/ {size} bytes · page {(SITE / 'index.html').stat().st_size} bytes · {js_url} · {css_url}")
