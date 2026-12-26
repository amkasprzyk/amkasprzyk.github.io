#!/usr/bin/env python3
"""Check local site links, metadata and accessibility basics; optionally run vnu.

python3 scripts/check_site.py [--vnu-jar /path/to/vnu.jar]
These checks do not certify WCAG compliance or check external link availability.
"""

import argparse
from collections import Counter
from html.parser import HTMLParser
from pathlib import Path
import re
import subprocess
import sys
from urllib.parse import unquote, urljoin, urlsplit
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
SITE = "https://kasprzyk.work/"
HOSTS = {"kasprzyk.work", "www.kasprzyk.work", "amkasprzyk.github.io"}


class Page(HTMLParser):
    def __init__(self, text):
        super().__init__(convert_charrefs=True)
        self.nodes = []
        self.title = ""
        self.in_title = False
        self.feed(text)

    def handle_starttag(self, tag, attrs):
        self.nodes.append((tag, dict(attrs), self.getpos()[0]))
        if tag == "title":
            self.in_title = True

    def handle_endtag(self, tag):
        if tag == "title":
            self.in_title = False

    def handle_data(self, data):
        if self.in_title:
            self.title += data

    def elements(self, tag):
        return [attrs for name, attrs, _ in self.nodes if name == tag]


def luminance(color):
    values = [int(color[i:i + 2], 16) / 255 for i in (1, 3, 5)]
    values = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in values]
    return sum(a * b for a, b in zip(values, (0.2126, 0.7152, 0.0722)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vnu-jar", type=Path)
    args = parser.parse_args()
    files = {p.relative_to(ROOT).as_posix(): p for p in ROOT.rglob("*")
             if p.is_file() and ".git" not in p.relative_to(ROOT).parts}
    pages = {name: Page(path.read_text()) for name, path in files.items()
             if name.endswith(".html") and not path.read_text().startswith("google-site-verification:")}
    anchors = {name: {a["id"] for _, a, _ in page.nodes if "id" in a}
               | {a["name"] for a in page.elements("a") if "name" in a}
               for name, page in pages.items()}
    errors = []

    def check(condition, message):
        if not condition:
            errors.append(message)

    def local_link(source, link, line=""):
        url = urlsplit(urljoin(SITE + source, link))
        if url.scheme not in {"http", "https"} or url.netloc not in HOSTS:
            return
        target = unquote(url.path).lstrip("/")
        if not target or target.endswith("/"):
            target += "index.html"
        check(target in files, f"{source}:{line}: missing local file {link}")
        if url.fragment and target in pages:
            check(unquote(url.fragment) in anchors[target],
                  f"{source}:{line}: missing fragment {link}")

    for name, page in sorted(pages.items()):
        text = files[name].read_text()
        ids = [a["id"] for _, a, _ in page.nodes if "id" in a]
        check(not any(n > 1 for n in Counter(ids).values()), f"{name}: duplicate IDs")
        check(text.lower().startswith("<!doctype html>"), f"{name}: missing HTML doctype")
        check(len(page.elements("html")) == 1 and page.elements("html")[0].get("lang"), f"{name}: missing document language")
        check(len(page.elements("title")) == 1 and page.title.strip(), f"{name}: missing title")
        meta = page.elements("meta")
        check(any(a.get("charset", "").lower() == "utf-8" for a in meta), f"{name}: missing UTF-8 declaration")
        check(any(a.get("name") == "viewport" and "width=device-width" in a.get("content", "") for a in meta), f"{name}: missing responsive viewport")
        refresh = [a for a in meta if a.get("http-equiv", "").lower() == "refresh"]
        if refresh:
            for attrs in refresh:
                match = re.fullmatch(r"0\s*;\s*url\s*=\s*(.+)", attrs.get("content", ""), re.I)
                check(match, f"{name}: redirect must be immediate and specify a URL")
                if match:
                    local_link(name, match[1])
        else:
            check(len(page.elements("h1")) == 1, f"{name}: expected one page heading")
            mains = page.elements("main")
            check(len(mains) == 1, f"{name}: expected one main landmark")
            if len(mains) == 1:
                target = mains[0].get("id")
                check(target and mains[0].get("tabindex") == "-1", f"{name}: main must be a focusable skip-link target")
                links = page.elements("a")
                check(links and "skip-link" in links[0].get("class", "").split()
                      and links[0].get("href") == "#" + (target or ""),
                      f"{name}: first link must skip to main content")
            check(any(a.get("name") == "description" and a.get("content", "").strip() for a in meta), f"{name}: missing description")
            noindex = any(a.get("name") == "robots" and "noindex" in a.get("content", "") for a in meta)
            if not noindex:
                canonical = [a for a in page.elements("link") if a.get("rel") == "canonical"]
                check(len(canonical) == 1 and canonical[0].get("href") == SITE + name,
                      f"{name}: missing or incorrect canonical URL")
            check(any(a.get("rel") == "describedby" for a in page.elements("link")), f"{name}: missing site-guide discovery link")
        for tag, attrs, line in page.nodes:
            if tag == "nav":
                check(attrs.get("aria-label") or attrs.get("aria-labelledby"), f"{name}:{line}: navigation needs a label")
            if tag == "img":
                check("alt" in attrs, f"{name}:{line}: missing image alternative")
                check(all(attrs.get(key, "").isdigit() and int(attrs[key]) > 0 for key in ("width", "height")), f"{name}:{line}: missing image dimensions")
            for key in ("href", "src"):
                if attrs.get(key):
                    local_link(name, attrs[key], line)
                    if tag in {"img", "script", "link", "iframe", "source"}:
                        check(not attrs[key].startswith(("http:", "//")), f"{name}:{line}: insecure embedded resource")

    css = (ROOT / "style.css").read_text()
    check(not re.search(r"display\s*:\s*contents", css), "style.css: keep landmark elements as layout boxes")
    colors = re.findall(r"--(bg|ink|muted|accent):\s*(#[0-9a-fA-F]{6})", css)
    palette = {}
    contrast = []
    for key, color in colors:
        if key == "bg":
            palette = {}
        palette[key] = color
        if len(palette) == 4:
            for text_color in ("ink", "muted", "accent"):
                low, high = sorted((luminance(palette["bg"]), luminance(palette[text_color])))
                ratio = (high + 0.05) / (low + 0.05)
                contrast.append(ratio)
                check(ratio >= 4.5, f"style.css: {text_color} contrast is {ratio:.2f}:1 (needs 4.5:1)")
    check(len(contrast) == 6, "style.css: expected light and dark palettes")
    sitemap = ET.parse(ROOT / "sitemap.xml")
    sitemap_urls = [e.text for e in sitemap.findall("{*}url/{*}loc")]
    check(len(sitemap_urls) == len(set(sitemap_urls)), "sitemap.xml: duplicate URLs")
    for url in sitemap_urls:
        check(url.startswith(SITE), f"sitemap.xml: unexpected origin {url}")
        local_link("sitemap.xml", url)
    check("Sitemap: " + SITE + "sitemap.xml" in (ROOT / "robots.txt").read_text(), "robots.txt: missing sitemap declaration")
    if errors:
        print("\n".join(errors), file=sys.stderr)
        return 1
    print(f"Checked {len(pages)} HTML documents: local links/fragments, metadata, landmarks, skip links, image dimensions, palettes and sitemap.")
    if args.vnu_jar:
        for options, targets in [([], sorted(pages)), (["--css"], ["style.css"])]:
            result = subprocess.run(["java", "-jar", str(args.vnu_jar.resolve()), "--format", "gnu", *options, *targets], cwd=ROOT)
            if result.returncode:
                return result.returncode
        print("Nu Html Checker: HTML and CSS validation passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
