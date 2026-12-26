#!/usr/bin/env python3
"""Generate research guides and the sitemap using only the Python standard library.

Edit research/llms.txt (the authoritative summary source), then run this script.
Use --check to validate coverage, identifiers, local links and generated files.
"""

import argparse
from datetime import date
from html import escape, unescape
from html.parser import HTMLParser
from pathlib import Path
import re
import sys
from urllib.parse import unquote, urljoin, urlsplit
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
SITE = "https://kasprzyk.work/"
RESEARCH = SITE + "research/"
NOTICE = (
    "These summaries were prepared with AI assistance and checked against the papers. "
    "The papers themselves are authoritative; consult the linked PDF for precise "
    "statements, hypotheses and proofs."
)
LINK = re.compile(r"\[([^\]\n]+)\]\(([^)\s]+)\)")


class Links(HTMLParser):
    def __init__(self, source):
        super().__init__(convert_charrefs=True)
        self.links = []
        self.feed(source)

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key in {"href", "src"} and value:
                self.links.append(value)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def markdown_links_html(text):
    """Render only the linked titles used in the topic guide; escape all text."""
    pieces = []
    start = 0
    for match in LINK.finditer(text):
        pieces.extend([escape(text[start:match.start()]),
                       f'<a href="{escape(match[2], quote=True)}">{escape(match[1])}</a>'])
        start = match.end()
    pieces.append(escape(text[start:]))
    return "".join(pieces)


def build():
    source = (ROOT / "research/llms.txt").read_text()
    updated = re.search(r"^Last updated: (\d{4}-\d{2}-\d{2})\.$", source, re.M)
    require(updated, "research/llms.txt needs a Last updated: YYYY-MM-DD. line")
    date.fromisoformat(updated[1])
    require(date.fromisoformat(updated[1]) <= date.today(), "Last updated date is in the future")
    chunks = re.split(r"^### ", source, flags=re.M)[1:]
    papers = []
    for chunk in chunks:
        chunk = re.split(r"^## ", chunk, maxsplit=1, flags=re.M)[0].strip()
        heading, body = chunk.split("\n", 1)
        match = re.search(r"\[PDF\]\((https://kasprzyk\.work/research/pdf/[^)]+\.pdf)\)", body)
        require(match, f"Missing PDF link: {heading}")
        pdf = match[1]
        slug = Path(urlsplit(pdf).path).stem
        authors = re.search(r"^- Authors: (.+)$", body, re.M)
        require(authors, f"Missing authors: {heading}")
        papers.append(dict(heading=heading, body=body.strip(), pdf=pdf, slug=slug,
                           url=RESEARCH + f"summaries/{slug}.md", authors=authors[1],
                           group="Preprints" if "- Status: Preprint" in body else "Publications"))
    require(len({p["slug"] for p in papers}) == len(papers), "Duplicate PDF stems")
    count = re.search(r"summaries of the (\d+) works", source)
    require(count and int(count[1]) == len(papers), "Research guide's work count is stale")
    root_source = (ROOT / "llms.txt").read_text()
    require(f"each of the {len(papers)} " in root_source, "Root guide's work count is stale")

    # Match by stable PDF URL, without interpreting or rewriting mathematics.
    research_html = (ROOT / "research/index.html").read_text()
    entries = [m[0] for m in re.finditer(r"<li>.*?</li>", research_html.split('id="edited"')[0], re.S)
               if re.search(r'<a href="pdf/[^\"]+\.pdf">', m[0])]
    expected_pdfs = []
    for entry in entries:
        pdf = RESEARCH + re.search(r'href="(pdf/[^\"]+\.pdf)"', entry)[1]
        expected_pdfs.append(pdf)
        matches = [p for p in papers if p["pdf"] == pdf]
        require(len(matches) == 1, f"Missing or duplicate summary for {pdf}")
        paper = matches[0]
        metadata = paper["body"].split("**Summary.**", 1)[0]
        for doi in re.findall(r"https://doi.org/([^\s)]+)", metadata):
            require(doi in entry, f"DOI mismatch for {pdf}: {doi}")
        for arxiv in re.findall(r"https://arxiv.org/abs/([^\s)]+)", metadata):
            require(arxiv in entry, f"arXiv mismatch for {pdf}: {arxiv}")
        require(f'href="summaries/{paper["slug"]}.md"' in entry,
                f"Research page needs a summary link for {pdf}")
    require(set(expected_pdfs) == {p["pdf"] for p in papers}, "Summary coverage differs from research page")

    topics = source.split("## Guide by topic\n", 1)[1].split("## Glossary\n", 1)[0].strip()
    topic_lines = [line for line in topics.splitlines() if line.startswith("- **")]
    summary_urls = {p["url"] for p in papers}
    require(all(url in summary_urls for line in topic_lines for _, url in LINK.findall(line)),
            "Topic guide links to an unknown summary")
    require(not any(re.search(r'"[^"\n]+"', line) for line in topic_lines),
            "Topic guide has unlinked paper titles")
    glossary = source.split("## Glossary\n", 1)[1].split("## Publications\n", 1)[0].strip()
    outputs = {}
    for paper in papers:
        outputs[f'research/summaries/{paper["slug"]}.md'] = (
            f'# {paper["heading"]}\n\nLast updated: {updated[1]}.\n\n'
            f'{NOTICE}\n\n'
            f'[Research summaries]({RESEARCH}summaries/index.md) · '
            f'[Glossary]({RESEARCH}summaries/glossary.md) · '
            f'[All summaries]({RESEARCH}llms.txt)\n\n{paper["body"]}\n'
        )
    outputs["research/summaries/glossary.md"] = (
        f'# Research glossary\n\nLast updated: {updated[1]}.\n\n'
        f'[Research summaries]({RESEARCH}summaries/index.md)\n\n{glossary}\n'
    )
    index = (
        '# Research summaries — Alexander M Kasprzyk\n\n'
        f'> A guide to {len(papers)} papers, preprints, a policy report and a PhD thesis. '
        'Follow a topic or paper link to fetch just the relevant summary, with its PDF, '
        'bibliography and data/code references.\n\n'
        f'Last updated: {updated[1]}.\n\n{NOTICE}\n\n'
        f'[Research page]({RESEARCH}index.html) · [Glossary]({RESEARCH}summaries/glossary.md) · '
        f'[All summaries in one file]({RESEARCH}llms.txt)\n\n'
        '## Guide by topic\n\n' + '\n\n'.join(topic_lines) + '\n'
    )
    for group in ("Publications", "Preprints"):
        index += f'\n## {group}\n\n'
        index += '\n'.join(f'- [{p["heading"]}]({p["url"]})' for p in papers if p["group"] == group) + '\n'
    outputs["research/summaries/index.md"] = index
    topic_html = []
    for line in topic_lines:
        label, titles = line.removeprefix("- **").split(":** ", 1)
        topic_html.append(f'<li><strong>{escape(label)}:</strong> {markdown_links_html(titles)}</li>')
    listing = ''
    for group in ("Publications", "Preprints"):
        listing += f'<h2 class="section" id="{group.lower()}">{group}</h2>\n<ul class="publications">\n'
        listing += '\n'.join(
            f'<li><a href="{escape(p["slug"])}.md">{escape(p["heading"])}</a><br>\n'
            f'{escape(p["authors"])}. <a href="{escape(p["pdf"])}">PDF</a></li>'
            for p in papers if p["group"] == group)
        listing += '\n</ul>\n'
    outputs["research/summaries/index.html"] = f'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Research summaries · Alexander M Kasprzyk</title>
<meta name="description" content="Research summaries by topic and paper, with links to PDFs, data and code, covering algebraic geometry, Fano varieties, mirror symmetry and combinatorics.">
<link rel="canonical" href="{RESEARCH}summaries/index.html">
<link rel="stylesheet" href="../../style.css">
<link rel="describedby" href="../llms.txt" type="text/plain" title="Detailed research summaries">
<link rel="alternate" href="index.md" type="text/markdown" title="Research summaries in Markdown">
<link rel="icon" href="/favicon.ico" type="image/vnd.microsoft.icon" sizes="16x16 32x32 48x48">
<link rel="icon" href="/favicon.png" type="image/png" sizes="256x256">
<link rel="apple-touch-icon" href="/apple-touch-icon.png" sizes="180x180">
</head>
<body>
<a class="skip-link" href="#main-content">Skip to main content</a>
<header>
<p class="owner"><a href="../../index.html">Alexander M Kasprzyk</a></p>
<h1 class="title">Research summaries</h1>
<nav aria-label="Research summary links"><ul class="topnavigation">
<li><a href="../index.html">Research</a></li>
<li><a href="index.md">Markdown index</a></li>
<li><a href="glossary.md">Glossary</a></li>
<li><a href="../llms.txt">All summaries in one file</a></li>
</ul></nav>
</header>
<main id="main-content" tabindex="-1">
<p>Summaries of {len(papers)} works, grouped by topic and publication status. Each paper link opens a separate Markdown summary with bibliographic details and links to its PDF, data and code.</p>
<p>{NOTICE} Last updated: <time datetime="{updated[1]}">{updated[1]}</time>.</p>
<h2 class="section" id="topics">Guide by topic</h2>
<ul class="itemize">
{chr(10).join(topic_html)}
</ul>
{listing}</main>
<footer><nav aria-label="Site"><ul class="navigation">
<li><a href="../../index.html">Contact Information</a></li>
<li><a href="../index.html">Research</a></li>
<li><a href="../../llms.txt">Site guide for AI assistants</a></li>
</ul></nav></footer>
</body>
</html>
'''
    # Use existing canonical URLs, omitting redirects and verification documents.
    urls = {SITE + 'llms.txt', RESEARCH + 'llms.txt'}
    for path in ROOT.rglob('*.html'):
        if '.git' in path.parts:
            continue
        text = outputs.get(path.relative_to(ROOT).as_posix(), path.read_text())
        canonical = re.search(r'<link rel="canonical" href="([^\"]+)"', text)
        if canonical:
            urls.add(unescape(canonical[1]))
    urls.update(SITE + name for name in outputs)
    ns = 'http://www.sitemaps.org/schemas/sitemap/0.9'
    ET.register_namespace('', ns)
    tree = ET.Element(f'{{{ns}}}urlset')
    for url in sorted(urls):
        ET.SubElement(ET.SubElement(tree, f'{{{ns}}}url'), f'{{{ns}}}loc').text = url
    ET.indent(tree)
    outputs['sitemap.xml'] = '<?xml version="1.0" encoding="utf-8"?>\n' + ET.tostring(tree, encoding='unicode') + '\n'

    # Check all generated links and the local links in both source guides.
    for name, text in {**outputs, 'llms.txt': root_source, 'research/llms.txt': source}.items():
        if name.endswith('.html'):
            links = Links(text).links
        elif name.endswith('.xml'):
            links = [n.text for n in ET.fromstring(text).iter(f'{{{ns}}}loc')]
        else:
            links = [url for _, url in LINK.findall(text)]
        for link in links:
            url = urlsplit(urljoin(SITE + name, link))
            if url.netloc != 'kasprzyk.work':
                continue
            target = unquote(url.path).lstrip('/') or 'index.html'
            if target.endswith('/'):
                target += 'index.html'
            require(target in outputs or (ROOT / target).is_file(), f'{name}: missing target {target}')
    return outputs, len(papers)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true', help='Validate without writing files')
    args = parser.parse_args()
    try:
        outputs, count = build()
        stale = []
        for name, content in outputs.items():
            path = ROOT / name
            if path.exists() and path.read_text() == content:
                continue
            stale.append(name)
            if not args.check:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text(content)
        if args.check and stale:
            print('Regenerate stale files with python3 scripts/build_research_guides.py:', *stale, sep='\n', file=sys.stderr)
            return 1
        print(f'Validated {count} paper summaries, identifiers, coverage and local links; '
              f'{len(outputs)} generated files are current.')
        return 0
    except (ValueError, KeyError, IndexError) as error:
        print(f'Validation failed: {error}', file=sys.stderr)
        return 1


if __name__ == '__main__':
    sys.exit(main())
