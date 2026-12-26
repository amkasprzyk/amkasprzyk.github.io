# Maintaining the research guides

This directory contains repository maintenance tools and documentation. It is
excluded from the GitHub Pages/Jekyll website by `_config.yml`, but remains
tracked so contributors and GitHub Actions can use it. An exclusion from the
website does not make these files private in a public GitHub repository.

`research/llms.txt` is the editable source for all research summaries, the topic
guide and glossary. Keep this existing URL and all paper/PDF URLs working.

After editing summaries or adding a paper:

1. Update `research/index.html`, including its link to the individual summary.
   Summary filenames use the existing PDF's filename with `.md` instead of `.pdf`,
   under `research/summaries/`. Keep that filename stable if a paper's title changes.
2. Edit `research/llms.txt`, including its topic links and `Last updated` date.
   When adding/removing an entry, update the work count in both `llms.txt` files.
3. Update the root `llms.txt` and its date if its information changes.
4. Run `python3 scripts/build_research_guides.py` from the repository root.
5. Run `python3 scripts/build_research_guides.py --check` and commit the sources
   together with all generated files.

The generator uses only the Python standard library. It copies each summary
verbatim from the combined file, adds navigation and the source's date, and writes:

- `research/summaries/*.md`: one file per paper, plus an index and shared glossary.
- `research/summaries/index.html`: a browser-friendly index with a Markdown alternate.
- `sitemap.xml`: existing canonical HTML URLs, both `llms.txt` files and generated guides.

Do not edit the generated files directly. They are committed so GitHub Pages can
serve them without a custom build. The generator never deletes files; previously
published summary URLs remain available even if an entry is removed from the index.
Review any such retained files manually if their content needs updating.

Validation checks work counts, summary coverage against PDF links on the Research
page, DOI/arXiv identifiers, links to individual summaries, topic links, local link
targets, and whether generated files match the source. It does not check the live
availability of external links or verify mathematical statements against the PDFs.
GitHub Actions runs the same `--check` command on pushes and pull requests.

Run `python3 scripts/check_site.py` to check all HTML documents for local links
and fragments, metadata, landmark/skip-link basics, image dimensions, text palette
contrast and sitemap consistency. To also validate HTML and CSS against current
standards, download the [Nu Html Checker](https://validator.github.io/validator/)
and run `python3 scripts/check_site.py --vnu-jar /path/to/vnu.jar` (Java 17+).
GitHub Actions runs both checks. These checks do not certify WCAG compliance,
validate mathematical content or test the live availability of external links.

When adding a new HTML page, give it a canonical URL and a `rel="describedby"`
link to `/llms.txt` (or `/research/llms.txt` for research pages), then regenerate
the sitemap. `robots.txt` advertises the sitemap without adding crawl restrictions.

The favicon assets live at the site root: `favicon.ico` contains 16px, 32px and
48px versions, `favicon.png` is 256px square, and `apple-touch-icon.png` is 180px
square. Every HTML document links to them, including the generated summary index;
keep its links in `build_research_guides.py` when changing that template.
