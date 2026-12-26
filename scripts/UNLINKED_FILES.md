# Files without incoming internal links

Audit of the current repository on 23 December 2026. This describes the local website content, including changes that have not been published.

## Results

| Category | HTML pages | PDFs | Other files | Total |
| --- | ---: | ---: | ---: | ---: |
| No incoming link from another published file | 1 | 26 | 2 | 29 |
| Linked only within disconnected groups | 0 | 0 | 0 | 0 |
| Total unreachable from the homepage | 1 | 26 | 2 | 29 |

The legacy redirect page below is a compatibility entry point; lacking an internal link does not make it redundant. External websites, bookmarks or search results may still link to any of these URLs.

## Pages with no incoming internal link

- [seminars/msg.html](../seminars/msg.html) — legacy redirect to `seminars/emsg.html`

## PDFs with no incoming internal link

- [research/outreach/NewScientist.pdf](../research/outreach/NewScientist.pdf)
- [research/pdf/Bunches.pdf](../research/pdf/Bunches.pdf)
- [research/pdf/Combinatorial_Picard.pdf](../research/pdf/Combinatorial_Picard.pdf)
- [research/pdf/GAELTalk.pdf](../research/pdf/GAELTalk.pdf)
- [research/pdf/Magdeburg.pdf](../research/pdf/Magdeburg.pdf)
- [research/pdf/ReidBirthday.pdf](../research/pdf/ReidBirthday.pdf)
- [research/pdf/sigma12-094Appendices.pdf](../research/pdf/sigma12-094Appendices.pdf)
- [seminars/danger3/Amir.pdf](../seminars/danger3/Amir.pdf)
- [seminars/danger3/Elli.pdf](../seminars/danger3/Elli.pdf)
- [seminars/danger3/Hirst.pdf](../seminars/danger3/Hirst.pdf)
- [seminars/danger3/Kazalicki.pdf](../seminars/danger3/Kazalicki.pdf)
- [seminars/danger3/Kohn.pdf](../seminars/danger3/Kohn.pdf)
- [seminars/danger3/Mishra.pdf](../seminars/danger3/Mishra.pdf)
- [seminars/pdf/Garcia2.pdf](../seminars/pdf/Garcia2.pdf)
- [seminars/pdf/join_instructions_reading_group.pdf](../seminars/pdf/join_instructions_reading_group.pdf)
- [teaching/math6991/SchemesExam.pdf](../teaching/math6991/SchemesExam.pdf)
- [teaching/students/pdf/Craddock.pdf](../teaching/students/pdf/Craddock.pdf)
- [teaching/students/pdf/Daisey.pdf](../teaching/students/pdf/Daisey.pdf)
- [teaching/students/pdf/Hamit.pdf](../teaching/students/pdf/Hamit.pdf)
- [teaching/students/pdf/Kobayashi.pdf](../teaching/students/pdf/Kobayashi.pdf)
- [teaching/students/pdf/Mao.pdf](../teaching/students/pdf/Mao.pdf)
- [teaching/students/pdf/Mijovic.pdf](../teaching/students/pdf/Mijovic.pdf)
- [teaching/students/pdf/Nguyen.pdf](../teaching/students/pdf/Nguyen.pdf)
- [teaching/students/pdf/Prince.pdf](../teaching/students/pdf/Prince.pdf)
- [teaching/students/pdf/Viswanathan.pdf](../teaching/students/pdf/Viswanathan.pdf)
- [teaching/students/pdf/Willis.pdf](../teaching/students/pdf/Willis.pdf)

## Other downloads with no incoming internal link

- [research/code/Polytope_Classify.c](../research/code/Polytope_Classify.c)
- [research/code/Weights.c](../research/code/Weights.c)

## Method and exclusions

- Scanned 447 published files and inspected URL annotations in all 340 PDFs; none of the PDF inspections failed.
- Counted actual HTML links and resource references, redirects, Markdown links, plain-text URLs in the LLM guides and other text files, CSS resource URLs, and PDF URL annotations. Closed disclosure panels still count as containing links.
- Recognised root-relative paths, directory indexes, and absolute links to `kasprzyk.work`, `www.kasprzyk.work` and the GitHub Pages hostname. Query strings and fragments do not change which file is referenced.
- Did not count a file linking to itself, canonical metadata, HTML comments, or sitemap entries as evidence of an incoming link. In particular, commented-out course links do not provide a navigation route.
- Followed the link graph from `index.html`, including links from the LLM guides and from reachable PDFs, to identify disconnected groups.
- Excluded repository-only files and directories, including `scripts/`, `.github/`, Git metadata, configuration and caches. This report itself is excluded from publication by `_config.yml`.
- Treated `404.html`, `robots.txt`, `sitemap.xml` and the Google verification file as special endpoints, not dead content.
- This is a repository audit, not a search for external backlinks or a crawl of the deployed site. Some files may be intentionally available by direct URL.
