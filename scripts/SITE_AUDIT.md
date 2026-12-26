# Website standards audit — 23 December 2026

The local site passes the Nu HTML/CSS checker and the automated browser checks
described below. This is not a certification of complete WCAG conformance.
All existing file paths, PDF paths, HTML links and anchor targets were preserved.
The changes have not been published.

## Checks and results

| Check | Result |
| --- | --- |
| HTML conformance | 34 HTML documents checked with Nu 26.12.22; no errors or warnings. The Google verification token is deliberately not an HTML document. |
| CSS conformance | `style.css` checked with Nu; no errors or warnings. |
| Internal navigation | All local HTML `href`/`src` targets and HTML fragments resolve, with exact filename case. No duplicate IDs. |
| Metadata | Content pages have a language, UTF-8 declaration, responsive viewport, title, description and site-guide link. Indexable pages have a canonical URL. The error page is marked `noindex`; redirect documents retain their existing destinations. |
| Keyboard navigation | On all 32 content pages, the first Tab reaches the skip link; Enter focuses the main-content landmark at both tested widths. |
| Browser accessibility | Axe-core 4.14.1 returned no violations for WCAG 2 A/AA, 2.1 AA, 2.2 AA and best-practice tags on 32 content pages at both 320px and 1440px, plus four dark-mode checks at 390px: 68 checks in Chrome Headless 159.0.8154.112. |
| Responsive layout | No page-wide horizontal overflow on the 32 content pages at either tested width. Schedule tables retain their own horizontal scrolling. |
| Landmarks | Chrome's accessibility tree exposes exactly one main landmark on every content page at both tested widths. |
| Contrast | Light-mode muted text is 5.74:1 and accent text 6.25:1; dark-mode muted text is 6.86:1 and accent text 8.74:1. Both palettes' primary text also exceeds the 4.5:1 AA threshold. |
| Images | All HTML images have alternative text and explicit dimensions. Book covers retain their 200px display width. |
| Research guides | All 54 summaries, their identifiers, coverage, generated files and local links pass the guide checker. |
| Sitemap | Contains 89 unique URLs with existing targets. Advertised by the repository's `robots.txt`. |

The browser checks used the actual local pages served over HTTP, including their
styles and images. The outreach page's section columns retain their previous
horizontal positions after the landmark change. Taller navigation targets add
approximately four pixels of vertical spacing on that page.

## Improvements made during this audit

- Added keyboard skip links and visible keyboard focus styles.
- Kept semantic header, main, footer and navigation elements as layout boxes,
  replacing the use of `display: contents` for the desktop grid. This also makes
  the main element a working skip-link target.
- Added a label to the homepage navigation.
- Made navigation links and abstract toggles at least 24px tall at the default
  font size, addressing small-target findings from the browser audit.
- Reserved space for images that previously lacked dimensions, reducing layout
  movement while loading.
- Made horizontally scrolling schedule regions focusable and labelled.
- Replaced empty workshop table headers with empty data cells and marked the
  course-outline layout table as presentational.
- Changed the legacy seminar redirect from a one-second delay to an immediate
  redirect; its JavaScript uses history replacement to avoid a Back-button loop.
- Added a custom `404.html` with recovery links and root-relative resources, so
  it also works when the missing URL is nested several directories deep.
- Added `scripts/check_site.py` and extended GitHub Actions to check the site,
  HTML/CSS conformance and research-guide consistency on pushes/pull requests.

## Live hosting observations

Read-only checks of `kasprzyk.work` on the audit date confirmed:

- HTTP redirects permanently to HTTPS (301), and the HTTPS homepage returns 200.
- Both existing `llms.txt` files return 200 with `text/plain; charset=utf-8`.
- A nonexistent URL returns a real 404 status rather than a successful homepage.
- The site is served through Cloudflare with GitHub Pages origin headers.

The homepage response did not include `Strict-Transport-Security`,
`X-Content-Type-Options`, `Referrer-Policy`, `Content-Security-Policy` or
`X-Frame-Options`. These are potential hosting hardening improvements, not HTML
validation failures. Configure suitable policies at Cloudflare, reviewing HSTS
scope and framing requirements before enabling them. A tailored CSP should be
tested with Cloudflare features such as email obfuscation before enforcement;
the site owner's desired policy is needed for those decisions. No hosting
settings were changed.

The live `robots.txt` currently contains Cloudflare-generated comments. Once the
local changes are published, check that its response also contains the sitemap
declaration and that Cloudflare does not replace the intended file.

## Limits and optional next steps

- Automated accessibility checks cover only some WCAG requirements. Manual checks
  with VoiceOver/Safari, Firefox and real touch devices would complement this
  Chrome run. PDF tagging, reading order and scanned-document accessibility were
  not audited.
- The audit did not crawl every external link in historical seminar/course
  archives. Existing external URLs were preserved. Outbound HTTP links are not
  embedded mixed content and were not rewritten speculatively.
- Open Graph/social-preview metadata and Person/ScholarlyArticle
  structured data could improve presentation or machine-readable attribution.
  They are optional enhancements, not requirements for HTML conformance.
- The custom error page, new navigation and sitemap need their production
  responses checked after publication. This audit does not publish changes.

## Repeatable checks

```sh
python3 scripts/build_research_guides.py --check
python3 scripts/check_site.py
python3 scripts/check_site.py --vnu-jar /path/to/vnu.jar
```

The Python checks use only the standard library. Nu requires Java 17 or later.
The one-off browser audit used tools installed in `/tmp`; no browser or npm
dependencies were added to this repository.

References:

- [Nu Html Checker](https://validator.github.io/validator/)
- [W3C: skip navigation](https://www.w3.org/WAI/tutorials/page-structure/in-page-navigation/)
- [MDN: accessibility considerations for display: contents](https://developer.mozilla.org/en-US/docs/Web/CSS/Reference/Properties/display#display_contents)
- [W3C: immediate client-side redirects](https://www.w3.org/WAI/WCAG22/Techniques/html/H76)
- [GitHub Pages: custom 404 pages](https://docs.github.com/en/pages/getting-started-with-github-pages/creating-a-custom-404-page-for-your-github-pages-site)
- [Cloudflare: response-header managed transforms](https://developers.cloudflare.com/rules/transform/managed-transforms/)
