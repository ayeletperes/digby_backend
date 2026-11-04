# VDJbase site revision: plan of action

Oct 22, 2026 · Ayelet Peres. Approved copy of the plan reviewed with William Lees (source: [Claude doc](https://claude.ai/artifact/49mHhcoW4K8HY1XzoVzT3y), mirrored in Google Docs). Change this file only together with the plan.

## Summary

We propose a new landing page, a revised top menu, a Downloads page and one site-wide colour scheme. The work needs **two new back-end endpoints and one helper** and touches about ten front-end files. Everything else reuses endpoints and components that already exist.

The design concept is the [landing page artifact](https://claude.ai/artifact/9tE8voBwzXPcAX9rfNeJgE). It uses the live site's news, help, citation and project data.

## Scope

This plan covers seven changes.

| Area | In this plan | Held or out |
| --- | --- | --- |
| Landing page | Search, question cards, three entry cards, news and docs, cite, contribute | Allele spotlight, population dashboard, stats strip |
| Top menu | AIRR-Seq Data, Genomic Data, Dashboards, Downloads, Reports, Help / About | Macaque Reference Book menu item, Gene Reference dashboard |
| Downloads page | Projects per species and locus, one download each for genotypes, haplotypes and AIRR-seq | Per-sample picking, download of all projects at once |
| Back end | Two script endpoints, one shared script helper, two `dataset_info` fields | Sequence search, AIRR Babel integration |
| Explore AIRR-seq | `/datarep?species=&dataset=` preselects a dataset (done, not committed) | Other changes to the page |
| Look | One colour scheme across the site, the logo unchanged | New fonts, new logo |
| Search visibility | robots.txt, sitemap, page metadata, llms.txt, API rate limits and crawler blocking | Prerendering pages for crawlers |

## Engineering principles

Every item below follows the same rules, so the code stays small and familiar to whoever maintains it next.

- **Reuse before adding.** News and help keep coming from WordPress. Project data keeps coming from `dataset_info`. The menu stays in `app-header`.
- **Angular best practice.** Follow the current Angular best practice for Angular 19, the version the dash branch uses. We stay on 19; William handles any upgrade. Use the official angular-developer skill for guidance and its MCP server to check the documentation for that Angular version. No npm packages beyond what that code base already uses.
- **One pattern per job.** The two new script endpoints copy `download_study_script` and share one helper with it, so all three scripts look and behave the same.
- **Content in one place.** Question cards and contribute links live in one small config file, not spread through templates.
- **Colour in one place.** The scheme is set once in Bootstrap's `$primary` and a few CSS variables, not per component.
- **Delete what goes.** Removed menu items take their routes and unused components with them, so nothing is left half-wired.
- **Small, reviewable changes.** One pull request per work item, each one revertible on its own.

## Current state

Most of what the new pages need already exists. The code base is settled: we build on the dash branches of williamdlees/digby and williamdlees/digby\_backend, which hold the dashboards.

| Piece | Where it lives today | What the plan does with it |
| --- | --- | --- |
| Top menu | `src/app/app-header/app-header.component.html` | Edit: new items, removals |
| Home page | `src/app/home/` with `wordpress.service.ts` (5 news and 5 help posts, title and link only) | Rewrite the template; add date and excerpt to the feed mapping |
| Routes | `src/app/app.module.ts` | Add `/downloads`; point the reference book route to the front page |
| Dashboards | Live on vdjbase-demo.airbabel.org (`/dash_refbook`, `/dash_qtl`), built from a newer Angular code base | Link to them; no change |
| Explore AIRR-seq | `src/app/rep-explore-data/`, study table with a Download Repertoires link | Reuse its study table on the Downloads page |
| Project list | `GET /repseq/dataset_info/{species}/{dataset}` | Add two path fields per study |
| AIRR-seq script | `GET /repseq/download_study_script/{species}/{study}/{dataset}`, curl lines to MADC | Keep; share its script helper |
| Genotype and haplotype files | Per sample under `static/study_data/VDJbase/samples/…`, listed by the sample table (commit 7afcc66) | Wrap in two per-project scripts |
| Dataset preselect | `/datarep?species=&dataset=`, 2 files and 34 lines, not committed | Commit after review |

The repo checked is ayeletperes/digby, branch `master`, Angular 12. The dash branches use Angular 19. What we need from ayeletperes/digby, such as the dataset preselect, is merged into dash first.

## Front-end work

Nine items, mostly edits to existing files; two new components. Sizes: S is under a day, M is two to three days.

| ID | Item | Files | Approach | Size |
| --- | --- | --- | --- | --- |
| F1 | Colour scheme | `src/styles.scss`, `angular.json` | Import Bootstrap from SCSS instead of the prebuilt CSS, set `$primary` and two or three variables to the dashboard palette, add CSS variables for the genomic and AIRR-seq colours | S |
| F2 | Top menu | `app-header.component.html` | Add Dashboards (layout A or B, decision D2), Downloads and a plain Reports link; remove the Analysis dropdown and the reference book menu item | S |
| F3 | Landing page | `home.component.html`, `home.component.scss`, new `home-content.ts` | Rewrite the template in the concept's layout; question cards and contribute links come from `home-content.ts` | M |
| F4 | News and docs | `wordpress.service.ts`, `home.component.ts` | News and docs in the OGRDB style: a search box and category browsing, both served by WordPress (its REST `search=` and `categories=` parameters), so categories are managed in WordPress, not in code. Keep the two existing feeds; also map `date` and the excerpt; page six at a time in the template | M |
| F5 | Search box | `home.component.*` | Uses the existing sequences endpoints (see Search); a result opens the existing `/generep/:species/:dataset/:alleleName` page or the gene in the allele dashboard | M |
| F6 | Download button | `home.component.*` | Small ng-bootstrap dropdown asks for species and locus, then routes to `/downloads?species=&dataset=` | S |
| F7 | Downloads page | new `downloads/` component, `rep-explore-data-panel` | Move the existing study table into a small `study-table` component used by both pages; add Genotypes and Haplotypes columns fed by B2 | M |
| F8 | Dataset preselect | `rep-explore-data.component.ts`, `gene-table-selector.component.ts` | Review and commit the change already made; the Downloads page reads the same query parameters | S |
| F9 | Sequence search link | `reports.component.ts` | Read optional query parameters, e.g. `/reports?report=sequence_search&sequence=…`, and open that report's parameter dialog with the sequence filled in. No back-end change | S |

The landing page keeps the live site's logo and Roboto font. No item adds an npm package.

## Back-end work

Three items, all in `api/vdjbase/vdjbase.py`. No database or schema change; no new package.

| ID | Item | Approach | Size |
| --- | --- | --- | --- |
| B1 | Shared script helper | Move the body of `DownloadStudyScript` into one helper that takes a list of (URL, file name) pairs and returns the script with the existing rate-limit header. The AIRR-seq endpoint then calls it; its output stays byte for byte the same | S |
| B2 | Two new script endpoints | `GET /repseq/download_study_genotypes/{species}/{study}/{dataset}` and `GET /repseq/download_study_haplotypes/{species}/{study}/{dataset}`. Find the study's samples the way `dataset_info` does, build each file URL the way the sample list already does (`BACKEND_LINK` + `static/study_data/VDJbase/samples/…`), skip missing files, call B1. Same decorator, 404s and file-name pattern as the AIRR-seq endpoint | S |
| B3 | Two fields in `dataset_info` | Add `genotypes` and `haplotypes` beside `repertoires` in each study row: the B2 path, or empty when the study has no such files. One existence check per study | S |

The search box needs no new endpoint. `GET /repseq/sequences/{species}/{dataset}` already accepts a name filter; `[{"field":"name","op":"ilike","value":"%IGHV1-69*0%"}]` returned 35 alleles on the live site on 22 Oct 2026. One quirk: the results come back under the key `samples`.

Settled: genotype and haplotype files are small, so they get no rate limit (D7).

## Search

The search box uses two endpoints that already exist; all the new code is in the front end (F5).

1. **Wait for a real query.** After three characters and a 300 ms pause, the box reads the locus from the name: IGHV gives IGH, IGKV gives IGK, IGLV gives IGL, TRBV gives TRB. With no prefix it searches every dataset of the selected species.
2. **Ask the existing endpoints.** One call per matching dataset, usually one:
   - AIRR-seq alleles: `GET /repseq/sequences/{species}/{dataset}` with `filter=[{"field":"name","op":"ilike","value":"%query%"}]`, `cols=["name","gene_name"]`, `page_size=8`.
   - Genomic alleles: the same filter on `GET /genomic/sequences/{species}/{dataset}`.
3. **Group the results.** Genes first (distinct gene names), then alleles, then one "Download curated data for {species} {locus}" row when the locus is known.
4. **Open the right page.** A gene opens the allele dashboard for that gene. An AIRR-seq allele opens the existing `/generep/{species}/{dataset}/{allele}` page. A genomic allele opens the genomic gene table filtered to it.
5. **Hand sequences to the report.** If the text is only nucleotides (A, C, G, T, N, gaps) and at least 30 characters long, the box skips the name search and shows one row: "Search this sequence". It opens the existing sequence-search report (`api/reports/sequence_search.py`) with the sequence filled in. The report stays as it is, because it aligns the query against every candidate sequence.

Both filters were checked on the live site on 22 Oct 2026: `IGHV1-69*0` matched 35 AIRR-seq alleles, `IGHV1-69` matched 237 genomic alleles. Step 5 needs one small Reports-page change (F9).

F5 grows from S to M with the genomic search and the grouping, about one extra day.

## Search visibility and crawler protection

Today vdjbase.org answers `robots.txt`, `sitemap.xml` and `llms.txt` with the app's HTML page, and crawlers probe the internal API (/admin/api/) with malformed requests, such as alleles without a species or results without a page size, as if testing which variations work. That API serves only the front end; its schema is not published. The published API is /api/v1. Five small items fix this with nginx configuration and static files; no application code. Here GEO means making VDJbase easy for AI answer engines to find, read and cite.

| ID | Item | Approach | Size |
| --- | --- | --- | --- |
| S1 | Confirm the probing pattern | From a week of nginx logs, list the failed /admin/api/ requests (missing species, missing page size and similar) by user agent and IP range. Confirm the source, possibly Alibaba, before blocking anything | S |
| S2 | Keep crawlers off the internal API | `robots.txt` disallows `/admin/api/` and points to the published API and its OpenAPI schema. nginx adds `X-Robots-Tag: noindex, nofollow` to every `/admin/api/` response. Only agents that keep probing after that get a 403, with an allowlist for search engines. Rate limits are optional | S |
| S3 | Real `robots.txt` and `sitemap.xml` | Static files that nginx serves before the app's fallback. Allow the pages, disallow /admin/api/, point to the sitemap and to the published API schema | S |
| S4 | Page metadata | In `index.html`: description, Open Graph tags, canonical URL, and schema.org `Dataset` and `WebSite` JSON-LD with the licence and the NAR 2025 citation. Page titles per route through Angular's built-in `Title` service | S |
| S5 | GEO | A plain-text `/llms.txt`: what VDJbase holds, how to cite it, the API base, the main endpoints and the download routes. Serve the existing `static/vdjbase-api-openapi3.yaml` at a stable public URL and link it from `llms.txt` | S |

William agreed to S3 to S5 on 28 Oct 2026. S1 and S2 can ship ahead of everything else, because the probing is happening now. They need server access, not a code release.

No prerendering for crawlers that don't run JavaScript: Angular Universal would be hard to maintain (D9).

## Phases and estimates

The work takes about 16 working days for one developer, a little over three weeks. The extra day is the news and docs search and categories (F4).

| Phase | Items | Estimate |
| --- | --- | --- |
| Gate: plan approved | | |
| 1. Server, back end | S1, S2 crawler limits; S3 to S5 visibility; B1, B2 scripts; B3 `dataset_info` fields | about 4 days |
| 2. Menu and colour | F1 colour scheme; F2 top menu; F8 dataset preselect | about 2 days |
| 3. Landing, downloads | F3 landing page; F4 news, F6 picker; F5, F9 search; F7 downloads page | about 9 days |
| Gate: demo review, D2 vote | | |
| 4. Release | Back end to demo; front end to demo; both to production | about 1 day |

Phases 1 and 2 can run in parallel. The review on the demo site is also where the team votes on the menu layout (D2).

## Testing and release

The back end ships first, then the front end, both through the demo site before production.

1. **Back-end checks**, on the smallest real project (one Human IGK study):
   - The AIRR-seq script is identical before and after B1.
   - Each new script has one line per sample that has the file, and every URL in it downloads.
   - Unknown species or dataset returns 404.
   - `dataset_info` shows the two new fields, empty for a study without the files.
2. **Front-end checks**: `ng build` passes, then a short manual checklist on the demo site:
   - Menu items and links, at desktop width and at phone width.
   - Landing page search, download picker, news and docs paging.
   - Downloads page for each species and locus.
   - `/datarep?species=Human&dataset=IGK` opens with IGK selected.
3. **Review**: one pull request per work item, reviewed by William.
4. **Release**: back end to the demo site, then front end to the demo site, then both to production.

Rollback is per pull request. The Downloads page hides a button whose path is empty, so the front end also works before B2 and B3 are live.

## Open decisions and risks

D1, D4, D5, D7 and D9 are decided; the rest can be settled during the work.

| ID | Decision | Options | Our recommendation |
| --- | --- | --- | --- |
| D1 | Which code base we build on | The branch or repo behind the demo site; `master` of ayeletperes/digby | Decided: the dash branches of williamdlees/digby and williamdlees/digby\_backend. Merge what we need from ayeletperes/digby into dash and treat it as master, or branch off it to keep dash matching the server |
| D2 | Dashboards in the menu | A: one Dashboards dropdown; B: each dashboard as a top-level item, first | Team vote, using the toggle in the concept |
| D3 | Colour scheme | Dashboard palette; current site; logo teal; OGRDB-aligned | Dashboard palette, the team's current preference |
| D4 | Login | Remove the link only; also remove the auth code | Decided: leave as is. The home page has no login; prototype deployments keep their password popup |
| D5 | Macaque Reference Book | Remove route and component; keep the page without a menu link | Decided: drop the menu item, keep the route (it is cited in a paper) and send it to the front page |
| D6 | Where contribute links go | Collaboration post; contact email; a short form | Collaboration post for now |
| D7 | Rate limit on genotype and haplotype files | Same limit as MADC; none (static files) | Decided: no limit; the files are small |
| D8 | Dashboard links in production | Same domain as the site; the demo host | Same domain |
| D9 | Prerender pages for crawlers | Angular Universal now; later; never | Decided: not planned. Angular Universal would be hard to maintain |
| D10 | Who changes the nginx configuration | William; the server host; us with access | Whoever holds server access, with the S1 log numbers first |

Risks:

- **Haplotypes are uneven.** They exist only where a sample allows inference, so some projects will have no haplotype button.
- **News excerpts vary.** Some WordPress posts have weak excerpts; the cards cut them at two lines.
- **The `samples` key in search results** could change if the sequences endpoint is ever cleaned up. The search code reads it in one place.
- **Blocking the wrong crawler.** A user-agent or IP block can catch search engines or legitimate users on the same cloud. S2 starts with robots.txt and noindex headers, keeps an allowlist, and blocks only agents that ignore both.
