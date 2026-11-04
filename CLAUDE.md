# VDJbase back end (digby_backend)

Flask-RESTX back end for vdjbase.org. The front end is williamdlees/digby.

## Site revision work

The approved plan is `docs/site-revision-plan.md`. Work from it:

- Build only what the plan lists, by item ID (B1 to B3 here; S1 to S5 are server configuration; F1 to F9 are front end). Anything outside the plan is a question for Ayelet and William, not code.
- One branch and one pull request per item, titled with its ID, e.g. `B1: shared script helper`.
- No new Python packages and no database or schema change.
- `/admin/api/` is the internal API for the front end only; the published API is `/api/v1`. Do not document or widen the internal API.
- If the code differs from what the plan assumes, stop and say so before working around it.
- An item is done when its back-end checks in "Testing and release" pass on the smallest real study. Say which checks ran and which could not.
