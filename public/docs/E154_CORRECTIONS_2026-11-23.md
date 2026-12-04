# E154 corrections (2026-11-23)

* The two citations rejected by the source filter were described in chat as "invented URLs". That was not established. One (`github.com/WecoAI/aideml`) was in the search results with different letter case, so it was a **false rejection** by a case-sensitive comparison. The other (`arxiv.org/abs/2603.28052`) was not in the returned results; it was never fetched, so whether it exists is unknown. The signed bundles only say NOT_IN_SEARCH_RESULTS, which is accurate, and are unchanged.
* VERIFIED_SOURCE means the URL was returned by the search, loads, and shows at least half of the title words. It does not check the summary, authors or numbers.
* Gate G09 counted 12 topics as searched; three of them ran no search in the first pass (two later retries found works).
* Every E154 Phase 1 gate except G23 is written by the builder, not computed (18 literal PASS). G08, G10 and G22 are backed by checks in the offline verifier; G16 and G30 have no E154 test behind them.
* E154 inputs described E150's H4 as non-inferior; that is corrected in docs/evolution/E150_ERRATA.md.
