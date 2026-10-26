# Negative-control evidence

The scientific checker was exercised against four plausible incomplete result families. Each mutation began from an otherwise correct sealed result so the failure isolates the omitted reasoning step rather than parser or environment problems.

| Partial strategy | Scientific cases passed |
| --- | ---: |
| Locate and classify the double roots, but return zero projectors and contour moments | 0 / 5 |
| Return correct degeneracies and local branches, but omit `M0` and `M1` | 0 / 5 |
| Solve the local roots independently at every loop checkpoint and geometrically re-sort them | 0 / 5 |
| Treat every double root as semisimple and omit the EP Jordan/Puiseux branch | 0 / 5 |

The shipped starter also passes 0 / 5 scientific cases while remaining deterministic. These controls show that locating a double root alone, contour work alone, or local root solves without analytic branch identity are insufficient for reward.
