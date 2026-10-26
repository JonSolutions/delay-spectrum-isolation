# Verifier isolation

The verifier image is separate and has no network access. `/tests` and `/logs/verifier` are root-only before candidate code executes.

The collected candidate artifact is `/app/epatlas/solver.py`. Before replay it is changed to root ownership and mode `0444`. Each candidate invocation receives a private writable directory containing only its input and output path.

Candidate execution uses uid/gid 10001 through `setpriv --no-new-privs --clear-groups`. The verifier supplies a minimal environment, starts each run in a new process session, kills the process group after completion or timeout, and performs a second process-table sweep for any process still owned by uid 10001.

Reward begins at zero. Only a successful completed pytest run replaces `/logs/verifier/reward.txt` with `1`. CTRF output is root-owned and candidate-inaccessible.
