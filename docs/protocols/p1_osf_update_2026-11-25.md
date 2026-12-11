# P1 registration update on OSF (https://osf.io/35nvh/), started 2026-11-25

OSF registration updates accept no files. The note's content therefore goes into the Summary
field, appended below the unchanged original Summary text. The full note is
`docs/protocols/p1_osf_note_2026-11-22.md`; its SHA-256 is in `prereg_evidence.md`.

## Reason for update (field text)

```text
Appends to the Summary a dated note (p1_osf_note_2026-11-22.md, SHA-256 f3664b20ba49d284b178554214fc8b827231144cf0c2e1b2a88f58a6d43b93ba) about an error in the registered E2 predictions and a correction to Section 2 on Block A. The note was written and committed to the author's repository on 2026-11-22, while this registration was pending. OSF registration updates do not accept files, so the note's content is given in the Summary; the original Summary text is kept unchanged above it. No registered hypothesis, decision rule or prediction file is changed. E2 is evaluated as registered, and rule (b) fails as registered; the P1 report also shows E2 evaluated against the corrected predictions, separately and labelled as a deviation.
```

## Summary addendum (pasted below the original Summary text)

```text
ADDENDUM (appended 2026-11-25; the Summary text above is unchanged)

Note dated 2026-11-22 on the registered predictions and on Block A. It was written and committed to the author's repository on 2026-11-22, while this registration was pending approval (file p1_osf_note_2026-11-22.md, SHA-256 f3664b20ba49d284b178554214fc8b827231144cf0c2e1b2a88f58a6d43b93ba; the repository is released with the P1 report). It was written after P1 results were computed: results for all 60 conditions (methods 1-10, 12 and 13) were computed and examined before the note was written.

1. Error in the registered E2 predictions.
The registered predictions file (predictions.csv, SHA-256 74c6292f449ebc01d41b279294f1c1581763953c48b7333313d37d9a17b148ca, unchanged) was computed with the focal group at theta_F ~ N(+mu, 1). Section 2 of the protocol specifies theta_F ~ N(-mu, 1), and the simulation uses N(-mu, 1). Section 2 and the simulation are correct. The error carries into the E2 values printed in Section 6 and into the direction stated in rule E2(b).
Effect: only the E2 predictions at mu = 0.5 change. Under the registered mechanism, the high-slope items (a = 1.4) are harder for the focal group, by 0.136 to 0.144 logits, and the low-slope items (a = 0.7) are easier, by 0.130 to 0.132. Section 6 states the opposite. Each per-item value at mu = 0.5 belongs to the item's mirror item (i1-i10, i2-i8, i3-i9). E1, E3, E2 at mu = 0, and E2 rules (a), (c), (d) and (e) are unaffected.
How it was found: on 2026-11-22, after the full simulation, a pilot of the summary script on 6 of the 60 conditions showed the opposite sign. The summary was then run on all 60 conditions and its results were examined. The prediction script was corrected after that.
How it is handled: E2 is evaluated exactly as registered, including rule (b). As registered, rule (b) fails for both tests, so E2 is not supported as registered. That result is not replaced. The P1 report describes the error in its deviations section and also shows E2 evaluated against the corrected predictions, separately and labelled as a deviation. No other hypothesis, rule or target is changed.

2. Block A reuses P0's data sets.
The registered Block A seed formula (20261122 + 1000c + r) is P0's formula (20261119 + 1000c + r) shifted by three replications, so Block A replication r regenerates P0's replication r + 3 for r <= 297 (11,880 of 12,000 data sets). Contrary to Section 2, Block A is therefore not an independent replication of P0's methods 1-10, and it is never pooled with P0. Check X2 found the overlap and the registered seeds were kept before any P1 rate was computed: repository commits pushed Nov 21, 9:00 PM EST (overlap) and Nov 22, 12:23 AM EST (seeds kept); the full run began Nov 22, 12:45 AM EST; the first P1 rates were computed on Nov 22 at about 1:30 PM EST. No hypothesis depends on Block A being independent of P0. Block B's conditions are numbered 41-60 in its seed formula (20261121 + 1000c + r).
```

## Status
- Started on 2026-11-25. Submitted ("Submit Changes") on 2026-11-30, as reported by the author.
- Approved: confirmed by the author on 2026-12-02. The registration is public, the Summary is
  tagged "Updated", and the banner dates the update to Nov 25, 2026.
- The submitted texts are exactly the two blocks above.
  - An optional clause for item 2 was suggested after the review but not added: that the
    original Summary already says the 40 conditions are re-run with identical data.
  - The P1 report can make that point instead.
