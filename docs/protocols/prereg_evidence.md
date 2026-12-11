# Pre-registration evidence for P1

Extract of the lab notebook's `docs/protocols/prereg_evidence.md` (commit `3e87634`): the two P1 sections, unchanged except that the citation of the raw GitHub push log is replaced by a note that the author retains it. The rest of that file covers the earlier power study (P0) and the NSDUH studies (P2). Paths named below are the lab notebook's; the files they name are copied into this repository at the same paths.

## First registration in a public registry: P1, Part I (2026-11-21)

- **Registered:** publicly on OSF on 2026-11-21, https://osf.io/35nvh/ (DOI pending; OSF mints
  it after registration).
- **Contents:** the protocol `papers/p1/protocol/p1_simulation_ADEMP.md` (repository commit
  `5716f64`) and the exact predictions `results/power_extension/predictions.csv`.
- **Not registered:** the scripts that computed the predictions (`R/13_extension_predict.R`,
  `R/power/exact_power.R`). They stay in this repository until the P1 report.
- **Data access answer:** "Data does not yet exist". No data set of the plan had been generated.
- **Keep the repository copy of the protocol identical to the registered version.** Later changes
  go to OSF amendments and are labelled in the report.

## Note on the P1 registration: E2 prediction error and Block A seeds (2026-11-22)

- **File:** `docs/protocols/p1_osf_note_2026-11-22.md`, committed and pushed on 2026-11-22.
  - SHA-256: `f3664b20ba49d284b178554214fc8b827231144cf0c2e1b2a88f58a6d43b93ba`.
  - The copy uploaded to the Files of the OSF project "DIF tests for binary items: more methods,
    unequal groups and unequal discrimination (registered simulation)" must be byte-identical.
  - The registration is https://osf.io/35nvh/.
  - Earlier versions were not uploaded:
    - commit `38f60ec` (SHA-256 `90966083…`) named the project wrongly;
    - commit `2b31563` (SHA-256 `681d98e4…`) lacked the dated commit and push times for item 2;
    - commit `49bc71d` (SHA-256 `89eda4da…`) said "Posted on 2026-11-22". The project upload has
      to wait for the registration's approval, so the date-neutral wording replaced it;
    - commit `4757986` (SHA-256 `ccd648d2…`) named the project by title. No parent project has
      been found yet, so the wording now names only the registration.
- **Why on the project, not the registration.** The P1 registration, submitted 2026-11-21, was
  pending approval, so nothing could be added to it.
  - Do not cancel it to add the note. A re-registration made after seeing results would not be a
    valid preregistration.
  - After approval, link the note from the registration wherever OSF allows it.
- **Upload plan (superseded).** The plan was to upload the file to a project linked to the
  registration after approval; the 35nvh Files page refused uploads while the registration was
  pending. Instead, the note's content went into the approved registration itself, as an OSF
  update (see "OSF update" below). That is a stronger record than a project upload, so the file
  upload is no longer needed.
- **Proof of timing:** the OSF upload timestamp (server-side, independent) and the push of this
  commit. A git commit date is self-reported and the repository is private until the P1 report,
  so the OSF timestamp is the primary proof.
- **Content:**
  - The registered E2 predictions were computed with the focal group at N(+μ, 1) instead of the
    protocol's N(−μ, 1). R/13 was fixed in `dae28be`.
  - E2 is evaluated as registered (Not supported); the corrected evaluation is reported as a
    deviation.
  - Block A reuses P0's data sets (r ≤ 297 = P0's r + 3).
- **Email timestamp.** On 2026-11-22 at 6:50 PM EST, the note's SHA-256 and commit were emailed
  from the author's Syracuse account to the author's personal Gmail account.
  - The received message is DKIM-signed by syr.edu.
  - Checked from the raw message:
    - Gmail received it at 2026-11-22 23:50:48 UTC; the Exchange arrival time is 23:50:45 UTC.
    - DKIM (d=syr.edu, s=selector2) passed. It covers the From, Date, Subject and Message-ID
      headers and the body, which holds the SHA-256 and the commit.
    - SPF and DMARC passed. Google's ARC seal records the passes at receipt.
    - The SHA-256 and the commit in the body match this log exactly.
  - The author keeps the message, and optionally its raw `.eml`. It is not stored in this
    repository because it contains personal addresses.
- **Push times.** Raw GitHub push-event export retained by the author; available on request. Item
  2's times come from it.
- **OSF update (started 2026-11-25).** The registration was approved, and OSF registration updates
  accept no files.
  - The note's content goes into the Summary field, appended below the unchanged original text.
  - The texts are in `docs/protocols/p1_osf_update_2026-11-25.md`.
  - The first "Reason for update" draft said corrected predictions appear "only as a labeled
    exploratory comparison". That is replaced by the text in that file, which matches the note.
  - Submitted on 2026-11-30, as reported by the author.
  - **Approved.** The author confirmed on 2026-12-02 that the update was approved.
    - The registration page (https://osf.io/35nvh/overview) shows "Public registration".
    - Its banner reads "This is an update to the original registration. This update was made on
      Nov 25, 2026", followed by the reason text.
    - The Summary is tagged "Updated" and carries the addendum.
  - **The record is complete.** The note's content, with its SHA-256, is in the public
    registration. The file with that hash is in this repository, which is released with the P1
    report. The email timestamp and the GitHub push log back up the 2026-11-22 date.
