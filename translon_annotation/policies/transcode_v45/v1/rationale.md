# v1 rationale

This is the baseline policy snapshot for the TransCODE v45 comprehensive
candidate set. It keeps observation, observability, attribution, and final
category as separate decisions. In particular, observed but unresolved signal
is not converted into `not translated`.

Candidate-specific regions are an attribution aid, not an observability gate. A shared body can
support locus-level density, frame, periodicity, uniformity, and stop evidence even when no read
can be assigned uniquely to one start. The scorer therefore emits locus metrics and attribution
metrics separately, and the policy reports both before assigning the release category.

Thresholds are provisional calibration parameters. Changes to them require a
new policy directory and a transition report; the v1 files must not be edited
in place after a run has been released.
