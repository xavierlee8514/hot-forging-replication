# Deterministic preflight | Zero model calls

Before inference or solver launch, run the local scanner on [driver] and the full suite gate on [deck directory]. Inspect script inputs, includes, material paths, raw particle-count thresholds, starter penetrations and initial density. Confirm that every declared case has a matched starter log. Keep reference readbacks outside solver inputs. Treat missing evidence as a blocked check.

Write a receipt containing scope, checks executed, failures, source lines, case IDs and exit status. For each failure, preserve the failing input, correct its source, and rerun the same command. Exercise a prohibited-input fixture and verify rejection. Record the exact rule for each permitted declaration. Deliver the receipt to [reviewer] with solver launch status and the authorized compute ceiling. Invoke a model only after deterministic checks finish.
