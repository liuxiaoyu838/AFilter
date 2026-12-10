# Raw verification output

One JSON per script, named for it. `phase_rosetta.log` and `s1_strip.log` are the console output
of the two sharded structural runs.

Two kinds of intermediate are **not** shipped, because they are large and regenerate in minutes
from the scripts beside them:

* `s5_{vhh,vhvl}_<shard>.json` - the 152,316 recomputed interface-energy values. Their comparison
  against the archive is in `v37_s5_compare.json`.
* `s2_{vhh,vhvl}_<shard>.json` - the per-shard hydrogen round-trip results, summarised in
  `v22_s2_roundtrip.json`.
