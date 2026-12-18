# Commitment — 2026-12-18

SHA-256 of a tar archive containing 1,180 equal-circle packings found with circlepack (development version),
each exact-verified, improving on the best-known radii published by Packomania on 2026-12-18
(N > 200 in ccq, crc_200 ... crc_800, crt, csc, and 36 entries of crc_var).

```
352fdbf54e47185e089e2497db31b58e5959ed65bef25355b96be7de4290a6bd  candidates-2026-12-18.tar
```

The archive will be published after processing by Packomania. Built with:

    tar --sort=name --mtime='2026-12-18 00:00:00Z' --owner=0 --group=0 \
        --numeric-owner --format=gnu -cf candidates-2026-12-18.tar selection.tsv sources
