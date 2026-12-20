# TLE snapshot (source of the "current state" constellations)

Two-line element sets downloaded from [CelesTrak](https://celestrak.org) (`gp.php?GROUP=<group>&FORMAT=tle`; groups `gps-ops`, `glo-ops`, `galileo`, `beidou`, `gnss`) on **2026-12-19**.
`gnss.tle` is used for NavIC (IRNSS/NVS) and QZSS (QZS-*). CelesTrak's operational groups are used as published; individual satellite *health* is not verified —
check the NavIC / QZSS satellites in the viewer (each is its own shell, switch off the ones that are not usable).

Refresh and regenerate:  `python python/scripts/import_tle.py --fetch`  (downloads fresh TLEs, rewrites `data/current/*.json` and `web/js/current.js`).
